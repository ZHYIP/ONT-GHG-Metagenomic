#!/usr/bin/env python3
"""
explain_calls.py <lengths folder> <sample> <calls.tsv.gz> <score folder> <truth genes.tsv> <ko, gene.tsv> <id2gene.map> <out folder>

A second look at a score: what each false call and each missed gene is. It decides nothing (README.md, "Reported next to it").

false.tsv    calls beyond the true copies of the gene on that read, by what lies there on the genome:
               below_threshold   a protein with a hit to the gene's own model, under KofamScan's threshold (the truth may be too strict)
               other_family      a protein that KOfam puts into another family
               no_family         a protein without a family among those searched
               short_piece       a true copy of the gene of which the read covers less than half
               second_call       a true copy that is counted already on this read
               no_gene           no annotated protein
               no_place          the region lies outside the unique alignment of the read
missed.tsv   true copies on genomes above 3x that were not counted, by what the pipeline has at that place of the read:
               partial | foldback | overlap ...   a hit to the gene that was not counted, with the reason the pipeline gives
               other_label       a counted hit to another label
               no_hit            nothing
Both list the database entry, so that a wrong label can be named.
"""
import csv
import gzip
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gene_lengths"))
from build_lengths import hits, ko_table, significant      # noqa: E402
from judge_copies import Genes, load_places, project       # noqa: E402


def tsv(path):
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as fh:
        yield from csv.DictReader((x for x in fh if x[0] != "#"), delimiter="\t")


def at(place, genes):
    """The annotated protein that holds most of a region, at least half of it, or of which the region holds at least half."""
    contig, a, b, _ = place
    share = lambda g: min(b, g[1]) - max(a, g[0]) + 1       # noqa: E731
    best = max(genes.near(contig, a, b), key=share, default=None)
    return best if best and share(best) >= 0.5 * min(b - a + 1, best[1] - best[0] + 1) else None


def on_read(place, start, end):
    """A stretch of the genome -> its region on the read, by one alignment."""
    qs, qe, strand, _, ts, te = place
    scale = (qe - qs + 1) / (te - ts + 1)
    lo, hi = (max(start, ts) - ts) * scale, (min(end, te) - ts) * scale
    return (qs + lo, qs + hi) if strand == "+" else (qe - hi, qe - lo)


def main():
    lengths, sample, calls, score, truth_genes, gene_ko, id2gene, out = sys.argv[1:]
    lengths, score, out = Path(lengths), Path(score), Path(out)
    ko = ko_table(lengths / "ko_list")
    model = defaultdict(set)                               # gene -> KOs that stand for it in the truth
    for r in tsv(gene_ko):
        model[r["gene"]].add(r["ko"])
    label = dict(line.rstrip("\n").split("\t")[:2] for line in open(id2gene))
    found = defaultdict(list)
    for prot, k, full, domain in hits(lengths / "refs.tbl"):
        if prot.startswith(sample + "~"):
            found[prot.split("~", 1)[1]].append((full, k, significant(full, domain, ko[k])))
    genes = Genes((r["contig"], int(r["start"]), int(r["end"]), r["protein"]) for r in tsv(lengths / sample / "refs.coords.tsv"))
    true_protein = {r["protein"]: r["gene"] for r in tsv(truth_genes)}
    places = load_places(lengths / sample / "reads.paf")
    copies = {(r["read_id"], r["gene"], r["contig"], int(r["gene_start"])) for r in tsv(score / "truth_all.tsv")}
    regions, left = defaultdict(list), Counter(c[:2] for c in copies)
    for r in tsv(calls):
        if r["read_id"] in places and r["gene"] != "non_target":
            regions[r["read_id"]].append(r)

    def protein_at(r):
        p = project(int(r["qstart"]), int(r["qend"]), places[r["read_id"]])
        return p and (p, at(p, genes))

    false = []
    for rid, rows in regions.items():
        counted = defaultdict(list)
        for r in rows:
            if r["counted"] == "1" and r["gene"] in model:
                counted[r["gene"]].append((r, protein_at(r)))
        for g, x in counted.items():
            extra, used, order = len(x) - left[rid, g], set(), []
            if extra <= 0:
                continue
            for r, seen in x:                              # calls on a true copy that no other call has used come last: they are the right ones
                prot = seen and seen[1] and seen[1][2]
                right = bool(prot) and (rid, g, seen[0][0], seen[1][0]) in copies and prot not in used
                used |= {prot} if right else set()
                order.append((right, r, seen, prot))
            for right, r, seen, prot in sorted(order, key=lambda z: z[0])[:extra]:
                best = max(found.get(prot, []), default=None) if prot else None
                own = max((f for f in found.get(prot, []) if f[1] in model[g]), default=None) if prot else None
                if seen is None:
                    kind = "no_place"
                elif not prot:
                    kind = "no_gene"
                elif true_protein.get(prot) == g:
                    kind = "second_call" if (rid, g, seen[0][0], seen[1][0]) in copies else "short_piece"
                elif own:
                    kind = "below_threshold"
                else:
                    kind = "other_family" if best and any(f[2] for f in found[prot]) else "no_family"
                false.append([g, kind, rid, r["qstart"], r["qend"], r["sseqid"], label.get(r["sseqid"], "-"), r["pident"], r["bitscore"], prot or "-",
                              best[1] if best else "-", ko[best[1]]["definition"] if best else "-",
                              f"{own[0]:.1f}/{ko[own[1]]['threshold']}" if own else "-"])
    missed = []
    want = defaultdict(list)
    for r in tsv(score / "truth_lod.tsv"):
        want[r["read_id"], r["gene"]].append(r)
    for (rid, g), here_true in want.items():
        rows = regions.get(rid, [])
        n = len(here_true) - sum(r["counted"] == "1" and r["gene"] == g for r in rows)
        found_there = []
        for t in here_true:
            s, e = int(t["gene_start"]), int(t["gene_end"])
            here = [on_read(p, s, e) for p in places[rid] if p[3] == t["contig"] and min(p[5], e) > max(p[4], s)]
            near = [r for r in rows if any(min(hi, int(r["qend"])) - max(lo, int(r["qstart"])) > 0.5 * min(hi - lo, int(r["qend"]) - int(r["qstart"])) for lo, hi in here)]
            own = [r for r in near if r["gene"] == g]
            if any(r["counted"] == "1" for r in own):
                found_there.append((1, t, "counted", own[0]))
            elif own:
                found_there.append((0, t, own[0]["note"] or "not_counted", own[0]))
            elif near:
                other = max(near, key=lambda r: (r["counted"] == "1", float(r["bitscore"])))
                found_there.append((0, t, "other_label" if other["counted"] == "1" else "other_label_not_counted", other))
            else:
                found_there.append((0, t, "no_hit", None))
        for _, t, kind, r in sorted(found_there, key=lambda z: z[0])[:max(0, n)]:
            missed.append([g, kind, rid, t["contig"], t["gene_start"], t["gene_end"], r["sseqid"] if r else "-", r["gene"] if r else "-", r["pident"] if r else "-"])
    out.mkdir(parents=True, exist_ok=True)
    for name, head, rows in (("false", "gene kind read_id qstart qend entry label pident bitscore protein best_ko definition own_score/threshold", false),
                             ("missed", "gene kind read_id contig gene_start gene_end entry counted_as pident", missed)):
        with open(out / f"{name}.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(head.split())
            w.writerows(sorted(rows))
        for (g, kind), n in sorted(Counter((r[0], r[1]) for r in rows).items()):
            print(name, g, kind, n, sep="\t")


if __name__ == "__main__":
    main()
