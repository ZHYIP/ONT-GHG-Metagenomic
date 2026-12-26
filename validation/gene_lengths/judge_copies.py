#!/usr/bin/env python3
"""
judge_copies.py <workdir> <outdir> <sample> ...: every counted copy of the genes without a length rule, held against annotated genomes, without and with the rule.

<workdir>/<sample>/ holds now.calls.tsv.gz and rule.calls.tsv.gz (bin/ghg_read_counts.py --per-read-out), reads.paf (where each read comes from), refs.coords.tsv (gene places);
<workdir>/ holds refs.tbl (KOfam models against all proteins, <sample>~<protein>), ko_list, labels.tsv (database id, label), gene_ko.tsv and final_gene_lengths.tsv.

A counted copy is   right     when a gene of one of the label's KOfam families lies there (>= half of the copy) and the read covers >= half of that gene
                    part      when the read covers less than half of that gene (the counting unit says: do not count)
                    wrong     when no such gene lies there
                    unplaced  when the read has no unique place (MAPQ < 20) or the copy lies outside the aligned part; not judged
Labels without a KOfam family are not judged either (column 'no_family').
"""
import bisect
import csv
import gzip
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_lengths import hits, ko_table        # noqa: E402

SEVEN = {"mcrA", "pmoA", "amoA", "amoA_A", "amoA_B", "nirK", "nirS", "nirS_unresolved", "norB", "nosZ"}
KINDS = ("right", "part", "wrong", "unplaced", "no_family")


def significant(full, domain, row):
    """KofamScan's own rule: the score named by score_type reaches the model's threshold; a model without a threshold confirms nothing."""
    try:
        return (domain if row["score_type"] == "domain" else full) >= float(row["threshold"])
    except ValueError:
        return False


def load_places(paf):
    """read -> [(q_start, q_end, strand, contig, t_start, t_end)], 1-based inclusive, unique primary alignments only."""
    places = defaultdict(list)
    for line in open(paf):
        f = line.rstrip("\n").split("\t")
        if int(f[11]) >= 20 and "tp:A:P" in f[12:]:
            places[f[0]].append((int(f[2]) + 1, int(f[3]), f[4], f[5], int(f[7]) + 1, int(f[8])))
    return places


def project(lo, hi, places):
    """Region of a read -> (contig, start, end, alignment) on the genome, by the alignment that holds most of it (at least half), else None."""
    best = max(places, key=lambda p: min(hi, p[1]) - max(lo, p[0]), default=None)
    if best is None or min(hi, best[1]) - max(lo, best[0]) + 1 < 0.5 * (hi - lo + 1):
        return None
    qs, qe, strand, contig, ts, te = best
    a, b = max(lo, qs), min(hi, qe)
    scale = (te - ts + 1) / (qe - qs + 1)
    if strand == "-":
        a, b = qs + qe - b, qs + qe - a
    return contig, ts + (a - qs) * scale, ts + (b - qs) * scale, best


class Genes:
    """Annotated genes with a KOfam family, by place."""
    def __init__(self, rows):
        self.by = defaultdict(list)
        for contig, start, end, kos in rows:
            self.by[contig].append((start, end, kos))
        self.longest = {}
        for c, x in self.by.items():
            x.sort(key=lambda g: g[:2])
            self.longest[c] = max(e - s for s, e, _ in x)

    def near(self, contig, a, b):
        x = self.by.get(contig, [])
        i = bisect.bisect_right(x, b, key=lambda g: g[0])
        while i and x[i - 1][0] >= a - self.longest[contig] - 1:
            i -= 1
            if x[i][1] >= a:
                yield x[i]


def judge_copy(lo, hi, kos, places, genes):
    if not kos:
        return "no_family"
    p = project(lo, hi, places)
    if p is None:
        return "unplaced"
    contig, a, b, aln = p
    seen = "wrong"
    for start, end, k in genes.near(contig, a, b):
        if k & kos and min(b, end) - max(a, start) + 1 >= 0.5 * (b - a + 1):
            if min(aln[5], end) - max(aln[4], start) + 1 >= 0.5 * (end - start + 1):
                return "right"
            seen = "part"
    return seen


def verdict(table, seven_same):
    """table: {sample: {gene: {arm: Counter}}} -> failed points by README.md."""
    bad = [f"1, {s}: calls of the seven genes differ" for s, same in seven_same.items() if not same]
    lost_by_gene, right_by_gene = Counter(), Counter()
    for s, genes in table.items():
        now, rule = Counter(), Counter()
        for g, arms in genes.items():
            now += arms["now"]
            rule += arms["rule"]
            right_by_gene[g] += arms["now"]["right"]
            lost_by_gene[g] += arms["now"]["right"] - arms["rule"]["right"]
        gone = {k: now[k] - rule[k] for k in ("right", "part", "wrong")}
        if gone["right"] > 0.01 * now["right"]:
            bad.append(f"2, {s}: {gone['right']} of {now['right']} right copies lost")
        if sum(gone.values()) < 0.01 * sum(now[k] for k in gone):
            bad.append(f"3, {s}: only {sum(gone.values())} of {sum(now[k] for k in gone)} copies removed")
        if gone["part"] + gone["wrong"] < 0.9 * sum(gone.values()):
            bad.append(f"3, {s}: {gone['right']} of {sum(gone.values())} removed copies are right")
    out = sorted(g for g, n in right_by_gene.items() if n >= 20 and lost_by_gene[g] > 0.05 * n)
    return bad, out


def main():
    w, outdir, samples = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:]
    ko = ko_table(w / "ko_list")
    family = defaultdict(set)
    for r in csv.DictReader(open(w / "gene_ko.tsv"), delimiter="\t"):
        if r["ko"] != "-":
            family[r["gene"]].add(r["ko"])
    label = dict(line.rstrip("\n").split("\t")[:2] for line in open(w / "labels.tsv"))
    prot_ko = defaultdict(set)
    for prot, k, full, domain in hits(w / "refs.tbl"):
        if significant(full, domain, ko[k]):
            prot_ko[prot].add(k)
    table, seven_same, gone = {}, {}, []
    for s in samples:
        rows = csv.DictReader(open(w / s / "refs.coords.tsv"), delimiter="\t")
        genes = Genes((r["contig"], int(r["start"]), int(r["end"]), prot_ko[f"{s}~{r['protein']}"]) for r in rows if f"{s}~{r['protein']}" in prot_ko)
        places, table[s], seven = load_places(w / s / "reads.paf"), defaultdict(lambda: {"now": Counter(), "rule": Counter()}), {}
        kept = {}
        for arm in ("now", "rule"):
            seven[arm], kept[arm] = [], {}
            with gzip.open(w / s / f"{arm}.calls.tsv.gz", "rt") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    if r["gene"] in SEVEN:
                        seven[arm].append(tuple(r.values()))
                    elif r["gene"] != "non_target" and r["counted"] == "1":
                        g, lo, hi = label[r["sseqid"]], int(r["qstart"]), int(r["qend"])
                        kind = judge_copy(lo, hi, family.get(g), places.get(r["read_id"], []), genes)
                        table[s][g][arm][kind] += 1
                        kept[arm][r["read_id"], lo, hi, g] = (kind, r["sseqid"])
        seven_same[s] = sorted(seven["now"]) == sorted(seven["rule"])
        gone += [[s, *key, *v] for key, v in kept["now"].items() if key not in kept["rule"]]
        gone += [[s, *key, *(v[0] + "_new", v[1])] for key, v in kept["rule"].items() if key not in kept["now"]]
    with open(outdir / "counts.tsv", "w") as o:
        o.write("sample\tgene\t" + "\t".join(f"{k}_{a}" for a in ("now", "rule") for k in KINDS) + "\n")
        for s in samples:
            for g in sorted(table[s]):
                o.write("\t".join(map(str, [s, g, *(table[s][g][a][k] for a in ("now", "rule") for k in KINDS)])) + "\n")
    with open(outdir / "removed.tsv", "w") as o:
        o.write("sample\tread_id\tqstart\tqend\tgene\tkind\tentry\n")
        o.writelines("\t".join(map(str, r)) + "\n" for r in sorted(gone))
    for s in samples:
        t = {a: sum((x[a] for x in table[s].values()), Counter()) for a in ("now", "rule")}
        print(s, *(f"{k} {t['now'][k]}->{t['rule'][k]}" for k in KINDS), sep="  ")
    bad, out = verdict(table, seven_same)
    print("labels that lose more than 5 % of 20 or more right copies:", *out or ["none"])
    print("holds" if not bad else "does not hold:\n" + "\n".join(bad))


if __name__ == "__main__":
    main()
