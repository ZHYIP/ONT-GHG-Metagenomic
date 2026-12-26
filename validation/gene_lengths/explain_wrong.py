#!/usr/bin/env python3
"""explain_wrong.py <workdir> <outdir> <sample> ...: what lies where a copy was judged wrong, for the copies that the length rule removes and for those it keeps.

A look after the verdict; it changes no number of judge_copies.py. Writes wrong_explained.tsv."""
import csv
import gzip
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_lengths import hits, ko_table, significant                         # noqa: E402
from judge_copies import SEVEN, Genes, judge_copy, load_places, project       # noqa: E402

KINDS = ("no gene", "gene of none of the families searched", "gene of another family", "gene that fits the label's family below its threshold")


def explain(lo, hi, kos, places, all_genes, scores):
    """scores: {protein: {KO: significant?}}"""
    contig, a, b, _ = project(lo, hi, places)
    there = [p for start, end, p in all_genes.near(contig, a, b) if min(b, end) - max(a, start) + 1 >= 0.5 * (b - a + 1)]
    if not there:
        return KINDS[0]
    seen = scores.get(there[0], {})
    return KINDS[2] if any(seen.values()) else KINDS[3] if kos & set(seen) else KINDS[1]


def main():
    w, out, samples = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:]
    ko, family, scores, n = ko_table(w / "ko_list"), defaultdict(set), defaultdict(dict), Counter()
    for r in csv.DictReader(open(w / "gene_ko.tsv"), delimiter="\t"):
        family[r["gene"]].add(r["ko"])
    label = dict(line.rstrip("\n").split("\t")[:2] for line in open(w / "labels.tsv"))
    for prot, k, full, domain in hits(w / "refs.tbl"):
        scores[prot][k] = significant(full, domain, ko[k])
    for s in samples:
        rows = [(r["contig"], int(r["start"]), int(r["end"]), f"{s}~{r['protein']}") for r in csv.DictReader(open(w / s / "refs.coords.tsv"), delimiter="\t")]
        every, places = Genes(rows), load_places(w / s / "reads.paf")
        named = Genes((c, a, b, k) for c, a, b, p in rows if (k := {x for x, sure in scores.get(p, {}).items() if sure}))
        for r in csv.DictReader(open(out / "removed.tsv"), delimiter="\t"):
            if (r["sample"], r["kind"]) == (s, "wrong"):
                n[s, "removed", explain(int(r["qstart"]), int(r["qend"]), family[r["gene"]], places[r["read_id"]], every, scores)] += 1
        with gzip.open(w / s / "rule.calls.tsv.gz", "rt") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["counted"] == "1" and r["gene"] not in SEVEN and r["gene"] != "non_target":
                    lo, hi, kos, at = int(r["qstart"]), int(r["qend"]), family[label[r["sseqid"]]], places.get(r["read_id"], [])
                    if judge_copy(lo, hi, kos, at, named) == "wrong":
                        n[s, "kept", explain(lo, hi, kos, at, every, scores)] += 1
    with open(out / "wrong_explained.tsv", "w") as o:
        o.write("sample\tcopies\twhat_is_there\tn\n")
        for s in samples:
            for arm in ("removed", "kept"):
                for k in KINDS:
                    o.write(f"{s}\t{arm}\t{k}\t{n[s, arm, k]}\n")
    for arm in ("removed", "kept"):
        print(arm, {k: sum(n[s, arm, k] for s in samples) for k in KINDS})


if __name__ == "__main__":
    main()
