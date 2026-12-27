#!/usr/bin/env python3
"""
identity_limit.py <accurate sample folder> <other sample folder> <seven|sulfur> <out.tsv>

Which true copies do read errors cost? Two read sets of one community, scored by run_test.sh. Each gene of the genomes gets the median identity of its counted hits on the accurate reads, that is
how close the nearest database entry is, and then the copies found of the true copies in both sets. A second look after the score; it decides nothing.
Genes without a counted hit on the accurate reads have no such identity and are left out: there the database is the cause, not the reads.
"""
import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gene_lengths"))
from judge_copies import load_places, project      # noqa: E402

BANDS = ((50, 60), (60, 70), (70, 80), (80, 100.1))


def read(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else open(path)) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def score(folder, gene_set):
    """(contig, start, end, gene) -> [true copies, found copies, identities of the hits that found them]"""
    places, on_read, genes = load_places(folder / "reads.paf"), defaultdict(list), {}
    for r in read(folder / gene_set / "score" / "truth_all.tsv"):
        key = r["contig"], int(r["gene_start"]), int(r["gene_end"]), r["gene"]
        on_read[r["read_id"], r["gene"]].append(key)
        genes.setdefault(key, [0, 0, []])[0] += 1
    for r in read(folder / gene_set / "ghg" / "ghg_reads_calls.tsv.gz"):
        left = on_read.get((r["read_id"], r["gene"])) if r["counted"] == "1" else None
        spot = project(int(r["qstart"]), int(r["qend"]), places.get(r["read_id"], [])) if left else None
        hit = next((k for k in left if k[0] == spot[0] and min(spot[2], k[2]) > max(spot[1], k[1])), None) if spot else None
        if hit:
            left.remove(hit)                                # each true copy is found once
            genes[hit][1] += 1
            genes[hit][2].append(float(r["pident"]))
    return genes


def main():
    good, other, gene_set, out = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]
    a, b = score(good, gene_set), score(other, gene_set)
    rows = sorted((round(median(v[2]), 1), *k, v[1], v[0], b[k][1], b[k][0]) for k, v in a.items() if v[2] and k in b)
    with open(out, "w") as fh:
        fh.write("identity\tcontig\tstart\tend\tgene\tfound_accurate\ttrue_accurate\tfound_other\ttrue_other\n")
        fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    for lo, hi in BANDS:
        x = [r for r in rows if lo <= r[0] < hi]
        print(f"{lo}-{int(hi)} % identity: {len(x)} genes, found {sum(r[5] for r in x)} of {sum(r[6] for r in x)} on {good.name}, {sum(r[7] for r in x)} of {sum(r[8] for r in x)} on {other.name}")


if __name__ == "__main__":
    main()
