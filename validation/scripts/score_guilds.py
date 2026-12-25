#!/usr/bin/env python3
"""Score guild calls (bin/ghg_read_guilds.py call) of simulated panels. Rules and pass marks: validation/guilds/README.md, section 5.

A counted copy is scored when make_read_truth.py has the same gene for the same read and all its rows of that gene come
from one genome. The guild of the genome is read from the panel table; copies of 'disputed' genomes are counted, not scored.
Accuracy is among resolved copies; the share unresolved is given beside it. Both with exact binomial (Clopper-Pearson) 95 %
intervals. Copies of one genome are not independent, so the genomes with most resolved copies right are counted as well.
"""
import argparse
import csv
import sys
from collections import defaultdict
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
import ghg_read_guilds as rg   # noqa: E402

COLS = ["gene", "guild", "genus_in_refs", "genomes", "genomes_right", "copies", "resolved", "correct", "accuracy_resolved",
        "accuracy_low", "accuracy_high", "share_unresolved", "unresolved_low", "unresolved_high"]


def exact_interval(k, n, alpha=0.05):
    """Clopper-Pearson interval by bisection on the binomial tail; ('', '') when n is 0."""
    if n == 0:
        return "", ""

    def tail(p, lo, hi):
        return sum(comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(lo, hi + 1))

    def solve(rises, f):
        a, b = 0.0, 1.0
        for _ in range(60):
            mid = (a + b) / 2
            a, b = (mid, b) if (f(mid) < alpha / 2) == rises else (a, mid)
        return (a + b) / 2
    low = 0.0 if k == 0 else solve(True, lambda p: tail(p, k, n))
    high = 1.0 if k == n else solve(False, lambda p: tail(p, 0, k))
    return low, high


def origins(paths):
    """(sample, read_id, gene) -> set of genomes; contigs are named <genome>__<accession>."""
    out = defaultdict(set)
    for path in paths:
        with rg.opener(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[r["sample"], r["read_id"], r["gene"]].add(r["contig"].split("__")[0])
    return out


def tally(calls, origin, panel):
    """(per genome and gene: copies, resolved, correct), and the copies that are not scored, by reason."""
    genomes, skipped = defaultdict(lambda: [0, 0, 0]), defaultdict(int)
    for path in calls:
        with rg.opener(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                found = origin.get((r["sample"], r["read_id"], r["gene"]), set())
                if len(found) != 1:
                    skipped[r["gene"], "several genomes" if found else "no truth"] += 1
                    continue
                key = next(iter(found)), r["gene"]
                if key not in panel:
                    sys.exit(f"{key[0]} has a true {key[1]} but no row in the panel table")
                if panel[key]["guild"] == "disputed":
                    skipped[r["gene"], "disputed genome, called " + r["guild"]] += 1
                    continue
                cell = genomes[key]
                cell[0] += 1
                cell[1] += r["guild"] != rg.UNRESOLVED
                cell[2] += r["guild"] == panel[key]["guild"]
    return genomes, skipped


def table(genomes, panel):
    rows = []
    for gene, guild in sorted({(k[1], panel[k]["guild"]) for k in genomes}):
        for stratum in ("all", "yes", "no"):
            cells = [v for k, v in genomes.items() if k[1] == gene and panel[k]["guild"] == guild
                     and stratum in ("all", panel[k]["genus_in_refs"])]
            if not cells:
                continue
            n, res, ok = (sum(c[i] for c in cells) for i in range(3))
            acc, un = exact_interval(ok, res), exact_interval(n - res, n)
            values = [ok / res if res else "", *acc, 1 - res / n, *un]
            rows.append([gene, guild, stratum, len(cells), sum(2 * c[2] > c[1] for c in cells), n, res, ok,
                         *(f"{v:.4f}" if v != "" else "" for v in values)])
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--calls", nargs="+", required=True, help="*_guild_calls.tsv.gz")
    ap.add_argument("--truth", nargs="+", required=True, help="truth.tsv of make_read_truth.py, same samples")
    ap.add_argument("--panel", required=True, help="validation/guilds/env_panels_v1.tsv")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    with open(a.panel) as fh:
        panel = {(r["genome"], r["gene"]): r for r in csv.DictReader(fh, delimiter="\t")}
    genomes, skipped = tally(a.calls, origins(a.truth), panel)
    with open(a.out, "w") as fh:
        for row in [COLS] + table(genomes, panel):
            fh.write("\t".join(map(str, row)) + "\n")
    for (gene, why), n in sorted(skipped.items()):
        print(f"not scored: {n} {gene} ({why})")


if __name__ == "__main__":
    main()
