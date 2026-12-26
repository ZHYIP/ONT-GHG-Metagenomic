#!/usr/bin/env python3
"""Score a full run by checks E and G to K of validation/full_run/README.md. A to D and F are read from the logs.

Usage: score_run.py <results folder of the run>
Writes one line per check: check, sample, verdict, numbers. A missing file is a failed check, not a crash.
"""
import re
import sys
from pathlib import Path

import pandas as pd

SEVEN = {"mcrA": ["mcrA"], "norB": ["norB"], "nirS": ["nirS"], "nirK": ["nirK"], "nosZ": ["nosZ"], "pmoA": ["pmoA"],
         "amoA": ["amoA", "amoA_A", "amoA_B"]}
SAMPLES = ["env", "mock", "env2"]
AT_LEAST = {"mcrA": 1, "norB": 100}   # check G; the other five: at most 2


def is_mock(name):
    """env, env2 or mock is a part of every bin name of nf-core/mag."""
    return re.search(r"(^|[-_.])mock([-_.]|$)", str(name)) is not None


def seven(counts, sample):
    return {g: int(counts.reindex(rows)[sample].fillna(0).sum()) for g, rows in SEVEN.items()}


def check_reads(counts):
    m = seven(counts, "mock")
    ok = all(m[g] >= AT_LEAST[g] if g in AT_LEAST else m[g] <= 2 for g in SEVEN)
    yield "G", "mock", ok, m
    for s in ("env", "env2"):
        yield "J", s, s in counts.columns, seven(counts, s)


def check_genomes(quality):
    m = quality[quality["Name"].map(is_mock)]
    n = int(((m["Completeness"] >= 90) & (m["Contamination"] <= 5)).sum())
    return "H", "mock", n >= 5, {"genomes": len(m), "clean": n}


def check_mag_genes(mags):
    m = mags[[is_mock(i) for i in mags.index]]
    n = {g: int((m[g] > 0).sum()) for g in ("norB", "nirS", "nosZ", "pmoA-amoA")}
    return "I", "mock", n["norB"] >= 1 and n["nirS"] + n["nosZ"] + n["pmoA-amoA"] == 0, n


def check_sums(retention, summary, mapping):
    clean = retention[retention["stage"] == "host_removed"].set_index("sample")["bases"]
    for s in SAMPLES:
        a, b = int(clean[s]), int(summary.loc[s, "clean_bases"])
        total = round(float(mapping.loc[s, "binned_pct"] + mapping.loc[s, "unmapped_pct"]), 2)
        yield "K", s, a == b and 99 <= total <= 101, {"retention": a, "ghg": b, "binned_plus_unmapped": total}


def score(res):
    res = Path(res)
    table = lambda p, i=None: pd.read_csv(res / p, sep="\t", index_col=i)
    for s in SAMPLES:
        n = len([p for p in res.glob("taxprofiler/kraken2/**/*report*.txt") if re.match(rf"{s}(?![0-9A-Za-z])", p.name)])
        yield "E", s, n > 0, {"reports": n}
    quality = sorted(res.glob("mag/**/*checkm2*summary*.tsv"))
    parts = [("G+J", lambda: list(check_reads(table("ghg/ghg_reads_counts.tsv", "gene")))),
             ("H", lambda: [check_genomes(pd.read_csv(quality[0], sep="\t"))]),
             ("I", lambda: [check_mag_genes(table("ghg/mag_ghg_genes.tsv", "mag"))]),
             ("K", lambda: list(check_sums(table("preprocess/read_retention.tsv"), table("ghg/ghg_reads_summary.tsv", "sample"),
                                           table("ghg/mag_mapping_summary.tsv", "sample"))))]
    for name, run in parts:
        try:
            yield from run()
        except (FileNotFoundError, KeyError, IndexError) as e:
            yield name, "all", False, {"missing": str(e)}


if __name__ == "__main__":
    print("check\tsample\tverdict\tnumbers")
    for check, sample, ok, numbers in score(sys.argv[1]):
        print(check, sample, "passed" if ok else "failed", ", ".join(f"{k} {v}" for k, v in numbers.items()), sep="\t")
