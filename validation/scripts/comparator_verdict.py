#!/usr/bin/env python3
"""The verdict of the outside-tool comparison, by the rules in the header of run_comparators.sh.

usage: comparator_verdict.py <benchmark_outside folder> [--out verdict.tsv]

Written on 2026-12-24 before any score of an outside tool was opened. One fault was mended after that: a gene without a true
copy was left out when the pipeline had no call of it, so false calls of other tools on it were not counted.
Per outside row, over the genes with at least 20 true copies:
  f1_same_or_higher   genes where its F1 is the same or higher, and "not better" if that is half of them or more
  ratio_error         its median |log2(called / true)|, and "not better for gene ratios" if it is not above the pipeline's
  per gene            "better": the pipeline's F1 is higher and its interval of precision or of recall lies wholly above the
                      other one; "worse": the same the other way round; "outside F1 higher"; else "no difference shown"
Genes without a true copy: the number of false calls. A row without any call of a gene has F1 0 and an infinite ratio error.
"""
import argparse
import math
from pathlib import Path

import pandas as pd

PIPELINE = "ont_ghg_meta"
INNER = [PIPELINE, "no_curation", "no_counting_unit", "no_foldback", "regions_raw", "per_read_best_hit", "published_profiler"]
MIN_COPIES = 20


def interval(text):
    try:
        lo, hi = str(text).rsplit("-", 1)
        return float(lo), float(hi)
    except ValueError:
        return math.nan, math.nan


def above(a, b, col):
    """The interval of a lies wholly above the one of b (False when either is missing)."""
    return interval(a[col])[0] > interval(b[col])[1]


def gene_verdict(p, o):
    fp, fo = (0.0 if pd.isna(x["f1"]) else x["f1"] for x in (p, o))
    if fp > fo and (above(p, o, "precision_ci") or above(p, o, "recall_ci")):
        return "better"
    if fo > fp:
        return "worse" if above(o, p, "precision_ci") or above(o, p, "recall_ci") else "outside F1 higher"
    return "no difference shown"


def ratio_error(copies, method, genes):
    c = copies.loc[method]
    errors = [abs(math.log2(c.loc[g, "called_copies"] / c.loc[g, "true_copies"])) if c.loc[g, "called_copies"] > 0 else math.inf
              for g in genes]
    return float(pd.Series(errors).median())


def verdicts(scores, copies):
    scores, copies = scores.set_index(["method", "gene"]), copies.set_index(["method", "gene"])
    true = copies.loc[PIPELINE, "true_copies"]
    genes = sorted(true[true >= MIN_COPIES].index)
    # a gene that a method never called and that has no true copy has no row in the copy table
    empty = sorted(g for g in set(scores.index.get_level_values(1)) if true.get(g, 0) == 0)
    mine = ratio_error(copies, PIPELINE, genes)
    rows = []
    for m in dict.fromkeys(scores.index.get_level_values(0)):
        if m in INNER:
            continue
        g = {x: gene_verdict(scores.loc[(PIPELINE, x)], scores.loc[(m, x)]) for x in genes}
        f1 = scores["f1"].fillna(0)
        same = sum(f1[(m, x)] >= f1[(PIPELINE, x)] for x in genes)
        err = ratio_error(copies, m, genes)
        rows.append(dict(method=m, genes=len(genes), f1_same_or_higher=same,
                         overall="not better" if 2 * same >= len(genes) else "ahead",
                         ratio_error=round(err, 3), pipeline_ratio_error=round(mine, 3),
                         ratios="not better" if err <= mine else "ahead",
                         false_calls_absent_genes=int(sum(scores.loc[(m, x), "fp"] for x in empty)),
                         pipeline_false_calls_absent_genes=int(sum(scores.loc[(PIPELINE, x), "fp"] for x in empty)), **g))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", type=Path)
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    v = verdicts(*(pd.read_csv(a.folder / f"benchmark_{x}.tsv", sep="\t") for x in ("scores", "copies")))
    v.to_csv(a.out or a.folder / "verdict.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
