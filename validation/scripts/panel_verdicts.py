#!/usr/bin/env python3
"""Verdicts of an environment panel by the rules of validation/panels/README.md, from the score/ folder of run_benchmark_panel.sh.

  panel_verdicts.py --panel env_x_v1.tsv --genes genes.tsv --origins reads.paf --score-dir score/ --criteria acceptance_criteria.yaml
                    [--swissprot env_x_v1.swissprot.tsv] --out verdicts.tsv

One row per gene: precision on all reads, recall on carriers at 3x or more (and on all carriers), exact 95% Clopper-Pearson
intervals, verdict ("too few" below MIN_COPIES true copies at 3x or more). Columns ending in _2 are the second look, which decides nothing:
the same numbers without disputed truth copies (--swissprot) and without calls of a gene that the panel lists as kofam_miss, on
reads of that genome. A read that holds a disputed and an undisputed copy gives its call to the undisputed one.
The last two rows are the environment's verdict and the abundance verdict, read from summary.md of mock_report.py.
"""
import argparse
import math
import re
import sys
from pathlib import Path

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mock_report import GENES, genome_of              # noqa: E402
from score_read_level import load_calls               # noqa: E402

MIN_COPIES = 10
KEY = ["read_id", "gene"]


def clopper_pearson(k, n, alpha=0.05):
    """Exact two-sided interval of k out of n, by bisection on the binomial tails; (nan, nan) for n = 0."""
    if n == 0:
        return math.nan, math.nan

    def tail(p, ks):
        return math.fsum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in ks)

    def solve(f):                            # f rises with p; where it crosses alpha / 2
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if f(mid) < alpha / 2 else (lo, mid)
        return (lo + hi) / 2
    low = 0.0 if k == 0 else solve(lambda p: tail(p, range(k, n + 1)))
    high = 1.0 if k == n else 1 - solve(lambda q: tail(1 - q, range(0, k + 1)))
    return low, high


def counts(calls, truth):
    """gene -> (tp, fp, fn, tp2, fn2); truth has a boolean column disputed."""
    t = truth.groupby(KEY)["disputed"].agg(["size", "sum"])
    df = pd.concat([calls.groupby(KEY).size().rename("c"), t], axis=1).fillna(0).astype(int)
    df["tp"] = df[["c", "size"]].min(axis=1)
    df["fp"], df["fn"] = df["c"] - df["tp"], df["size"] - df["tp"]
    df["rest"] = df["size"] - df["sum"]
    df["tp2"] = df[["c", "rest"]].min(axis=1)
    df["fn2"] = df["rest"] - df["tp2"]
    s = df.groupby(level="gene")[["tp", "fp", "fn", "tp2", "fn2"]].sum()
    return {g: tuple(int(x) for x in s.loc[g]) if g in s.index else (0,) * 5 for g in GENES}


def ratio(k, n):
    lo, hi = clopper_pearson(k, n)
    return ("-", "-") if n == 0 else (f"{k / n:.4f}", f"{lo:.3f}-{hi:.3f}")


def verdict(p, r, copies_lod, crit):
    """p, r: (hits, total)."""
    if copies_lod < MIN_COPIES:
        return "too few"
    ok = (p[1] == 0 or p[0] / p[1] >= crit["precision_min"]) and r[0] / r[1] >= crit["recall_min"]
    return "pass" if ok else "fail"


def abundance_verdict(summary, crit):
    m = re.search(r"median \|log2 error\| ([\d.]+) over (\d+) .*?log-log slope (-?[\d.]+) .*?Spearman (-?[\d.]+)", summary)
    if not m:
        return "too few carriers", "-"
    med, n, slope, rho = float(m[1]), int(m[2]), float(m[3]), float(m[4])
    lo, hi = crit["loglog_slope_range"]
    ok = med <= crit["median_abs_log2_error_max"] and lo <= slope <= hi and rho >= crit["spearman_min"]
    return "pass" if ok else "fail", f"median {med}, slope {slope}, Spearman {rho}, {n} pairs"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("panel", "genes", "origins", "score-dir", "criteria", "out"):
        ap.add_argument(f"--{x}", required=True)
    ap.add_argument("--swissprot")
    a = ap.parse_args()
    d, crit = Path(a.score_dir), yaml.safe_load(open(a.criteria))
    tsv = lambda p: pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)
    genes = tsv(a.genes)
    bad = set()
    if a.swissprot:
        s = tsv(a.swissprot)
        if list(s["protein"]) != list(genes["protein"]):
            sys.exit(f"{a.swissprot} does not list the genes of {a.genes}")
        bad = set(genes[(s["disputed"] == "yes").values][["contig", "start", "end"]].itertuples(index=False, name=None))
    truth = {}
    for name in ("truth_all", "truth_lod"):
        t = tsv(d / f"{name}.tsv")
        t["disputed"] = [x in bad for x in t[["contig", "gene_start", "gene_end"]].itertuples(index=False, name=None)]
        truth[name] = t[t["gene"].isin(GENES)]
    calls = load_calls(d / "calls.tsv.gz")
    calls = calls[calls["gene"].isin(GENES)]
    missed = {r.genome: r.kofam_miss for r in tsv(a.panel).itertuples() if r.kofam_miss != "-"}
    skip = set()                                     # (read, gene) of a gene KOfam misses in the read's own genome
    with open(a.origins) as fh:
        for line in fh:
            f = line.split("\t", 6)
            if genome_of(f[5]) in missed:
                skip.add((f[0], missed[genome_of(f[5])]))
    calls2 = calls[[x not in skip for x in calls[KEY].itertuples(index=False, name=None)]]
    al, lod = counts(calls, truth["truth_all"]), counts(calls, truth["truth_lod"])
    al2, lod2 = counts(calls2, truth["truth_all"]), counts(calls2, truth["truth_lod"])
    rows = []
    for g in GENES:
        (tp, fp, fn, _, _), (tl, _, fl, _, _) = al[g], lod[g]
        p, r = (tp, tp + fp), (tl, tl + fl)
        p2, r2 = (al2[g][3], al2[g][3] + al2[g][1]), (lod2[g][3], lod2[g][3] + lod2[g][4])
        c = crit["read_level"][g]
        rows.append([g, tp + fn, tl + fl, tp, fp, *ratio(*p), tl, fl, *ratio(*r), ratio(tp, tp + fn)[0], c["precision_min"], c["recall_min"],
                     verdict(p, r, tl + fl, c), p2[0], p2[1] - p2[0], *ratio(*p2), r2[0], r2[1] - r2[0], *ratio(*r2)])
    cols = ["gene", "true", "true_lod", "tp", "fp", "precision", "precision_ci", "tp_lod", "fn_lod", "recall", "recall_ci", "recall_all_carriers",
            "precision_min", "recall_min", "verdict", "tp_2", "fp_2", "precision_2", "precision_ci_2", "tp_lod_2", "fn_lod_2", "recall_2", "recall_ci_2"]
    failed = [r[0] for r in rows if r[14] == "fail"]
    judged = [r for r in rows if r[14] != "too few"]
    env = "no verdict" if not judged else "fail: " + ", ".join(failed) if failed else f"pass ({len(judged)} genes)"
    ab, detail = abundance_verdict((d / "summary.md").read_text(), crit["abundance"])
    with open(a.out, "w") as o:
        for r in [cols, *rows]:
            o.write("\t".join(map(str, r)) + "\n")
        o.write(f"# environment\t{env}\n# abundance\t{ab}\t{detail}\n")
    print(f"environment: {env}; abundance: {ab} ({detail})")


if __name__ == "__main__":
    main()
