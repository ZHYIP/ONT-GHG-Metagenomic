#!/usr/bin/env python3
"""
Score read-level GHG gene calls against truth and the pre-registered criteria.

Calls : ghg_reads_calls.tsv.gz from the pipeline (sample, read_id, gene, ...)
Truth : output of make_read_truth.py (sample, read_id, gene, ...)
Criteria : validation/acceptance_criteria.yaml

Per (sample, read, gene): TP = min(called, true), FP = called - TP, FN = true - TP.
95% CIs come from a bootstrap over reads.

Recall in the criteria is "above LOD": restrict --truth to carriers above the
LOD (e.g. by filtering the truth table on genome coverage) before scoring recall.
"""
import argparse
import sys

import numpy as np
import pandas as pd
import yaml


def tally(calls, truth):
    c = calls.groupby(["sample", "read_id", "gene"]).size().rename("called")
    t = truth.groupby(["sample", "read_id", "gene"]).size().rename("true")
    df = pd.concat([c, t], axis=1).fillna(0).astype(int).reset_index()
    df["tp"] = df[["called", "true"]].min(axis=1)
    df["fp"] = df["called"] - df["tp"]
    df["fn"] = df["true"] - df["tp"]
    return df


def prf(tp, fp, fn):
    p = tp / (tp + fp) if tp + fp else np.nan
    r = tp / (tp + fn) if tp + fn else np.nan
    f = 2 * p * r / (p + r) if p and r and not np.isnan(p) and not np.isnan(r) else np.nan
    return p, r, f


def bootstrap(sub, n_boot, rng):
    arr = sub[["tp", "fp", "fn"]].to_numpy()
    if len(arr) == 0:
        return (np.nan,) * 4
    idx = rng.integers(0, len(arr), size=(n_boot, len(arr)))
    s = arr[idx].sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = s[:, 0] / (s[:, 0] + s[:, 1])
        r = s[:, 0] / (s[:, 0] + s[:, 2])
    return (np.nanpercentile(p, 2.5), np.nanpercentile(p, 97.5),
            np.nanpercentile(r, 2.5), np.nanpercentile(r, 97.5))


def load_calls(path):
    """Counted target calls only: non-target regions and regions below the counting unit are dropped."""
    calls = pd.read_csv(path, sep="\t", dtype=str)
    calls = calls[calls["gene"] != "non_target"]
    if "counted" in calls.columns:      # regions below the counting unit are reported, not counted
        calls = calls[calls["counted"] == "1"]
    return calls


def score(calls, truth, crit, n_boot=1000, rng=None):
    """Per-gene TP/FP/FN, precision, recall, F1, bootstrap CIs and verdict against the criteria."""
    rng = rng if rng is not None else np.random.default_rng(1)
    df = tally(calls, truth)
    rows = []
    for gene in sorted(set(df["gene"]) | set(crit)):
        sub = df[df["gene"] == gene]
        tp, fp, fn = (int(sub[k].sum()) for k in ("tp", "fp", "fn"))
        p, r, f = prf(tp, fp, fn)
        p_lo, p_hi, r_lo, r_hi = bootstrap(sub, n_boot, rng)
        c = crit.get(gene, {})
        p_min, r_min = c.get("precision_min"), c.get("recall_min")
        verdict = "no_criterion"
        if p_min is not None and r_min is not None:
            if tp + fp + fn == 0:
                verdict = "no_data"
            else:
                ok_p = np.isnan(p) or p >= p_min      # no calls = no false positives
                ok_r = np.isnan(r) or r >= r_min      # no truth = recall untestable here
                verdict = "pass" if ok_p and ok_r else "fail"
        rows.append(dict(gene=gene, tp=tp, fp=fp, fn=fn,
                         precision=p, precision_ci=f"{p_lo:.3f}-{p_hi:.3f}",
                         recall=r, recall_ci=f"{r_lo:.3f}-{r_hi:.3f}", f1=f,
                         precision_min=p_min, recall_min=r_min, verdict=verdict))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--calls", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--criteria", required=True)
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    calls = load_calls(a.calls)
    truth = pd.read_csv(a.truth, sep="\t", dtype=str)
    crit = yaml.safe_load(open(a.criteria))["read_level"]
    out = score(calls, truth, crit, a.n_boot, np.random.default_rng(a.seed))
    out.to_csv(a.out, sep="\t", index=False, float_format="%.4f")
    print(out[["gene", "tp", "fp", "fn", "precision", "recall", "verdict"]].to_string(index=False),
          file=sys.stderr)


if __name__ == "__main__":
    main()
