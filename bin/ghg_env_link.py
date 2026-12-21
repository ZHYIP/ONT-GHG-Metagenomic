#!/usr/bin/env python3
"""
Relate read-level CH4 / N2O gene abundance to environment metadata, against pre-registered
expectations (assets/env_hypotheses.tsv).

Inputs
  --genes       ghg_reads_per_Gb.tsv (gene x sample)
  --metadata    CSV: sample, environment, [site], numeric variables (fluxes, pH, temperature,
                NH4+, same-extract qPCR copies, ...)
  --hypotheses  feature, variable, expected_sign (+/-), kind (ecological|qpcr), scope (all|<environment>)
  --criteria    validation/acceptance_criteria.yaml (qPCR thresholds under external_evidence)

Features are gene labels or built-in indices. amoA merges amoA + amoA_A + amoA_B (NCycDB and
MCycDB label it differently); the indices are
  CH4_balance_index   = log2((mcrA + 0.5) / (pmoA + 0.5))
  N2O_reduction_index = log2((nosZ + 0.5) / (nirK + nirS + 0.5))

Each hypothesis with scope 'all' is tested in every environment and pooled ('all'). Pooled tests
rank within each environment before correlating and permute within environment, so differences
between environments cannot create an association. Spearman rho; permutation p (two-sided);
95% CI from a bootstrap over sites (over samples if there is no site column); BH q per
(environment, kind) family.

Verdicts
  ecological: insufficient_n | below_detection | supported | contradicted | not_supported
              (DNA is potential, not activity: a null result does not falsify the pipeline)
  qpcr:       insufficient_n | below_detection | concordant (rho >= qpcr_spearman_min) |
              pipeline_falsified (rho < falsified_if_spearman_below) | weak
  both:       not_measured (the variable is not a metadata column; n = 0) |
              constant (the feature or the variable does not vary, so rho is undefined)
A hypothesis file whose variables are all absent from the metadata stops the run (wrong file or typo).

Output (--out): environment, feature, variable, kind, expected_sign, n, n_sites, rho, ci_low,
ci_high, p_perm, q_bh, verdict
"""
import argparse
import sys

import numpy as np
import pandas as pd
import yaml

ALIASES = {"amoA": ["amoA", "amoA_A", "amoA_B"]}
COLUMNS = ["environment", "feature", "variable", "kind", "expected_sign", "n", "n_sites", "rho",
           "ci_low", "ci_high", "p_perm", "q_bh", "verdict"]


def gene(table, name):
    rows = [g for g in ALIASES.get(name, [name]) if g in table.index]
    if not rows:
        return pd.Series(0.0, index=table.columns)
    return table.loc[rows].sum(axis=0)


def feature_values(table, name):
    if name == "CH4_balance_index":
        return np.log2((gene(table, "mcrA") + 0.5) / (gene(table, "pmoA") + 0.5))
    if name == "N2O_reduction_index":
        return np.log2((gene(table, "nosZ") + 0.5) /
                       (gene(table, "nirK") + gene(table, "nirS") + 0.5))
    return gene(table, name)


def detected(table, name):
    """Fraction of samples in which the feature's genes were observed at all."""
    parts = {"CH4_balance_index": ["mcrA", "pmoA"],
             "N2O_reduction_index": ["nosZ", "nirK", "nirS"]}.get(name, [name])
    return max((gene(table, p) > 0).mean() for p in parts)


def spearman(x, y, groups):
    """Spearman on ranks taken within each group (one group = ordinary Spearman)."""
    rx = x.groupby(groups).rank()
    ry = y.groupby(groups).rank()
    rx = rx - rx.groupby(groups).transform("mean")
    ry = ry - ry.groupby(groups).transform("mean")
    den = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / den) if den > 0 else np.nan


def permutation_p(x, y, groups, rho, n_perm, rng):
    """Two-sided p from permuting y within groups; ranks within a group are permuted with it."""
    if np.isnan(rho):
        return np.nan
    rx = x.groupby(groups).rank()
    ry = y.groupby(groups).rank()
    rx = (rx - rx.groupby(groups).transform("mean")).to_numpy()
    ry = (ry - ry.groupby(groups).transform("mean")).to_numpy()
    den = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    gv = groups.to_numpy()
    perm = np.tile(np.arange(len(ry)), (n_perm, 1))
    for g in np.unique(gv):
        ix = np.flatnonzero(gv == g)
        perm[:, ix] = rng.permuted(np.tile(ix, (n_perm, 1)), axis=1)
    r = (ry[perm] * rx).sum(axis=1) / den
    hits = int((np.abs(r) >= abs(rho) - 1e-12).sum())
    return (hits + 1) / (n_perm + 1)


def bootstrap_ci(x, y, groups, sites, n_boot, rng):
    units = sites.unique()
    vals = []
    for _ in range(n_boot):
        pick = rng.choice(units, size=len(units), replace=True)
        ix = np.concatenate([np.flatnonzero(sites.to_numpy() == u) for u in pick])
        sx, sy, sg = (s.iloc[ix].reset_index(drop=True) for s in (x, y, groups))
        r = spearman(sx, sy, sg)
        if not np.isnan(r):
            vals.append(r)
    if not vals:
        return np.nan, np.nan
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def bh(p):
    p = np.asarray(p, dtype=float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.any():
        pv = p[ok]
        order = np.argsort(pv)
        ranked = pv[order] * len(pv) / (np.arange(len(pv)) + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        out = np.empty_like(pv)
        out[order] = np.minimum(ranked, 1.0)
        q[ok] = out
    return q


def check_inputs(table, meta, hyp):
    problems = []
    for col in ("sample", "environment"):
        if col not in meta.columns:
            problems.append(f"metadata lacks column '{col}'")
    if "sample" in meta.columns:
        missing = sorted(set(table.columns) - set(meta["sample"].astype(str)))
        if missing:
            problems.append(f"samples in the gene table without metadata: {', '.join(missing)}")
        dup = meta["sample"][meta["sample"].duplicated()].tolist()
        if dup:
            problems.append(f"duplicated metadata samples: {', '.join(map(str, dup))}")
    if not set(hyp["variable"]) & set(meta.columns):
        problems.append("none of the hypothesis variables is a metadata column: "
                        + ", ".join(dict.fromkeys(hyp["variable"])))
    for r in hyp.itertuples():
        if r.expected_sign not in ("+", "-"):
            problems.append(f"expected_sign must be + or -, got '{r.expected_sign}'")
        if r.kind not in ("ecological", "qpcr"):
            problems.append(f"kind must be ecological or qpcr, got '{r.kind}'")
    if problems:
        sys.exit("ghg_env_link.py: input problems:\n  " + "\n  ".join(problems))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--hypotheses", required=True)
    ap.add_argument("--criteria", required=True)
    ap.add_argument("--min-samples", type=int, default=8)
    ap.add_argument("--min-detected", type=float, default=0.5,
                    help="fraction of samples in which the feature's genes must be observed")
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--n-perm", type=int, default=9999)
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    table = pd.read_csv(a.genes, sep="\t", index_col=0)
    table.columns = table.columns.astype(str)
    meta = pd.read_csv(a.metadata)
    hyp = pd.read_csv(a.hypotheses, sep="\t", comment="#", dtype=str)
    check_inputs(table, meta, hyp)
    ext = yaml.safe_load(open(a.criteria)).get("external_evidence", {})
    q_pass, q_fail = ext.get("qpcr_spearman_min", 0.8), ext.get("falsified_if_spearman_below", 0.6)

    meta = meta.assign(sample=meta["sample"].astype(str)).set_index("sample")
    meta = meta.loc[table.columns]
    if "site" not in meta.columns:
        meta["site"] = meta.index
    rng = np.random.default_rng(a.seed)
    envs = sorted(meta["environment"].astype(str).unique())

    rows = []
    for h in hyp.itertuples():
        scopes = envs + ["all"] if h.scope == "all" else [h.scope]
        for env in scopes:
            m = meta if env == "all" else meta[meta["environment"].astype(str) == env]
            if h.variable not in m.columns:   # e.g. no qPCR done: reported, not an error
                rows.append({"environment": env, "feature": h.feature, "variable": h.variable,
                             "kind": h.kind, "expected_sign": h.expected_sign, "n": 0, "n_sites": 0,
                             "rho": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p_perm": np.nan,
                             "verdict": "not_measured"})
                continue
            m = m[pd.to_numeric(m[h.variable], errors="coerce").notna()]
            sub = table[m.index]
            row = {"environment": env, "feature": h.feature, "variable": h.variable, "kind": h.kind,
                   "expected_sign": h.expected_sign, "n": len(m), "n_sites": m["site"].nunique(),
                   "rho": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p_perm": np.nan}
            if len(m) < a.min_samples:
                row["verdict"] = "insufficient_n"
            elif detected(sub, h.feature) < a.min_detected:
                row["verdict"] = "below_detection"
            else:
                x = feature_values(sub, h.feature).astype(float)
                y = pd.to_numeric(m[h.variable]).astype(float)
                g = m["environment"].astype(str)
                x, y, g, s = (v.reset_index(drop=True) for v in (x, y, g, m["site"].astype(str)))
                rho = spearman(x, y, g)
                row["rho"] = round(rho, 6) if not np.isnan(rho) else rho
                row["p_perm"] = permutation_p(x, y, g, rho, a.n_perm, rng)
                row["ci_low"], row["ci_high"] = bootstrap_ci(x, y, g, s, a.n_boot, rng)
                row["verdict"] = None
            rows.append(row)

    out = pd.DataFrame(rows)
    out["q_bh"] = np.nan
    for _, ix in out.groupby(["environment", "kind"]).groups.items():
        out.loc[ix, "q_bh"] = bh(out.loc[ix, "p_perm"])
    for i, r in out.iterrows():
        if pd.notna(r["verdict"]):   # pandas >= 3 stores the None placeholder as NaN
            continue
        sign_ok = (r["rho"] > 0) == (r["expected_sign"] == "+")
        if pd.isna(r["rho"]):   # x or y constant: no rank correlation exists
            v = "constant"
        elif r["kind"] == "qpcr":
            rho_dir = r["rho"] if r["expected_sign"] == "+" else -r["rho"]
            v = "concordant" if rho_dir >= q_pass else ("pipeline_falsified" if rho_dir < q_fail else "weak")
        elif r["q_bh"] < a.alpha:
            v = "supported" if sign_ok else "contradicted"
        else:
            v = "not_supported"
        out.at[i, "verdict"] = v
    out[COLUMNS].to_csv(a.out, sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
