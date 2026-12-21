#!/usr/bin/env python3
"""Check pipeline outputs against assets/contracts.yaml.

Usage: check_contracts.py <results_dir> [--only prefix ...] [--samples S1,S2]
Exits non-zero listing every violation. Files not present are reported as missing
unless filtered out with --only.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]


def check(results, contracts, only=None, samples=None):
    problems = []
    for rel, c in contracts["outputs"].items():
        if only and not any(rel.startswith(o) for o in only):
            continue
        if "{sample}" in rel:   # one file per sample
            paths = ([Path(results) / rel.format(sample=s) for s in samples] if samples
                     else sorted(Path(results).glob(rel.format(sample="*"))) or [Path(results) / rel])
        else:
            paths = [Path(results) / rel]
        for path in paths:
            problems += check_file(path, str(path.relative_to(results)), c, samples)
    return problems


def check_file(path, rel, c, samples):
    problems = []
    if not path.exists():
        return [f"{rel}: missing"]
    if c.get("format") == "html":
        text = path.read_text(encoding="utf-8", errors="replace")
        if not text.strip():
            return [f"{rel}: empty HTML report"]
        for needle in c.get("contains", []):
            if needle not in text:
                problems.append(f"{rel}: missing expected section/marker '{needle}'")
        return problems
    sep = "," if rel.endswith(".csv") else "\t"
    df = pd.read_csv(path, sep=sep, keep_default_na=False, dtype=str)   # values as written
    cols = list(df.columns)
    lacking = [x for x in c.get("columns", []) if x not in cols]
    if lacking:
        problems.append(f"{rel}: missing columns {lacking} (has {cols})")
    if "stages" in c and "stage" in cols:
        got = list(dict.fromkeys(df["stage"]))
        if got != c["stages"]:
            problems.append(f"{rel}: stages {got} != contract {c['stages']}")
    for col, allowed in (c.get("values") or {}).items():
        if col in cols:
            bad = sorted(set(df[col]) - set(map(str, allowed)))
            if bad:
                problems.append(f"{rel}: column {col} has values {bad} outside contract {allowed}")
    num = lambda col: pd.to_numeric(df[col].replace("", "nan"), errors="coerce")
    for col in (cols[1:] if c.get("no_inf") else []):        # empty allowed (undefined), inf never
        if (num(col).abs() == float("inf")).any():
            problems.append(f"{rel}: infinite values in column {col}")
    for col in [x for x in c.get("finite") or [] if x in cols]:   # must be a finite number
        v = num(col)
        if (v.isna() | (v.abs() == float("inf"))).any():
            problems.append(f"{rel}: missing or infinite values in column {col}")
    if c.get("sample_columns") and samples:
        missing_s = [s for s in samples if s not in cols]
        if missing_s:
            problems.append(f"{rel}: missing sample columns {missing_s}")
    return problems


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--samples")
    ap.add_argument("--contracts", default=ROOT / "assets" / "contracts.yaml")
    a = ap.parse_args()
    problems = check(a.results, yaml.safe_load(open(a.contracts)), a.only,
                     a.samples.split(",") if a.samples else None)
    for p in problems:
        print(f"CONTRACT VIOLATION: {p}", file=sys.stderr)
    if problems:
        sys.exit(1)
    print("Contracts OK", file=sys.stderr)


if __name__ == "__main__":
    main()
