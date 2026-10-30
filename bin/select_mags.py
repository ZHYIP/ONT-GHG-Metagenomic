#!/usr/bin/env python3
"""
Filter nf-core/mag bins by CheckM2 quality and write inputs for galah.

Accepts the CheckM2 summary produced by nf-core/mag (column names are detected
flexibly) and matches rows to bin FASTA files by name without extension.

Outputs:
  --out-list  paths of bins passing completeness/contamination thresholds
  --out-info  genome info CSV for galah --genome-info (genome,completeness,contamination);
              galah 0.4.2 keys this file on the genome name WITHOUT extension
              (verified with galah 0.4.2: a basename or path key makes galah panic;
              see tests/test_scripts.py::test_galah_dereplication_real)
"""
import argparse
import os
import re
import sys

import pandas as pd


def strip_ext(name):
    name = re.sub(r"\.gz$", "", os.path.basename(str(name)))
    return re.sub(r"\.(fa|fasta|fna)$", "", name)


def pick(cols, candidates, contains=None):
    for c in candidates:
        if c in cols:
            return c
    if contains:
        for c in cols:
            if c.lower() == contains or c.lower().startswith(contains):
                return c
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bins", nargs="+", required=True)
    ap.add_argument("--checkm2", required=True)
    ap.add_argument("--min-comp", type=float, default=50)
    ap.add_argument("--max-cont", type=float, default=10)
    ap.add_argument("--out-list", required=True)
    ap.add_argument("--out-info", required=True)
    a = ap.parse_args()

    q = pd.read_csv(a.checkm2, sep="\t")
    name_col = pick(q.columns, ["Name", "name", "Bin Id", "bin", "genome", "user_genome"])
    comp_col = pick(q.columns, ["Completeness"], contains="completeness")
    cont_col = pick(q.columns, ["Contamination"], contains="contamination")
    if not all([name_col, comp_col, cont_col]):
        sys.exit(f"Could not find name/completeness/contamination columns in {a.checkm2}: "
                 f"{list(q.columns)}")

    q["key"] = q[name_col].map(strip_ext)
    q = q.drop_duplicates("key").set_index("key")

    passed, info, missing = [], [], 0
    for path in a.bins:
        key = strip_ext(path)
        if key not in q.index:
            missing += 1
            continue
        comp, cont = float(q.at[key, comp_col]), float(q.at[key, cont_col])
        if comp >= a.min_comp and cont <= a.max_cont:
            passed.append(path)
            info.append((key, comp, cont))

    if missing:
        print(f"WARNING: {missing} bins had no CheckM2 row and were skipped", file=sys.stderr)
    if not passed:
        sys.exit("No bins passed the quality thresholds; check --checkm2_report and --bins")

    with open(a.out_list, "w") as fh:
        fh.write("\n".join(passed) + "\n")
    pd.DataFrame(info, columns=["genome", "completeness", "contamination"]).to_csv(
        a.out_info, index=False)
    print(f"{len(passed)} / {len(a.bins)} bins passed "
          f"(>= {a.min_comp}% complete, <= {a.max_cont}% contaminated)", file=sys.stderr)


if __name__ == "__main__":
    main()
