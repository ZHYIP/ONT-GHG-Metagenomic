#!/usr/bin/env python3
"""
Compare MAG roles and flags from ghg/mag_ghg_genes.tsv with an expected table
(validation/expected/role_panel_expected.tsv: genome, gtdb_classification, expected_role, expected_flags, basis).
Row names of mag_ghg_genes.tsv must be the genome names (name the input FASTA files <genome>.fasta).
Prints per-genome results and mcr / CuMMO role accuracy; exits 1 if a genome is missing.
"""
import argparse
import sys

import pandas as pd

ROLE_FLAGS = ["methanogen", "anaerobic_methanotroph", "aerobic_methanotroph", "nitrite_dependent_methanotroph",
              "ammonia_oxidiser", "CuMMO_unresolved"]
N_FLAGS = ["N2O_source_no_nosZ", "complete_denitrifier", "N2O_sink_nosZ"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mag-genes", required=True)
    ap.add_argument("--expected", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    exp = pd.read_csv(a.expected, sep="\t", comment="#", keep_default_na=False).set_index("genome")
    got = pd.read_csv(a.mag_genes, sep="\t", index_col=0, keep_default_na=False)
    missing = [g for g in exp.index if g not in got.index]
    if missing:
        sys.exit(f"genomes missing from {a.mag_genes}: {', '.join(missing)}")
    rows = []
    for g, e in exp.iterrows():
        r = got.loc[g]
        want = {x for x in e.expected_flags.split(",") if x}
        wrong = [f for f in ROLE_FLAGS + N_FLAGS if f in got.columns
                 and (f in ROLE_FLAGS or f in want) and int(r[f]) != int(f in want)]
        rows.append({"genome": g, "expected_role": e.expected_role, "assigned_role": r.get("role", ""),
                     "role_ok": r.get("role", "") == e.expected_role, "wrong_flags": ",".join(wrong),
                     "mcrA": int(r.get("mcrA", 0)) > 0, "cummo": int(r.get("pmoA-amoA", 0)) > 0})
    res = pd.DataFrame(rows)
    res.to_csv(a.out, sep="\t", index=False)
    print(res.drop(columns=["mcrA", "cummo"]).to_string(index=False))
    for name, col in (("mcr_role_accuracy", "mcrA"), ("cummo_role_accuracy", "cummo")):
        sub = res[res[col]]
        if len(sub):
            print(f"{name}: {sub.role_ok.mean():.3f} ({int(sub.role_ok.sum())}/{len(sub)})")


if __name__ == "__main__":
    main()
