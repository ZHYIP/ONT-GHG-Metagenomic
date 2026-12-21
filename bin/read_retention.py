#!/usr/bin/env python3
"""
Merge per-stage seqkit stats into one read-retention table with fixed stage names.

Stage contract (in pipeline order)
  raw           reads as supplied
  qc_pass       after chopper (min quality, min length, headcrop)
  host_removed  after host-read removal; identical to qc_pass when host = none.
                This stage's bases are the denominator for all per-Gb gene counts.

Output columns: sample, host, stage, reads, bases, reads_frac_raw, bases_frac_raw
"""
import argparse

import pandas as pd

STAGES = ["raw", "qc_pass", "host_removed"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", required=True)
    ap.add_argument("--qc-pass", required=True)
    ap.add_argument("--host-removed", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    frames = []
    for stage, path in zip(STAGES, (a.raw, a.qc_pass, a.host_removed)):
        df = pd.read_csv(path, sep="\t")
        df = df.groupby("sample", as_index=False)[["num_seqs", "sum_len"]].sum() \
            if "host" not in df.columns else \
            df.groupby(["sample", "host"], as_index=False)[["num_seqs", "sum_len"]].sum()
        df["stage"] = stage
        frames.append(df)
    hosts = frames[2][["sample", "host"]]
    out = pd.concat(frames, ignore_index=True).drop(columns="host", errors="ignore")
    out = out.merge(hosts, on="sample", how="left")
    out = out.rename(columns={"num_seqs": "reads", "sum_len": "bases"})
    raw = out[out.stage == "raw"].set_index("sample")
    for col in ("reads", "bases"):   # a sample with no raw reads (an empty blank) gets 0.0, not NaN
        denom = out["sample"].map(raw[col])
        out[f"{col}_frac_raw"] = (out[col] / denom.where(denom > 0)).mask(denom == 0, 0.0).round(4)
    out["stage"] = pd.Categorical(out["stage"], STAGES, ordered=True)
    out = out.sort_values(["sample", "stage"])[
        ["sample", "host", "stage", "reads", "bases", "reads_frac_raw", "bases_frac_raw"]]
    out.to_csv(a.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
