#!/usr/bin/env python3
"""
Read-level benchmark: the pipeline, its ablations and standard practice, scored on the same truth.

Every method starts from the same DIAMOND --long-reads hits (one <sample>.ghg_hits.tsv per sample,
as DIAMOND_READS writes them), so differences come from counting alone:

  ont_ghg_meta        the pipeline's counting (bin/ghg_read_counts.py): best hit per read region,
                      DB curation (--relabel), counting unit (--min-gene-frac of the canonical
                      length), fold-back rule (--foldback)
  no_curation         as ont_ghg_meta without the DB label curation
  no_counting_unit    as ont_ghg_meta with --min-gene-frac 0 (any target fragment counts)
  no_foldback         as ont_ghg_meta without the fold-back rule
  regions_raw         all three off: every best-hit target region counts
  per_read_best_hit   standard practice for NCycDB/MCycDB: one call per read from its single best
                      hit, raw DB labels, no length unit (a read with two genes counts once)

Truth : make_read_truth.py output (sample, read_id, gene). Criteria : acceptance_criteria.yaml.

Outputs in --out-dir:
  benchmark_scores.tsv   method x gene: tp, fp, fn, precision, recall (bootstrap CIs), f1, verdict
  benchmark_copies.tsv   method x gene: called and true copies and their ratio (called / true;
                         empty when there is no true copy), the bias that reaches gene ratios
  calls/<method>.tsv     counted calls (sample, read_id, gene) per method
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "bin"))
sys.path.insert(0, str(HERE))
import ghg_read_counts as grc          # noqa: E402  (the pipeline's own counting code)
from score_read_level import score     # noqa: E402

METHODS = ["ont_ghg_meta", "no_curation", "no_counting_unit", "no_foldback", "regions_raw",
           "per_read_best_hit"]
SETTINGS = {   # method: (use curation, use counting unit, use fold-back rule)
    "ont_ghg_meta": (True, True, True),
    "no_curation": (False, True, True),
    "no_counting_unit": (True, False, True),
    "no_foldback": (True, True, False),
    "regions_raw": (False, False, False),
}
CALL_COLS = ["sample", "read_id", "gene"]


def sample_of(path):
    return os.path.basename(path).replace(".ghg_hits.tsv", "")


def curated(id2gene, relabel):
    """id2gene with the curation table applied, and the set of dropped DB ids (as the pipeline does)."""
    m, dropped = dict(id2gene), set()
    for i, action in relabel.items():
        if action == "drop":
            dropped.add(i)
        elif action == "non_target":
            m.pop(i, None)
        else:
            m[i] = action
    return m, dropped


def pipeline_calls(hits, id2gene, relabel, gene_len, aliases, foldback, min_frac, max_overlap, setting):
    use_cur, use_unit, use_fb = setting
    m, dropped = curated(id2gene, relabel) if use_cur else (dict(id2gene), set())
    rows = []
    for f in hits:
        calls = []
        grc.count_file(f, m, max_overlap, calls, sample_of(f), gene_len,
                       min_frac if use_unit else 0.0, aliases, dropped, foldback if use_fb else {})
        rows += [(c[0], c[1], c[4]) for c in calls if c[8] == 1 and c[4] != "non_target"]
    return pd.DataFrame(rows, columns=CALL_COLS)


def best_hit_calls(hits, id2gene, aliases):
    """One call per read: the label of its strongest hit (same tie rule as the pipeline)."""
    rows = []
    for f in hits:
        if os.path.getsize(f) == 0:
            continue
        df = pd.read_csv(f, sep="\t", names=grc.COLS, header=None, dtype={"qseqid": str, "sseqid": str})
        df["lo"] = df[["qstart", "qend"]].min(axis=1)
        df["hi"] = df[["qstart", "qend"]].max(axis=1)
        top = (df.sort_values(["qseqid", "bitscore", "pident", "sseqid", "lo", "hi"],
                              ascending=[True, False, False, True, True, True])
                 .drop_duplicates("qseqid"))
        for r in top.itertuples(index=False):
            gene = id2gene.get(r.sseqid)
            if gene is not None:
                rows.append((sample_of(f), r.qseqid, aliases.get(gene, gene)))
    return pd.DataFrame(rows, columns=CALL_COLS)


def copies(method, calls, truth):
    c = calls.groupby("gene").size()
    t = truth.groupby("gene").size()
    genes = sorted(set(c.index) | set(t.index))
    out = pd.DataFrame({"method": method, "gene": genes,
                        "called_copies": [int(c.get(g, 0)) for g in genes],
                        "true_copies": [int(t.get(g, 0)) for g in genes]})
    out["ratio"] = np.where(out["true_copies"] > 0,
                            out["called_copies"] / out["true_copies"].where(out["true_copies"] > 0), np.nan)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", nargs="+", required=True, help="<sample>.ghg_hits.tsv files")
    ap.add_argument("--id2gene", required=True)
    ap.add_argument("--gene-lengths", required=True)
    ap.add_argument("--aliases")
    ap.add_argument("--relabel", help="DB curation table (assets/ghg_db_relabel.tsv)")
    ap.add_argument("--foldback", nargs="*", default=[], help="<sample>.foldback.tsv files")
    ap.add_argument("--truth", required=True)
    ap.add_argument("--criteria", required=True)
    ap.add_argument("--min-gene-frac", type=float, default=0.5)
    ap.add_argument("--max-overlap", type=float, default=0.5)
    ap.add_argument("--methods", nargs="+", default=METHODS, choices=METHODS)
    ap.add_argument("--n-boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    id2gene = grc.load_id2gene(a.id2gene)
    gene_len = grc.load_table(a.gene_lengths, "gene", "aa_length", float)
    aliases = grc.load_table(a.aliases, "from", "to")
    relabel = grc.load_table(a.relabel, "id", "action")
    foldback = grc.load_foldback(a.foldback)
    truth = pd.read_csv(a.truth, sep="\t", dtype=str)[CALL_COLS]
    crit = yaml.safe_load(open(a.criteria))["read_level"]

    out = Path(a.out_dir)
    (out / "calls").mkdir(parents=True, exist_ok=True)
    scores, cps = [], []
    for method in a.methods:
        if method == "per_read_best_hit":
            calls = best_hit_calls(a.hits, id2gene, aliases)
        else:
            calls = pipeline_calls(a.hits, id2gene, relabel, gene_len, aliases, foldback,
                                   a.min_gene_frac, a.max_overlap, SETTINGS[method])
        calls.to_csv(out / "calls" / f"{method}.tsv", sep="\t", index=False)
        s = score(calls, truth, crit, a.n_boot, np.random.default_rng(a.seed))
        s.insert(0, "method", method)
        scores.append(s)
        cps.append(copies(method, calls, truth))
    scores = pd.concat(scores, ignore_index=True)
    cps = pd.concat(cps, ignore_index=True)
    scores.to_csv(out / "benchmark_scores.tsv", sep="\t", index=False, float_format="%.4f")
    cps.to_csv(out / "benchmark_copies.tsv", sep="\t", index=False, float_format="%.4f")
    print(scores.pivot(index="gene", columns="method", values="verdict")[a.methods].to_string(),
          file=sys.stderr)


if __name__ == "__main__":
    main()
