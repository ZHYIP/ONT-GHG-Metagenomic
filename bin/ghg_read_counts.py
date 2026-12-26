#!/usr/bin/env python3
"""
Count CH4 / N2O marker-gene copies on ONT reads from DIAMOND --long-reads output.

A long read can carry several genes. Hits are grouped by read; overlapping hits on
the same read region are collapsed to the best-scoring one (that region = one gene
copy). Regions whose best hit is a non-target homolog (IDs absent from id2gene,
as in the NCycDB/MCycDB design) are discarded rather than counted as a target.

Counting unit: a region counts as a gene copy only if its aligned read span covers
>= --min-gene-frac of the gene's usual protein length (--gene-lengths). DIAMOND
--subject-cover alone is relative to the matched entry, and most NCycDB/MCycDB entries
are amplicon fragments, so it lets reads holding a small part of a gene through.
Fold-back reads: one molecule read there and back carries each gene copy once on each strand
(DIAMOND reports a minus-strand hit with qstart > qend). --foldback gives, per read, the stretch
that bin/ghg_foldback.py found to be its own reverse complement. Inside that stretch, per gene, at
most max(+ strand, - strand) regions count: the strand with fewer counted regions (if tied, the one
with the weaker best hit) is left uncounted (R37). Regions outside it all count, so two real copies
in opposite orientation (an inverted pair) both count when more than ~500 bp apart; closer pairs look
like a fold-back to ghg_foldback.py and count once (R38). Without --foldback nothing is collapsed.

Uncounted target regions stay in the calls table with counted = 0 and note = partial | foldback.
Labels are then renamed with --aliases (e.g. amoA_A/amoA_B -> amoA).

--relabel applies a curation table (id, action[, reason]) on top of id2gene, built once per
database release (validation/scripts/audit_ghg_db.py): action 'non_target' turns an entry
into a decoy, 'drop' removes its hits before collapsing, 'min_aa:<N>' removes its hits whose aligned
read span is shorter than N aa, any other value relabels it. min_aa is for entries that fuse a marker
gene to other domains: N = the other domains + half the gene, so a hit that long holds at least half
of the gene wherever it starts. The span is used because DIAMOND 2.1.10 does not report sstart/send
with --long-reads (always 1 and 0).

Outputs:
  <prefix>_counts.tsv   gene x sample, raw copy counts
  <prefix>_per_Gb.tsv   gene x sample, copies per Gb of clean (host-removed) bases,
                        without the bases that fold-back reads show twice (--returned-share)
  <prefix>_summary.tsv  per-sample totals
  <prefix>_indices.tsv  per sample: CuMMO (pmoA + amoA) per Gb, CH4_balance_index, N2O_reduction_index,
                        from unrounded per-Gb values (formulas in ghg_indices.py)
  --per-read-out FILE   optional: every collapsed read region and its call
                        (sample, read_id, qstart, qend, gene, sseqid, pident, bitscore, counted, note);
                        used by validation/scripts/score_read_level.py
"""
import argparse
import os
import sys
from collections import defaultdict

import pandas as pd

from ghg_indices import indices

COLS = ["qseqid", "sseqid", "pident", "length", "qstart", "qend",
        "sstart", "send", "evalue", "bitscore", "slen"]
NON_TARGET = "__non_target__"


def load_id2gene(path):
    m = {}
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0] and not parts[0].startswith("#"):
                m[parts[0]] = parts[1]
    return m


def load_table(path, key, value, cast=str):
    if not path:
        return {}
    t = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    return {r[key]: cast(r[value]) for _, r in t.iterrows()}


def curate(id2gene, relabel):
    """Apply {id: action} to id2gene: (new id2gene, dropped ids, {fused id: minimum aligned aa}).
    Two actions for one id are joined by ';' (a fused entry with a new label: nirK;min_aa:578)."""
    labels, dropped, min_aa = dict(id2gene), set(), {}
    for i, action in ((i, x) for i, both in relabel.items() for x in both.split(";")):
        if action == "drop":
            dropped.add(i)
        elif action == "non_target":
            labels.pop(i, None)
        elif action.startswith("min_aa:"):
            min_aa[i] = int(action.split(":")[1])
        else:
            labels[i] = action
    return labels, dropped, min_aa


def overlap_frac(a, b):
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    ov = max(0, hi - lo + 1)
    return ov / min(a[1] - a[0] + 1, b[1] - b[0] + 1)


def load_foldback(paths):
    """{(sample, read_id): (pal_start, pal_end)} for reads flagged as fold-back."""
    out = {}
    for p in paths or []:
        df = pd.read_csv(p, sep="\t", dtype={"read_id": str, "sample": str})
        for r in df[df["foldback"] == 1].itertuples(index=False):
            out[(r.sample, r.read_id)] = (int(r.pal_start), int(r.pal_end))
    return out


def inside(lo, hi, seg):
    """>= 50% of region lo..hi lies in seg (1-based, inclusive)."""
    return max(0, min(hi, seg[1]) - max(lo, seg[0]) + 1) >= 0.5 * (hi - lo + 1)


def count_file(path, id2gene, max_overlap, calls=None, sample=None, gene_len=None, min_frac=0.5,
               aliases=None, dropped=None, foldback=None, min_aa=None):
    gene_len, aliases, dropped, foldback = gene_len or {}, aliases or {}, dropped or set(), foldback or {}
    counts = defaultdict(int)
    non_target = 0
    if os.path.getsize(path) == 0:
        return counts, non_target
    df = pd.read_csv(path, sep="\t", names=COLS, header=None,
                     dtype={"qseqid": str, "sseqid": str})
    df = df[~df["sseqid"].isin(dropped)]
    df["gene"] = df["sseqid"].map(id2gene).fillna(NON_TARGET)
    df["lo"] = df[["qstart", "qend"]].min(axis=1)
    df["hi"] = df[["qstart", "qend"]].max(axis=1)
    df = df[(df["hi"] - df["lo"] + 1) / 3 >= df["sseqid"].map(min_aa or {}).fillna(0)]
    df["strand"] = (df["qend"] < df["qstart"]).map({True: "-", False: "+"})
    # strongest hit first; equal bitscores are broken by identity, then DB id and position, so the call
    # never depends on the order DIAMOND wrote the hits in
    df = df.sort_values(["qseqid", "bitscore", "pident", "sseqid", "lo", "hi"],
                        ascending=[True, False, False, True, True, True])

    for read, grp in df.groupby("qseqid", sort=False):
        kept, regions = [], []
        for row in grp.itertuples(index=False):
            lo, hi, gene = row.lo, row.hi, row.gene
            if all(overlap_frac((lo, hi), k) <= max_overlap for k in kept):
                kept.append((lo, hi))
                counted = gene != NON_TARGET and (
                    gene not in gene_len or (hi - lo + 1) / 3 >= min_frac * gene_len[gene])
                label = "non_target" if gene == NON_TARGET else aliases.get(gene, gene)
                note = "" if counted or gene == NON_TARGET else "partial"
                regions.append([row, lo, hi, label, counted, note])
        # fold-back: inside the read's palindromic stretch, per gene keep max(+, -) counted regions;
        # regions are in bitscore order
        seg = foldback.get((sample, read))
        folded = [r for r in regions if r[4] and seg and inside(r[1], r[2], seg)]
        for label in {r[3] for r in folded}:
            by_strand = {s: [r for r in folded if r[3] == label and r[0].strand == s] for s in "+-"}
            plus, minus = by_strand["+"], by_strand["-"]
            if plus and minus:
                weaker = min((plus, minus), key=lambda rs: (len(rs), rs[0][0].bitscore))
                for r in weaker:
                    r[4], r[5] = False, "foldback"
        for row, lo, hi, label, counted, note in regions:
            if calls is not None:
                calls.append((sample, row.qseqid, lo, hi, label,
                              row.sseqid, row.pident, row.bitscore, int(counted), note))
            if label == "non_target":
                non_target += 1
            elif counted:
                counts[label] += 1
    return counts, non_target


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hits", nargs="+", required=True)
    ap.add_argument("--id2gene", required=True)
    ap.add_argument("--read-stats", required=True,
                    help="read_retention.tsv (stage host_removed is used) or a per-sample stats table")
    ap.add_argument("--max-overlap", type=float, default=0.5)
    ap.add_argument("--gene-lengths", help="TSV gene, aa_length: usual protein length per DB gene label; a label not listed is not checked")
    ap.add_argument("--min-gene-frac", type=float, default=0.5,
                    help="aligned read span must cover this fraction of the usual length")
    ap.add_argument("--aliases", help="TSV from, to: rename DB gene labels in the outputs")
    ap.add_argument("--relabel", help="TSV id, action[, reason]: DB curation (non_target | drop | min_aa:<N> | <gene> | <gene>;min_aa:<N>)")
    ap.add_argument("--out-prefix", default="ghg_reads")
    ap.add_argument("--per-read-out", help="optional TSV(.gz) of per-read calls")
    ap.add_argument("--foldback", nargs="*", default=[],
                    help="TSVs from ghg_foldback.py (sample, read_id, foldback, pal_start, pal_end)")
    ap.add_argument("--returned-share", nargs="*", default=[],
                    help="TSVs from ghg_foldback.py --share-out: bases read twice leave the per-Gb denominator")
    a = ap.parse_args()

    id2gene = load_id2gene(a.id2gene)
    gene_len = load_table(a.gene_lengths, "gene", "aa_length", float)
    aliases = load_table(a.aliases, "from", "to")
    id2gene, dropped, min_aa = curate(id2gene, load_table(a.relabel, "id", "action"))
    stats = pd.read_csv(a.read_stats, sep="\t", dtype={"sample": str})
    if "stage" in stats.columns:  # contract: per-Gb denominator = host_removed bases, less those read twice
        stats = stats[stats["stage"] == "host_removed"].rename(
            columns={"reads": "num_seqs", "bases": "sum_len"})
    stats = stats.set_index("sample")
    hit_files = sorted(a.hits, key=lambda f: os.path.basename(f).replace(".ghg_hits.tsv", ""))
    samples = [os.path.basename(f).replace(".ghg_hits.tsv", "") for f in hit_files]
    missing = [s for s in samples if s not in stats.index]
    if missing:   # per-Gb needs every sample's host_removed bases: never write NaN silently
        sys.exit(f"ghg_read_counts.py: no read stats in {a.read_stats} for sample(s): {', '.join(missing)}")

    foldback = load_foldback(a.foldback)
    share = {s: v for p in a.returned_share for s, v in load_table(p, "sample", "returned_share", float).items()}
    missing = [s for s in samples if s not in share]
    if a.returned_share and missing:
        sys.exit(f"ghg_read_counts.py: no returned share for sample(s): {', '.join(missing)}")
    all_counts, summary, gb_exact = {}, [], {}
    calls = [] if a.per_read_out else None
    for f in hit_files:
        sample = os.path.basename(f).replace(".ghg_hits.tsv", "")
        counts, non_target = count_file(f, id2gene, a.max_overlap, calls, sample, gene_len,
                                        a.min_gene_frac, aliases, dropped, foldback, min_aa)
        all_counts[sample] = counts
        gb = stats.loc[sample, "sum_len"] / 1e9
        gb_exact[sample] = gb * (1 - share.get(sample, 0))          # unrounded: the per-Gb denominator
        summary.append({
            "sample": sample,
            "clean_reads": stats.loc[sample, "num_seqs"],
            "clean_bases": stats.loc[sample, "sum_len"],
            "clean_Gb": round(gb, 4),
            "returned_share": round(share.get(sample, 0), 5),
            "unique_Gb": round(gb_exact[sample], 4),
            "target_gene_copies": sum(counts.values()),
            "non_target_regions": non_target,
        })

    counts_df = (pd.DataFrame(all_counts).fillna(0).astype(int)
                 .sort_index().rename_axis("gene"))
    gb = pd.Series(gb_exact)
    gb = gb.where(gb > 0)              # 0 bases (an extraction blank): per-Gb is undefined, left empty, never inf
    per_gb_exact = counts_df.div(gb[counts_df.columns], axis=1)
    per_gb = per_gb_exact.round(3)

    counts_df.to_csv(f"{a.out_prefix}_counts.tsv", sep="\t")
    per_gb.to_csv(f"{a.out_prefix}_per_Gb.tsv", sep="\t")
    indices(per_gb_exact, gb.isna(), {aliases.get(g, g) for g in set(id2gene.values())}).round(4).to_csv(f"{a.out_prefix}_indices.tsv", sep="\t")
    pd.DataFrame(summary).to_csv(f"{a.out_prefix}_summary.tsv", sep="\t", index=False)
    if calls is not None:
        pd.DataFrame(calls, columns=["sample", "read_id", "qstart", "qend", "gene",
                                     "sseqid", "pident", "bitscore", "counted", "note"]).to_csv(
            a.per_read_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
