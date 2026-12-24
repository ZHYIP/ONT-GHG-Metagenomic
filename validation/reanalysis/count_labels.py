#!/usr/bin/env python3
"""
Count the same DIAMOND hits with the original and the corrected database labels (rules: README.md, section 2).

  ids      database entries that matter (labelled with a gene of GENES, or named in the curation table), one per line:
           the runner keeps only hits to these
  count    samples.tsv  sample x database x gene: reads per class and per label set, change
           indices.tsv  sample: nirS / nirK, nosZ / (nirK + nirS), N2O_reduction_index, CH4_balance_index, both label sets
           studies.tsv  study x database x gene: pooled counts, change, its range over samples, bounds, rank test
           verdict.tsv  the decision of README.md, section 5, from the medians over studies

Classes of a hit whose entry is labelled with a gene of GENES:
  contradicted  the entry is a named look-alike or another gene (rules A, D), or the read lies outside the gene part of a
                fused entry (min_aa)
  unsupported   rule C: neither Swiss-Prot nor the entry's neighbours support the label
  doubtful      `drop` in the curation table (rules B, E): not proven, not disproven
  kept          all others
  gained        an entry without label that Swiss-Prot shows to be the gene (rule F)
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "bin"))
import ghg_read_counts as grc         # noqa: E402  (map, table and alias readers of the pipeline)
from ghg_indices import indices       # noqa: E402

GENES = {"ncyc": ["nirS", "nirK", "nosZ", "norB", "amoA", "pmoA"], "mcyc": ["mcrA", "pmoA", "amoA", "nirS", "nirK"]}
MAIN = ["nirS", "nirK", "nosZ"]
COLS = grc.COLS + ["full_qseq"]
SETS = {"original": ["kept", "contradicted", "unsupported", "doubtful"],
        "corrected": ["kept", "doubtful", "gained"],
        "only_contradicted": ["kept", "doubtful", "unsupported", "gained"],      # smallest correction
        "with_doubtful": ["kept", "gained"]}                                     # largest correction
CLASSES = ["kept", "contradicted", "unsupported", "doubtful", "gained"]
MIN_SAMPLE, MIN_STUDY = 50, 100       # reads under the original labels
MIN_STUDIES = 5                       # studies with enough reads of a gene, for a median
LARGE, SMALL = 0.32, 0.14             # |log2 change|: 25% (acceptance_criteria.yaml, abundance) and 10%
CONFIRM_REMOVED, CONFIRM_KEPT = 0.20, 0.80


def in_part(reason, sstart, send):
    """Does at least half of the alignment lie in the part of a fused entry where Swiss-Prot places the gene?"""
    a, b = map(int, re.search(r"at (\d+)-(\d+)$", reason).groups())
    lo, hi = min(sstart, send), max(sstart, send)
    return max(0, min(hi, b) - max(lo, a) + 1) >= 0.5 * (hi - lo + 1)


def classify(gene, action, reason, sstart, send, aliases=None):
    """(gene, class) of one hit; gene = the entry's own label or None. None when the hit concerns no gene."""
    al = aliases or {}
    gene = al.get(gene, gene)
    if action is None:
        return (gene, "kept") if gene else None
    about, rule = re.match(r"(\w+): (\w)", reason).groups()
    if rule == "F":
        if gene:
            return gene, "kept"
        found, *fused = action.split(";")
        return (found, "gained") if not fused or in_part(reason, sstart, send) else None
    if not gene:
        return None
    if al.get(about, about) != gene:          # the curation judged this id under the other database's label
        return gene, "kept"
    if action == "drop":
        return gene, "doubtful"
    if action.startswith("min_aa:"):
        return gene, "kept" if in_part(reason, sstart, send) else "contradicted"
    return gene, {"A": "contradicted", "D": "contradicted", "C": "unsupported", "U": "doubtful"}[rule]


def load_relabel(path):
    t = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    return {r.id: (r.action, r.reason) for r in t.itertuples()}


def load_hits(path, id2gene, relabel, aliases, genes):
    """First hit of each read (the profilers' rule) with its gene and class."""
    h = pd.read_csv(path, sep="\t", names=COLS, header=None, dtype={"qseqid": str, "sseqid": str})
    h = h.drop_duplicates("qseqid")
    got = [classify(id2gene.get(r.sseqid), *relabel.get(r.sseqid, (None, None)), r.sstart, r.send, aliases)
           for r in h.itertuples()]
    h["gene"], h["cls"] = [g[0] if g else None for g in got], [g[1] if g else None for g in got]
    return h[h["gene"].isin(genes)]


def log2_change(new, old):
    return float(np.log2(new / old)) if old > 0 and new > 0 else (float("-inf") if old > 0 else float("nan"))


def tally(h, genes):
    """gene x class counts, plus one column per label set."""
    t = h.groupby(["gene", "cls"]).size().unstack(fill_value=0).reindex(index=genes, columns=CLASSES, fill_value=0)
    for s, cl in SETS.items():
        t[s] = t[cl].sum(axis=1)
    return t.astype(int)


def halves_differ(t1, t2, g):
    """Does the change of gene g differ between the first and second half of the reads: by more than LARGE, and by more
    than three standard errors of the share of reads that keep a label?"""
    (n1, k1), (n2, k2) = [(int(t.loc[g, "original"]), int(t.loc[g, "corrected"])) for t in (t1, t2)]
    if min(n1, n2, k1, k2) == 0:
        return "too few"
    p = min((k1 + k2) / (n1 + n2), 1 - 1e-9)
    se = np.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    return "yes" if abs(np.log2((k1 / n1) / (k2 / n2))) > LARGE and abs(k1 / n1 - k2 / n2) > 3 * se else "no"


def spearman(a, b):
    return float(np.corrcoef(pd.Series(a).rank(), pd.Series(b).rank())[0, 1]) if len(set(a)) > 1 and len(set(b)) > 1 \
        else float("nan")


def flipped(a, b):
    """Sample pairs in the opposite order under the two label sets, and all pairs."""
    n = len(a)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    return sum((a[i] - a[j]) * (b[i] - b[j]) < 0 for i, j in pairs), len(pairs)


def decide(studies, n2o_shift, confirmed=None):
    """README.md, section 5. studies: rows of studies.tsv; n2o_shift: median |change| of the index per study;
    confirmed: {gene: (share of removed reads confirmed as the gene, share of kept reads confirmed)} or None."""
    s = studies[(studies["database"] == "ncyc") & studies["gene"].isin(MAIN) & (studies["reported"] == "yes")]
    med = {g: float(d["log2_change"].abs().median()) for g, d in s.groupby("gene") if len(d) >= MIN_STUDIES}
    large = [g for g in MAIN if med.get(g, 0) > LARGE]
    beyond = s.loc[s["log2_change"].abs() > LARGE, "study"].nunique()
    idx = float(np.median([abs(x) for x in n2o_shift])) if len(n2o_shift) else float("nan")
    if large:
        if confirmed is None:
            return f"large for {', '.join(large)}, if the independent check agrees", med, idx
        ok = [g for g in large if g in confirmed and confirmed[g][0] <= CONFIRM_REMOVED and confirmed[g][1] >= CONFIRM_KEPT]
        return (f"large for {', '.join(ok)}" if ok else f"mixed: large change for {', '.join(large)}, but the independent check does not support it"), med, idx
    if len(med) < len(MAIN):
        return "not enough data", med, idx
    if max(med.values()) <= SMALL and idx <= SMALL and beyond <= 1:
        return "small", med, idx
    return "mixed", med, idx


def cmd_ids(a, maps, relabel, aliases):
    genes = {g for v in GENES.values() for g in v}
    keep = set(relabel)
    for m in maps.values():
        keep |= {i for i, g in m.items() if aliases.get(g, g) in genes}
    print("\n".join(sorted(keep)))


def cmd_count(a, maps, relabel, aliases):
    runs = pd.read_csv(a.studies, sep="\t", dtype=str)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    samples, idx_rows, pooled, missing = [], [], {}, []
    for r in runs.itertuples():
        info = a.hits_dir / f"{r.run}.info.tsv"
        dbs = r.database.split(",")
        if not info.exists() or not all((a.hits_dir / f"{r.run}.{d}.tsv.gz").exists() for d in dbs):
            missing.append(r.run)
            continue
        inf = pd.read_csv(info, sep="\t").iloc[0]
        gb, idx = inf["bases"] / 1e9, {"study": r.study, "run": r.run}
        for db in dbs:
            h = load_hits(a.hits_dir / f"{r.run}.{db}.tsv.gz", maps[db], relabel, aliases, GENES[db])
            h = h.assign(study=r.study, run=r.run, half=(h["qseqid"].str[1:].astype(int) > inf["reads"] / 2) + 1)
            pooled.setdefault((r.study, db), []).append(h)
            t = tally(h, GENES[db])
            for g, x in t.iterrows():
                samples.append({"study": r.study, "run": r.run, "database": db, "gene": g, "reads": inf["reads"],
                                "bases": inf["bases"], **x.to_dict(), "log2_change": log2_change(x.corrected, x.original),
                                "reported": "yes" if x.original >= MIN_SAMPLE else "too few"})
            both = {s: indices((t[[s]] / gb).rename(columns={s: r.run})).iloc[0] for s in ("original", "corrected")}
            n = t["original"]
            if db == "ncyc":
                nir = n["nirS"] + n["nirK"]
                for s in both:
                    c = t[s]
                    if min(n["nirS"], n["nirK"]) >= MIN_SAMPLE:
                        idx[f"nirS_nirK_{s}"] = c["nirS"] / c["nirK"]
                    if min(n["nosZ"], nir) >= MIN_SAMPLE:
                        idx[f"nosZ_nir_{s}"] = c["nosZ"] / (c["nirS"] + c["nirK"])
                        idx[f"N2O_reduction_index_{s}"] = both[s]["N2O_reduction_index"]
            elif min(n["mcrA"], n["pmoA"] + n["amoA"]) >= MIN_SAMPLE:
                for s in both:
                    idx[f"CH4_balance_index_{s}"] = both[s]["CH4_balance_index"]
        idx_rows.append(idx)
    if not samples:
        sys.exit("no searched run found")
    samples = pd.DataFrame(samples)
    icols = [f"{x}_{s}" for x in ("nirS_nirK", "nosZ_nir", "N2O_reduction_index", "CH4_balance_index")
             for s in ("original", "corrected")]
    idx = pd.DataFrame(idx_rows).reindex(columns=["study", "run"] + icols)
    out = []
    for (st, db), hs in sorted(pooled.items()):
        h = pd.concat(hs, ignore_index=True)
        t, t80 = tally(h, GENES[db]), tally(h[h["pident"] >= 80], GENES[db])
        half = {k: tally(h[h["half"] == k], GENES[db]) for k in (1, 2)}
        for g, x in t.iterrows():
            s = samples[(samples["study"] == st) & (samples["database"] == db) & (samples["gene"] == g)]
            ok = s[s["reported"] == "yes"]
            per_gb = {k: (ok[k] / ok["bases"]).tolist() for k in ("original", "corrected")}
            fl = flipped(per_gb["original"], per_gb["corrected"])
            out.append({"study": st, "database": db, "gene": g, "samples": len(s), **x.to_dict(),
                        "log2_change": log2_change(x.corrected, x.original),
                        "min_sample": ok["log2_change"].min(), "max_sample": ok["log2_change"].max(),
                        "log2_only_contradicted": log2_change(x.only_contradicted, x.original),
                        "log2_with_doubtful": log2_change(x.with_doubtful, x.original),
                        "log2_id80": log2_change(t80.loc[g, "corrected"], t80.loc[g, "original"]),
                        "log2_first_half": log2_change(half[1].loc[g, "corrected"], half[1].loc[g, "original"]),
                        "log2_second_half": log2_change(half[2].loc[g, "corrected"], half[2].loc[g, "original"]),
                        "halves_differ": halves_differ(half[1], half[2], g),
                        "samples_reported": len(ok),
                        "spearman": spearman(per_gb["original"], per_gb["corrected"]) if len(ok) >= 5 else np.nan,
                        "pairs_flipped": f"{fl[0]}/{fl[1]}",
                        "reported": "yes" if x.original >= MIN_STUDY else "too few"})
    out = pd.DataFrame(out)
    shift = (idx["N2O_reduction_index_corrected"] - idx["N2O_reduction_index_original"]).abs()
    shift = shift.groupby(idx["study"]).median().dropna().tolist()
    confirmed = None
    if a.check:
        c = pd.read_csv(a.check, sep="\t")
        c = c[c["level"] == "entry"].set_index(["gene", "group"])["confirmed"]
        confirmed = {g: (c[g, "removed"], c[g, "kept"]) for g in MAIN if (g, "removed") in c and (g, "kept") in c}
    text, med, i = decide(out, shift, confirmed)
    for name, d in (("samples", samples), ("indices", idx), ("studies", out)):
        d.to_csv(a.out_dir / f"{name}.tsv", sep="\t", index=False, float_format="%.4f")
    with open(a.out_dir / "verdict.tsv", "w") as fo:
        fo.write("what\tvalue\n" + f"verdict\t{text}\n" + "".join(f"median |log2 change| {g}\t{v:.3f}\n" for g, v in med.items())
                 + f"median |shift| N2O_reduction_index\t{i:.3f}\nruns missing\t{','.join(missing) or 'none'}\n")
    print(open(a.out_dir / "verdict.tsv").read(), end="")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["ids", "count"])
    ap.add_argument("--ncyc-map", required=True, help="id2gene.map.2019Jul, the map NCycProfiler.PL reads")
    ap.add_argument("--mcyc-map", required=True)
    ap.add_argument("--relabel", required=True)
    ap.add_argument("--aliases", required=True)
    ap.add_argument("--studies", help="validation/reanalysis/studies.tsv")
    ap.add_argument("--hits-dir", type=Path)
    ap.add_argument("--check", help="check.tsv of label_check.py")
    ap.add_argument("--out-dir", type=Path)
    a = ap.parse_args()
    maps = {"ncyc": grc.load_id2gene(a.ncyc_map), "mcyc": grc.load_id2gene(a.mcyc_map)}
    {"ids": cmd_ids, "count": cmd_count}[a.cmd](a, maps, load_relabel(a.relabel), grc.load_table(a.aliases, "from", "to"))


if __name__ == "__main__":
    main()
