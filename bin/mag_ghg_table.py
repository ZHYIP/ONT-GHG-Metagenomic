#!/usr/bin/env python3
"""
Combine KofamScan GHG hits, GTDB-Tk taxonomy and CoverM abundance for dereplicated MAGs.

Gene presence alone can mislead across environments: mcrA in ANME lineages oxidises
methane, and pmoA and amoA are one enzyme family (KEGG K10944 and, since KOfam of 2026-11-30, K28504;
some proteins pass both thresholds). They stay one column, pmoA-amoA, and the lineage says which it is.
A protein counts once per gene, however many of its KOs it hits. With --gtdbtk and --roles, each MAG gets
an ecological role from its GTDB lineage (first matching pattern whose required gene is
present), and the methane/ammonia flags use that role. Without taxonomy those flags are
left empty rather than guessed.

Outputs:
  <prefix>_ghg_genes.tsv          MAG x gene copy counts + taxonomy + functional flags
  <prefix>_abundance.tsv          MAG x sample relative abundance (%) + taxonomy
  <prefix>_ghg_sample_potential.tsv
        gene/flag x sample: summed relative abundance (%) of MAGs carrying it,
        i.e. how much of the binned community has the genetic potential
"""
import argparse
import os
import re
from collections import defaultdict

import pandas as pd


FASTA_EXT = re.compile(r"\.(fa|fna|fasta)(\.gz)?$|\.gz$")
COVERM_COL = re.compile(r" Relative Abundance \(%\)$|(\.clean)?\.(fastq|fq|fasta|fa)(\.gz)?$")


def strip_ext(name):
    """Genome name without a FASTA extension, so GTDB-Tk, CoverM and KofamScan names join."""
    return FASTA_EXT.sub("", os.path.basename(str(name)))


def load_kofam(files, ko2gene):
    rows = []
    for f in files:
        mag = os.path.basename(f)[: -len(".kofam.tsv")]
        proteins = defaultdict(set)
        with open(f) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2 and p[1] in ko2gene:
                    proteins[ko2gene[p[1]]].add(p[0])
        c = {gene: len(ids) for gene, ids in proteins.items()}
        rows.append({"mag": mag, **c})
    return pd.DataFrame(rows).set_index("mag")


def load_roles(path):
    roles = pd.read_csv(path, sep="\t", comment="#")
    return [(r.pattern, r.role, str(r.requires).split("|")) for r in roles.itertuples()]


def assign_roles(genes, tax, roles):
    out = pd.Series("", index=genes.index, dtype=object)
    if tax is None or roles is None:
        return out
    for mag in genes.index:
        cls = tax.get(mag)
        if not isinstance(cls, str):
            continue
        for pattern, role, req in roles:
            if pattern in cls and any(genes.at[mag, r] > 0 for r in req if r in genes.columns):
                out[mag] = role
                break
    return out


def add_flags(g, role, cls):
    have_tax = cls is not None
    has = lambda col: g[col] > 0 if col in g.columns else pd.Series(False, index=g.index)
    nir = has("nirK") | has("nirS")
    nor = has("norB")
    cummo = has("pmoA-amoA")
    f = pd.DataFrame(index=g.index)
    f["mcr_carrier"] = has("mcrA")
    if have_tax:
        archaea = cls.fillna("").str.startswith("d__Archaea")   # mcrA in a bacterial/unclassified bin: carrier only
        f["methanogen"] = has("mcrA") & archaea & (role != "anaerobic_methanotroph")
        f["anaerobic_methanotroph"] = role == "anaerobic_methanotroph"
        f["aerobic_methanotroph"] = role == "aerobic_methanotroph"
        f["nitrite_dependent_methanotroph"] = role == "nitrite_dependent_methanotroph"
        f["ammonia_oxidiser"] = role.isin(["ammonia_oxidiser_AOB", "ammonia_oxidiser_AOA", "comammox"])
        f["CuMMO_unresolved"] = cummo & (role == "")
    f["nitrifier_hao"] = has("hao")
    f["N2O_source_no_nosZ"] = (nir | nor) & ~has("nosZ")
    f["complete_denitrifier"] = nir & nor & has("nosZ")
    f["N2O_sink_nosZ"] = has("nosZ")
    f["sulfate_reducer_dsrAB"] = has("dsrA") & has("dsrB")
    f["urea_hydrolysis_ureC"] = has("ureC")
    return f.astype(int)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kofam", nargs="+", required=True)
    ap.add_argument("--kos", required=True)
    ap.add_argument("--coverm", required=True)
    ap.add_argument("--gtdbtk", nargs="+",
                    help="GTDB-Tk summary TSV(s), e.g. gtdbtk.bac120.summary.tsv gtdbtk.ar53.summary.tsv")
    ap.add_argument("--roles", help="lineage_roles.tsv (pattern, role, requires, note)")
    ap.add_argument("--out-prefix", default="mag")
    a = ap.parse_args()

    kos = pd.read_csv(a.kos, sep="\t", comment="#")
    ko2gene = dict(zip(kos["KO"], kos["gene"]))
    gene_order = list(dict.fromkeys(kos["gene"]))

    genes = (load_kofam(a.kofam, ko2gene)
             .reindex(columns=gene_order).fillna(0).astype(int).sort_index())
    tax = None
    if a.gtdbtk:
        t = pd.concat([pd.read_csv(f, sep="\t") for f in a.gtdbtk], ignore_index=True)
        t["user_genome"] = t["user_genome"].map(strip_ext)
        tax = t.drop_duplicates("user_genome").set_index("user_genome")["classification"]
    roles = load_roles(a.roles) if a.roles else None
    role = assign_roles(genes, tax, roles)
    flags = add_flags(genes, role, None if tax is None else tax.reindex(genes.index))

    out = pd.concat([flags, genes], axis=1)
    if tax is not None:
        out.insert(0, "role", role)
        out.insert(0, "gtdb_classification", tax.reindex(out.index))
    out.rename_axis("mag").to_csv(f"{a.out_prefix}_ghg_genes.tsv", sep="\t")

    ab_raw = pd.read_csv(a.coverm, sep="\t")
    ab_raw["Genome"] = ab_raw["Genome"].map(lambda g: g if g == "unmapped" else strip_ext(g))
    ab_raw = ab_raw.set_index("Genome")
    ab_raw.columns = [COVERM_COL.sub("", COVERM_COL.sub("", c)) for c in ab_raw.columns]
    ab_raw = ab_raw[sorted(ab_raw.columns)]    # CoverM writes samples in read-file order, which follows task completion
    unmapped = ab_raw.loc["unmapped"].astype(float) if "unmapped" in ab_raw.index else None
    ab = ab_raw.drop(index="unmapped", errors="ignore").reindex(genes.index).fillna(0).astype(float)

    ab_out = ab.copy()
    if tax is not None:
        ab_out.insert(0, "gtdb_classification", tax.reindex(ab_out.index))
    ab_out.rename_axis("mag").to_csv(f"{a.out_prefix}_abundance.tsv", sep="\t")

    map_rows = []
    for sample in ab.columns:
        binned = float(ab[sample].sum())
        unm = float(unmapped[sample]) if unmapped is not None else max(0.0, 100.0 - binned)
        map_rows.append({
            "sample": sample,
            "binned_pct": round(binned, 4),
            "unmapped_pct": round(unm, 4),
            "n_mags_detected": int((ab[sample] > 0).sum()),
        })
    pd.DataFrame(map_rows, columns=["sample", "binned_pct", "unmapped_pct", "n_mags_detected"]).to_csv(
        f"{a.out_prefix}_mapping_summary.tsv", sep="\t", index=False)

    carriers = pd.concat([flags, (genes > 0).astype(int)], axis=1)
    potential = carriers.T.dot(ab).round(4)
    potential.rename_axis("gene_or_flag").to_csv(
        f"{a.out_prefix}_ghg_sample_potential.tsv", sep="\t")


if __name__ == "__main__":
    main()
