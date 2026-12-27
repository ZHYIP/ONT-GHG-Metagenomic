#!/usr/bin/env python3
"""
Read-level gene features and indices: one definition for ghg_read_counts.py (ghg_reads_indices.tsv)
and ghg_env_link.py (the features it tests against environment metadata).

  amoA                    amoA + amoA_A + amoA_B (NCycDB and MCycDB label it differently)
  CuMMO_pmoA_amoA         pmoA + amoA: one copper membrane monooxygenase family, because the
                          pmoA / amoA split is unreliable at read level (docs/validation_status.md)
  CH4_balance_index       log2((mcrA + 0.5) / (pmoA + amoA + 0.5))
                          methane production vs CuMMO potential. The denominator includes ammonia
                          oxidisers' amoA, so in strongly nitrifying samples it overstates aerobic
                          CH4 oxidation potential; MAG roles (mag_ghg_genes.tsv) separate the two.
  N2O_reduction_index     log2((nosZ + 0.5) / (nirK + nirS + 0.5))
                          N2O sink vs NO2- reduction potential
Any other name is a gene label. Values are per Gb; the 0.5 pseudocount is in the same unit.
With another gene set an index can lack its genes altogether: it is then left empty. Two zeros would read as "balanced".
"""
import numpy as np
import pandas as pd

ALIASES = {"amoA": ["amoA", "amoA_A", "amoA_B"]}
PARTS = {"CuMMO_pmoA_amoA": ["pmoA", "amoA"],
         "CH4_balance_index": ["mcrA", "pmoA", "amoA"],
         "N2O_reduction_index": ["nosZ", "nirK", "nirS"]}
# what the database must have for an index to mean anything: one label of every group
NEEDS = {"CuMMO_pmoA_amoA_per_Gb": [{"pmoA", "amoA"}],
         "CH4_balance_index": [{"mcrA"}, {"pmoA", "amoA"}],
         "N2O_reduction_index": [{"nosZ"}, {"nirK", "nirS"}]}
INDEX_COLUMNS = ["CuMMO_pmoA_amoA_per_Gb", "CH4_balance_index", "N2O_reduction_index"]


def gene(table, name):
    """Sum of a gene's rows (aliases merged) in a gene x sample table; 0 if absent."""
    rows = [g for g in ALIASES.get(name, [name]) if g in table.index]
    if not rows:
        return pd.Series(0.0, index=table.columns)
    return table.loc[rows].sum(axis=0)


def feature(table, name):
    if name == "CuMMO_pmoA_amoA":
        return gene(table, "pmoA") + gene(table, "amoA")
    if name == "CH4_balance_index":
        return np.log2((gene(table, "mcrA") + 0.5) / (feature(table, "CuMMO_pmoA_amoA") + 0.5))
    if name == "N2O_reduction_index":
        return np.log2((gene(table, "nosZ") + 0.5) / (gene(table, "nirK") + gene(table, "nirS") + 0.5))
    return gene(table, name)


def parts(name):
    """Genes a feature is built from (for detection checks)."""
    return PARTS.get(name, [name])


def indices(per_gb, undefined=None, labels=None):
    """sample x index table from a gene x sample per-Gb table (undefined samples stay NaN).
    labels: gene labels of the database; an index whose genes are not among them stays NaN (None: do not check)."""
    out = pd.DataFrame({
        "CuMMO_pmoA_amoA_per_Gb": feature(per_gb, "CuMMO_pmoA_amoA"),
        "CH4_balance_index": feature(per_gb, "CH4_balance_index"),
        "N2O_reduction_index": feature(per_gb, "N2O_reduction_index"),
    })
    if undefined is None:
        # Guard empty (0-gene) table: .all() on 0 rows is vacuously True and would blank valid 0.0 samples
        undef = per_gb.isna().all(axis=0) if len(per_gb) > 0 else pd.Series(False, index=per_gb.columns)
    else:
        undef = pd.Series(undefined).reindex(per_gb.columns, fill_value=False).astype(bool)
    out[undef] = np.nan
    if labels is not None:
        known = {next((k for k, v in ALIASES.items() if g in v), g) for g in labels}
        for name, groups in NEEDS.items():
            if not all(group & known for group in groups):
                out[name] = np.nan
    return out[INDEX_COLUMNS].rename_axis("sample")
