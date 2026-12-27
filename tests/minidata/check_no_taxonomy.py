#!/usr/bin/env python3
"""Compare a ghg run without GTDB-Tk table with the same run that had one. Usage: check_no_taxonomy.py <with> <without>"""
import sys
from pathlib import Path

import pandas as pd

TAXONOMY = {"gtdb_classification", "role", "methanogen", "anaerobic_methanotroph", "aerobic_methanotroph",
            "nitrite_dependent_methanotroph", "ammonia_oxidiser", "CuMMO_unresolved"}   # left out, not 0: nobody knows them

full, bare = (Path(p) for p in sys.argv[1:3])
for name in ("mag_ghg_genes.tsv", "mag_abundance.tsv"):
    a, b = (pd.read_csv(d / name, sep="\t", index_col="mag") for d in (full, bare))
    assert "gtdb_classification" in a.columns and not TAXONOMY & set(b.columns), (name, list(b.columns))
    pd.testing.assert_frame_equal(a[[c for c in a.columns if c not in TAXONOMY]], b)
assert "Read-level GHG genes" in (bare / "report.html").read_text() and not (bare / "env_associations.tsv").exists()
print("MAGs without taxonomy OK")
