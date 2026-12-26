"""Unit tests for the Python helpers in bin/ and validation/scripts/.

Run: pytest -q tests
"""
import math
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "bin"
VAL = ROOT / "validation" / "scripts"


def run(script, *args, cwd):
    subprocess.run([sys.executable, str(script), *map(str, args)], cwd=cwd, check=True)


def write(path, text):
    path.write_text(text)
    return path


# ---------------------------------------------------------------- bin/ghg_read_counts.py

def test_ghg_read_counts_collapses_overlaps_and_drops_decoys(tmp_path):
    # read1: mcrA hit with a weaker overlapping nirK hit (collapsed) + nosZ elsewhere
    # read2: best hit is a non-target homolog -> region discarded, not counted as nirK
    write(tmp_path / "S1.ghg_hits.tsv",
          "read1\tp1\t80\t500\t100\t1600\t1\t500\t1e-50\t900\t550\n"
          "read1\tp2\t60\t480\t150\t1550\t1\t480\t1e-30\t500\t500\n"
          "read1\tp3\t75\t600\t5000\t3200\t1\t600\t1e-60\t1000\t640\n"
          "read2\thomolog9\t70\t300\t10\t910\t1\t300\t1e-40\t700\t320\n"
          "read2\tp2\t55\t290\t20\t890\t1\t290\t1e-20\t300\t300\n")
    write(tmp_path / "S2.ghg_hits.tsv", "")
    write(tmp_path / "id2gene.map", "p1\tmcrA\np2\tnirK\np3\tnosZ\n")
    write(tmp_path / "stats.tsv",
          "sample\tfile\tnum_seqs\tsum_len\nS1\tx\t1000\t2000000000\nS2\tx\t500\t1000000000\n")
    run(BIN / "ghg_read_counts.py", "--hits", "S1.ghg_hits.tsv", "S2.ghg_hits.tsv",
        "--id2gene", "id2gene.map", "--read-stats", "stats.tsv",
        "--per-read-out", "calls.tsv", "--out-prefix", "out", cwd=tmp_path)

    counts = pd.read_csv(tmp_path / "out_counts.tsv", sep="\t", index_col=0)
    assert counts.loc["mcrA", "S1"] == 1
    assert counts.loc["nosZ", "S1"] == 1
    assert "nirK" not in counts.index
    per_gb = pd.read_csv(tmp_path / "out_per_Gb.tsv", sep="\t", index_col=0)
    assert per_gb.loc["mcrA", "S1"] == 0.5
    calls = pd.read_csv(tmp_path / "calls.tsv", sep="\t")
    assert sorted(calls["gene"]) == ["mcrA", "non_target", "nosZ"]


def test_ghg_read_counts_fails_on_missing_read_stats(tmp_path):
    # a sample with hits but no read stats must stop the run, not write NaN per Gb (R09)
    hit = "r1\tp1\t80\t500\t100\t1600\t1\t500\t1e-50\t900\t550\n"
    write(tmp_path / "S1.ghg_hits.tsv", hit)
    write(tmp_path / "S3.ghg_hits.tsv", hit)
    write(tmp_path / "id2gene.map", "p1\tmcrA\n")
    write(tmp_path / "stats.tsv", "sample\tfile\tnum_seqs\tsum_len\nS1\tx\t1000\t2000000000\n")
    res = subprocess.run([sys.executable, str(BIN / "ghg_read_counts.py"), "--hits", "S1.ghg_hits.tsv",
                          "S3.ghg_hits.tsv", "--id2gene", "id2gene.map", "--read-stats", "stats.tsv",
                          "--out-prefix", "out"], cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode != 0
    assert "S3" in res.stderr and "S1" not in res.stderr.split(":", 1)[-1]
    assert not (tmp_path / "out_per_Gb.tsv").exists()


def test_ghg_read_counts_zero_base_blank(tmp_path):
    # extraction blank: 0 host_removed bases, no hits -> per-Gb is empty (undefined), never inf (R09)
    write(tmp_path / "S1.ghg_hits.tsv", "r1\tp1\t80\t500\t100\t1600\t1\t500\t1e-50\t900\t550\n")
    write(tmp_path / "B.ghg_hits.tsv", "")
    write(tmp_path / "id2gene.map", "p1\tmcrA\n")
    write(tmp_path / "rr.tsv", "sample\thost\tstage\treads\tbases\treads_frac_raw\tbases_frac_raw\n"
          "B\tnone\thost_removed\t0\t0\t0.0\t0.0\nS1\tnone\thost_removed\t1000\t2000000000\t1.0\t1.0\n")
    run(BIN / "ghg_read_counts.py", "--hits", "S1.ghg_hits.tsv", "B.ghg_hits.tsv", "--id2gene", "id2gene.map",
        "--read-stats", "rr.tsv", "--out-prefix", "out", cwd=tmp_path)
    counts = pd.read_csv(tmp_path / "out_counts.tsv", sep="\t", index_col=0)
    assert counts.loc["mcrA", "B"] == 0 and counts.loc["mcrA", "S1"] == 1
    text = (tmp_path / "out_per_Gb.tsv").read_text()
    assert "inf" not in text
    per_gb = pd.read_csv(tmp_path / "out_per_Gb.tsv", sep="\t", index_col=0)
    assert pd.isna(per_gb.loc["mcrA", "B"]) and per_gb.loc["mcrA", "S1"] == 0.5
    summ = pd.read_csv(tmp_path / "out_summary.tsv", sep="\t").set_index("sample")
    assert summ.loc["B", "clean_bases"] == 0 and summ.loc["B", "clean_Gb"] == 0.0


def test_ghg_read_counts_deterministic_bitscore_ties(tmp_path):
    # two overlapping hits with the same bitscore: the higher pident wins, then sseqid, whatever the
    # order DIAMOND wrote them in (R09: the call must not depend on thread scheduling)
    a = "r1\tpA\t70\t500\t100\t1600\t1\t500\t1e-50\t900\t550\n"      # nirK, pident 70
    b = "r1\tpB\t80\t500\t120\t1620\t1\t500\t1e-50\t900\t550\n"      # mcrA, pident 80
    c = "r2\tpD\t75\t500\t100\t1600\t1\t500\t1e-50\t900\t550\n"      # nirK, sseqid pD
    d = "r2\tpC\t75\t500\t100\t1600\t1\t500\t1e-50\t900\t550\n"      # mcrA, sseqid pC
    write(tmp_path / "id2gene.map", "pA\tnirK\npB\tmcrA\npC\tmcrA\npD\tnirK\n")
    write(tmp_path / "stats.tsv", "sample\tfile\tnum_seqs\tsum_len\nS1\tx\t10\t1000000000\n")
    for order in ((a, b, c, d), (b, a, d, c)):
        write(tmp_path / "S1.ghg_hits.tsv", "".join(order))
        run(BIN / "ghg_read_counts.py", "--hits", "S1.ghg_hits.tsv", "--id2gene", "id2gene.map",
            "--read-stats", "stats.tsv", "--out-prefix", "out", cwd=tmp_path)
        counts = pd.read_csv(tmp_path / "out_counts.tsv", sep="\t", index_col=0)
        assert counts.loc["mcrA", "S1"] == 2 and "nirK" not in counts.index, order


def test_ghg_indices_formulas():
    # one definition for the table and for ENV_LINK: pmoA and amoA (all its labels) form one CuMMO family
    import math
    sys.path.insert(0, str(BIN))
    import ghg_indices
    table = pd.DataFrame({"S1": {"mcrA": 7.5, "pmoA": 1.0, "amoA": 1.5, "amoA_A": 0.5, "nosZ": 3.5, "nirK": 1.0, "nirS": 2.0},
                          "S2": {"mcrA": 0.0, "pmoA": 0.0, "amoA": 0.0, "amoA_A": 0.0, "nosZ": 0.0, "nirK": 0.0, "nirS": 0.0}})
    assert ghg_indices.feature(table, "CuMMO_pmoA_amoA").tolist() == [3.0, 0.0]
    assert ghg_indices.feature(table, "CH4_balance_index").tolist() == [math.log2(8 / 3.5), 0.0]
    assert ghg_indices.feature(table, "N2O_reduction_index").tolist() == [math.log2(4 / 3.5), 0.0]
    assert ghg_indices.feature(table, "amoA").tolist() == [2.0, 0.0]               # amoA + amoA_A
    assert ghg_indices.parts("CH4_balance_index") == ["mcrA", "pmoA", "amoA"]


def test_ghg_read_counts_writes_indices(tmp_path):
    # indices from unrounded per-Gb values: S1 has 1 mcrA and 1 amoA_A copy in 2 Gb; B is a 0-base blank
    write(tmp_path / "S1.ghg_hits.tsv",
          "r1\tp1\t80\t500\t100\t1600\t1\t500\t1e-50\t900\t550\n"
          "r2\tp2\t80\t300\t100\t1000\t1\t300\t1e-50\t600\t300\n")
    write(tmp_path / "B.ghg_hits.tsv", "")
    write(tmp_path / "id2gene.map", "p1\tmcrA\np2\tamoA_A\np3\tnosZ\np4\tnirS\n")
    write(tmp_path / "alias.tsv", "from\tto\namoA_A\tamoA\n")
    write(tmp_path / "stats.tsv", "sample\tfile\tnum_seqs\tsum_len\nS1\tx\t10\t2000000000\nB\tx\t0\t0\n")
    run(BIN / "ghg_read_counts.py", "--hits", "S1.ghg_hits.tsv", "B.ghg_hits.tsv", "--id2gene", "id2gene.map",
        "--aliases", "alias.tsv", "--read-stats", "stats.tsv", "--out-prefix", "out", cwd=tmp_path)
    ix = pd.read_csv(tmp_path / "out_indices.tsv", sep="\t").set_index("sample")
    assert list(ix.columns) == ["CuMMO_pmoA_amoA_per_Gb", "CH4_balance_index", "N2O_reduction_index"]
    assert ix.loc["S1", "CuMMO_pmoA_amoA_per_Gb"] == 0.5
    assert ix.loc["S1", "CH4_balance_index"] == 0.0                   # log2((0.5 + 0.5) / (0.5 + 0.5))
    assert ix.loc["S1", "N2O_reduction_index"] == 0.0                 # the database has nosZ and nirS, the sample has none
    assert ix.loc["B"].isna().all() and "inf" not in (tmp_path / "out_indices.tsv").read_text()


def test_an_index_whose_genes_the_database_lacks_is_empty(tmp_path):
    # another gene set (R54): 0 would read as "balanced". One label on each side of an index is enough, nirK and nirS are one side
    write(tmp_path / "S1.ghg_hits.tsv", "r1\tp1\t80\t500\t100\t1600\t1\t500\t1e-50\t900\t550\n")
    write(tmp_path / "stats.tsv", "sample\tfile\tnum_seqs\tsum_len\nS1\tx\t10\t2000000000\n")
    write(tmp_path / "alias.tsv", "from\tto\namoA_A\tamoA\n")
    write(tmp_path / "relabel.tsv", "id\taction\np9\tnon_target\n")
    for db, want in (("p1\tdsrA\np2\tsoxB\n", (None, None, None)),
                     ("p1\tmcrA\np2\tnirK\n", (None, None, None)),
                     ("p1\tmcrA\np2\tamoA_A\np3\tnosZ\n", (0.0, 1.0, None)),        # log2((0.5 + 0.5) / 0.5)
                     ("p1\tnosZ\np2\tnirS\n", (None, None, 1.0)),
                     ("p1\tnosZ\np9\tnirS\n", (None, None, None))):                   # its only nirS entry is curated away
        write(tmp_path / "id2gene.map", db)
        run(BIN / "ghg_read_counts.py", "--hits", "S1.ghg_hits.tsv", "--id2gene", "id2gene.map", "--aliases", "alias.tsv",
            "--relabel", "relabel.tsv", "--read-stats", "stats.tsv", "--out-prefix", "out", cwd=tmp_path)
        row = pd.read_csv(tmp_path / "out_indices.tsv", sep="\t").iloc[0]
        got = tuple(None if pd.isna(row[c]) else row[c] for c in ("CuMMO_pmoA_amoA_per_Gb", "CH4_balance_index", "N2O_reduction_index"))
        assert got == want, db


# ---------------------------------------------------------------- bin/read_retention.py

def test_read_retention_zero_read_blank(tmp_path):
    # an extraction blank with no reads keeps all three stages, with fractions 0.0 (not NaN) (R06)
    hdr = "sample\tfile\tformat\ttype\tnum_seqs\tsum_len\n"
    write(tmp_path / "raw.tsv", hdr + "S1\ta\tFASTQ\tDNA\t10\t1000\nB\tb\t\t\t0\t0\n")
    write(tmp_path / "qc.tsv", hdr + "S1\ta\tFASTQ\tDNA\t8\t900\nB\tb\t\t\t0\t0\n")
    write(tmp_path / "host.tsv", "sample\thost\tfile\tformat\ttype\tnum_seqs\tsum_len\n"
          "S1\tcow\ta\tFASTQ\tDNA\t6\t600\nB\tnone\tb\t\t\t0\t0\n")
    run(BIN / "read_retention.py", "--raw", "raw.tsv", "--qc-pass", "qc.tsv", "--host-removed", "host.tsv",
        "--out", "rr.tsv", cwd=tmp_path)
    rr = pd.read_csv(tmp_path / "rr.tsv", sep="\t")
    b = rr[rr["sample"] == "B"]
    assert b["stage"].tolist() == ["raw", "qc_pass", "host_removed"]
    assert b["host"].tolist() == ["none"] * 3
    assert b["reads_frac_raw"].tolist() == [0.0] * 3 and b["bases_frac_raw"].tolist() == [0.0] * 3
    s1 = rr[rr["sample"] == "S1"].set_index("stage")
    assert s1.loc["qc_pass", "reads_frac_raw"] == 0.8 and s1.loc["host_removed", "bases_frac_raw"] == 0.6


# ---------------------------------------------------------------- bin/select_mags.py

def test_select_mags_filters_on_checkm2(tmp_path):
    (tmp_path / "bins").mkdir()
    for b in ("A.1", "B.2", "C.3"):
        write(tmp_path / "bins" / f"{b}.fa", ">c\nACGT\n")
    write(tmp_path / "checkm2.tsv",
          "Name\tCompleteness\tContamination\tCompleteness_Model_Used\n"
          "A.1\t95\t2\tx\nB.2\t40\t1\tx\nC.3\t80\t5\tx\n")
    run(BIN / "select_mags.py", "--bins", "bins/A.1.fa", "bins/B.2.fa", "bins/C.3.fa",
        "--checkm2", "checkm2.tsv", "--out-list", "pass.txt", "--out-info", "info.csv",
        cwd=tmp_path)
    assert (tmp_path / "pass.txt").read_text().split() == ["bins/A.1.fa", "bins/C.3.fa"]
    # galah --genome-info is keyed on the name without extension
    assert (tmp_path / "info.csv").read_text().splitlines()[1:] == ["A.1,95.0,2.0", "C.3,80.0,5.0"]


# ---------------------------------------------------------------- bin/mag_ghg_table.py

def test_mag_ghg_table_flags_and_potential(tmp_path):
    write(tmp_path / "A.1.kofam.tsv", "g1\tK00399\ng2\ng3\tK00368\ng4\tK04561\n")
    write(tmp_path / "C.3.kofam.tsv", "g1\tK00368\ng2\tK04561\ng3\tK00376\n")
    write(tmp_path / "coverm.tsv",
          "Genome\tS1.clean.fastq.gz Relative Abundance (%)\n"
          "unmapped\t60\nA.1\t30\nC.3\t10\n")
    run(BIN / "mag_ghg_table.py", "--kofam", "A.1.kofam.tsv", "C.3.kofam.tsv",
        "--kos", ROOT / "assets" / "ghg_kos.tsv", "--coverm", "coverm.tsv",
        "--out-prefix", "mag", cwd=tmp_path)
    genes = pd.read_csv(tmp_path / "mag_ghg_genes.tsv", sep="\t", index_col=0)
    assert genes.loc["A.1", "mcr_carrier"] == 1
    assert "methanogen" not in genes.columns          # no taxonomy -> no guess
    assert genes.loc["A.1", "N2O_source_no_nosZ"] == 1
    assert genes.loc["C.3", "complete_denitrifier"] == 1
    pot = pd.read_csv(tmp_path / "mag_ghg_sample_potential.tsv", sep="\t", index_col=0)
    assert pot.loc["nirK", "S1"] == 40


def test_mag_roles_separate_anme_from_methanogens(tmp_path):
    write(tmp_path / "M1.kofam.tsv", "g1\tK00399\n")                 # mcrA
    write(tmp_path / "M2.kofam.tsv", "g1\tK00399\n")                 # mcrA
    write(tmp_path / "M3.kofam.tsv", "g1\tK10944\n")                 # pmoA-amoA
    write(tmp_path / "M4.kofam.tsv", "g1\tK10944\n")                 # pmoA-amoA
    write(tmp_path / "coverm.tsv", "Genome\tS1 Relative Abundance (%)\n"
          "M1\t10\nM2\t5\nM3\t2\nM4\t1\n")
    write(tmp_path / "gtdb.tsv", "user_genome\tclassification\n"
          "M1\td__Archaea;p__Halobacteriota;g__Methanosarcina\n"
          "M2\td__Archaea;f__Methanoperedenaceae;g__Methanoperedens\n"
          "M3\td__Bacteria;f__Nitrosomonadaceae;g__Nitrosomonas\n"
          "M4\td__Bacteria;f__Unknownaceae;g__X\n")
    run(BIN / "mag_ghg_table.py", "--kofam", "M1.kofam.tsv", "M2.kofam.tsv", "M3.kofam.tsv",
        "M4.kofam.tsv", "--kos", ROOT / "assets" / "ghg_kos.tsv", "--coverm", "coverm.tsv",
        "--gtdbtk", "gtdb.tsv", "--roles", ROOT / "assets" / "lineage_roles.tsv",
        "--out-prefix", "mag", cwd=tmp_path)
    g = pd.read_csv(tmp_path / "mag_ghg_genes.tsv", sep="\t", index_col=0)
    assert g.loc["M1", "methanogen"] == 1 and g.loc["M1", "anaerobic_methanotroph"] == 0
    assert g.loc["M2", "methanogen"] == 0 and g.loc["M2", "anaerobic_methanotroph"] == 1
    assert g.loc["M3", "ammonia_oxidiser"] == 1 and g.loc["M3", "CuMMO_unresolved"] == 0
    assert g.loc["M4", "CuMMO_unresolved"] == 1


def test_mag_ghg_table_counts_amoa_ko_once_per_protein(tmp_path):
    # KOfam of 2026-11-30: AOB amoA is K28504 only (A1, 2 copies); a pmoA protein can pass both K10944 and
    # K28504 (P1: two proteins, one of them twice), and a protein is one copy whatever its number of KOs
    write(tmp_path / "A1.kofam.tsv", "g1\tK28504\ng2\tK28504\ng3\tK10535\n")
    write(tmp_path / "P1.kofam.tsv", "g1\tK10944\ng1\tK28504\ng2\tK10944\n")
    write(tmp_path / "coverm.tsv", "Genome\tS1 Relative Abundance (%)\nA1\t10\nP1\t5\n")
    write(tmp_path / "gtdb.tsv", "user_genome\tclassification\n"
          "A1\td__Bacteria;f__Nitrosomonadaceae;g__Nitrosomonas\nP1\td__Bacteria;f__Methylococcaceae;g__Methylococcus\n")
    run(BIN / "mag_ghg_table.py", "--kofam", "A1.kofam.tsv", "P1.kofam.tsv",
        "--kos", ROOT / "assets" / "ghg_kos.tsv", "--coverm", "coverm.tsv", "--gtdbtk", "gtdb.tsv",
        "--roles", ROOT / "assets" / "lineage_roles.tsv", "--out-prefix", "mag", cwd=tmp_path)
    g = pd.read_csv(tmp_path / "mag_ghg_genes.tsv", sep="\t", index_col=0)
    assert g["pmoA-amoA"].to_dict() == {"A1": 2, "P1": 2}
    assert g["ammonia_oxidiser"].to_dict() == {"A1": 1, "P1": 0}
    assert g["aerobic_methanotroph"].to_dict() == {"A1": 0, "P1": 1}
    pot = pd.read_csv(tmp_path / "mag_ghg_sample_potential.tsv", sep="\t", index_col=0)
    assert pot.loc["ammonia_oxidiser", "S1"] == 10 and pot.loc["pmoA-amoA", "S1"] == 15


def test_kofam_subset_skips_only_optional_kos_the_release_lacks(tmp_path):
    kos = pd.read_csv(ROOT / "assets" / "ghg_kos.tsv", sep="\t")
    assert len(kos) == 22 and kos.loc[kos.optional == "yes", "KO"].tolist() == ["K28504"]
    prof = tmp_path / "profiles"
    prof.mkdir()
    for ko in kos.KO:
        write(prof / f"{ko}.hmm", "HMM\n")
    new = "knum\tthreshold\n" + "".join(f"{k}\t1\n" for k in kos.KO)
    write(tmp_path / "new", new)
    write(tmp_path / "old", new.replace("K28504\t1\n", ""))

    def subset(ko_list, out):
        r = subprocess.run([str(BIN / "kofam_subset.sh"), str(ROOT / "assets" / "ghg_kos.tsv"), ko_list, str(prof), out],
                           cwd=tmp_path, capture_output=True, text=True)
        hal = tmp_path / out / "ghg.hal"
        return r, sorted(hal.read_text().split()) if hal.exists() else []

    everything = sorted(f"{k}.hmm" for k in kos.KO)
    r, hal = subset("new", "a")
    assert r.returncode == 0 and hal == everything and (tmp_path / "a" / "K28504.hmm").read_text() == "HMM\n"
    r, hal = subset("old", "b")                              # older release: skipped, and said so
    assert r.returncode == 0 and hal == [h for h in everything if h != "K28504.hmm"] and "K28504 is not in this" in r.stderr
    (prof / "K28504.hmm").unlink()                           # the release has it, the download does not
    r, _ = subset("new", "c")
    assert r.returncode != 0 and "Missing KOfam profile" in r.stderr and "K28504" in r.stderr
    (prof / "K00399.hmm").unlink()                           # a KO that is not optional never goes missing quietly
    r, _ = subset("old", "d")
    assert r.returncode != 0 and "K00399" in r.stderr


def test_mag_ghg_table_methanogen_needs_archaea(tmp_path):
    # mcrA in an unclassified or bacterial bin is a carrier but not a methanogen (decision 4)
    for m in ("A1", "B1", "U1"):
        write(tmp_path / f"{m}.kofam.tsv", "g1\tK00399\n")             # mcrA
    write(tmp_path / "coverm.tsv", "Genome\tS1 Relative Abundance (%)\nA1\t10\nB1\t5\nU1\t1\n")
    write(tmp_path / "gtdb.tsv", "user_genome\tclassification\n"
          "A1\td__Archaea;p__Halobacteriota;g__Methanosarcina\n"
          "B1\td__Bacteria;p__Firmicutes;g__X\n")                      # U1: no GTDB-Tk row
    run(BIN / "mag_ghg_table.py", "--kofam", "A1.kofam.tsv", "B1.kofam.tsv", "U1.kofam.tsv",
        "--kos", ROOT / "assets" / "ghg_kos.tsv", "--coverm", "coverm.tsv", "--gtdbtk", "gtdb.tsv",
        "--roles", ROOT / "assets" / "lineage_roles.tsv", "--out-prefix", "mag", cwd=tmp_path)
    g = pd.read_csv(tmp_path / "mag_ghg_genes.tsv", sep="\t", index_col=0)
    assert g["mcr_carrier"].to_dict() == {"A1": 1, "B1": 1, "U1": 1}
    assert g["methanogen"].to_dict() == {"A1": 1, "B1": 0, "U1": 0}
    pot = pd.read_csv(tmp_path / "mag_ghg_sample_potential.tsv", sep="\t", index_col=0)
    assert pot.loc["methanogen", "S1"] == 10 and pot.loc["mcr_carrier", "S1"] == 16


def test_mag_ghg_table_strips_extensions_and_merges_bac_ar_gtdbtk(tmp_path):
    # GTDB-Tk run separately for bacteria and archaea (two summaries), genome names with extensions,
    # and CoverM column names in several forms: every join must still hit (R19, R20)
    write(tmp_path / "M1.kofam.tsv", "g1\tK00399\n")                    # mcrA
    write(tmp_path / "N1.kofam.tsv", "g1\tK10944\n")                    # pmoA-amoA
    write(tmp_path / "coverm.tsv",
          "Genome\tS2.fq Relative Abundance (%)\tS3.fastq Relative Abundance (%)\t"
          "S1.clean.fastq.gz Relative Abundance (%)\n"                # sample order as reads arrived
          "unmapped\t50\t50\t50\nM1.fna\t10\t5\t30\nN1.fa.gz\t40\t45\t20\n")
    write(tmp_path / "gtdbtk.ar53.summary.tsv", "user_genome\tclassification\n"
          "M1.fa\td__Archaea;p__Halobacteriota;g__Methanosarcina\n")
    write(tmp_path / "gtdbtk.bac120.summary.tsv", "user_genome\tclassification\n"
          "N1.fasta.gz\td__Bacteria;f__Nitrosomonadaceae;g__Nitrosomonas\n")
    run(BIN / "mag_ghg_table.py", "--kofam", "M1.kofam.tsv", "N1.kofam.tsv",
        "--kos", ROOT / "assets" / "ghg_kos.tsv", "--coverm", "coverm.tsv",
        "--gtdbtk", "gtdbtk.bac120.summary.tsv", "gtdbtk.ar53.summary.tsv",
        "--roles", ROOT / "assets" / "lineage_roles.tsv", "--out-prefix", "mag", cwd=tmp_path)
    g = pd.read_csv(tmp_path / "mag_ghg_genes.tsv", sep="\t", index_col=0)
    assert g.loc["M1", "gtdb_classification"].startswith("d__Archaea") and g.loc["M1", "methanogen"] == 1
    assert g.loc["N1", "role"] == "ammonia_oxidiser_AOB" and g.loc["N1", "ammonia_oxidiser"] == 1
    ab = pd.read_csv(tmp_path / "mag_abundance.tsv", sep="\t", index_col=0)
    assert list(ab.columns) == ["gtdb_classification", "S1", "S2", "S3"]
    assert ab.loc["M1", ["S1", "S2", "S3"]].tolist() == [30, 10, 5]
    assert ab.loc["N1", ["S1", "S2", "S3"]].tolist() == [20, 40, 45]


def test_mag_roles_cover_methylocapsa_and_nitrosococcus(tmp_path):
    # pMMO/AMO lineages outside the original patterns: alphaproteobacterial Methylocapsa (its GTDB family
    # Beijerinckiaceae also holds non-methanotrophs) and gammaproteobacterial AOB Nitrosococcus
    for m in ("C1", "A1", "B1"):
        write(tmp_path / f"{m}.kofam.tsv", "g1\tK10944\n")           # pmoA-amoA
    write(tmp_path / "coverm.tsv", "Genome\tS1 Relative Abundance (%)\nC1\t1\nA1\t1\nB1\t1\n")
    write(tmp_path / "gtdb.tsv", "user_genome\tclassification\n"
          "C1\td__Bacteria;o__Rhizobiales;f__Beijerinckiaceae;g__Methylocapsa\n"
          "A1\td__Bacteria;o__Nitrosococcales;f__Nitrosococcaceae;g__Nitrosococcus\n"
          "B1\td__Bacteria;o__Rhizobiales;f__Beijerinckiaceae;g__Bradyrhizobium\n")
    run(BIN / "mag_ghg_table.py", "--kofam", "C1.kofam.tsv", "A1.kofam.tsv", "B1.kofam.tsv",
        "--kos", ROOT / "assets" / "ghg_kos.tsv", "--coverm", "coverm.tsv", "--gtdbtk", "gtdb.tsv",
        "--roles", ROOT / "assets" / "lineage_roles.tsv", "--out-prefix", "mag", cwd=tmp_path)
    g = pd.read_csv(tmp_path / "mag_ghg_genes.tsv", sep="\t", index_col=0, keep_default_na=False)
    assert g.loc["C1", "role"] == "aerobic_methanotroph"
    assert g.loc["A1", "role"] == "ammonia_oxidiser_AOB" and g.loc["A1", "ammonia_oxidiser"] == 1
    assert g.loc["B1", "role"] == "" and g.loc["B1", "CuMMO_unresolved"] == 1   # family alone is not enough


def test_score_mags_completeness_contamination_and_carriers(tmp_path):
    write(tmp_path / "m1.fa", ">x1\nACGT\n>x2\nACGT\n")
    write(tmp_path / "m2.fa", ">y1\nACGT\n")
    write(tmp_path / "sizes.tsv", "A\t1000\nB\t2000\nC\t500\n")
    # m1: two contigs on A, overlapping -> 900 of 1000 bp covered, nothing elsewhere
    # m2: 1000 bp on B (50%) + 100 bp on A -> contamination 100/1100
    write(tmp_path / "mags.paf",
          "x1\t600\t0\t600\t+\tA__c1\t1000\t0\t600\t600\t600\t60\n"
          "x2\t400\t0\t400\t+\tA__c1\t1000\t500\t900\t400\t400\t60\n"
          "y1\t1100\t0\t1000\t+\tB__c1\t2000\t0\t1000\t1000\t1000\t60\n"
          "y1\t1100\t1000\t1100\t+\tA__c1\t1000\t0\t100\t100\t100\t60\n")
    write(tmp_path / "expected.tsv", "genome\tgene\nA\tmcrA\nB\tnorB\nC\tnirK\n")
    write(tmp_path / "genes.tsv", "mag\tmcrA\tnorB\nm1\t1\t0\nm2\t0\t0\n")
    run(VAL / "score_mags.py", "--paf", "mags.paf", "--bins", "m1.fa", "m2.fa", "--ref-sizes", "sizes.tsv",
        "--expected", "expected.tsv", "--mag-genes", "genes.tsv", "--out", "s", cwd=tmp_path)
    m = pd.read_csv(tmp_path / "s_mags.tsv", sep="\t").set_index("mag")
    assert m.loc["m1", "genome"] == "A" and m.loc["m1", "completeness"] == 90 and m.loc["m1", "contamination"] == 0
    assert m.loc["m1", "passes"] and not m.loc["m2", "passes"]
    assert m.loc["m2", "genome"] == "B" and m.loc["m2", "completeness"] == 50
    assert m.loc["m2", "contamination"] == round(100 * 100 / 1100, 2)
    c = pd.read_csv(tmp_path / "s_carriers.tsv", sep="\t").set_index("genome")
    assert c.loc["A", "best_mag"] == "m1" and c.loc["A", "mag_passes"] and c.loc["A", "gene_called"] == 1
    assert c.loc["B", "best_mag"] == "m2" and not c.loc["B", "mag_passes"] and c.loc["B", "gene_called"] == 0
    assert pd.isna(c.loc["C", "best_mag"]) and not c.loc["C", "mag_passes"]      # no MAG for C


def test_score_mags_reads_gzipped_bins(tmp_path):
    # dereplicated MAGs are often .fa.gz: contig names must still be read
    import gzip
    with gzip.open(tmp_path / "m1.fa.gz", "wt") as fh:
        fh.write(">x1\nACGT\n>x2\nACGT\n")
    write(tmp_path / "sizes.tsv", "A\t1000\n")
    write(tmp_path / "mags.paf",
          "x1\t600\t0\t600\t+\tA__c1\t1000\t0\t600\t600\t600\t60\n"
          "x2\t400\t0\t400\t+\tA__c1\t1000\t500\t900\t400\t400\t60\n")
    write(tmp_path / "expected.tsv", "genome\tgene\nA\tmcrA\n")
    write(tmp_path / "genes.tsv", "mag\tmcrA\nm1\t1\n")
    run(VAL / "score_mags.py", "--paf", "mags.paf", "--bins", "m1.fa.gz", "--ref-sizes", "sizes.tsv",
        "--expected", "expected.tsv", "--mag-genes", "genes.tsv", "--out", "s", cwd=tmp_path)
    m = pd.read_csv(tmp_path / "s_mags.tsv", sep="\t").set_index("mag")
    assert m.loc["m1", "genome"] == "A" and m.loc["m1", "completeness"] == 90


def test_run_mag_validation_reads_published_reps():
    # DEREPLICATE_MAGS publishes its 'reps/*' output under ghg/mags/reps/; the validation script must look there
    nf = (ROOT / "main.nf").read_text()
    assert "path 'reps/*', emit: reps" in nf and "publishDir \"${params.outdir}/ghg/mags\"" in nf
    sh = (VAL / "run_mag_validation.sh").read_text()
    assert 'MAGS=("$RES"/ghg/mags/reps/*.fa*)' in sh
    assert 'gzip -cdf "${MAGS[@]}"' in sh                     # plain and gzipped bins mixed


def test_check_roles_accuracy(tmp_path):
    write(tmp_path / "exp.tsv", "genome\tgtdb_classification\texpected_role\texpected_flags\tbasis\n"
          "G1\tx\tanaerobic_methanotroph\tanaerobic_methanotroph\tANME\n"
          "G2\tx\t\tmethanogen\tmethanogen\n"
          "G3\tx\tammonia_oxidiser_AOB\tammonia_oxidiser\tAOB\n")
    write(tmp_path / "genes.tsv", "mag\trole\tmethanogen\tanaerobic_methanotroph\taerobic_methanotroph\t"
          "nitrite_dependent_methanotroph\tammonia_oxidiser\tCuMMO_unresolved\tmcrA\tpmoA-amoA\n"
          "G1\tanaerobic_methanotroph\t0\t1\t0\t0\t0\t0\t1\t0\n"
          "G2\t\t1\t0\t0\t0\t0\t0\t1\t0\n"
          "G3\t\t0\t0\t0\t0\t0\t1\t0\t1\n")
    p = subprocess.run([sys.executable, str(VAL / "check_roles.py"), "--mag-genes", "genes.tsv", "--expected",
                        "exp.tsv", "--out", "r.tsv"], cwd=tmp_path, check=True, capture_output=True, text=True)
    r = pd.read_csv(tmp_path / "r.tsv", sep="\t", keep_default_na=False).set_index("genome")
    assert list(r.role_ok) == [True, True, False]
    assert r.loc["G3", "wrong_flags"] == "ammonia_oxidiser,CuMMO_unresolved"
    assert "mcr_role_accuracy: 1.000 (2/2)" in p.stdout and "cummo_role_accuracy: 0.000 (0/1)" in p.stdout


def test_ghg_read_counts_counting_unit_and_aliases(tmp_path):
    # canonical nirK 360 aa, 50% rule -> a region must span >= 180 aa = 540 nt of the read.
    # r1: 600 nt nirK region (counted); r2: 450 nt region against a 150-aa fragment (passes
    # DIAMOND --subject-cover, not the counting unit); r3/r4: amoA_A and amoA_B, both reported as amoA.
    write(tmp_path / "S1.ghg_hits.tsv",
          "r1\tfull\t90\t200\t1\t600\t1\t200\t1e-50\t300\t360\n"
          "r2\tfrag\t95\t150\t1\t450\t1\t150\t1e-40\t250\t150\n"
          "r3\taoa\t90\t200\t1\t660\t1\t200\t1e-50\t300\t215\n"
          "r4\taob\t90\t250\t1\t810\t1\t250\t1e-60\t350\t270\n")
    write(tmp_path / "id2gene.map", "full\tnirK\nfrag\tnirK\naoa\tamoA_A\naob\tamoA_B\n")
    write(tmp_path / "len.tsv", "gene\taa_length\nnirK\t360\namoA_A\t215\namoA_B\t270\n")
    write(tmp_path / "alias.tsv", "from\tto\namoA_A\tamoA\namoA_B\tamoA\n")
    write(tmp_path / "stats.tsv", "sample\tnum_seqs\tsum_len\nS1\t4\t1000000000\n")
    run(BIN / "ghg_read_counts.py", "--hits", "S1.ghg_hits.tsv", "--id2gene", "id2gene.map",
        "--read-stats", "stats.tsv", "--gene-lengths", "len.tsv", "--aliases", "alias.tsv",
        "--per-read-out", "calls.tsv", "--out-prefix", "out", cwd=tmp_path)
    counts = pd.read_csv(tmp_path / "out_counts.tsv", sep="\t", index_col=0)["S1"].to_dict()
    assert counts == {"amoA": 2, "nirK": 1}
    calls = pd.read_csv(tmp_path / "calls.tsv", sep="\t").set_index("read_id")
    assert calls.loc["r2", "counted"] == 0 and calls.loc["r2", "gene"] == "nirK"
    assert calls.loc[["r1", "r3", "r4"], "counted"].tolist() == [1, 1, 1]


def test_ghg_read_counts_foldback_counts_once(tmp_path):
    # R37/R38. DIAMOND reports a minus-strand hit with qstart > qend. A fold-back read is one molecule read
    # there and back; ghg_foldback.py gives its palindromic stretch. Inside that stretch, per gene, count
    # max(+, -); everywhere else every copy counts.
    # fb: flagged, stretch 1..3400; mcrA on + (1..1650) and on - (3400..1780): one copy, the weaker uncounted.
    # tandem: two mcrA copies on + : two copies (not a candidate).
    # fb_tandem: flagged, stretch 1..7650; the fold-back of a read holding two copies (+ + then - -): two.
    # inv: nirK on + and mcrA on - : different genes, both counted.
    # invpair (R38): mcrA on + and mcrA on -, checked and NOT a fold-back (an inverted pair): two copies.
    # noseq: looks like fb but has no fold-back row (e.g. its return half was too noisy to align): two copies.
    hits = ("fb\tm1\t98\t550\t1\t1650\t1\t550\t1e-99\t1000\t550\n"
            "fb\tm1\t55\t540\t3400\t1780\t1\t540\t1e-40\t400\t550\n"
            "tandem\tm1\t95\t550\t1\t1650\t1\t550\t1e-99\t950\t550\n"
            "tandem\tm1\t95\t550\t3001\t4650\t1\t550\t1e-99\t940\t550\n"
            "fb_tandem\tm1\t95\t550\t1\t1650\t1\t550\t1e-99\t950\t550\n"
            "fb_tandem\tm1\t95\t550\t2001\t3650\t1\t550\t1e-99\t940\t550\n"
            "fb_tandem\tm1\t60\t550\t7650\t6001\t1\t550\t1e-50\t500\t550\n"
            "fb_tandem\tm1\t60\t550\t5650\t4001\t1\t550\t1e-50\t490\t550\n"
            "inv\tk1\t95\t360\t1\t1080\t1\t360\t1e-99\t700\t360\n"
            "inv\tm1\t95\t550\t3650\t2001\t1\t550\t1e-99\t950\t550\n"
            "invpair\tm1\t97\t550\t1\t1650\t1\t550\t1e-99\t990\t550\n"
            "invpair\tm1\t96\t550\t5650\t4001\t1\t550\t1e-99\t980\t550\n"
            "noseq\tm1\t98\t550\t1\t1650\t1\t550\t1e-99\t1000\t550\n"
            "noseq\tm1\t55\t540\t3400\t1780\t1\t540\t1e-40\t400\t550\n")
    write(tmp_path / "S1.ghg_hits.tsv", hits)
    write(tmp_path / "S1.foldback.tsv", "sample\tread_id\tread_len\tfoldback\tpal_start\tpal_end\n"
          "S1\tfb\t3400\t1\t1\t3400\nS1\tfb_tandem\t7650\t1\t1\t7650\nS1\tinv\t3650\t0\t\t\n"
          "S1\tinvpair\t5800\t0\t\t\n")
    write(tmp_path / "id2gene.map", "m1\tmcrA\nk1\tnirK\n")
    write(tmp_path / "len.tsv", "gene\taa_length\nmcrA\t550\nnirK\t360\n")
    write(tmp_path / "stats.tsv", "sample\tnum_seqs\tsum_len\nS1\t6\t1000000000\n")
    common = ["--hits", "S1.ghg_hits.tsv", "--id2gene", "id2gene.map", "--read-stats", "stats.tsv",
              "--gene-lengths", "len.tsv"]
    run(BIN / "ghg_read_counts.py", *common, "--foldback", "S1.foldback.tsv", "--per-read-out", "calls.tsv",
        "--out-prefix", "out", cwd=tmp_path)
    counts = pd.read_csv(tmp_path / "out_counts.tsv", sep="\t", index_col=0)["S1"].to_dict()
    assert counts == {"mcrA": 1 + 2 + 2 + 1 + 2 + 2, "nirK": 1}
    calls = pd.read_csv(tmp_path / "calls.tsv", sep="\t", keep_default_na=False)
    fb = calls[calls.read_id == "fb"].set_index("bitscore")
    assert fb.loc[1000, "counted"] == 1 and fb.loc[400, "counted"] == 0
    assert fb.loc[400, "note"] == "foldback" and fb.loc[1000, "note"] == ""
    assert calls[calls.read_id == "fb_tandem"].groupby("counted").size().to_dict() == {0: 2, 1: 2}
    assert (calls[calls.read_id.isin(["tandem", "inv", "invpair", "noseq"])].counted == 1).all()
    assert (calls.note == "foldback").sum() == 3
    # without fold-back evidence nothing is collapsed
    run(BIN / "ghg_read_counts.py", *common, "--out-prefix", "nofb", cwd=tmp_path)
    assert pd.read_csv(tmp_path / "nofb_counts.tsv", sep="\t", index_col=0)["S1"].to_dict() == {"mcrA": 13, "nirK": 1}


def _fold_tools():
    import importlib.util
    import shutil
    import pytest
    if importlib.util.find_spec("mappy") is None or not shutil.which("seqkit"):
        pytest.skip("mappy or seqkit not available")


def test_ghg_foldback_flags_palindromes_not_inverted_pairs(tmp_path):
    # R38. ghg_foldback.py on reads of known structure (every read given hits on both strands):
    # a fold-back (exact, return half 10% / 20% error, off-centre fold) is flagged and its palindromic
    # stretch covers the gene on both strands; an inverted pair (identical copies 2 kb apart, or 85%
    # identical copies 12 kb apart, as in Nitrospira nirK) and a plain read are not.
    import random
    _fold_tools()
    rng = random.Random(11)
    comp = str.maketrans("ACGT", "TGCA")
    rc = lambda s: s.translate(comp)[::-1]
    rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))

    def noisy(s, err):
        out = []
        for ch in s:
            r = rng.random()
            if r < err / 3:
                continue
            if r < 2 * err / 3:
                out += [rng.choice("ACGT"), ch]
                continue
            out.append(rng.choice("ACGT") if r < err else ch)
        return "".join(out)
    g = rnd(1800)
    x = rnd(1000) + g
    reads = {"fold": x + rc(x), "fold_err10": x + noisy(rc(x), 0.10), "fold_err20": x + noisy(rc(x), 0.20),
             "fold_offcentre": rnd(5000) + x[600:] + rc(x[600:]),
             "inv_2kb": rnd(500) + g + rnd(2000) + rc(g) + rnd(500),
             "inv_85pc_12kb": rnd(500) + g + rnd(12000) + rc(noisy(g, 0.15)) + rnd(500),
             "plain": rnd(6000)}
    write(tmp_path / "S1.fq", "".join(f"@{k}\n{v}\n+\n{'I' * len(v)}\n" for k, v in reads.items()))
    write(tmp_path / "S1.ghg_hits.tsv", "".join(f"{k}\tm1\t90\t500\t10\t1500\t1\t500\t1e-50\t500\t550\n"
                                                f"{k}\tm1\t80\t500\t{len(v) - 10}\t{len(v) - 1500}\t1\t500\t1e-40\t400\t550\n"
                                                for k, v in reads.items()))
    run(BIN / "ghg_foldback.py", "--hits", "S1.ghg_hits.tsv", "--reads", "S1.fq", "--sample", "S1",
        "--out", "S1.foldback.tsv", cwd=tmp_path)
    fb = pd.read_csv(tmp_path / "S1.foldback.tsv", sep="\t").set_index("read_id")
    assert list(fb.columns) == ["sample", "read_len", "foldback", "pal_start", "pal_end"]
    assert fb["foldback"].to_dict() == {"fold": 1, "fold_err10": 1, "fold_err20": 1, "fold_offcentre": 1,
                                        "inv_2kb": 0, "inv_85pc_12kb": 0, "plain": 0}
    for k in ["fold", "fold_err10", "fold_err20"]:      # stretch spans both gene copies (the whole read here)
        assert fb.loc[k, "pal_start"] <= 50 and fb.loc[k, "pal_end"] >= fb.loc[k, "read_len"] - 50
    assert 4950 <= fb.loc["fold_offcentre", "pal_start"] <= 5050      # the fold sits in the last 4.4 kb
    assert (fb["read_len"] == pd.Series({k: len(v) for k, v in reads.items()})).all()


def test_ghg_foldback_inverted_pair_spacer_limit(tmp_path):
    # R38 limit, pinned so that a minimap2/mappy change that moves it shows here. Two inverted copies of a
    # gene close together align to the read's reverse complement as one mirror image (the chain spans the
    # spacer), so a sequence-only check cannot tell them from a fold-back. Measured: < ~500 bp apart they
    # are flagged (and count once), >= 500 bp apart never. Identical 1.2-kb copies, 4% read errors.
    import random
    _fold_tools()
    rng = random.Random(23)
    comp = str.maketrans("ACGT", "TGCA")
    rc = lambda s: s.translate(comp)[::-1]
    rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))

    def noisy(s, err=0.04):
        out = []
        for ch in s:
            r = rng.random()
            if r < err / 3:
                continue
            if r < 2 * err / 3:
                out += [rng.choice("ACGT"), ch]
                continue
            out.append(rng.choice("ACGT") if r < err else ch)
        return "".join(out)
    reads = {}
    for i in range(3):
        for spacer in (150, 2000):
            g = rnd(1200)
            reads[f"inv_{spacer}_{i}"] = noisy(rnd(1500) + g + rnd(spacer) + rc(g) + rnd(1500))
    write(tmp_path / "S1.fq", "".join(f"@{k}\n{v}\n+\n{'I' * len(v)}\n" for k, v in reads.items()))
    write(tmp_path / "S1.ghg_hits.tsv", "".join(f"{k}\tm1\t90\t400\t1500\t2700\t1\t400\t1e-50\t500\t400\n"
                                                f"{k}\tm1\t90\t400\t{len(v) - 1500}\t{len(v) - 2700}\t1\t400"
                                                f"\t1e-50\t500\t400\n" for k, v in reads.items()))
    run(BIN / "ghg_foldback.py", "--hits", "S1.ghg_hits.tsv", "--reads", "S1.fq", "--sample", "S1",
        "--out", "S1.foldback.tsv", cwd=tmp_path)
    fb = pd.read_csv(tmp_path / "S1.foldback.tsv", sep="\t").set_index("read_id")["foldback"].to_dict()
    assert fb == {k: int(k.startswith("inv_150_")) for k in reads}



def test_annotate_mock_refs_keeps_significant_target_kos(tmp_path):
    # KofamScan detail-tsv: only '*' rows count; non-target KOs are ignored; the higher-scoring
    # significant target KO wins (p3: nirK 300 over nirS 250); p4 is below threshold.
    write(tmp_path / "k.tsv",
          "#\tgene name\tKO\tthrshld\tscore\tE-value\tKO definition\n"
          "*\tG|1\tK04561\t400.0\t812.3\t1e-240\tnorB\n"
          "*\tG|2\tK02305\t100.0\t300.0\t1e-90\tnorC\n"
          "*\tG|3\tK15864\t200.0\t250.0\t1e-70\tnirS\n"
          "*\tG|3\tK00368\t200.0\t300.0\t1e-80\tnirK\n"
          "\tG|5\tK10944\t351.4\t334.1\t1e-99\tpmoA\n"
          "*\tG|5\tK28504\t273.2\t500.0\t1e-150\tamoA\n"
          "\tG|4\tK00376\t500.0\t120.0\t1e-30\tnosZ\n")
    write(tmp_path / "c.tsv", "protein\tgenome\tcontig\tstart\tend\tstrand\taa_len\n"
          "G|1\tG\tG__c1\t100\t2346\t+\t748\nG|2\tG\tG__c1\t2400\t2800\t+\t133\n"
          "G|3\tG\tG__c1\t5000\t6080\t-\t360\nG|4\tG\tG__c1\t9000\t10800\t+\t600\n"
          "G|5\tG\tG__c1\t12000\t12824\t+\t274\n")
    run(VAL / "annotate_mock_refs.py", "genes", "--coords", "c.tsv", "--kofam", "k.tsv", "--out", "g.tsv",
        cwd=tmp_path)
    g = pd.read_csv(tmp_path / "g.tsv", sep="\t").set_index("protein")
    assert g.gene.to_dict() == {"G|1": "norB", "G|3": "nirK", "G|5": "amoA"}
    assert g.loc["G|1", ["contig", "start", "end"]].tolist() == ["G__c1", 100, 2346]
    # another gene set (R54): its own KOs and names, two KOs may share a name; the seven genes are then no targets
    write(tmp_path / "ko.tsv", "ko\tgene\nK02305\tcytC\nK00376\tcytC\nK15864\tcd1\n")
    run(VAL / "annotate_mock_refs.py", "genes", "--coords", "c.tsv", "--kofam", "k.tsv", "--ko-gene", "ko.tsv", "--out", "g2.tsv", cwd=tmp_path)
    assert pd.read_csv(tmp_path / "g2.tsv", sep="\t").set_index("protein").gene.to_dict() == {"G|2": "cytC", "G|3": "cd1"}


def test_mock_report_split_score_summary(tmp_path):
    # Pseudomonas_x (3 kb, nirS at 1001-2700): r1 called (TP), r2 missed (FN), r3 fold-back counted once (TP)
    #   -> 3 reads x 3 kb = 3x coverage: above the LOD, scored for recall
    # Deinococcus_radiodurans (1 kb): r4 carries a counted nirK call and no nirK copy (FP)
    # Low_cov (100 kb, nirS): r5 called (TP for precision; 0.03x, below LOD, not in recall)
    # r6 aligns to nothing: its nirK call is reported, not scored
    write(tmp_path / "refs.fa", ">Pseudomonas_x__c1\n" + "A" * 3000 + "\n>Deinococcus_radiodurans__c1\n"
          + "C" * 1000 + "\n>Low_cov__c1\n" + "G" * 100000 + "\n")
    paf = [("r1", "Pseudomonas_x__c1", 3000, 0, 3000), ("r2", "Pseudomonas_x__c1", 3000, 0, 3000),
           ("r3", "Pseudomonas_x__c1", 3000, 0, 3000), ("r4", "Deinococcus_radiodurans__c1", 1000, 0, 1000),
           ("r5", "Low_cov__c1", 100000, 0, 3000)]
    write(tmp_path / "r.paf", "".join(f"{q}\t3000\t0\t3000\t+\t{t}\t{tl}\t{s}\t{e}\t2950\t3000\t60\ttp:A:P\n"
                                      for q, t, tl, s, e in paf))
    write(tmp_path / "truth.tsv", "sample\tread_id\tgene\tcontig\tgene_start\tgene_end\tcovered_frac\n"
          + "".join(f"M\t{r}\tnirS\tPseudomonas_x__c1\t1001\t2700\t1.000\n" for r in ("r1", "r2", "r3"))
          + "M\tr5\tnirS\tLow_cov__c1\t5001\t6700\t1.000\n")
    head = "sample\tread_id\tqstart\tqend\tgene\tsseqid\tpident\tbitscore\tcounted\tnote\n"
    write(tmp_path / "calls.tsv", head
          + "M\tr1\t1001\t2700\tnirS\tS1\t95\t900\t1\t\n"
          + "M\tr3\t1001\t2700\tnirS\tS1\t95\t900\t1\t\nM\tr3\t3301\t5000\tnirS\tS1\t60\t400\t0\tfoldback\n"
          + "M\tr4\t1\t1000\tnirK\tK9\t50\t300\t1\t\nM\tr5\t1\t1700\tnirS\tS1\t95\t900\t1\t\n"
          + "M\tr6\t1\t1000\tnirK\tK9\t50\t300\t1\t\n")
    write(tmp_path / "sus.txt", "K9\n")
    run(VAL / "mock_report.py", "split", "--paf", "r.paf", "--refs", "refs.fa", "--truth", "truth.tsv",
        "--calls", "calls.tsv", "--outdir", "sc", cwd=tmp_path)
    crit = ROOT / "validation" / "acceptance_criteria.yaml"
    run(VAL / "score_read_level.py", "--calls", "sc/calls_mapped.tsv", "--truth", "sc/truth_all.tsv",
        "--criteria", crit, "--n-boot", "10", "--out", "sc/score_precision.tsv", cwd=tmp_path)
    run(VAL / "score_read_level.py", "--calls", "sc/calls_lod.tsv", "--truth", "sc/truth_lod.tsv",
        "--criteria", crit, "--n-boot", "10", "--out", "sc/score_recall.tsv", cwd=tmp_path)
    run(VAL / "mock_report.py", "summary", "--outdir", "sc", "--criteria", crit, "--suspects", "sus.txt", cwd=tmp_path)
    g = pd.read_csv(tmp_path / "sc" / "genomes.tsv", sep="\t").set_index("genome")
    assert g.above_lod.to_dict() == {"Deinococcus_radiodurans": False, "Low_cov": False, "Pseudomonas_x": True}
    s = pd.read_csv(tmp_path / "sc" / "summary.tsv", sep="\t").set_index("gene")
    assert s.loc["nirS", ["tp", "fp", "tp_lod", "fn_lod"]].tolist() == [3, 0, 2, 1]
    assert s.loc["nirS", "verdict"] == "fail"                         # recall 2/3 < 0.90
    assert s.loc["nirK", "verdict"] == "no_true_copies: precision only (1 false calls)"
    md = (tmp_path / "sc" / "summary.md").read_text()
    assert "1 regions left uncounted as fold-back; 0 of the reads lost a true copy" in md
    assert "1 counted nirK calls on its reads, 0 true nirK copies" in md and "1 of these calls hit" in md
    assert "align to no reference (not scored): nirK 1" in md and "R10-class" in md
    # another gene set (R54): the report holds the genes of the criteria file it is given; below --min-copies there is no verdict
    write(tmp_path / "own.yaml", "read_level:\n  nirS: {precision_min: 0.9, recall_min: 0.6}\n  soxB: {precision_min: 0.9, recall_min: 0.8}\n"
          "abundance: {median_abs_log2_error_max: 0.32, loglog_slope_range: [0.9, 1.1], spearman_min: 0.95}\n")
    for part, calls, truth in (("precision", "mapped", "all"), ("recall", "lod", "lod")):
        run(VAL / "score_read_level.py", "--calls", f"sc/calls_{calls}.tsv", "--truth", f"sc/truth_{truth}.tsv", "--criteria", "own.yaml",
            "--n-boot", "10", "--out", f"sc/score_{part}.tsv", cwd=tmp_path)
    for least, want in ((3, "pass"), (4, "too few: 3 true copies")):
        run(VAL / "mock_report.py", "summary", "--outdir", "sc", "--criteria", "own.yaml", "--min-copies", str(least), cwd=tmp_path)
        assert pd.read_csv(tmp_path / "sc" / "summary.tsv", sep="\t").set_index("gene").verdict.to_dict() == {"nirS": want, "soxB": "no_data"}


def test_list_unsupported_nirk(tmp_path):
    # e1 listed (nirK, 200 aa, no SwissProt hit); e2 has a hit; e3 too short; e4 not nirK;
    # e5 relabelled to non_target; e6 relabelled to nirK and unsupported -> listed
    write(tmp_path / "t.faa", "".join(f">{i}\n{'M' * n}\n" for i, n in
                                       (("e1", 200), ("e2", 300), ("e3", 120), ("e4", 400), ("e5", 250), ("e6", 210))))
    write(tmp_path / "vs.tsv", "e2\tsprot|P1\t60\n")
    write(tmp_path / "id2gene.map", "e1\tnirK\ne2\tnirK\ne3\tnirK\ne4\tnirS\ne5\tnirK\n")
    write(tmp_path / "relabel.tsv", "# curation\ne5\tnon_target\tx\ne6\tnirK\ty\n")
    run(VAL / "list_unsupported_nirk.py", "--targets-faa", "t.faa", "--vs-sprot", "vs.tsv", "--id2gene", "id2gene.map",
        "--relabel", "relabel.tsv", "--out", "o.txt", cwd=tmp_path)
    assert (tmp_path / "o.txt").read_text().split() == ["e1", "e6"]


def test_ghg_read_counts_relabel(tmp_path):
    # r1 best hit 'nirN_as_nirS' (curated -> non_target): region discarded, not nirS
    # r2 best hit 'oversize' (curated -> drop): ignored, so the weaker 'nirS_ok' hit wins
    # r3 best hit 'hidden_norB' is unlabelled in id2gene (decoy) but curated -> norB
    write(tmp_path / "S1.ghg_hits.tsv",
          "r1\tnirN_as_nirS\t98\t480\t1\t1500\t1\t480\t1e-90\t900\t493\n"
          "r2\toversize\t60\t600\t1\t1800\t1\t600\t1e-90\t800\t1064\n"
          "r2\tnirS_ok\t70\t560\t1\t1700\t1\t560\t1e-80\t700\t568\n"
          "r3\thidden_norB\t96\t700\t1\t2200\t1\t700\t1e-99\t1100\t756\n")
    write(tmp_path / "id2gene.map", "nirN_as_nirS\tnirS\noversize\tnosZ\nnirS_ok\tnirS\n")
    write(tmp_path / "relabel.tsv", "id\taction\treason\nnirN_as_nirS\tnon_target\tNirN\n"
                                    "oversize\tdrop\t1064 aa\nhidden_norB\tnorB\town qNOR\n")
    write(tmp_path / "stats.tsv", "sample\tnum_seqs\tsum_len\nS1\t3\t1000000000\n")
    run(BIN / "ghg_read_counts.py", "--hits", "S1.ghg_hits.tsv", "--id2gene", "id2gene.map",
        "--read-stats", "stats.tsv", "--relabel", "relabel.tsv", "--per-read-out", "calls.tsv",
        "--out-prefix", "out", cwd=tmp_path)
    counts = pd.read_csv(tmp_path / "out_counts.tsv", sep="\t", index_col=0)["S1"].to_dict()
    assert counts == {"nirS": 1, "norB": 1}
    calls = pd.read_csv(tmp_path / "calls.tsv", sep="\t").set_index("read_id")
    assert calls.loc["r1", "gene"] == "non_target" and calls.loc["r2", "sseqid"] == "nirS_ok"


def test_ghg_read_counts_fused_entry_needs_its_gene(tmp_path):
    # 'fused' = 398 aa of other domains + a nirK of 261 aa; min_aa = 398 + 180 = 578
    # r1 aligns all 659 aa, on the - strand                    -> nirK
    # r2 aligns 400 aa: could be the other domains only        -> hit removed, no region left
    # r3 same, and a weaker hit to a normal nirK entry remains -> nirK from that entry
    # r4 aligns exactly 578 aa / r5 577 aa                     -> counted / removed
    write(tmp_path / "S1.ghg_hits.tsv",
          "r1\tfused\t95\t659\t2977\t1001\t1\t0\t1e-99\t1200\t659\n"
          "r2\tfused\t95\t400\t1\t1200\t1\t0\t1e-99\t700\t659\n"
          "r3\tfused\t95\t400\t1\t1200\t1\t0\t1e-99\t700\t659\n"
          "r3\tplain\t80\t360\t100\t1179\t1\t0\t1e-80\t500\t360\n"
          "r4\tfused\t95\t578\t1\t1734\t1\t0\t1e-99\t1000\t659\n"
          "r5\tfused\t95\t577\t1\t1731\t1\t0\t1e-99\t1000\t659\n")
    # r6, r7: as r4, r5 on 'hidden', the same fused gene without a label in the DB: "nirK;min_aa:578" does both
    with open(tmp_path / "S1.ghg_hits.tsv", "a") as fh:
        fh.write("r6\thidden\t95\t578\t1\t1734\t1\t0\t1e-99\t1000\t659\n"
                 "r7\thidden\t95\t577\t1\t1731\t1\t0\t1e-99\t1000\t659\n")
    write(tmp_path / "id2gene.map", "fused\tnirK\nplain\tnirK\n")
    write(tmp_path / "len.tsv", "gene\taa_length\nnirK\t360\n")
    write(tmp_path / "relabel.tsv", "# curation\nid\taction\treason\nfused\tmin_aa:578\tnirK: B oversize\n"
                                    "hidden\tnirK;min_aa:578\tnon_target: F unlabelled_target\n")
    write(tmp_path / "stats.tsv", "sample\tnum_seqs\tsum_len\nS1\t7\t1000000000\n")
    run(BIN / "ghg_read_counts.py", "--hits", "S1.ghg_hits.tsv", "--id2gene", "id2gene.map",
        "--read-stats", "stats.tsv", "--relabel", "relabel.tsv", "--gene-lengths", "len.tsv",
        "--per-read-out", "calls.tsv", "--out-prefix", "out", cwd=tmp_path)
    calls = pd.read_csv(tmp_path / "calls.tsv", sep="\t")
    assert dict(zip(calls.read_id, calls.sseqid)) == {"r1": "fused", "r3": "plain", "r4": "fused", "r6": "hidden"}
    assert calls.gene.eq("nirK").all() and calls.counted.eq(1).all()
    assert pd.read_csv(tmp_path / "out_counts.tsv", sep="\t", index_col=0).loc["nirK", "S1"] == 4


def test_diamond_strand_convention_and_foldback(tmp_path):
    # R37 rests on DIAMOND reporting a minus-strand hit with qstart > qend. Check that with the
    # pipeline's own DIAMOND flags, then run ghg_foldback.py and count, against a DB holding the gene
    # and a 15%-divergent copy: a fold-back read (gene, then its reverse complement) counts once, and an
    # inverted pair (gene, 2 kb, reverse complement of the divergent copy) counts twice (R38).
    import random
    import shutil
    import pytest
    if not shutil.which("diamond"):
        pytest.skip("diamond not on PATH")
    _fold_tools()
    rng = random.Random(7)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    codon = dict(zip(aa, ["GCT", "TGT", "GAT", "GAA", "TTT", "GGT", "CAT", "ATT", "AAA", "CTG",
                          "ATG", "AAT", "CCG", "CAG", "CGT", "AGC", "ACC", "GTG", "TGG", "TAT"]))
    comp = str.maketrans("ACGT", "TGCA")
    rc = lambda s: s.translate(comp)[::-1]
    prot = "M" + "".join(rng.choice(aa) for _ in range(399))
    other = "".join(c if i == 0 or rng.random() > 0.15 else rng.choice(aa) for i, c in enumerate(prot))
    gene = "".join(codon[c] for c in prot) + "TAA"
    flank = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    left, right = flank(600), flank(600)
    fwd = left + gene + right
    # the return half of a real fold-back carries its own sequencing errors: 8% of codons changed, and the
    # DB holds a close homolog (C) of that error-laden copy, so A best-hits the forward half and C the
    # return half on every machine
    prot_err = "".join(c if i == 0 or rng.random() > 0.08 else rng.choice(aa) for i, c in enumerate(prot))
    fwd_err = left + "".join(codon[c] for c in prot_err) + "TAA" + right
    write(tmp_path / "db.faa", f">A\n{prot}\n>B\n{other}\n>C\n{prot_err}\n")
    gene_b = "".join(codon[c] for c in other) + "TAA"
    invpair = flank(600) + gene + flank(2000) + rc(gene_b) + flank(600)
    write(tmp_path / "reads.fa", f">plus\n{fwd}\n>minus\n{rc(fwd)}\n>fold\n{fwd + rc(fwd_err)}\n"
                                 f">invpair\n{invpair}\n")
    subprocess.run(["diamond", "makedb", "--in", "db.faa", "-d", "db", "--quiet"], cwd=tmp_path, check=True)
    hits = _read_search(tmp_path, "reads.fa", "db", "S1")
    assert (hits[hits[0] == "plus"][4] < hits[hits[0] == "plus"][5]).all() and (hits[0] == "plus").any()
    assert (hits[hits[0] == "minus"][4] > hits[hits[0] == "minus"][5]).all() and (hits[0] == "minus").any()
    write(tmp_path / "id2gene.map", "A\tmcrA\nB\tmcrA\nC\tmcrA\n")
    write(tmp_path / "len.tsv", "gene\taa_length\nmcrA\t400\n")
    write(tmp_path / "stats.tsv", "sample\tnum_seqs\tsum_len\nS1\t4\t1000000000\n")
    run(BIN / "ghg_foldback.py", "--hits", "S1.ghg_hits.tsv", "--reads", "reads.fa", "--sample", "S1",
        "--out", "S1.foldback.tsv", cwd=tmp_path)
    fb = pd.read_csv(tmp_path / "S1.foldback.tsv", sep="\t").set_index("read_id")["foldback"].to_dict()
    assert fb == {"fold": 1, "invpair": 0}          # the only reads with hits on both strands
    run(BIN / "ghg_read_counts.py", "--hits", "S1.ghg_hits.tsv", "--id2gene", "id2gene.map", "--read-stats",
        "stats.tsv", "--gene-lengths", "len.tsv", "--foldback", "S1.foldback.tsv", "--per-read-out", "calls.tsv",
        "--out-prefix", "out", cwd=tmp_path)
    calls = pd.read_csv(tmp_path / "calls.tsv", sep="\t", keep_default_na=False)
    assert calls.groupby("read_id").counted.sum().to_dict() == {"fold": 1, "invpair": 2, "minus": 1, "plus": 1}


def _read_search(folder, reads, db, sample, **params):
    """Run the script of main.nf's DIAMOND_READS itself, as Nextflow would write it, with the default search settings."""
    script = (ROOT / "main.nf").read_text().split("process DIAMOND_READS {")[1].split('"""')[1]
    config = (ROOT / "nextflow.config").read_text()
    values = {"reads": reads, "db": db, "sample": sample, "task.cpus": 2, "params.ghg_diamond_block": 0.4, "params.ghg_diamond_chunks": 1, **params}
    for name in ("ghg_evalue", "ghg_min_id", "ghg_min_scov"):
        values[f"params.{name}"] = re.search(rf"\b{name}\s*=\s*(\S+)", config).group(1)
    script = re.sub(r"(?<!\\)\$\{([\w.]+)\}", lambda m: str(values[m.group(1)]), script).replace("\\\\", "\\").replace("\\$", "$")
    subprocess.run(["bash", "-ue", "-c", script], cwd=folder, check=True, capture_output=True)
    assert not (folder / "strand.tsv").exists()
    return pd.read_csv(folder / f"{sample}.ghg_hits.tsv", sep="\t", header=None)


def test_two_similar_copies_on_one_read_both_count(tmp_path):
    # one DB entry; the read "pair" holds its gene twice, 1 kb apart, the second copy with 5% of its amino acids changed.
    # By default DIAMOND reports one alignment per entry and read, so one copy would be lost (validation/max_hsps).
    # "inverted" holds the same two in opposite orientation, 2 kb apart: one search of both strands finds one of them (validation/strands).
    import random
    import shutil
    if not shutil.which("diamond"):
        pytest.skip("diamond not on PATH")
    rng = random.Random(11)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    codon = dict(zip(aa, "GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCG CAG CGT AGC ACC GTG TGG TAT".split()))
    prot = "M" + "".join(rng.choice(aa) for _ in range(399))
    near = "".join(rng.choice(aa) if i % 20 == 10 else c for i, c in enumerate(prot))
    one, two = ("".join(codon[c] for c in p) + "TAA" for p in (prot, near))
    flank = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    write(tmp_path / "db.faa", f">A\n{prot}\n")
    write(tmp_path / "reads.fa", f">single\n{flank(600) + one + flank(600)}\n>pair\n{flank(600) + one + flank(1000) + two + flank(600)}\n"
                                 f">inverted\n{flank(600) + one + flank(2000) + two[::-1].translate(str.maketrans('ACGT', 'TGCA')) + flank(600)}\n")
    subprocess.run(["diamond", "makedb", "--in", "db.faa", "-d", "db", "--quiet"], cwd=tmp_path, check=True)
    _read_search(tmp_path, "reads.fa", "db", "S1")
    write(tmp_path / "id2gene.map", "A\tnosZ\n")
    write(tmp_path / "len.tsv", "gene\taa_length\nnosZ\t400\n")
    write(tmp_path / "stats.tsv", "sample\tnum_seqs\tsum_len\nS1\t2\t1000000000\n")
    run(BIN / "ghg_read_counts.py", "--hits", "S1.ghg_hits.tsv", "--id2gene", "id2gene.map", "--read-stats", "stats.tsv", "--gene-lengths",
        "len.tsv", "--per-read-out", "calls.tsv", "--out-prefix", "out", cwd=tmp_path)
    calls = pd.read_csv(tmp_path / "calls.tsv", sep="\t", keep_default_na=False)
    assert calls.groupby("read_id").counted.sum().to_dict() == {"inverted": 2, "pair": 2, "single": 1}


def _turning_reads():
    """Error-free reads and the bases that each reads twice, by the definition of validation/foldback_survey."""
    import random
    rng = random.Random(21)
    dna = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
    a, b, c, d, e = dna(2000), dna(1500), dna(900), dna(300), dna(700)
    unit = "ACGTTGCAACGT"
    return {"full": (a + rc(a), 2000),                       # there and back
            "part": (dna(2500) + b + rc(b), 1500),           # turns back 1,500 bp before its end
            "plain": (dna(4000), 0),
            "pair": (dna(500) + c + dna(2000) + rc(c) + dna(500), 0),     # inverted pair: two places of the genome
            "internal": (dna(1500) + e + rc(e) + dna(1500), 0),           # a palindrome of the genome, not a turn
            "short": (dna(3000) + d + rc(d), 0),             # 600 bp: cannot hold a second count of any gene
            "repeat": ((unit + rc(unit)) * 150, 0)}          # tandem repeat, its own mirror anywhere


def test_returned_share_counts_the_bases_read_twice(tmp_path):
    _fold_tools()
    reads = _turning_reads()
    write(tmp_path / "S1.ghg_hits.tsv", "")
    names = list(reads)
    for order, out in ((names, "a"), (names[::-1], "b")):
        write(tmp_path / f"{out}.fq", "".join(f"@{n} x=1\n{reads[n][0]}\n+\n{'I' * len(reads[n][0])}\n" for n in order))
        for k in (20000, 3, 0):
            run(BIN / "ghg_foldback.py", "--hits", "S1.ghg_hits.tsv", "--reads", f"{out}.fq", "--sample", "S1", "--out", "f.tsv",
                "--share-out", f"{out}{k}.tsv", "--share-reads", str(k), cwd=tmp_path)
    got = pd.read_csv(tmp_path / "a20000.tsv", sep="\t").iloc[0]
    total = sum(len(s) for s, _ in reads.values())
    assert (got["sample"], got.reads_tested, got.bases_tested, got.foldback_reads, got.returned_bases) == ("S1", 7, total, 2, 3500)
    assert abs(got.returned_share - 3500 / total) < 1e-9
    three = (tmp_path / "a3.tsv").read_text()                # the same three reads, whatever their order in the file
    assert three == (tmp_path / "b3.tsv").read_text() and three.split("\n")[1].split("\t")[1] == "3"
    assert (tmp_path / "a0.tsv").read_text().split("\n")[1].split("\t") == ["S1", "0", "0", "0", "0", "0.0"]


def test_returned_share_uses_the_definition_of_the_survey():
    _fold_tools()
    import mappy
    sys.path[:0] = [str(BIN), str(VAL.parent / "foldback_survey")]
    import ghg_foldback as gf
    import survey_foldback as sf
    assert [getattr(gf, x) == getattr(sf, x) for x in ("MIN_STRETCH", "MIN_SHARE", "END_GAP", "MIN_DISTINCT")] == [True] * 4

    def factory(ref):
        return mappy.Aligner(seq=ref, preset="map-ont", extra_flags=gf.FOR_ONLY)
    seen = {}
    for name, (seq, want) in _turning_reads().items():
        c = sf.classify(seq, factory)
        survey = (c[2] - c[1] + 1) // 2 if c and c[0] == "foldback" else 0
        assert gf.returned_bases(seq, factory) == survey == want, name
        seen[name] = c and c[0]
    assert seen == {"full": "foldback", "part": "foldback", "plain": None, "pair": None, "internal": "internal",
                    "short": "short", "repeat": "repeat"}


def test_ghg_read_counts_leave_returned_bases_out_of_per_gb(tmp_path):
    # S1: 4 copies in 2 Gb of which 20% was read twice -> 4 / 1.6 = 2.5 per Gb. S2: 3 copies in 1 Gb, nothing twice -> 3
    hit = "{}\tm\t95\t500\t1\t1500\t1\t500\t1e-99\t900\t550\n"
    write(tmp_path / "S1.ghg_hits.tsv", "".join(hit.format(f"r{i}") for i in range(4)))
    write(tmp_path / "S2.ghg_hits.tsv", "".join(hit.format(f"r{i}") for i in range(3)))
    write(tmp_path / "id2gene.map", "m\tmcrA\np\tpmoA\n")
    write(tmp_path / "stats.tsv", "sample\tnum_seqs\tsum_len\nS1\t10\t2000000000\nS2\t10\t1000000000\n")
    head = "sample\treads_tested\tbases_tested\tfoldback_reads\treturned_bases\treturned_share\n"
    write(tmp_path / "S1.returned_share.tsv", head + "S1\t10\t1000\t4\t200\t0.2\n")
    write(tmp_path / "S2.returned_share.tsv", head + "S2\t10\t1000\t0\t0\t0.0\n")
    args = ["--hits", "S1.ghg_hits.tsv", "S2.ghg_hits.tsv", "--id2gene", "id2gene.map", "--read-stats", "stats.tsv"]
    run(BIN / "ghg_read_counts.py", *args, "--returned-share", "S1.returned_share.tsv", "S2.returned_share.tsv", "--out-prefix", "new",
        cwd=tmp_path)
    run(BIN / "ghg_read_counts.py", *args, "--out-prefix", "old", cwd=tmp_path)            # without shares: all bases
    per_gb = {k: pd.read_csv(tmp_path / f"{k}_per_Gb.tsv", sep="\t", index_col=0).loc["mcrA"].to_dict() for k in ("new", "old")}
    assert per_gb == {"new": {"S1": 2.5, "S2": 3.0}, "old": {"S1": 2.0, "S2": 3.0}}
    s = pd.read_csv(tmp_path / "new_summary.tsv", sep="\t", index_col=0)
    assert s.clean_Gb.tolist() == [2.0, 1.0] and s.returned_share.tolist() == [0.2, 0.0] and s.unique_Gb.tolist() == [1.6, 1.0]
    idx = pd.read_csv(tmp_path / "new_indices.tsv", sep="\t", index_col=0)
    assert idx.loc["S1", "CH4_balance_index"] == round(math.log2(3.0 / 0.5), 4)            # the indices use the same values
    r = subprocess.run([sys.executable, BIN / "ghg_read_counts.py", *args, "--returned-share", "S1.returned_share.tsv"], cwd=tmp_path,
                       capture_output=True, text=True)
    assert r.returncode == 1 and "no returned share for sample(s): S2" in r.stderr


def test_audit_ghg_db_flags_known_label_errors(tmp_path):
    import random
    import shutil
    import pytest
    if not shutil.which("diamond"):
        pytest.skip("diamond not on PATH")
    rng = random.Random(3)
    aa = "ACDEFGHIKLMNPQRSTVWY"

    def prot(n):
        return "M" + "".join(rng.choice(aa) for _ in range(n - 1))

    def mutate(p, f):
        p = list(p)
        for i in rng.sample(range(1, len(p)), int(f * len(p))):
            p[i] = rng.choice(aa)
        return "".join(p)

    nirs, nirf, amo, norb = prot(560), prot(390), prot(270), prot(470)
    write(tmp_path / "sprot.faa", f">sprot|NIRS\n{nirs}\n>sprot|NIRF\n{nirf}\n>sprot|AMOA\n{amo}\n"
          f">sprot|NORB\n{norb}\n")
    write(tmp_path / "sprot.tsv", "sprot|NIRS\ttarget\tnirS\nsprot|NIRF\tdecoy\tNirF\n"
          "sprot|AMOA\ttarget\tamoA_bact\nsprot|NORB\ttarget\tnorB\n")
    # e1: a real nirS (kept); e2: NirF labelled nirS (-> non_target); e3: 1100-aa 'nosZ' (-> drop);
    # e4: NCycDB amoA_B whose SwissProt match is labelled amoA_bact by another tool (kept);
    # e5: MCycDB 'amoA' whose neighbours are all NCycDB amoA_B, the same gene under --aliases (kept);
    # e6: SwissProt-supported norB whose DB neighbours are all unlabelled (kept: curated evidence wins);
    # d0-d5: those neighbours, real norB without a label, as MCycDB's "amoA homolog" entries (-> norB);
    # u1: unlabelled real nirS (-> nirS); u2: unlabelled NirF (stays a decoy);
    # f1: nirS (560 aa) behind 500 aa of another domain (kept, but a hit must align >= 500 + 280 aa);
    # f2: the same with NirF instead of nirS (-> non_target: length does not hide a decoy);
    # f3-f9: as f1 but the nirS part is far below MIN_ID (as NirN is) -> drop, although all are labelled nirS and
    # are each other's nearest neighbours: a shared label does not prove a fused entry
    amob = "".join(f">b{i}\n{mutate(amo, 0.1)}\n" for i in range(6))
    amob += f">e6\n{mutate(norb, 0.02)}\n" + "".join(f">d{i}\n{mutate(norb, 0.08)}\n" for i in range(6))
    amob += f">u1\n{mutate(nirs, 0.3)}\n>u2\n{mutate(nirf, 0.05)}\n"
    amob += f">f1\n{prot(500)}{nirs}\n>f2\n{prot(500)}{nirf}\n"
    weak = mutate(nirs, 0.68)
    amob += "".join(f">f{i}\n{prot(500)}{mutate(weak, 0.05)}\n" for i in range(3, 10))
    write(tmp_path / "db.faa", f">e1\n{mutate(nirs, 0.05)}\n>e2\n{mutate(nirf, 0.05)}\n>e3\n{prot(1100)}\n"
          f">e4\n{mutate(amo, 0.1)}\n>e5\n{mutate(amo, 0.1)}\n{amob}")
    write(tmp_path / "id2gene.map", "e1\tnirS\ne2\tnirS\ne3\tnosZ\ne4\tamoA_B\ne5\tamoA\ne6\tnorB\n"
          + "".join(f"f{i}\tnirS\n" for i in range(1, 10))
          + "".join(f"b{i}\tamoA_B\n" for i in range(6)))
    write(tmp_path / "aliases.tsv", "from\tto\namoA_A\tamoA\namoA_B\tamoA\n")
    subprocess.run(["diamond", "makedb", "--in", "db.faa", "-d", "db", "--quiet"], cwd=tmp_path, check=True)
    run(VAL / "audit_ghg_db.py", "--db-faa", "db.faa", "--id2gene", "id2gene.map", "--dmnd", "db",
        "--sprot-faa", "sprot.faa", "--sprot-labels", "sprot.tsv", "--work", "w", "--threads", "1",
        "--chunk-size", "4", "--aliases", "aliases.tsv", "--out", "relabel.tsv",
        cwd=tmp_path)                                                   # 3 chunks: exercises chunking
    rel = pd.read_csv(tmp_path / "relabel.tsv", sep="\t").set_index("id")["action"].to_dict()
    assert rel == {"e2": "non_target", "e3": "drop", "u1": "nirS", "f1": "min_aa:780", "f2": "non_target",
                   **{f"d{i}": "norB" for i in range(6)}, **{f"f{i}": "drop" for i in range(3, 10)}}
    hits = (tmp_path / "w.vs_sprot.tsv").read_text()
    assert "f3\tsprot|NIRS" in hits          # f3 is dropped for its weak evidence, not for having none
    near = [x.split("\t")[1] for x in (tmp_path / "w.c_cand.vs_db.tsv").read_text().splitlines() if x.startswith("f3\t")]
    assert len({x for x in near if x[0] == "f" and x != "f3"}) >= 5    # and rule C's neighbour test would keep it


def test_audit_ghg_db_knows_nirn_by_its_swissprot_name(tmp_path):
    # NirN is a NirS look-alike that SwissProt files as "Dihydro-heme d1 dehydrogenase" (Q9I609), not "Protein
    # NirN". n0-n6 are NirN labelled nirS and are each other's nearest neighbours, so without a named NirN they
    # vouch for each other (rule C) and stay nirS. s1 is a real nirS. x0-x6 are far from both NirS and NirN (about
    # 37% to NirN): NirN is their best hit but no proof, so they are not made decoys, and they are proven by nothing but
    # each other, so they are counted apart (rule U). Titles are the real ones of NCBI's swissprot.
    import os
    import random
    import shutil
    import pytest
    if not shutil.which("diamond"):
        pytest.skip("diamond not on PATH")
    rng = random.Random(5)
    aa = "ACDEFGHIKLMNPQRSTVWY"

    def mutate(p, f):
        p = list(p)
        for i in rng.sample(range(1, len(p)), int(f * len(p))):
            p[i] = rng.choice(aa)
        return "".join(p)

    nirs = "M" + "".join(rng.choice(aa) for _ in range(559))
    nirn = mutate(nirs, 0.70)                              # about 30% identity, as real NirN and NirS
    nirf, synth = ("M" + "".join(rng.choice(aa) for _ in range(n)) for n in (391, 403))
    cd1 = "AltName: Full=Cytochrome cd1; AltName: Full=Cytochrome oxidase; AltName: Full=Hydroxylamine reductase; "
    rows = [("P24474.1", f"RecName: Full=Nitrite reductase; {cd1}Flags: Precursor [Pseudomonas aeruginosa PAO1]", nirs),
            ("Q9I609.1", "RecName: Full=Dihydro-heme d1 dehydrogenase; Flags: Precursor [Pseudomonas aeruginosa PAO1]", nirn),
            ("Q51480.1", "RecName: Full=Protein NirF [Pseudomonas aeruginosa PAO1]", nirf),
            ("A8LLZ7.1", "RecName: Full=Pre-heme d1 synthase [Dinoroseobacter shibae DFL 12 = DSM 16493]", synth)]
    write(tmp_path / "sprot.tab", "".join("\t".join(r) + "\n" for r in rows))
    (tmp_path / "bin").mkdir()
    write(tmp_path / "bin" / "blastdbcmd", f"#!/bin/sh\ncat '{tmp_path}/sprot.tab'\n")     # stands in for BLAST+
    (tmp_path / "bin" / "blastdbcmd").chmod(0o755)
    far = mutate(nirn, 0.66)
    far = far[:420] + mutate(nirf[200:340], 0.55)          # and a second, weaker hit, to NirF: no proof either
    db = {"s1": mutate(nirs, 0.1), **{f"n{i}": mutate(nirn, 0.1) for i in range(7)},
          **{f"x{i}": mutate(far, 0.02) for i in range(7)}}
    write(tmp_path / "db.faa", "".join(f">{k}\n{v}\n" for k, v in db.items()))
    write(tmp_path / "id2gene.map", "".join(f"{k}\tnirS\n" for k in db))
    subprocess.run(["diamond", "makedb", "--in", "db.faa", "-d", "db", "--quiet"], cwd=tmp_path, check=True)
    subprocess.run([sys.executable, str(VAL / "audit_ghg_db.py"), "--db-faa", "db.faa", "--id2gene", "id2gene.map",
                    "--dmnd", "db", "--swissprot", "any", "--work", "w", "--threads", "1", "--out", "relabel.tsv"],
                   cwd=tmp_path, check=True, env={**os.environ, "PATH": f"{tmp_path / 'bin'}:{os.environ['PATH']}"})
    labels = (tmp_path / "w.sprot.labels.tsv").read_text().split("\n")
    assert labels[:3] == ["sprot|P24474.1\ttarget\tnirS", "sprot|Q9I609.1\tdecoy\tNirN", "sprot|Q51480.1\tdecoy\tNirF"]
    best = {}
    for line in (tmp_path / "w.vs_sprot.tsv").read_text().splitlines():      # hits come best first
        q, s, pid = line.split("\t")[:3]
        best.setdefault(q, (s, float(pid)))
    assert all(best[f"x{i}"][0] == "sprot|Q9I609.1" and best[f"x{i}"][1] < 40 for i in range(7))
    assert "x0\tsprot|Q51480.1" in (tmp_path / "w.vs_sprot.tsv").read_text()
    rel = pd.read_csv(tmp_path / "relabel.tsv", sep="\t").set_index("id")
    assert rel["action"].to_dict() == {**{f"n{i}": "non_target" for i in range(7)},
                                       **{f"x{i}": "nirS_unresolved" for i in range(7)}}
    assert rel["reason"][:7].str.contains("A decoy_wins: best SwissProt hit is NirN").all()
    assert rel["reason"][7:].str.contains("U unresolved: .* none of them proven").all()


def test_audit_ghg_db_active_site_and_literature(tmp_path):
    # Every entry below is about 30% identical to its reference, under the bars of 35% (nirK) and 40% (nirS).
    # nirK: nine residues of the active site decide, where a label has no other support.
    #   k1 has all nine (kept); k2 lacks one and has no neighbours of its label (-> non_target, rule C);
    #   k3 has all nine behind 500 aa of another domain (-> min_aa: 500 + 180); u1 as k1 and u3 as k3, but unlabelled;
    #   u2 as k2, unlabelled (stays so). The second reference has 5 aa more in front of the sites: its columns are shifted.
    # nirS: 326298.Suden_1985 is proven by literature, c0-c6 are 60% identical to it (kept); y0-y6 have only each other.
    #   t1 matches only its cytochrome c domain, which proves nothing: that part is not in the reference.
    import random
    import shutil
    import pytest
    if not shutil.which("diamond"):
        pytest.skip("diamond not on PATH")
    rng = random.Random(8)
    aa = "ACDEFGHIKLMNPQRSTVWY"
    prot = lambda n: "M" + "".join(rng.choice(aa) for _ in range(n - 1))

    def mutate(p, f, keep=()):
        p = list(p)
        for i in rng.sample([i for i in range(1, len(p)) if i not in keep], int(f * len(p))):
            p[i] = rng.choice([c for c in aa if c != p[i]])
        return "".join(p)

    site = {95: "H", 136: "C", 145: "H", 150: "M", 100: "H", 135: "H", 306: "H", 98: "D", 255: "H"}
    at = {p + 36 - 1: c for p, c in site.items()}
    k = list(prot(376))
    for i, c in at.items():
        k[i] = c
    ref1 = "".join(k)
    far = mutate(ref1, 0.70, keep=at)                        # about 30% identical to ref1, sites kept
    ref2 = far[:60] + "WWWWW" + far[60:]
    at2 = {i + 5 for i in at}
    low = mutate(ref2, 0.69, keep=at2)                       # ref2 is its nearest reference
    lost = list(low)
    lost[306 + 36 - 1 + 5] = "A"
    lost = "".join(lost)
    nirs, epsilon, other = prot(560), prot(546), prot(530)
    write(tmp_path / "sprot.faa", f">sprot|P38501.1\n{ref1}\n>sprot|K2\n{ref2}\n>sprot|S1\n{nirs}\n")
    write(tmp_path / "sprot.tsv", "sprot|P38501.1\ttarget\tnirK\nsprot|K2\ttarget\tnirK\nsprot|S1\ttarget\tnirS\n")
    db = {"k1": low, "k2": lost, "k3": prot(500) + low, "326298.Suden_1985": epsilon,
          **{f"c{i}": mutate(epsilon, 0.4) for i in range(7)}, **{f"y{i}": mutate(other, 0.1) for i in range(7)},
          "t1": epsilon[:100]}
    label = {x: "nirK" if x[0] == "k" else "nirS" for x in db}
    db |= {"u1": low, "u2": lost, "u3": prot(500) + low}
    write(tmp_path / "db.faa", "".join(f">{x} [description=x]\n{s}\n" for x, s in db.items()))
    write(tmp_path / "id2gene.map", "".join(f"{x}\t{g}\n" for x, g in label.items()))
    subprocess.run(["diamond", "makedb", "--in", "db.faa", "-d", "db", "--quiet"], cwd=tmp_path, check=True)
    run(VAL / "audit_ghg_db.py", "--db-faa", "db.faa", "--id2gene", "id2gene.map", "--dmnd", "db", "--sprot-faa", "sprot.faa",
        "--sprot-labels", "sprot.tsv", "--work", "w", "--threads", "1", "--out", "relabel.tsv", cwd=tmp_path)
    pid = {}
    for line in (tmp_path / "w.vs_sprot.tsv").read_text().splitlines():
        q, s, p, _, _, _, lo, hi = line.split("\t")[:8]
        pid.setdefault(q, (s, float(p), int(hi) - int(lo) + 1))
    assert "t1" not in pid
    assert pid["k1"][0] == "sprot|K2" and pid["k1"][1] < 35 and pid["c0"][0] == "literature|326298.Suden_1985"
    rel = pd.read_csv(tmp_path / "relabel.tsv", sep="\t").set_index("id")
    fused = rel.loc["k3", "action"], rel.loc["u3", "action"]
    part = pid["k3"][2]                                       # of its 500 + 381 aa, DIAMOND aligns the NirK less a few end residues
    assert 360 <= part <= 381 and fused == (f"min_aa:{881 - part + 180}", f"nirK;min_aa:{881 - part + 180}")
    assert rel["action"].drop(["k3", "u3"]).to_dict() == {"k2": "non_target", "u1": "nirK",
                                                          **{f"y{i}": "nirS_unresolved" for i in range(7)}}
    assert "complete active site" in rel.loc["u1", "reason"]


# ---------------------------------------------------------------- bin/ghg_env_link.py

def _env_fixture(tmp_path):
    """3 environments x 4 sites x 3 samples (+ a 4-sample 'marine' set) with known associations."""
    rows, genes = [], {}
    for env in ("paddy", "wastewater", "manure", "marine"):
        n = 4 if env == "marine" else 12
        for i in range(n):
            s = f"{env}_{i}"
            mcrA = 10.0 * (i + 1)
            nirS = 5.0 + i
            nosZ = 40.0 - 3 * i                      # N2O_reduction_index falls with i
            total = 100.0 * (i + 1)                  # amoA_A and amoA_B zig-zag, amoA is flat,
            amoA_A = total if i % 2 else 1.0         # so only their merged sum rises with i
            amoA_B = 1.0 if i % 2 else total
            amoA = 2.0
            genes[s] = {"mcrA": mcrA, "pmoA": 3.0, "amoA_A": amoA_A, "amoA_B": amoA_B, "amoA": amoA,
                        "nirK": 0.0, "nirS": nirS, "nosZ": nosZ}
            rows.append({"sample": s, "environment": env, "site": f"{env}_site{i // 3}",
                         "CH4_flux": 2 * mcrA + 0.1 * (i % 2), "N2O_flux": 1.0 + 0.5 * i,
                         "amoA_sum": total, "qpcr_mcrA": mcrA * 1e4, "qpcr_nirS": 1e5 / nirS,
                         "qpcr_nirK": 1e3 + i, "qpcr_nosZ": nosZ * 10})
    pd.DataFrame(genes).rename_axis("gene").to_csv(tmp_path / "per_Gb.tsv", sep="\t")
    pd.DataFrame(rows).to_csv(tmp_path / "meta.csv", index=False)
    write(tmp_path / "hyp.tsv",
          "feature\tvariable\texpected_sign\tkind\tscope\trationale\n"
          "mcrA\tCH4_flux\t+\tecological\tall\tx\n"
          "mcrA\tCH4_flux\t-\tecological\tpaddy\twrong sign on purpose\n"
          "N2O_reduction_index\tN2O_flux\t-\tecological\tall\tx\n"
          "amoA\tamoA_sum\t+\tecological\tpaddy\talias merge\n"
          "nirK\tN2O_flux\t+\tecological\tpaddy\tnever detected\n"
          "mcrA\tqpcr_mcrA\t+\tqpcr\tall\tx\n"
          "nirS\tqpcr_nirS\t+\tqpcr\tpaddy\tx\n")


def test_env_link_verdicts(tmp_path):
    _env_fixture(tmp_path)
    run(BIN / "ghg_env_link.py", "--genes", "per_Gb.tsv", "--metadata", "meta.csv",
        "--hypotheses", "hyp.tsv", "--criteria", ROOT / "validation" / "acceptance_criteria.yaml",
        "--min-samples", "8", "--n-perm", "999", "--n-boot", "200", "--seed", "1",
        "--out", "env.tsv", cwd=tmp_path)
    df = pd.read_csv(tmp_path / "env.tsv", sep="\t")
    v = {(r.environment, r.feature, r.variable, r.expected_sign): r for r in df.itertuples()}
    for env in ("paddy", "wastewater", "manure", "all"):
        r = v[(env, "mcrA", "CH4_flux", "+")]
        assert r.verdict == "supported" and r.rho == 1.0
        assert v[(env, "N2O_reduction_index", "N2O_flux", "-")].verdict == "supported"
        assert v[(env, "mcrA", "qpcr_mcrA", "+")].verdict == "concordant"
    assert v[("all", "mcrA", "CH4_flux", "+")].n == 40          # pooled, within-environment ranks
    assert v[("marine", "mcrA", "CH4_flux", "+")].verdict == "insufficient_n"
    assert v[("paddy", "mcrA", "CH4_flux", "-")].verdict == "contradicted"
    r = v[("paddy", "amoA", "amoA_sum", "+")]                  # amoA + amoA_A + amoA_B merged
    assert r.verdict == "supported" and r.rho == 1.0
    assert v[("paddy", "nirK", "N2O_flux", "+")].verdict == "below_detection"
    r = v[("paddy", "nirS", "qpcr_nirS", "+")]
    assert r.verdict == "pipeline_falsified" and r.rho == -1.0
    assert list(df.columns) == ["environment", "feature", "variable", "kind", "expected_sign", "n",
                                "n_sites", "rho", "ci_low", "ci_high", "p_perm", "q_bh", "verdict"]


def test_env_link_reports_all_metadata_problems(tmp_path):
    _env_fixture(tmp_path)
    meta = pd.read_csv(tmp_path / "meta.csv").drop(columns=["environment"])
    meta = meta[meta["sample"] != "paddy_0"]
    meta.to_csv(tmp_path / "bad.csv", index=False)
    res = subprocess.run([sys.executable, str(BIN / "ghg_env_link.py"), "--genes", "per_Gb.tsv",
                          "--metadata", "bad.csv", "--hypotheses", "hyp.tsv",
                          "--criteria", str(ROOT / "validation" / "acceptance_criteria.yaml"),
                          "--out", "env.tsv"], cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode != 0
    assert "environment" in res.stderr and "paddy_0" in res.stderr   # both problems in one report


def test_env_link_unmeasured_variables_and_constant_input(tmp_path):
    # metadata without the qPCR columns: those hypotheses are reported not_measured, the rest run (decision 3);
    # a constant variable gives no rho and is reported constant, not weak or not_supported
    _env_fixture(tmp_path)
    meta = pd.read_csv(tmp_path / "meta.csv").drop(columns=["qpcr_mcrA", "qpcr_nirS", "qpcr_nirK", "qpcr_nosZ"])
    meta["flat"] = 1.0
    meta.to_csv(tmp_path / "meta2.csv", index=False)
    with open(tmp_path / "hyp.tsv", "a") as fh:
        fh.write("mcrA\tflat\t+\tqpcr\tpaddy\tconstant on purpose\n"
                 "mcrA\tflat\t+\tecological\tpaddy\tconstant on purpose\n")
    run(BIN / "ghg_env_link.py", "--genes", "per_Gb.tsv", "--metadata", "meta2.csv",
        "--hypotheses", "hyp.tsv", "--criteria", ROOT / "validation" / "acceptance_criteria.yaml",
        "--min-samples", "8", "--n-perm", "99", "--n-boot", "20", "--seed", "1",
        "--out", "env.tsv", cwd=tmp_path)
    df = pd.read_csv(tmp_path / "env.tsv", sep="\t")
    v = {(r.environment, r.feature, r.variable, r.kind, r.expected_sign): r for r in df.itertuples()}
    for env in ("paddy", "wastewater", "manure", "marine", "all"):
        r = v[(env, "mcrA", "qpcr_mcrA", "qpcr", "+")]
        assert r.verdict == "not_measured" and r.n == 0
    assert v[("paddy", "nirS", "qpcr_nirS", "qpcr", "+")].verdict == "not_measured"
    assert v[("paddy", "mcrA", "CH4_flux", "ecological", "+")].verdict == "supported"   # measured ones still run
    for kind in ("qpcr", "ecological"):
        r = v[("paddy", "mcrA", "flat", kind, "+")]
        assert r.verdict == "constant" and pd.isna(r.rho) and r.n == 12
    assert list(df.columns) == ["environment", "feature", "variable", "kind", "expected_sign", "n",
                                "n_sites", "rho", "ci_low", "ci_high", "p_perm", "q_bh", "verdict"]


def test_env_link_zero_matching_variables_fails(tmp_path):
    # no hypothesis variable is a metadata column: a wrong file or a typo, so stop with a clear message
    _env_fixture(tmp_path)
    meta = pd.read_csv(tmp_path / "meta.csv")[["sample", "environment", "site"]]
    meta["ch4_flx"] = 1.0
    meta.to_csv(tmp_path / "meta3.csv", index=False)
    res = subprocess.run([sys.executable, str(BIN / "ghg_env_link.py"), "--genes", "per_Gb.tsv",
                          "--metadata", "meta3.csv", "--hypotheses", "hyp.tsv",
                          "--criteria", str(ROOT / "validation" / "acceptance_criteria.yaml"),
                          "--out", "env.tsv"], cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode != 0
    assert "none of the hypothesis variables" in res.stderr and "CH4_flux" in res.stderr


# ---------------------------------------------------------------- validation scripts

def test_benchmark_read_level_methods(tmp_path):
    # one sample, six reads; each pipeline component changes exactly the calls it is built for
    #   r1 mcrA full length            all methods count it (truth 1)
    #   r2 fold-back nosZ, + and - copy inside the palindrome   pipeline 1, no fold-back rule 2 (truth 1)
    #   r3 nirS fragment, 100 of 560 aa   counted only without the counting unit (truth 0)
    #   r4 full-length hit to an entry the curation makes non-target   counted only without curation (truth 0)
    #   r5 nirK and norB on one read     regions count both; per-read best hit only nirK (truth both)
    #   r6 decoy hit                     never counted
    # published_profiler reads its own -k 1 hits, one per read and DB: r3 is nirS in both DBs (one call),
    # r5 is nirK in NCyc and mcrA in MCyc (two calls), r1 is missed
    write(tmp_path / "id2gene.map", "e_mcrA\tmcrA\ne_nosZ\tnosZ\ne_nirS_frag\tnirS\ne_bad\tnirS\n"
                                    "e_nirK\tnirK\ne_norB\tnorB\n")
    write(tmp_path / "len.tsv", "gene\taa_length\nmcrA\t550\nnosZ\t630\nnirS\t560\nnirK\t380\nnorB\t450\n")
    write(tmp_path / "relabel.tsv", "id\taction\treason\ne_bad\tnon_target\tnot a NirS\n")
    write(tmp_path / "S1.ghg_hits.tsv",
          "r1\te_mcrA\t90\t550\t1\t1650\t1\t550\t1e-100\t900\t550\n"
          "r2\te_nosZ\t90\t630\t100\t1990\t1\t630\t1e-100\t1000\t630\n"
          "r2\te_nosZ\t89\t630\t5990\t4100\t1\t630\t1e-100\t990\t630\n"
          "r3\te_nirS_frag\t80\t100\t10\t310\t1\t100\t1e-20\t150\t100\n"
          "r4\te_bad\t85\t560\t1\t1680\t1\t560\t1e-90\t800\t560\n"
          "r5\te_nirK\t88\t380\t1\t1140\t1\t380\t1e-90\t700\t380\n"
          "r5\te_norB\t87\t450\t3001\t4350\t1\t450\t1e-90\t650\t450\n"
          "r6\td1\t70\t500\t1\t1500\t1\t500\t1e-50\t500\t500\n")
    write(tmp_path / "S1.foldback.tsv", "sample\tread_id\tread_len\tfoldback\tpal_start\tpal_end\n"
                                        "S1\tr2\t6000\t1\t1\t6000\n")
    write(tmp_path / "truth.tsv", "sample\tread_id\tgene\nS1\tr1\tmcrA\nS1\tr2\tnosZ\nS1\tr5\tnirK\nS1\tr5\tnorB\n")
    write(tmp_path / "S1.ncyc_k1.tsv",
          "r2\te_nosZ\t90\t630\t100\t1990\t1\t630\t1e-100\t1000\t630\n"
          "r3\te_nirS_frag\t80\t100\t10\t310\t1\t100\t1e-20\t150\t100\n"
          "r5\te_nirK\t88\t380\t1\t1140\t1\t380\t1e-90\t700\t380\n")
    write(tmp_path / "S1.mcyc_k1.tsv",
          "r3\te_bad\t70\t90\t10\t280\t1\t90\t1e-9\t100\t560\n"
          "r5\te_mcrA\t40\t60\t2000\t2180\t1\t60\t1e-5\t50\t550\n"
          "r6\td1\t70\t500\t1\t1500\t1\t500\t1e-50\t500\t500\n")
    run(VAL / "benchmark_read_level.py", "--hits", "S1.ghg_hits.tsv", "--id2gene", "id2gene.map",
        "--profiler-hits", "S1.ncyc_k1.tsv", "S1.mcyc_k1.tsv",
        "--gene-lengths", "len.tsv", "--relabel", "relabel.tsv", "--foldback", "S1.foldback.tsv",
        "--truth", "truth.tsv", "--criteria", ROOT / "validation" / "acceptance_criteria.yaml",
        "--n-boot", "20", "--out-dir", "bench", cwd=tmp_path)
    s = pd.read_csv(tmp_path / "bench" / "benchmark_scores.tsv", sep="\t")
    got = {(r.method, r.gene): (r.tp, r.fp, r.fn) for r in s.itertuples() if r.tp + r.fp + r.fn}
    exact = {("mcrA", (1, 0, 0)), ("nirK", (1, 0, 0)), ("norB", (1, 0, 0)), ("nosZ", (1, 0, 0))}
    want = {
        "ont_ghg_meta": dict(exact),
        "no_curation": {**dict(exact), "nirS": (0, 1, 0)},
        "no_counting_unit": {**dict(exact), "nirS": (0, 1, 0)},
        "no_foldback": {**dict(exact), "nosZ": (1, 1, 0)},
        "regions_raw": {**dict(exact), "nirS": (0, 2, 0), "nosZ": (1, 1, 0)},
        "per_read_best_hit": {**dict(exact), "nirS": (0, 2, 0), "norB": (0, 0, 1)},
        "published_profiler": {"mcrA": (0, 1, 1), "nirK": (1, 0, 0), "nirS": (0, 1, 0),
                               "norB": (0, 0, 1), "nosZ": (1, 0, 0)},
    }
    for method, genes in want.items():
        assert {g: v for (m, g), v in got.items() if m == method} == genes, method
    v = {(r.method, r.gene): r.verdict for r in s.itertuples()}
    assert v[("ont_ghg_meta", "nirS")] == "no_data" and v[("no_curation", "nirS")] == "fail"
    assert v[("ont_ghg_meta", "nosZ")] == "pass" and v[("no_foldback", "nosZ")] == "fail"
    c = pd.read_csv(tmp_path / "bench" / "benchmark_copies.tsv", sep="\t").set_index(["method", "gene"])
    assert c.loc[("no_foldback", "nosZ"), ["called_copies", "true_copies", "ratio"]].tolist() == [2, 1, 2.0]
    assert c.loc[("per_read_best_hit", "norB"), "ratio"] == 0.0
    assert c.loc[("regions_raw", "nirS"), "called_copies"] == 2 and pd.isna(c.loc[("regions_raw", "nirS"), "ratio"])
    calls = pd.read_csv(tmp_path / "bench" / "calls" / "per_read_best_hit.tsv", sep="\t")
    assert sorted(calls.read_id) == ["r1", "r2", "r3", "r4", "r5"]
    # r4 aligns to no reference: its call is left out of the scores and counted apart
    write(tmp_path / "scored.txt", "r1\nr2\nr3\nr5\nr6\n")
    run(VAL / "benchmark_read_level.py", "--hits", "S1.ghg_hits.tsv", "--id2gene", "id2gene.map",
        "--gene-lengths", "len.tsv", "--truth", "truth.tsv", "--scored-reads", "scored.txt",
        "--criteria", ROOT / "validation" / "acceptance_criteria.yaml",
        "--methods", "regions_raw", "--n-boot", "20", "--out-dir", "bench2", cwd=tmp_path)
    s = pd.read_csv(tmp_path / "bench2" / "benchmark_scores.tsv", sep="\t").set_index("gene")
    assert s.loc["nirS", ["tp", "fp", "fn"]].tolist() == [0, 1, 0]      # r3 only
    u = pd.read_csv(tmp_path / "bench2" / "benchmark_unscored.tsv", sep="\t")
    assert u.values.tolist() == [["regions_raw", "nirS", 1]]


def test_sim_panel_builder_pure_steps(tmp_path):
    sys.path.insert(0, str(VAL))
    import build_sim_panel as b
    # the shipped panel is valid, and its table is what the builder reads
    panel = b.read_panel(ROOT / "validation" / "panels" / "kofam_truth_v1.tsv")
    assert len(panel) == 30 and {r["cumo"] for r in panel} == {"pmoA", "amoA", "-"}
    assert [(r["genome"], r["kofam_miss"]) for r in panel if r["kofam_miss"] != "-"] == [("Nitrososphaera_viennensis", "amoA")]
    # headers get the genome prefix; a missing accession stops the build
    assert b.prefixed("Gx", ">A.1 some title\nACGT\n\n>B.2 plasmid\nGG\n", ["B.2", "A.1"]) == ">Gx__A.1\nACGT\n>Gx__B.2\nGG\n"
    with pytest.raises(SystemExit, match="asked NCBI for"):
        b.prefixed("Gx", ">A.1 some title\nACGT\n", ["A.1", "B.2"])
    # the panel's known pmoA / amoA carriers check KOfam's truth: a missing, unexpected or swapped gene stops the build
    head = "contig\tstart\tend\tgene\tgenome\tprotein\n"
    write(tmp_path / "g.tsv", head + "M__1\t1\t750\tpmoA\tM\tM|1\nN__1\t1\t750\tamoA\tN\tN|1\nN__1\t900\t2000\tnirK\tN\tN|2\n")
    who = [{"genome": "M", "cumo": "pmoA"}, {"genome": "N", "cumo": "amoA"}, {"genome": "Z", "cumo": "-"}]
    assert b.check_cumo(tmp_path / "g.tsv", who) == 3
    for i, cumo, message in [(0, "-", r"M: panel says - \(kofam_miss -\), KOfam finds pmoA"), (1, "pmoA", r"N: panel says pmoA \(kofam_miss -\), KOfam finds amoA"),
                             (2, "amoA", r"Z: panel says amoA \(kofam_miss -\), KOfam finds neither")]:
        bad = [dict(r, cumo=cumo) if n == i else r for n, r in enumerate(who)]
        with pytest.raises(SystemExit, match=message):
            b.check_cumo(tmp_path / "g.tsv", bad)
    # a listed KOfam miss passes, and stops the build once KOfam does find the gene
    assert b.check_cumo(tmp_path / "g.tsv", who[:2] + [{"genome": "Z", "cumo": "amoA", "kofam_miss": "amoA"}]) == 3
    with pytest.raises(SystemExit, match="kofam_miss amoA"):
        b.check_cumo(tmp_path / "g.tsv", [dict(who[0]), dict(who[1], kofam_miss="amoA"), who[2]])


def test_fetch_mock_refs_takes_the_listed_assembly_and_checks_its_length(tmp_path, monkeypatch):
    # NCBI is replaced by canned answers: a GCA_ accession filed under its GCF_ copy, two replicons (5 + 3 bp).
    import json
    monkeypatch.syspath_prepend(str(VAL))
    import fetch_mock_refs as f
    total = {"n": 8}

    def get(url, tries=3):
        if "esearch" in url:
            assert "GCA_1.1" in url                         # the assembly column decides, not the supplier's record
            return json.dumps({"esearchresult": {"idlist": ["7"]}}).encode()
        if "esummary" in url:
            return json.dumps({"result": {"uids": ["7"], "7": {
                "assemblyaccession": "GCF_1.1", "synonym": {"genbank": "GCA_1.1", "refseq": "GCF_1.1"},
                "biosource": {"infraspecieslist": [{"sub_value": "ATCC 1"}]},
                "meta": f'<Stat category="total_length" sequence_tag="all">{total["n"]}</Stat>'}}}).encode()
        if "elink" in url:
            return json.dumps({"linksets": [{"linksetdbs": [
                {"linkname": "assembly_nuccore_refseq", "links": ["99"]},
                {"linkname": "assembly_nuccore_insdc", "links": ["12", "11"]}]}]}).encode()
        assert url.endswith("id=12,11")
        return b">B2.1 plasmid\nAC\nG\n\n>A1.1 chromosome\nACG\nTT\n\n"

    monkeypatch.setattr(f, "get", get)
    monkeypatch.setattr(f.time, "sleep", lambda s: None)
    write(tmp_path / "s.tsv", "species\trefseq\tassembly\nGenus one\tNC_9.9\tGCA_1.1\n")
    monkeypatch.setattr(sys, "argv", ["x", "--strains", str(tmp_path / "s.tsv"), "--outdir", str(tmp_path / "refs")])
    f.main()
    assert (tmp_path / "refs" / "Genus_one.fasta").read_text() == ">Genus_one__A1.1\nACGTT\n>Genus_one__B2.1\nACG\n"
    ref = pd.read_csv(tmp_path / "refs" / "refs.tsv", sep="\t").iloc[0]
    assert (ref.assembly, ref.strain, ref.contigs, ref.length) == ("GCA_1.1", "ATCC 1", 2, 8)
    total["n"] = 9                                          # a missing replicon must stop the build
    with pytest.raises(SystemExit, match="add up to 8 bp, the assembly has 9"):
        f.main()


def test_mock_truth_contig_names_match_the_references():
    # fetch_mock_refs.py already writes >Genus_species__contig; a second prefix would match no alignment
    sys.path.insert(0, str(VAL))
    from annotate_mock_refs import contig_name
    assert contig_name("Lf", "chr1") == "Lf__chr1"
    assert contig_name("Lf", "Lf__chr1") == "Lf__chr1"


def test_truth_badread_and_scoring(tmp_path):
    write(tmp_path / "genes.tsv",
          "contig\tstart\tend\tgene\nctg1\t1001\t2000\tmcrA\nctg1\t5001\t6000\tnirK\n")
    # ctg1 is 10,000 bp. Badread samples a '-strand' read from the reverse complement, so its
    # interval s-e maps to forward [L-e, L-s); a circular read may run past the contig end.
    write(tmp_path / "ref.fasta", ">ctg1 circular=true\n" + "A" * 10_000 + "\n>ctg9\n" + "C" * 600 + "\n")
    # r1 covers all of mcrA
    # r2 '-strand' 5600-7000 -> forward 3001-4400: touches no gene (forward reading would give 40% nirK)
    # r3 chimera covers nirK fully
    # r5 '-strand' 3900-5100 -> forward 4901-6100: covers nirK fully (forward reading: 10%)
    # r6 '+strand' 9800-12100 on the circular contig -> 9801-10000 + 1-2100: covers mcrA fully
    write(tmp_path / "reads.fastq",
          "@r1 ctg1,+strand,900-2100 length=1200\nA\n+\nI\n"
          "@r2 ctg1,-strand,5600-7000 length=1400\nA\n+\nI\n"
          "@r3 ctg9,+strand,0-500,ctg1,+strand,4900-6100 length=1700\nA\n+\nI\n"
          "@r4 junk_seq length=300\nA\n+\nI\n"
          "@r5 ctg1,-strand,3900-5100 length=1200\nA\n+\nI\n"
          "@r6 ctg1,+strand,9800-12100 length=2300\nA\n+\nI\n")
    run(VAL / "make_read_truth.py", "--mode", "badread", "--input", "reads.fastq",
        "--reference", "ref.fasta", "--minus-coords", "reverse",
        "--genes", "genes.tsv", "--sample", "S1", "--out", "truth.tsv", cwd=tmp_path)
    truth = pd.read_csv(tmp_path / "truth.tsv", sep="\t")
    assert set(zip(truth.read_id, truth.gene)) == {("r1", "mcrA"), ("r3", "nirK"),
                                                   ("r5", "nirK"), ("r6", "mcrA")}

    # badread mode without the reference cannot place '-strand' reads: it must stop
    res = subprocess.run([sys.executable, str(VAL / "make_read_truth.py"), "--mode", "badread",
                          "--input", "reads.fastq", "--genes", "genes.tsv", "--sample", "S1",
                          "--out", "t2.tsv"], cwd=tmp_path, capture_output=True, text=True)
    assert res.returncode != 0 and "--reference" in res.stderr

    # calls: r1 and r6 mcrA (TP), r2 nirK (FP), r3 and r5 nirK missed (FN)
    write(tmp_path / "calls.tsv",
          "sample\tread_id\tqstart\tqend\tgene\tsseqid\tpident\tbitscore\n"
          "S1\tr1\t1\t1000\tmcrA\tp1\t90\t800\n"
          "S1\tr6\t1\t1000\tmcrA\tp1\t90\t800\n"
          "S1\tr2\t1\t600\tnirK\tp2\t60\t300\n")
    run(VAL / "score_read_level.py", "--calls", "calls.tsv", "--truth", "truth.tsv",
        "--criteria", ROOT / "validation" / "acceptance_criteria.yaml",
        "--n-boot", "50", "--out", "score.tsv", cwd=tmp_path)
    score = pd.read_csv(tmp_path / "score.tsv", sep="\t").set_index("gene")
    assert score.loc["mcrA", "verdict"] == "pass"
    assert score.loc["mcrA", ["tp", "fp", "fn"]].tolist() == [2, 0, 0]
    assert score.loc["nirK", ["tp", "fp", "fn"]].tolist() == [0, 1, 2]
    assert score.loc["nirK", "verdict"] == "fail"


def test_truth_badread_reads_tell_which_strand_minus_coordinates_use(tmp_path):
    # a '-strand' read of ref[2900:4100] (covers nirK at 3001-4000) from a 10,000 bp contig is written
    # 5900-7100 by Badread < 0.6.0 and 2900-4100 from 0.6.0 on; mcrA at 6001-7000 is where the wrong
    # reading would put it. The bases decide, so both files must give nirK and nothing else.
    import random
    rng = random.Random(7)
    ref = "".join(rng.choice("ACGT") for _ in range(10_000))
    write(tmp_path / "ref.fasta", ">ctg1\n" + ref + "\n")
    write(tmp_path / "genes.tsv", "contig\tstart\tend\tgene\nctg1\t3001\t4000\tnirK\nctg1\t6001\t7000\tmcrA\n")
    minus = ref[2900:4100].translate(str.maketrans("ACGT", "TGCA"))[::-1]
    def truth(header, seq, *extra):
        write(tmp_path / "r.fastq", f"@r1 {header} length=1200\n{seq}\n+\n{'I' * len(seq)}\n")
        cmd = [sys.executable, str(VAL / "make_read_truth.py"), "--mode", "badread", "--input", "r.fastq",
               "--reference", "ref.fasta", "--genes", "genes.tsv", "--sample", "S", "--out", "t.tsv", *extra]
        return subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True)
    for header, system in [("ctg1,-strand,5900-7100", "reverse"), ("ctg1,-strand,2900-4100", "forward")]:
        res = truth(header, minus)
        assert res.returncode == 0 and f"coordinates: {system} strand (1 of 1" in res.stderr, res.stderr
        assert pd.read_csv(tmp_path / "t.tsv", sep="\t").gene.tolist() == ["nirK"]
    # a read that matches neither place decides nothing: stop, unless the user says which it is
    res = truth("ctg1,-strand,5900-7100", "A" * 1200)
    assert res.returncode != 0 and "--minus-coords" in res.stderr
    assert truth("ctg1,-strand,5900-7100", "A" * 1200, "--minus-coords", "reverse").returncode == 0
    # no '-strand' read: nothing to decide
    assert truth("ctg1,+strand,2900-4100", ref[2900:4100]).returncode == 0


def test_truth_paf_primary_only(tmp_path):
    write(tmp_path / "genes.tsv", "contig\tstart\tend\tgene\nctg1\t1001\t2000\tmcrA\n")
    write(tmp_path / "aln.paf",
          "rA\t3000\t0\t1200\t+\tctg1\t9000\t899\t2100\t1100\t1200\t60\ttp:A:P\n"
          "rB\t3000\t0\t1200\t+\tctg1\t9000\t899\t2100\t1100\t1200\t60\ttp:A:S\n"
          "rC\t3000\t0\t1200\t+\tctg1\t9000\t899\t2100\t1100\t1200\t5\ttp:A:P\n")
    run(VAL / "make_read_truth.py", "--mode", "paf", "--input", "aln.paf",
        "--genes", "genes.tsv", "--sample", "M", "--out", "truth.tsv", cwd=tmp_path)
    truth = pd.read_csv(tmp_path / "truth.tsv", sep="\t")
    assert truth["read_id"].tolist() == ["rA"]


def test_truth_paf_foldback_read_counts_one_copy(tmp_path):
    # rF is a fold-back read: its two halves align to opposite strands of the same locus, so the one
    # molecule holds one copy of mcrA; rG spans two different copies and keeps both
    write(tmp_path / "genes.tsv", "contig\tstart\tend\tgene\nctg1\t1001\t2000\tmcrA\nctg1\t5001\t6000\tmcrA\n")
    write(tmp_path / "aln.paf",
          "rF\t2400\t0\t1200\t+\tctg1\t9000\t899\t2100\t1100\t1200\t60\ttp:A:P\n"
          "rF\t2400\t1200\t2400\t-\tctg1\t9000\t899\t2100\t1100\t1200\t60\ttp:A:P\n"
          "rG\t6000\t0\t6000\t+\tctg1\t9000\t500\t6500\t5800\t6000\t60\ttp:A:P\n")
    run(VAL / "make_read_truth.py", "--mode", "paf", "--input", "aln.paf",
        "--genes", "genes.tsv", "--sample", "M", "--out", "truth.tsv", cwd=tmp_path)
    truth = pd.read_csv(tmp_path / "truth.tsv", sep="\t")
    assert truth.groupby("read_id").size().to_dict() == {"rF": 1, "rG": 2}


# ---------------------------------------------------------------- real galah (skipped if absent)

def test_galah_dereplication_real(tmp_path):
    import random
    import shutil
    import pytest
    if not (shutil.which("galah") and shutil.which("skani")):
        pytest.skip("galah/skani not on PATH")
    rng = random.Random(1)
    base = "".join(rng.choice("ACGT") for _ in range(200_000))
    near = list(base)
    for i in rng.sample(range(len(near)), 2000):          # ~99% ANI copy
        near[i] = rng.choice("ACGT")
    other = "".join(rng.choice("ACGT") for _ in range(200_000))
    (tmp_path / "bins").mkdir()
    import gzip
    for name, seq in (("A.1", base), ("B.2", "".join(near)), ("C.3", other)):
        with gzip.open(tmp_path / "bins" / f"{name}.fa.gz", "wt") as fh:
            fh.write(f">{name}\n{seq}\n")
    write(tmp_path / "checkm2.tsv", "Name\tCompleteness\tContamination\n"
          "A.1\t95\t2\nB.2\t99\t1\nC.3\t80\t5\n")
    run(BIN / "select_mags.py", "--bins", "bins/A.1.fa.gz", "bins/B.2.fa.gz", "bins/C.3.fa.gz",
        "--checkm2", "checkm2.tsv", "--out-list", "pass.txt", "--out-info", "info.csv", cwd=tmp_path)
    # same flags as DEREPLICATE_MAGS in main.nf
    subprocess.run(["galah", "cluster", "--genome-fasta-list", "pass.txt", "--genome-info", "info.csv",
                    "--min-completeness", "50", "--max-contamination", "10", "--ani", "95",
                    "--precluster-method", "skani", "--cluster-method", "skani",
                    "--output-cluster-definition", "clusters.tsv",
                    "--output-representative-fasta-directory", "reps", "--threads", "1"],
                   cwd=tmp_path, check=True, capture_output=True)
    reps = sorted(p.name for p in (tmp_path / "reps").iterdir())
    assert reps == ["B.2.fa.gz", "C.3.fa.gz"]       # A.1 merged into the more complete B.2


# ---------------------------------------------------------------- v0.6.1 hardening, MAG mapping summary & report

def test_ghg_read_counts_all_zero_hits_clean_sample_indices_zero(tmp_path):
    # Clean sample S1 has 1 Gb and 0 hits -> indices must be 0.0 (not NaN from vacuous .all() on 0 rows).
    # Blank B has 0 clean bases -> indices must be NaN (undefined).
    write(tmp_path / "S1.ghg_hits.tsv", "")
    write(tmp_path / "B.ghg_hits.tsv", "")
    write(tmp_path / "id2gene.map", "p1\tmcrA\np2\tpmoA\np3\tnosZ\np4\tnirK\n")      # genes on both sides of every index
    write(tmp_path / "stats.tsv",
          "sample\thost\tstage\treads\tbases\treads_frac_raw\tbases_frac_raw\n"
          "S1\tnone\thost_removed\t100\t1000000000\t1.0\t1.0\n"
          "B\tnone\thost_removed\t0\t0\t0.0\t0.0\n")
    run(BIN / "ghg_read_counts.py", "--hits", "S1.ghg_hits.tsv", "B.ghg_hits.tsv",
        "--id2gene", "id2gene.map", "--read-stats", "stats.tsv", "--out-prefix", "out", cwd=tmp_path)
    idx = pd.read_csv(tmp_path / "out_indices.tsv", sep="\t", index_col=0)
    assert list(idx.index) == ["B", "S1"]
    assert idx.loc["S1"].tolist() == [0.0, 0.0, 0.0]
    assert idx.loc["B"].isna().all()


def test_ghg_read_counts_numeric_sample_ids_and_sorted_order(tmp_path):
    # Numeric sample IDs ('01', '100') stay strings and output columns/rows are sorted deterministically
    write(tmp_path / "100.ghg_hits.tsv", "r1\tp1\t90\t550\t1\t1650\t1\t550\t1e-80\t900\t550\n")
    write(tmp_path / "01.ghg_hits.tsv", "r2\tp2\t90\t360\t1\t1080\t1\t360\t1e-60\t600\t360\n")
    write(tmp_path / "id2gene.map", "p1\tmcrA\np2\tnirK\n")
    write(tmp_path / "stats.tsv",
          "sample\thost\tstage\treads\tbases\treads_frac_raw\tbases_frac_raw\n"
          "01\tnone\thost_removed\t10\t1000000000\t1.0\t1.0\n"
          "100\tnone\thost_removed\t10\t2000000000\t1.0\t1.0\n")
    run(BIN / "ghg_read_counts.py", "--hits", "100.ghg_hits.tsv", "01.ghg_hits.tsv",
        "--id2gene", "id2gene.map", "--read-stats", "stats.tsv", "--out-prefix", "out", cwd=tmp_path)
    counts = pd.read_csv(tmp_path / "out_counts.tsv", sep="\t", index_col=0)
    summary = pd.read_csv(tmp_path / "out_summary.tsv", sep="\t", dtype={"sample": str})
    idx = pd.read_csv(tmp_path / "out_indices.tsv", sep="\t", dtype={"sample": str})
    assert list(counts.columns) == ["01", "100"]
    assert list(summary["sample"]) == ["01", "100"]
    assert list(idx["sample"]) == ["01", "100"]
    assert counts.loc["nirK", "01"] == 1 and counts.loc["mcrA", "100"] == 1


def test_mag_ghg_table_mapping_summary(tmp_path):
    write(tmp_path / "A.1.kofam.tsv", "g1\tK00399\n")
    write(tmp_path / "C.3.kofam.tsv", "g1\tK00368\n")
    write(tmp_path / "coverm.tsv",
          "Genome\tS2.clean.fastq.gz Relative Abundance (%)\tS1.clean.fastq.gz Relative Abundance (%)\n"
          "unmapped\t85.5\t60.0\nA.1\t14.5\t30.0\nC.3\t0.0\t10.0\n")
    run(BIN / "mag_ghg_table.py", "--kofam", "A.1.kofam.tsv", "C.3.kofam.tsv",
        "--kos", ROOT / "assets" / "ghg_kos.tsv", "--coverm", "coverm.tsv",
        "--out-prefix", "mag", cwd=tmp_path)
    ms = pd.read_csv(tmp_path / "mag_mapping_summary.tsv", sep="\t").set_index("sample")
    assert list(ms.index) == ["S1", "S2"]
    assert ms.loc["S1", ["binned_pct", "unmapped_pct", "n_mags_detected"]].tolist() == [40.0, 60.0, 2]
    assert ms.loc["S2", ["binned_pct", "unmapped_pct", "n_mags_detected"]].tolist() == [14.5, 85.5, 1]


def test_env_link_stratified_pooled_bootstrap(tmp_path):
    # Two environments with distinct baseline levels and 2 sites each (4 samples/site = 8 per env);
    # within-environment rank correlation is 1.0, so stratified site bootstrap keeps CI == [1.0, 1.0].
    rows, genes = [], {}
    for env, offset in (("paddy", 0.0), ("manure", 500.0)):
        for i in range(8):
            s = f"{env}_{i}"
            mcr = offset + 10.0 * (i + 1)
            genes[s] = {"mcrA": mcr}
            rows.append({"sample": s, "environment": env, "site": f"{env}_site{i // 4}",
                         "CH4_flux": 2.0 * (i + 1) + (1000.0 if env == "paddy" else 0.0)})
    pd.DataFrame(genes).rename_axis("gene").to_csv(tmp_path / "per_Gb.tsv", sep="\t")
    pd.DataFrame(rows).to_csv(tmp_path / "meta.csv", index=False)
    write(tmp_path / "hyp.tsv", "feature\tvariable\texpected_sign\tkind\tscope\trationale\n"
                                "mcrA\tCH4_flux\t+\tecological\tall\tx\n")
    run(BIN / "ghg_env_link.py", "--genes", "per_Gb.tsv", "--metadata", "meta.csv",
        "--hypotheses", "hyp.tsv", "--criteria", ROOT / "validation" / "acceptance_criteria.yaml",
        "--min-samples", "8", "--n-perm", "199", "--n-boot", "100", "--seed", "1",
        "--out", "env.tsv", cwd=tmp_path)
    df = pd.read_csv(tmp_path / "env.tsv", sep="\t").set_index("environment")
    assert df.loc["all", "rho"] == 1.0
    assert df.loc["all", "ci_low"] == 1.0 and df.loc["all", "ci_high"] == 1.0


def test_env_link_bootstrap_resamples_sites_within_each_environment(monkeypatch):
    # every pooled bootstrap replicate keeps every environment with its own number of sites.
    # Unstratified resampling of 12 sites drops the 2-site environment in ~11% of replicates.
    import numpy as np
    sys.path.insert(0, str(BIN))
    import ghg_env_link
    groups = pd.Series(["small"] * 2 + ["big"] * 20)                     # 2 + 10 sites, 2 samples each
    sites = pd.Series(["s0", "s1"] + [f"b{i // 2}" for i in range(20)])
    x = pd.Series(np.arange(22, dtype=float))
    seen = []

    def record(sx, sy, sg):
        seen.append(sg.value_counts().to_dict())
        return 1.0
    monkeypatch.setattr(ghg_env_link, "spearman", record)
    ghg_env_link.bootstrap_ci(x, x, groups, sites, 200, np.random.default_rng(1))
    assert len(seen) == 200
    assert all(c == {"small": 2, "big": 20} for c in seen)


def test_env_link_numeric_sample_ids(tmp_path):
    # samples named 01..08 match the gene table columns (metadata sample read as text, not 1..8)
    ids = [f"{i:02d}" for i in range(1, 9)]
    pd.DataFrame({s: {"mcrA": 10.0 * (i + 1)} for i, s in enumerate(ids)}).rename_axis("gene").to_csv(
        tmp_path / "per_Gb.tsv", sep="\t")
    write(tmp_path / "meta.csv", "sample,environment,site,CH4_flux\n" +
          "".join(f"{s},paddy,{s},{i + 1}\n" for i, s in enumerate(ids)))
    write(tmp_path / "hyp.tsv", "feature\tvariable\texpected_sign\tkind\tscope\trationale\n"
                                "mcrA\tCH4_flux\t+\tecological\tpaddy\tx\n")
    run(BIN / "ghg_env_link.py", "--genes", "per_Gb.tsv", "--metadata", "meta.csv",
        "--hypotheses", "hyp.tsv", "--criteria", ROOT / "validation" / "acceptance_criteria.yaml",
        "--min-samples", "8", "--n-perm", "199", "--n-boot", "50", "--seed", "1",
        "--out", "env.tsv", cwd=tmp_path)
    r = pd.read_csv(tmp_path / "env.tsv", sep="\t").iloc[0]
    assert (r.environment, r.n, r.n_sites, r.rho, r.verdict) == ("paddy", 8, 8, 1.0, "supported")


def test_ghg_report_renders_read_mag_and_env_sections(tmp_path):
    rdir, mdir = tmp_path / "read", tmp_path / "mag"
    rdir.mkdir()
    mdir.mkdir()
    write(tmp_path / "rr.tsv",
          "sample\thost\tstage\treads\tbases\treads_frac_raw\tbases_frac_raw\n"
          "S1\tcow\traw\t100\t200000\t1.0\t1.0\n"
          "S1\tcow\tqc_pass\t90\t190000\t0.9\t0.95\n"
          "S1\tcow\thost_removed\t80\t160000\t0.8\t0.8\n")
    write(rdir / "ghg_reads_summary.tsv",
          "sample\tclean_reads\tclean_bases\tclean_Gb\ttarget_gene_copies\tnon_target_regions\n"
          "S1\t80\t160000\t0.0002\t5\t2\n")
    write(rdir / "ghg_reads_per_Gb.tsv", "gene\tS1\nmcrA\t12500.0\n")
    write(rdir / "ghg_reads_indices.tsv",
          "sample\tCuMMO_pmoA_amoA_per_Gb\tCH4_balance_index\tN2O_reduction_index\n"
          "S1\t0.0\t14.6097\t0.0\n")
    write(tmp_path / "S1.foldback.tsv", "sample\tread_id\tread_len\tfoldback\tpal_start\tpal_end\nS1\tr1\t3000\t1\t1\t3000\n")
    write(mdir / "mag_ghg_genes.tsv",
          "mag\tgtdb_classification\trole\tmcr_carrier\tmethanogen\tmcrA\n"
          "M1\td__Archaea;g__Methanosarcina\t\t1\t1\t1\n")
    write(mdir / "mag_mapping_summary.tsv", "sample\tbinned_pct\tunmapped_pct\tn_mags_detected\nS1\t42.5\t57.5\t1\n")
    write(mdir / "mag_ghg_sample_potential.tsv", "gene_or_flag\tS1\nmethanogen\t42.5\n")
    write(tmp_path / "env.tsv",
          "environment\tfeature\tvariable\tkind\texpected_sign\tn\tn_sites\trho\tci_low\tci_high\tp_perm\tq_bh\tverdict\n"
          "paddy\tmcrA\tCH4_flux\tecological\t+\t12\t4\t0.9\t0.7\t1.0\t0.001\t0.002\tsupported\n")

    # Full mode (reads + MAGs + env)
    run(BIN / "ghg_report.py", "--read-retention", "rr.tsv", "--read-dir", "read",
        "--foldback", "S1.foldback.tsv", "--mag-dir", "mag", "--env-assoc", "env.tsv",
        "--version", "0.6.0", "--out", "report.html", cwd=tmp_path)
    full = (tmp_path / "report.html").read_text(encoding="utf-8")
    for needle in ("<!DOCTYPE html>", "ont-ghg-meta 0.6.0", "Read retention", "Read-level GHG genes",
                   "MAG-level GHG genes", "Environment associations", "42.5", "Methanosarcina", "supported"):
        assert needle in full

    # Read-only mode (no MAGs, no env)
    run(BIN / "ghg_report.py", "--read-retention", "rr.tsv", "--read-dir", "read",
        "--foldback", "S1.foldback.tsv", "--out", "report_reads.html", cwd=tmp_path)
    ro = (tmp_path / "report_reads.html").read_text(encoding="utf-8")
    assert "Read-level GHG genes" in ro and "MAG-level GHG genes" not in ro and "Environment associations" not in ro


def test_ghg_report_keeps_numeric_sample_ids(tmp_path):
    # sample "01" is shown as 01 in every table and chart label, never as 1
    (tmp_path / "read").mkdir()
    write(tmp_path / "rr.tsv", "sample\thost\tstage\treads\tbases\treads_frac_raw\tbases_frac_raw\n"
                               "01\tnone\thost_removed\t80\t160000\t0.8\t0.8\n")
    write(tmp_path / "read" / "ghg_reads_summary.tsv",
          "sample\tclean_reads\tclean_bases\tclean_Gb\ttarget_gene_copies\tnon_target_regions\n"
          "01\t80\t160000\t0.0002\t5\t2\n")
    run(BIN / "ghg_report.py", "--read-retention", "rr.tsv", "--read-dir", "read",
        "--out", "report.html", cwd=tmp_path)
    html = (tmp_path / "report.html").read_text(encoding="utf-8")
    assert html.count('<td class="">01</td>') == 2 and '<td class="">1</td>' not in html
    assert 'text-anchor="end" font-size="11" fill="#43464b">01</text>' in html

