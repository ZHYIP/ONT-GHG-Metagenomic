"""Tests for validation/reanalysis: study selection, read slices, label counts and the independent check.

Run: pytest -q tests/test_reanalysis.py
"""
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REA = ROOT / "validation" / "reanalysis"
sys.path.insert(0, str(REA))
import select_studies as sel          # noqa: E402


# ---------------------------------------------------------------- study selection

def test_draw_order_is_the_md5_of_seed_and_doi():
    # expected values from: printf '20261223|10.1000/a' | md5sum
    assert sel.draw_key("10.1000/a") == "c9aa64a84b6bd217eec55cdbdc579252"
    assert sel.draw_key("10.1000/A") == sel.draw_key("10.1000/a")
    assert sel.draw_key("", "PMC7") == "f212d998a4b15a31992e1d49e2c88655"


def run(acc, sample="s", n=6_000_000, bp=None, **kw):
    r = {"run_accession": acc, "sample_accession": sample, "library_strategy": "WGS", "library_source": "METAGENOMIC",
         "library_layout": "PAIRED", "instrument_platform": "ILLUMINA", "read_count": str(n),
         "base_count": str(bp if bp is not None else n * 300),
         "fastq_ftp": f"ftp.sra.ebi.ac.uk/x/{acc}_1.fastq.gz;ftp.sra.ebi.ac.uk/x/{acc}_2.fastq.gz"}
    return {**r, **kw}


def test_usable_runs():
    assert sel.usable(run("SRR1"))
    assert sel.usable(run("SRR1", n=5_000_000)) and not sel.usable(run("SRR1", n=4_999_999))
    assert sel.usable(run("SRR1", bp=6_000_000 * 200)) and not sel.usable(run("SRR1", bp=6_000_000 * 198))
    assert not sel.usable(run("SRR1", library_strategy="AMPLICON"))
    assert not sel.usable(run("SRR1", library_source="METATRANSCRIPTOMIC"))
    assert not sel.usable(run("SRR1", library_layout="SINGLE"))
    assert not sel.usable(run("SRR1", instrument_platform="OXFORD_NANOPORE"))
    assert not sel.usable(run("SRR1", fastq_ftp="ftp.sra.ebi.ac.uk/x/SRR1.fastq.gz"))
    assert not sel.usable(run("SRR1", read_count="", base_count="", fastq_ftp=""))


def test_one_run_per_sample_then_six_evenly_spaced():
    runs = [run("SRR1002", "b"), run("SRR999", "a"), run("SRR1000", "a"), run("SRR1001", "b")]
    assert [r["run_accession"] for r in sel.one_per_sample(runs)] == ["SRR999", "SRR1001"]
    assert sel.evenly(list(range(6))) == [0, 1, 2, 3, 4, 5]
    assert sel.evenly(list(range(7))) == [0, 1, 2, 4, 5, 6]          # floor((i + 0.5) * 7 / 6)
    assert sel.evenly(list(range(12))) == [1, 3, 5, 7, 9, 11]
    assert sel.evenly(list(range(60))) == [5, 15, 25, 35, 45, 55]


def test_paragraphs_leave_the_references_out():
    root = ET.fromstring("<article><front><article-meta><title-group><article-title>T</article-title></title-group>"
                         "<abstract><p>We used <i>NCycDB</i>.</p></abstract></article-meta></front>"
                         "<body><sec><title>Methods</title><sec><title>Reads</title><p>DIAMOND  against\nNCyc.</p></sec>"
                         "</sec></body><back><ref-list><ref><mixed-citation>NCycDB: a database</mixed-citation></ref>"
                         "</ref-list></back></article>")
    assert sel.paragraphs(root) == [("", "T"), ("Abstract", "We used NCycDB."), ("Methods", "Methods"),
                                    ("Methods > Reads", "Reads"), ("Methods > Reads", "DIAMOND against NCyc.")]


def test_data_statements_keep_their_heading_and_results_lose_their_digits():
    root = ET.fromstring("<article><front><custom-meta><meta-name>Data Availability</meta-name>"
                         "<meta-value>PRJNA1</meta-value></custom-meta></front><back><notes><title>Data</title><p>x</p></notes>"
                         "<notes notes-type='data-availability'><p>y</p></notes></back></article>")
    assert sel.paragraphs(root) == [("Data Availability", "PRJNA1"), ("Data", "Data"), ("Data", "x"),
                                    ("data-availability", "y")]
    assert sel.readable("Methods > Reads", "NCycDB hits, E < 1e-5") == "NCycDB hits, E < 1e-5"
    assert sel.readable("Methods > Reads", "DNA was extracted") == ""
    assert sel.readable("Data availability", "reads are in PRJNA123") == "reads are in PRJNA123"
    assert sel.readable("Results > Metagenomic data", "nirS (NCycDB) rose by 35%") == "nirS (NCycDB) rose by ##%"
    assert sel.readable("Results > Metagenomic data", "nirS rose by 35%") == ""


def test_database_and_gene_names():
    for s in ("NCycDB", "the NCyc database", "MCycDB_2021", "N-CycDB", "NCycProfiler.PL"):
        assert sel.DATABASE.search(s), s
    for s in ("mcyC gene", "Ncycle", "cyclone", "NCyclic"):
        assert not sel.DATABASE.search(s), s
    for s in ("nirS-type", "nosZI", "pmoABC", "pmoCAB", "amoCAB", "mcrABG", "NirK"):
        assert sel.GENE.search(s), s
    for s in ("nirB", "pmoC", "amoB", "narG"):
        assert not sel.GENE.search(s), s


def paper(order, env, acc, verdict="pass"):
    return {"order": str(order), "environment": env, "accession": acc, "verdict": verdict}


def test_draw_takes_ten_with_three_per_environment():
    # 1-5 soil (3 taken, 2 wait), 6 reuses the data of 1, 7 fails, 8-10 water, 11-13 sediment, 14 manure: the tenth
    papers = [paper(i, "soil", f"P{i}") for i in range(1, 6)] + [paper(6, "water", "P1"), paper(7, "water", "P7", "out")]
    papers += [paper(i, "water", f"P{i}") for i in (8, 9, 10)] + [paper(i, "sediment", f"P{i}") for i in (11, 12, 13)]
    papers += [paper(14, "manure", "P14"), paper(15, "manure", "P15"), paper(16, "manure", "", "not read")]
    taken, must_read = sel.draw(papers)
    assert [p["order"] for p in taken] == ["1", "2", "3", "8", "9", "10", "11", "12", "13", "14"]
    assert len(must_read) == 14
    # without the manure studies the pool ends at nine: the first waiting soil study fills the tenth place
    taken, must_read = sel.draw(papers[:13])
    assert [p["order"] for p in taken] == ["1", "2", "3", "4", "8", "9", "10", "11", "12", "13"]
    assert len(must_read) == 13
