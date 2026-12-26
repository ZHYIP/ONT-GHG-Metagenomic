"""Tests for validation/reanalysis: study selection, read slices, label counts and the independent check.

Run: pytest -q tests/test_reanalysis.py
"""
import gzip
import math
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
REA = ROOT / "validation" / "reanalysis"
sys.path.insert(0, str(REA))
import count_labels as cl             # noqa: E402
import label_check as lc              # noqa: E402
import select_studies as sel          # noqa: E402
import take_reads as tr               # noqa: E402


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
    runs = [run("SRR1002", "b", 7_000_002), run("SRR999", "a", 7_000_000), run("SRR1000", "a", 7_000_003),
            run("SRR1001", "b", 7_000_001), run("SRR1003", "c", 7_000_000)]          # c holds the reads of a again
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


# ---------------------------------------------------------------- reads

def test_cut_gzip_gives_the_complete_records():
    text = "".join(f"@run.{i} x/1\n{'ACGT' * 5}\n+\n{'I' * 20}\n" for i in range(1, 501)).encode()
    whole = gzip.compress(text)
    chunks = lambda b, n=997: [b[i:i + n] for i in range(0, len(b), n)]          # noqa: E731
    assert len(list(tr.fastq_records(chunks(whole)))) == 500
    two = gzip.compress(text[:5000]) + gzip.compress(text[5000:])                # joined members, cut inside a record
    assert [n for n, _ in tr.fastq_records(chunks(two))] == [f"run.{i} x/1" for i in range(1, 501)]
    # stored blocks (level 0) keep the text readable: 20 bytes of gzip and block headers, then the text itself
    raw = gzip.compress(text, compresslevel=0)
    start = raw.index(b"@run.1 ")
    size = len(text.split(b"@run.3 ")[0])                                        # the first two records
    assert [n for n, _ in tr.fastq_records([raw[:start + size + 10]])] == ["run.1 x/1", "run.2 x/1"]
    assert len(list(tr.fastq_records([raw[:start + size - 1]]))) == 1            # the last newline is missing
    with pytest.raises(ValueError):
        list(tr.fastq_records([gzip.compress(b"@a\nACGT\n+\nIII\n")]))


def test_broken_connection_goes_on_at_the_same_byte(monkeypatch):
    data, asked = bytes(range(100)), []

    class Answer:
        status = 206

        def __init__(self, start):
            self.headers, self.left = {"Content-Range": f"bytes {start}-99/100"}, data[start:start + 40]      # cut after 40

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def read(self, n):
            out, self.left = self.left[:n], self.left[n:]
            return out

    def urlopen(req, timeout):
        asked.append(req.get_header("Range"))
        if len(asked) == 2:
            raise ConnectionResetError
        return Answer(int(asked[-1][6:-1]))

    monkeypatch.setattr(tr.urllib.request, "urlopen", urlopen)
    assert b"".join(tr.stream("https://x", 100, chunk=16, wait=0)) == data
    assert asked == ["bytes=0-", "bytes=40-", "bytes=40-", "bytes=80-"]
    with pytest.raises(SystemExit):                      # another file size than in studies.tsv: stop
        list(tr.stream("https://x", 101, wait=0))


# ---------------------------------------------------------------- labels

FUSED = "nirK: B oversize: 858 aa > 540, SwissProt places nirK at 594-855"


def test_classify_every_action():
    al = {"amoA_B": "amoA"}
    assert cl.classify("nirS", None, None, 1, 50) == ("nirS", "kept")
    assert cl.classify(None, None, None, 1, 50) is None
    assert cl.classify("nirS", "non_target", "nirS: A decoy_wins: best SwissProt hit is NirF", 1, 50) == ("nirS", "contradicted")
    assert cl.classify("nirK", "non_target", "nirK: D cross_gene: best SwissProt target is nirS", 1, 50) == ("nirK", "contradicted")
    assert cl.classify("nosZ", "non_target", "nosZ: C low_identity: none", 1, 50) == ("nosZ", "unsupported")
    assert cl.classify("amoA_B", "drop", "amoA_B: E neighbours: 8/10 neighbours not amoA_B", 1, 50, al) == ("amoA", "doubtful")
    assert cl.classify(None, "nirK", "non_target: F unlabelled_target: SwissProt nirK 52%", 1, 50) == ("nirK", "gained")
    # fused entry, nirK at 594-855: 25 of 50 aligned aa inside is enough, 24 is not; the strand does not matter
    assert cl.classify("nirS", "nirS_unresolved", "nirS: U unresolved: no SwissProt nirS >= 40%, 10/10 neighbours nirS, "
                       "none of them proven", 1, 50) == ("nirS", "doubtful")
    hidden = "non_target: F unlabelled_target: SwissProt nirK 34%, complete active site, 912 aa, SwissProt places nirK at 651-910"
    assert cl.classify(None, "nirK;min_aa:832", hidden, 651, 700) == ("nirK", "gained")
    assert cl.classify(None, "nirK;min_aa:832", hidden, 1, 50) is None
    assert cl.classify("nirK", "min_aa:776", FUSED, 569, 618) == ("nirK", "kept")
    assert cl.classify("nirK", "min_aa:776", FUSED, 568, 617) == ("nirK", "contradicted")
    assert cl.classify("nirK", "min_aa:776", FUSED, 700, 651) == ("nirK", "kept")
    # an id that this database does not label, or labels as another gene than the curation judged, is left as it is
    assert cl.classify(None, "non_target", "nirK: C low_identity: x", 1, 50) is None
    assert cl.classify("nirS", "non_target", "nirK: C low_identity: x", 1, 50) == ("nirS", "kept")


def test_every_line_of_the_curation_table_is_understood():
    rel = cl.load_relabel(ROOT / "assets" / "ghg_db_relabel.tsv")
    seen = {}
    for action, reason in rel.values():
        gene = None if reason.startswith("non_target") else reason.split(":")[0]
        at = re.search(r"at (\d+)-(\d+)$", reason) if gene is None else None       # an unlabelled fused entry: inside its gene
        c = cl.classify(gene, action, reason, *(map(int, at.groups()) if at else (1, 1)))
        assert c and c[1] in cl.CLASSES
        seen[c[1]] = seen.get(c[1], 0) + 1
    assert len(rel) == 1389 and seen["gained"] == 410 and seen["unsupported"] == 586 and seen["doubtful"] == 109


def hit(read, entry, pident=90, sstart=1, send=50):
    return f"{read}\t{entry}\t{pident}\t50\t1\t150\t{sstart}\t{send}\t1e-20\t100\t500\t{'ACG' * 50}\n"


@pytest.fixture
def searched(tmp_path):
    """Two samples of one study. s1, original labels: 100 nirS (60 NirF), 100 nirK (20 in the wrong part of a fused
    entry, 10 doubtful), 50 nosZ (10 unsupported); 20 unlabelled nirK. s2: 40 nirS (30 NirF), 50 nirK, 60 nosZ."""
    ids = "S\tnirS\nF\tnirS\nK\tnirK\nU\tnirK\nD\tnirK\nZ\tnosZ\nZc\tnosZ\n"
    (tmp_path / "ncyc.map").write_text(ids)
    (tmp_path / "mcyc.map").write_text("M\tmcrA\n")
    (tmp_path / "al.tsv").write_text("from\tto\namoA_B\tamoA\n")
    (tmp_path / "rel.tsv").write_text(f"id\taction\treason\nF\tnon_target\tnirS: A decoy_wins: NirF\nU\tmin_aa:776\t{FUSED}\n"
                                      "D\tdrop\tnirK: B oversize: 700 aa\nZc\tnon_target\tnosZ: C low_identity: x\n"
                                      "G\tnirK\tnon_target: F unlabelled_target: SwissProt nirK 50%\n")
    (tmp_path / "hits").mkdir()
    plan = {"s1": [("S", 40), ("F", 60), ("K", 70), ("U", 20), ("D", 10), ("Z", 40), ("Zc", 10), ("G", 20), ("other", 5)],
            "s2": [("S", 10), ("F", 30), ("K", 50), ("Z", 60)]}
    for run_, parts in plan.items():
        n, rows = 0, []
        for entry, k in parts:
            for _ in range(k):
                n += 1
                rows.append(hit(f"r{n}", entry, 95 if entry != "F" else 70))
        rows.append(hit("r1", "F"))                                              # a second hit of a read never counts
        with gzip.open(tmp_path / "hits" / f"{run_}.ncyc.tsv.gz", "wt") as fo:
            fo.write("".join(rows))
        (tmp_path / "hits" / f"{run_}.info.tsv").write_text("run\treads\tbases\n" + f"{run_}\t1000\t150000000\n")
    (tmp_path / "studies.tsv").write_text("study\trun\tdatabase\nS01\ts1\tncyc\nS01\ts2\tncyc\nS01\ts3\tncyc\n")
    return tmp_path


def test_count_labels_end_to_end(searched):
    t = searched
    maps = ["--ncyc-map", t / "ncyc.map", "--mcyc-map", t / "mcyc.map", "--relabel", t / "rel.tsv", "--aliases", t / "al.tsv"]
    r = subprocess.run([sys.executable, REA / "count_labels.py", "ids", *maps], check=True, capture_output=True, text=True)
    assert r.stdout.split() == ["D", "F", "G", "K", "M", "S", "U", "Z", "Zc"]
    subprocess.run([sys.executable, REA / "count_labels.py", "count", *maps, "--studies", t / "studies.tsv", "--hits-dir",
                    t / "hits", "--out-dir", t / "out"], check=True, capture_output=True)
    s = pd.read_csv(t / "out" / "samples.tsv", sep="\t").set_index(["run", "gene"])
    cols = ["original", "corrected", "only_contradicted", "with_doubtful"]
    assert s.loc[("s1", "nirS"), cols].tolist() == [100, 40, 40, 40]
    assert s.loc[("s1", "nirK"), cols].tolist() == [100, 100, 100, 90]           # -20 fused, +20 gained; -10 doubtful
    assert s.loc[("s1", "nosZ"), cols].tolist() == [50, 40, 50, 40]
    assert s.loc[("s2", "nirS"), "reported"] == "too few" and s.loc[("s2", "nirK"), "reported"] == "yes"
    assert s.loc[("s1", "nirS"), "log2_change"] == pytest.approx(math.log2(0.4), abs=1e-4)
    i = pd.read_csv(t / "out" / "indices.tsv", sep="\t").set_index("run")
    assert i.loc["s1", "nirS_nirK_original"] == 1.0 and i.loc["s1", "nirS_nirK_corrected"] == 0.4
    assert i.loc["s1", "nosZ_nir_original"] == 0.25 and i.loc["s1", "nosZ_nir_corrected"] == pytest.approx(40 / 140, abs=1e-4)
    # per Gb: 0.15 Gb searched, pseudocount 0.5 per Gb as in bin/ghg_indices.py
    want = math.log2((50 / 0.15 + 0.5) / (200 / 0.15 + 0.5)), math.log2((40 / 0.15 + 0.5) / (140 / 0.15 + 0.5))
    assert i.loc["s1", ["N2O_reduction_index_original", "N2O_reduction_index_corrected"]].tolist() == \
        pytest.approx(want, abs=1e-4)
    assert pd.isna(i.loc["s2", "nirS_nirK_original"]) and i.loc["s2", "nosZ_nir_corrected"] == 1.0
    assert pd.isna(i.loc["s1", "CH4_balance_index_original"])                    # mcrA is in MCycDB only
    st = pd.read_csv(t / "out" / "studies.tsv", sep="\t").set_index("gene")
    assert st.loc["nirS", ["original", "corrected", "reported"]].tolist() == [140, 50, "yes"]
    assert st.loc["nirS", "log2_id80"] == 0.0                                    # the NirF hits here are at 70%
    assert st.loc["nirK", "pairs_flipped"] == "0/1" and st.loc["norB", "reported"] == "too few"
    v = (t / "out" / "verdict.tsv").read_text()
    assert "verdict\tnot enough data" in v and "runs missing\ts3" in v


def rows(changes, gene, n=5):
    return [{"study": f"S{i:02d}", "database": "ncyc", "gene": gene, "reported": "yes", "log2_change": c}
            for i, c in enumerate(changes * (n if len(changes) == 1 else 1), 1)]


def test_decision_rule():
    d = lambda s, k, z, shift=(0.0,), c=None: cl.decide(                         # noqa: E731
        pd.DataFrame(rows(s, "nirS") + rows(k, "nirK") + rows(z, "nosZ")), list(shift), c)[0]
    assert d([-0.10], [0.05], [0.0]) == "small"
    assert d([-0.10], [0.05], [0.0], [0.2]) == "mixed"                           # the index moves more than 10%
    assert d([-0.10, -0.1, -0.1, -0.4, -0.1], [0.05], [0.0]) == "small"          # one study beyond 25%
    assert d([-0.10, -0.1, -0.1, -0.4, -0.4], [0.05], [0.0]) == "mixed"          # two
    assert d([-0.20], [0.05], [0.0]) == "mixed"
    assert d([-0.50], [0.05], [0.0]) == "large for nirS, if the independent check agrees"
    good, bad = {"nirS": (0.10, 0.95)}, {"nirS": (0.40, 0.95)}
    assert d([-0.50], [0.05], [0.0], c=good) == "large for nirS"
    assert d([-0.50], [0.05], [0.0], c=bad) == \
        "mixed: large change for nirS, but the independent check does not support it"
    assert d([-0.10], [0.05], [0.0], []) == "mixed"                              # index not measured: not "small"
    assert d([-0.1] * 4, [0.0], [0.0]) == "not enough data"                      # nirS in four studies only


def test_halves():
    t = lambda n, k: pd.DataFrame({"original": [n], "corrected": [k]}, index=["nirS"])      # noqa: E731
    assert cl.halves_differ(t(200, 160), t(200, 80), "nirS") == "yes"            # 0.8 and 0.4: z = 8.2
    assert cl.halves_differ(t(10, 8), t(10, 4), "nirS") == "no"                  # the same shares, z = 1.8
    assert cl.halves_differ(t(2000, 1800), t(2000, 1500), "nirS") == "no"        # z = 12, but log2 only 0.26
    assert cl.halves_differ(t(50, 50), t(50, 50), "nirS") == "no" and cl.halves_differ(t(0, 0), t(9, 9), "nirS") == "too few"


def test_ranks_and_flips():
    assert cl.spearman([1, 2, 3, 4], [10, 20, 40, 30]) == pytest.approx(0.8)
    assert cl.flipped([1, 2, 3], [3, 2, 1]) == (3, 3) and cl.flipped([1, 1, 2], [1, 2, 3]) == (0, 3)


# ---------------------------------------------------------------- independent check

def test_judge_needs_a_clear_winner():
    m = lc.load_models(REA / "cdd_models.tsv")
    assert m["nirS", "cd20779"] == "target" and m["nirS", "cd20778"] == "look_alike" and m["nirS", "cd20782"] == "unclear"
    assert lc.judge({"cd20779": 825, "cd20781": 463, "cd20777": 144}, "nirS", m) == "target"
    assert lc.judge({"cd20779": 62.7, "cd20778": 606}, "nirS", m) == "look_alike"
    assert lc.judge({"cd20779": 60, "cd20778": 56}, "nirS", m) == "unclear"
    assert lc.judge({"cd20779": 60, "cd20778": 55}, "nirS", m) == "target"
    assert lc.judge({"cd20718": 300}, "nirS", m) == "no_model" and lc.judge({"cd20779": 60}, "nirK", m) == "no_model"


def test_pick_is_fixed_and_draws_removed_reads_together():
    h = pd.DataFrame([{"study": "S01", "run": "x", "qseqid": f"r{i}", "gene": "nirS",
                       "cls": "contradicted" if i % 4 else "unsupported"} for i in range(200)]
                     + [{"study": "S01", "run": "x", "qseqid": "k1", "gene": "nirS", "cls": "kept"}])
    a, b = lc.pick(h, 40), lc.pick(h.sample(frac=1, random_state=3), 40)
    assert a["qseqid"].tolist() == b["qseqid"].tolist() and len(a) == 41
    assert (a["cls"] == "kept").sum() == 1


def test_check_table():
    j = pd.DataFrame([("nirS", "contradicted", "look_alike", "look_alike")] * 9 + [("nirS", "unsupported", "target", "no_model")]
                     + [("nirS", "kept", "target", "unclear")] * 4, columns=["gene", "cls", "entry", "read"])
    s = lc.summary(j).set_index(["level", "group"])
    assert s.loc[("entry", "removed"), ["reads", "look_alike", "target", "confirmed"]].tolist() == [10, 9, 1, 0.1]
    assert s.loc[("entry", "kept"), "confirmed"] == 1.0 and s.loc[("read", "kept"), "unclear"] == 4
    lo, hi = lc.wilson(1, 10)
    assert (round(lo, 3), round(hi, 3)) == (0.018, 0.404)


# ---------------------------------------------------------------- the committed choice

def test_committed_studies_follow_the_rules():
    papers = sel.read(REA / "considered.tsv")
    assert len(papers) == 198 and [int(p["order"]) for p in papers] == list(range(1, 199))
    keys = [sel.draw_key(p["doi"], p["pmcid"]) for p in papers]
    assert keys == sorted(keys)
    for p in papers:
        p["verdict"] = "pass" if p["decision"] in ("in", "passes, not drawn") else "out"
    taken, _ = sel.draw(papers)
    assert [p["study"] for p in taken] == [f"S{i:02d}" for i in range(1, 11)]
    assert sum(p["decision"] == "in" for p in papers) == 10
    runs = pd.read_csv(REA / "studies.tsv", sep="\t")
    assert runs.groupby("study").size().tolist() == [6] * 10 and runs["sample"].is_unique and runs["md5"].is_unique
    assert (runs["read_pairs"] >= 5_000_000).all() and (runs["read_len"] >= 100).all()
    drawn = {p["study"]: p for p in taken}
    for r in runs.itertuples():
        p = drawn[r.study]
        assert (r.doi, r.accession, r.environment, r.database) == (p["doi"], p["accession"], p["environment"], p["database"])
        assert r.url.endswith(f"/{r.run}_1.fastq.gz")


def test_committed_result_follows_from_its_tables():
    d = Path(cl.__file__).resolve().parent / "outcome"
    s, i, c = [pd.read_csv(d / f"{n}.tsv", sep="\t") for n in ("studies", "indices", "check")]
    shift = (i["N2O_reduction_index_corrected"] - i["N2O_reduction_index_original"]).abs().groupby(i["study"]).median()
    c = c[c["level"] == "entry"].set_index(["gene", "group"])["confirmed"]
    text, med, idx = cl.decide(s, shift.tolist(), {g: (c[g, "removed"], c[g, "kept"]) for g in cl.MAIN})
    assert text == "large for nirS"
    assert {g: round(v, 2) for g, v in med.items()} == {"nirS": 1.69, "nirK": 0.37, "nosZ": 0.82} and round(idx, 2) == 0.19
    assert len(i) == 60 and len(pd.read_csv(d / "searches.tsv", sep="\t")) == 78
    # S08 nirS by hand: 20 kept + 35 doubtful = 55 of 574 reads; log2(55 / 574) = -3.38
    x = s[(s["study"] == "S08") & (s["database"] == "ncyc") & (s["gene"] == "nirS")].iloc[0]
    assert (x["original"], x["corrected"]) == (574, 55) and round(x["log2_change"], 2) == -3.38
    # the check table is the summary of the judged reads
    t = lc.summary(pd.read_csv(d / "judged.tsv", sep="\t")).set_index(["level", "gene", "group"])["target"]
    assert (t["entry", "nirS", "removed"], t["entry", "nirK", "kept"], t["entry", "nosZ", "removed"]) == (3, 286, 212)
