"""Read-level guild call (bin/ghg_read_guilds.py, validation/scripts/guild_loo.py) and its references. Answers worked out by hand."""
import csv
import gzip
import random
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
S = ROOT / "validation" / "scripts"
G = ROOT / "validation" / "guilds"
sys.path[:0] = [str(S), str(ROOT / "bin")]
import guild_loo as loo            # noqa: E402
import ghg_read_guilds as rg       # noqa: E402
import score_guilds as sg          # noqa: E402

REFS = ("ref_id\tgene\tguild\tlineage\tholdout_unit\torganism\tlength_aa\tsource\n"
        "M1\tmcrA\tmethanogen\tMa\tMa\to\t9\ts\nM2\tmcrA\tmethanogen\tMb\tMb\to\t9\ts\n"
        "A1\tmcrA\tanme\tANME-1\tMp\to\t9\ts\nA2\tmcrA\tanme\tANME-1\tMq\to\t9\ts\n"
        "C1\tnosZ\tclade_I\tPa\tPa\to\t9\ts\nC2\tnosZ\tclade_II\tWo\tWo\to\t9\ts\n")
CALLS = ("sample\tread_id\tqstart\tqend\tgene\tsseqid\tpident\tbitscore\tcounted\tnote\n"
         "S1\tr1\t3\t8\tmcrA\tx\t90\t500\t1\t\n"          # resolved methanogen
         "S1\tr1\t11\t14\tnosZ\tx\t90\t400\t1\t\n"        # second gene on the same read: clade_II
         "S1\tr2\t1\t4\tmcrA\tx\t90\t500\t1\t\n"          # margin 0.05: unresolved
         "S1\tr3\t1\t4\tmcrA\tx\t90\t500\t0\tpartial\n"   # not counted: no guild
         "S1\tr4\t1\t4\tnirK\tx\t90\t500\t1\t\n"          # another gene: no guild
         "S2\tr1\t1\t4\tmcrA\tx\t90\t500\t1\t\n")         # no hit on a reference: unresolved
HITS = ("S1|r1|3|8|mcrA\tM1\t80\t2\t500\nS1|r1|3|8|mcrA\tM2\t90\t2\t600\nS1|r1|3|8|mcrA\tA1\t70\t2\t450\n"
        "S1|r1|3|8|mcrA\tC1\t70\t2\t900\n"                # a reference of the other gene does not count
        "S1|r1|11|14|nosZ\tC2\t80\t1\t400\n"
        "S1|r2|1|4|mcrA\tA1\t80\t1\t400\nS1|r2|1|4|mcrA\tM1\t80\t1\t380\n")


@pytest.fixture
def d(tmp_path):
    (tmp_path / "refs.tsv").write_text(REFS)
    (tmp_path / "calls.tsv").write_text(CALLS)
    (tmp_path / "hits.tsv").write_text(HITS)
    return tmp_path


def run(d, *args):
    return subprocess.run([sys.executable, str(ROOT / "bin" / "ghg_read_guilds.py"), *map(str, args)], cwd=d, capture_output=True, text=True)


def test_segments_are_the_counted_intervals(d):
    with gzip.open(d / "r.fastq.gz", "wt") as fh:
        for name, seq in (("r1 runid=1", "AACCCGGGTTTTAAC"), ("r2", "GATTACA"), ("r3", "TTTTT"), ("r4", "CCCCC")):
            fh.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")
    r = run(d, "segments", "--calls", "calls.tsv", "--reads", "r.fastq.gz", "--sample", "S1", "--out", "s.fa")
    assert r.returncode == 0, r.stderr
    assert (d / "s.fa").read_text() == (">S1|r1|3|8|mcrA\nCCCGGG\n>S1|r1|11|14|nosZ\nTTAA\n>S1|r2|1|4|mcrA\nGATT\n")
    # a counted read missing from the FASTQ stops the step
    (d / "short.fastq").write_text("@r1\nAACCCGGGTTTTAAC\n+\nIIIIIIIIIIIIIII\n")
    r = run(d, "segments", "--calls", "calls.tsv", "--reads", "short.fastq", "--sample", "S1", "--out", "s2.fa")
    assert r.returncode != 0 and "r2" in r.stderr


def test_call_table_and_totals(d):
    r = run(d, "call", "--calls", "calls.tsv", "--hits", "hits.tsv", "--refs", "refs.tsv", "--margin", "0.1", "--samples", "S0")
    assert r.returncode == 0, r.stderr
    rows = gzip.open(d / "ghg_reads_guild_calls.tsv.gz", "rt").read().splitlines()
    assert rows == ["sample\tread_id\tqstart\tqend\tgene\tguild\tbest_guild\tmargin",
                    "S1\tr1\t3\t8\tmcrA\tmethanogen\tmethanogen\t0.2500",      # 1 - 450/600
                    "S1\tr1\t11\t14\tnosZ\tclade_II\tclade_II\t1.0000",        # no hit of another guild
                    "S1\tr2\t1\t4\tmcrA\tunresolved\tanme\t0.0500",            # 1 - 380/400
                    "S2\tr1\t1\t4\tmcrA\tunresolved\t\t0.0000"]
    got = {(r["sample"], r["gene"], r["guild"]): int(r["copies"])
           for r in csv.DictReader(open(d / "ghg_reads_guilds.tsv"), delimiter="\t")}
    assert len(got) == 3 * 6                                                    # every guild listed for every sample
    assert {k: v for k, v in got.items() if v} == {("S1", "mcrA", "methanogen"): 1, ("S1", "mcrA", "unresolved"): 1,
                                                  ("S1", "nosZ", "clade_II"): 1, ("S2", "mcrA", "unresolved"): 1}
    # totals are the counted copies: S1 mcrA 2, nosZ 1; S2 mcrA 1; S0 none
    assert sum(v for (s, g, _), v in got.items() if (s, g) == ("S1", "mcrA")) == 2
    assert sum(v for (s, _, _), v in got.items() if s == "S0") == 0


def test_only_guilds_that_passed_their_test_are_named(d):
    """R47: a guild outside --named is unresolved in the counts, and the calls table still shows it as the best one."""
    r = run(d, "call", "--calls", "calls.tsv", "--hits", "hits.tsv", "--refs", "refs.tsv", "--margin", "0.1", "--named", "anme,clade_II")
    assert r.returncode == 0, r.stderr
    rows = [x.split("\t") for x in gzip.open(d / "ghg_reads_guild_calls.tsv.gz", "rt").read().splitlines()[1:]]
    assert [x[5:8] for x in rows] == [["unresolved", "methanogen", "0.2500"], ["clade_II", "clade_II", "1.0000"],
                                      ["unresolved", "anme", "0.0500"], ["unresolved", "", "0.0000"]]
    listed = {(r["gene"], r["guild"]) for r in csv.DictReader(open(d / "ghg_reads_guilds.tsv"), delimiter="\t")}
    assert listed == {("mcrA", "anme"), ("mcrA", "unresolved"), ("nosZ", "clade_II"), ("nosZ", "unresolved")}
    r = run(d, "call", "--calls", "calls.tsv", "--hits", "hits.tsv", "--refs", "refs.tsv", "--margin", "0.1", "--named", "anme,cladeII")
    assert r.returncode != 0 and "cladeII" in r.stderr


def test_the_pipeline_names_the_guilds_that_reached_their_marks():
    """The committed scores of both panel runs against the pass marks of validation/guilds/README.md, section 5."""
    marks = {"clade_I": (0.90, 0.20, 1), "clade_II": (0.90, 0.20, 1), "methanogen": (0.95, 0.50, 1), "anme": (0.90, 0.50, 5), "alkane_oxidiser": (0.90, 0.50, 5)}
    passed = set()
    for run_ in ("scored_env", "scored_anme"):
        for r in csv.DictReader(open(G / run_ / "guild_score.tsv"), delimiter="\t"):
            acc, unresolved, genomes = marks[r["guild"]]
            if r["genus_in_refs"] == "all" and int(r["genomes"]) >= genomes:
                assert float(r["accuracy_resolved"]) >= acc and float(r["share_unresolved"]) <= unresolved, r
                passed.add(r["guild"])
    named = re.search(r"ghg_guilds\s*=\s*'([^']+)'", (ROOT / "nextflow.config").read_text()).group(1)
    assert set(named.split(",")) == passed == {"methanogen", "anme", "clade_I", "clade_II"}


def test_committed_anme_score_follows_from_the_committed_calls(tmp_path):
    a = G / "scored_anme"
    r = subprocess.run([sys.executable, str(S / "score_guilds.py"), "--calls", str(a / "anme_v1.guild_calls.tsv.gz"), "--truth", str(a / "truth.tsv"),
                        "--panel", str(G / "anme_panel_v1.tsv"), "--out", str(tmp_path / "s.tsv")], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert (tmp_path / "s.tsv").read_text() == (a / "guild_score.tsv").read_text()
    # how many true genes the pipeline counted at all: 70 of 70 ANME, 1 of 64 alkane oxidiser
    guild = {r["genome"]: r["guild"] for r in csv.DictReader(open(G / "anme_panel_v1.tsv"), delimiter="\t")}
    counted = {r["read_id"] for r in csv.DictReader(gzip.open(a / "anme_v1.guild_calls.tsv.gz", "rt"), delimiter="\t")}
    true = [(guild[r["contig"].split("__")[0]], r["read_id"]) for r in csv.DictReader(open(a / "truth.tsv"), delimiter="\t")]
    assert {g: (sum(x == g and read in counted for x, read in true), sum(x == g for x, _ in true)) for g in set(guild.values())} == {
        "anme": (70, 70), "alkane_oxidiser": (1, 64)}


def test_real_mock_calls_are_as_reported():
    for mock, copies in (("msa1002", 50), ("msa1003", 26)):
        rows = list(csv.DictReader(gzip.open(G / "real_mocks" / f"{mock}.guild_calls.tsv.gz", "rt"), delimiter="\t"))
        assert [(r["gene"], r["guild"]) for r in rows] == [("nosZ", "clade_I")] * copies
        assert round(min(float(r["margin"]) for r in rows), 2) == 0.46
    assert not [r for r in rg.read_refs(ROOT / "assets" / "ghg_guild_refs.tsv").values() if "Pseudomonas" in r["organism"]]


def test_hits_of_an_unknown_segment_stop_the_call(d):
    (d / "hits.tsv").write_text("S1|r3|1|4|mcrA\tM1\t80\t2\t500\n")
    r = run(d, "call", "--calls", "calls.tsv", "--hits", "hits.tsv", "--refs", "refs.tsv", "--margin", "0.1")
    assert r.returncode != 0 and "not in the calls table" in r.stderr


def test_decide_edges():
    assert rg.decide({"a": 100, "b": 80}, 0.2) == ("a", "a", pytest.approx(0.2))
    assert rg.decide({"a": 100, "b": 81}, 0.2)[0] == "unresolved"
    assert rg.decide({"b": 100, "a": 100}, 0) == ("unresolved", "a", 0.0)       # a tie is never resolved
    assert rg.decide({}, 0) == ("unresolved", "", 0.0)


def test_hold_out_leaves_out_the_own_unit_or_lineage(d):
    refs = rg.read_refs(d / "refs.tsv")
    hits = [dict(zip(rg.HIT_COLS, x)) for x in (("A1|0|10", "A1", 99, 9, 900), ("A1|0|10", "A2", 80, 9, 500), ("A1|0|10", "M1", 70, 9, 450))]
    assert loo.collect(hits, refs, refs, "holdout_unit", 1.0) == {"A1|0|10": {"anme": 500, "methanogen": 450}}
    assert loo.collect(hits, refs, refs, "lineage", 1.0) == {"A1|0|10": {"methanogen": 450}}
    # way (a): only hits within 10 % of the best remaining score are in the pipeline's table; 450 = 0.9 * 500 stays
    assert loo.collect(hits, refs, refs, "holdout_unit", 0.10) == {"A1|0|10": {"anme": 500, "methanogen": 450}}
    assert loo.collect(hits, refs, refs, "holdout_unit", 0.09) == {"A1|0|10": {"anme": 500}}


def test_shares_and_margin_rule(monkeypatch):
    # unit a: 10 fragments, 5 resolved, 4 correct; unit b: 10, 10, 10; unit c: none resolved
    units = {"a": [10, 5, 4], "b": [10, 10, 10], "c": [10, 0, 0]}
    acc, unresolved = loo.shares(units)
    assert acc == pytest.approx(0.9) and unresolved == pytest.approx((0.5 + 0 + 1) / 3)
    monkeypatch.setattr(loo, "MIN_UNITS", 1)
    table = {m: {("mcrA", "anme"): {"u": [10, 10, c]}, ("nosZ", "clade_I"): {"u": [10, 10, z]}}
             for m, c, z in ((0.0, 9, 8), (0.1, 10, 9), (0.2, 10, 9))}
    assert loo.choose(table, [0.0, 0.1, 0.2]) == {"mcrA": (0.1, True), "nosZ": (0.1, False)}


def test_errors_and_codons():
    assert loo.with_errors("ACGT" * 5, 0, random.Random(1)) == "ACGT" * 5
    assert abs(len(loo.with_errors("ACGT" * 2500, 10, random.Random(1))) - 10000) < 150   # insertions balance deletions
    assert {k: len(v) for k, v in loo.CODONS.items() if k in "MWL*"} == {"M": 1, "W": 1, "L": 6, "*": 3}


def test_reference_files_agree_and_hold_no_validation_genus():
    refs = rg.read_refs(ROOT / "assets" / "ghg_guild_refs.tsv")
    fasta = loo.read_fasta(ROOT / "assets" / "ghg_guild_refs.faa")
    assert list(fasta) == list(refs) and all(len(fasta[k]) == int(r["length_aa"]) for k, r in refs.items())
    n = {}
    for r in refs.values():
        n[r["gene"], r["guild"]] = n.get((r["gene"], r["guild"]), 0) + 1
    assert n == {("mcrA", "methanogen"): 51, ("mcrA", "anme"): 16, ("mcrA", "alkane_oxidiser"): 15,
                 ("nosZ", "clade_I"): 34, ("nosZ", "clade_II"): 42, ("nosZ", "haloarchaea"): 5}
    panel = {r["genome"].split("_")[0] for r in csv.DictReader(open(ROOT / "validation/panels/kofam_truth_v1.tsv"), delimiter="\t")}
    genera = {w for r in refs.values() for w in r["organism"].replace("Candidatus ", "").split()[:1]}
    assert not panel & genera
    assert not [r["organism"] for r in refs.values() if "nitratireducens" in r["organism"]]


def test_left_out_references_do_not_count(d):
    (d / "panel.tsv").write_text("genome\trefs_left_out\nx\tM2,A1\ny\t-\n")
    r = run(d, "call", "--calls", "calls.tsv", "--hits", "hits.tsv", "--refs", "refs.tsv", "--margin", "0.1", "--leave-out", "panel.tsv")
    assert r.returncode == 0, r.stderr
    rows = [x.split("\t") for x in gzip.open(d / "ghg_reads_guild_calls.tsv.gz", "rt").read().splitlines()[1:]]
    # r1 mcrA has M1 left; r2 mcrA had A1 400 and M1 380, and now M1 alone
    assert [x[5] for x in rows] == ["methanogen", "clade_II", "methanogen", "unresolved"]
    (d / "panel.tsv").write_text("genome\trefs_left_out\nx\tQ9\n")
    r = run(d, "call", "--calls", "calls.tsv", "--hits", "hits.tsv", "--refs", "refs.tsv", "--margin", "0.1", "--leave-out", "panel.tsv")
    assert r.returncode != 0 and "Q9" in r.stderr


def test_panel_table_fits_the_references():
    refs = rg.read_refs(ROOT / "assets" / "ghg_guild_refs.tsv")
    rows = list(csv.DictReader(open(G / "env_panels_v1.tsv"), delimiter="\t"))
    drop = rg.left_out(G / "env_panels_v1.tsv")
    assert len(rows) == 32 and len(drop) == 6 and drop <= set(refs)
    assert {r["guild"] for r in rows} <= {r["guild"] for r in refs.values()} | {"disputed"}

    def two(name):
        return name.replace("Candidatus ", "").replace("_", " ").split()[:2]
    kept = [r for k, r in refs.items() if k not in drop]
    for r in rows:
        same_gene = [two(x["organism"]) for x in kept if x["gene"] == r["gene"]]
        assert two(r["genome"]) not in same_gene, r["genome"]                       # no species of a panel is left
        genus = two(r["genome"])[0] in [x[0] for x in same_gene] or r["genome"] in (
            "Azospira_restricta", "Methanoperedens_sp_BLZ2")     # references named Dechlorosoma, and by family (ANME-2d)
        assert ("yes" if genus else "no") == r["genus_in_refs"], r["genome"]


def test_exact_interval():
    # 10 of 10: low = 0.025 ** (1/10); 0 of 10 is its mirror; 9 of 10: published Clopper-Pearson limits
    assert sg.exact_interval(10, 10) == (pytest.approx(0.025 ** 0.1), 1.0)
    assert sg.exact_interval(0, 10) == (0.0, pytest.approx(1 - 0.025 ** 0.1))
    assert sg.exact_interval(9, 10) == (pytest.approx(0.5550, abs=1e-4), pytest.approx(0.9975, abs=1e-4))
    assert sg.exact_interval(0, 0) == ("", "")


def test_score_table(tmp_path):
    head = "sample\tread_id\tqstart\tqend\tgene\tguild\tbest_guild\tmargin\n"
    calls = [("r1", "methanogen"), ("r2", "methanogen"), ("r3", "unresolved"), ("r4", "anme"),    # genome Ga: 4, 3, 2
             ("r5", "anme"),                                                                    # genome Gb: 1, 1, 0
             ("r6", "clade_I"), ("r7", "methanogen"), ("r8", "methanogen")]                     # disputed, chimera, no truth
    gene = {"r6": "nosZ"}
    (tmp_path / "c.tsv").write_text(head + "".join(f"S\t{r}\t1\t9\t{gene.get(r, 'mcrA')}\t{g}\t{g}\t0.3\n" for r, g in calls))
    truth = [("r1", "Ga"), ("r2", "Ga"), ("r3", "Ga"), ("r4", "Ga"), ("r5", "Gb"), ("r6", "Gd"), ("r7", "Ga"), ("r7", "Gb")]
    (tmp_path / "t.tsv").write_text("sample\tread_id\tgene\tcontig\tgene_start\tgene_end\tcovered_frac\n"
                                    + "".join(f"S\t{r}\t{gene.get(r, 'mcrA')}\t{g}__N1.1\t1\t9\t1\n" for r, g in truth))
    (tmp_path / "p.tsv").write_text("genome\tgene\tguild\tbasis\tgenus_in_refs\trefs_left_out\nGa\tmcrA\tmethanogen\tb\tno\t-\n"
                                    "Gb\tmcrA\tmethanogen\tb\tyes\t-\nGd\tnosZ\tdisputed\tb\tno\t-\n")
    r = subprocess.run([sys.executable, str(S / "score_guilds.py"), "--calls", "c.tsv", "--truth", "t.tsv", "--panel", "p.tsv",
                        "--out", "o.tsv"], cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rows = {x["genus_in_refs"]: x for x in csv.DictReader(open(tmp_path / "o.tsv"), delimiter="\t")}
    cols = ("genomes", "genomes_right", "copies", "resolved", "correct", "accuracy_resolved", "share_unresolved")
    assert [rows["all"][c] for c in cols] == ["2", "1", "5", "4", "2", "0.5000", "0.2000"]
    assert [rows["no"][c] for c in cols] == ["1", "1", "4", "3", "2", "0.6667", "0.2500"]
    assert [rows["yes"][c] for c in cols] == ["1", "0", "1", "1", "0", "0.0000", "0.0000"]
    assert r.stdout.splitlines() == ["not scored: 1 mcrA (no truth)", "not scored: 1 mcrA (several genomes)",
                                     "not scored: 1 nosZ (disputed genome, called clade_I)"]


def test_anme_panel_takes_the_first_different_genomes_of_a_lineage():
    """Rules 4 of validation/guilds/README.md 5a and 2 of 5b: order kept; near-identical genes, incomplete genes and wrongly named genomes passed over."""
    import pick_anme_panel as pick
    rows = [dict(lineage="ANME-1", assembly=f"GCA_{i}.1") for i in range(10)]
    name = pick.genome_name
    found = {name(r): [(900.0, "p", c * 500)] for r, c in zip(rows, "KABCDEFGHI")}
    found[name(rows[1])] = []                                                      # no gene
    found[name(rows[2])] = [(900.0, "p", "B" * 479)]                               # cut off
    found[name(rows[3])] = [(950.0, "p", "X" * 100), (900.0, "q", "C" * 500)]      # the best complete one counts
    found[name(rows[4])] = [(900.0, "p", "C" * 500)]                               # as rows[3]
    support = {name(r): 60.0 for r in rows} | {name(rows[5]): 59.9, name(rows[6]): None}   # None: nothing to compare with
    taken = ["K" * 500]                                                            # known from another panel
    n = pick.walk(rows, found, support, taken, lambda q, others: 95.0 if q in others else 94.9)
    assert [r["verdict"] for r in rows] == ["same as one taken", "no gene", "no complete gene", "taken", "same as one taken",
                                            "genome is not of this lineage"] + ["taken"] * 4
    assert n == 5 and len(taken) == 7 and rows[3]["gene_copies"] == 2 and rows[3]["best_gene_aa"] == 500 and rows[6]["lineage_aai"] == "-"
    paralogues = {name(rows[0]): [(9.0, "p", "A" * 500), (8.0, "q", "B" * 500)], name(rows[1]): [(9.0, "p", "B" * 500)]}
    pick.walk(rows[:2], paralogues, {}, [], lambda q, others: 95.0 if q in others else 0.0)
    assert rows[1]["verdict"] == "same as one taken"                               # compared with every gene of a genome, not only its best
    more = [dict(lineage="ANME-1", assembly="GCA_10.1")]
    assert pick.walk(rows[3:5] + rows[6:] + more, found, {}, [], lambda q, o: 0.0) == 5 and more[0]["verdict"] == "not needed"


def test_a_genome_is_supported_by_its_lineage_from_another_project_only():
    import pick_anme_panel as pick
    rows = [dict(lineage=x, bioproject=p, assembly=a + ".1") for x, p, a in (("A", "P1", "g1"), ("A", "P1", "g2"), ("A", "P2", "g3"), ("B", "P3", "g4"))]
    aai = {("A_g1", "A_g2"): 95.0, ("A_g1", "A_g3"): 57.0, ("A_g2", "A_g1"): 95.0, ("A_g3", "A_g1"): 58.0, ("A_g1", "B_g4"): 79.0}
    assert pick.lineage_support(rows, aai) == {"A_g1": 57.0, "A_g2": 0.0, "A_g3": 58.0, "B_g4": None}


def test_wgs_master_names_every_contig():
    import pick_anme_panel as pick
    assert pick.wgs_contigs("LOCUS x\nWGS         JAOQIL010000009-JAOQIL010000011\nORIGIN") == ["JAOQIL010000009", "JAOQIL010000010", "JAOQIL010000011"]
    assert pick.wgs_contigs("WGS  ABCD02000001") == ["ABCD02000001"]


def test_panel_table_leaves_near_identical_references_out_for_every_genome():
    import pick_anme_panel as pick
    refs = [dict(ref_id=i, lineage=x, seq=s) for i, x, s in (("r1", "ANME-2a", "A"), ("r2", "ANME-1", "B"), ("r3", "Syntropharchaeum", "C"), ("r4", "ANME-1", "D"))]
    taken = [("g1", "ANME-2ab", "anme", ["A"]), ("g2", "ANME-1", "anme", ["x", "B"]), ("g3", "Syntropharchaeales", "alkane_oxidiser", ["y"])]
    rows = list(pick.guild_rows(taken, refs, lambda p, seqs: [95.0 if s == p else 94.9 for s in seqs]))
    assert rows == [["g1", "mcrA", "anme", "ANME-2ab", "no", "r1"], ["g2", "mcrA", "anme", "ANME-1", "yes", "r2"],
                    ["g3", "mcrA", "alkane_oxidiser", "Syntropharchaeales", "yes", "-"]]
