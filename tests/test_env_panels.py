"""Environment panels (validation/panels/env_*_v1.tsv): genome rule, depth rule, depth column of the builder, read origins."""
import argparse
import math
import random
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
VAL = ROOT / "validation" / "scripts"
PANELS = ROOT / "validation" / "panels"
sys.path.insert(0, str(VAL))
import build_sim_panel as b        # noqa: E402
import make_env_panels as m        # noqa: E402


def asm(acc, sp, tax, cat="reference genome", status="Complete Genome", fromtype=""):
    return {"assemblyaccession": acc, "speciesname": sp, "speciestaxid": tax, "refseq_category": cat, "assemblystatus": status, "fromtype": fromtype}


def test_genome_rule_order():
    t = "assembly from type material"
    ds = [asm("GCF_9.1", "A a", "1", fromtype=t), asm("GCF_10.1", "A b", "2", fromtype=t), asm("GCF_2.1", "A c", "3"),
          asm("GCF_1.1", "A d", "4", cat="na", fromtype=t), asm("GCA_3.1", "A e", "5", cat="na"), asm("GCF_5.1", "A f", "6", fromtype=t)]
    # A f is an earlier panel's species: last although it is the best otherwise. 9 before 10: numbers, not text
    assert [d["speciesname"][-1] for d in sorted(ds, key=lambda d: m.sort_key(d, {"6"}))] == list("abcdef")
    assert m.tier(asm("GCF_1.1", "A a", "1", status="Scaffold")) is None
    assert m.tier(asm("GCA_1.1", "Nitrospirales bacterium", "1", cat="na")) is None
    assert m.genome_name("Candidatus Nitrospira bockiana (bacteria)") == "Nitrospira_bockiana"
    assert m.genome_name("Nitrospira sp. Kam-Ns4a (bacteria)") == "Nitrospira_sp_Kam-Ns4a"


def test_choose_roles_needs_background_and_added_carriers(monkeypatch):
    monkeypatch.setattr(m, "GENES", ["amoA", "pmoA"])
    monkeypatch.setattr(m, "MIN_CARRIERS", 2)
    monkeypatch.setattr(m, "BASE_SIZE", 3)
    row = lambda e, role, tax, genes="-", needs="-": dict(environment=e, role=role, taxon=tax, genes=genes, needs=needs)
    taxa = [row("manure", "comammox", "N", "amoA", "amoA"), row("manure", "nitrite_oxidiser", "N", "-", "!amoA"),
            row("manure", "background", "X"), row("manure", "background", "Y"), row("paddy", "methanotroph", "Q", "pmoA"), row("paddy", "methanotroph", "P", "pmoA")]
    c = lambda g, seen="no": dict(genome=g, species_taxid=g, seen=seen)
    cands = {"N": [c("n1"), c("n2"), c("n3")], "X": [c("x")], "Y": [c("y")], "P": [c("p1"), c("p2"), c("p3")], "Q": [c("q0", "yes"), c("q1")]}
    carried = {"n2": {"amoA"}, "n3": {"amoA"}, "p1": {"pmoA"}, "p3": {"pmoA"}, "q0": {"pmoA"}}
    # n2 is the first with amoA, n1 the first without; Y is over the size; p2 is passed over: it lacks the gene that is short,
    # and q0 because its species was seen before and unseen carriers are left
    assert [(r, x["genome"]) for r, _, x in m.choose("manure", taxa, cands, carried)] == [
        ("comammox", "n2"), ("nitrite_oxidiser", "n1"), ("background", "x"), ("added_amoA", "n3"), ("added_pmoA", "p1"), ("added_pmoA", "p3")]


def test_depth_rule(monkeypatch):
    rng = random.Random(7)
    assert m.draw(2, 7) == [round(3 * math.exp(rng.gauss(0, 1)), 2), round(3 * math.exp(rng.gauss(0, 1)), 2)]
    monkeypatch.setattr(m, "GENES", ["mcrA"])
    g, L = ["a", "b", "c"], {"a": 1e6, "b": 1e6, "c": 1e6}
    copies = {("a", "mcrA"): 2, ("b", "mcrA"): 1, ("c", "mcrA"): 1}
    assert m.depth_ok(g, L, [5, 10, 1], copies)              # 2 x 5 + 10 = 20 copies above 3x, c below, a and b 10 of 21 each
    assert not m.depth_ok(g, L, [5, 9.9, 1], copies)         # 19.9
    assert not m.depth_ok(g, L, [5, 10, 3], copies)          # none below 3x
    assert not m.depth_ok(g, L, [1, 20, 2], copies)          # one carrier only above 3x
    assert not m.depth_ok(g, L, [5, 12, 1], copies)          # b has 12 of 23, more than half
    assert not m.depth_ok(g, dict(L, a=1.58e8), [5, 10, 1], copies)      # 801 Mb


def test_builder_depth_column(tmp_path):
    a = argparse.Namespace(badread="badread", depth=5.0, identity="98,99.9,2", length="8000,7000")
    old = ["badread", "simulate", "--reference", "x.fa", "--quantity", "5.0x", "--seed", "3", "--error_model", "nanopore2023",
           "--qscore_model", "nanopore2023", "--identity", "98,99.9,2", "--length", "8000,7000"]
    assert b.badread_command({"genome": "G"}, "x.fa", 3, a) == old          # no column: the command kofam_truth_v1 was made with
    assert b.badread_command({"genome": "G", "depth": "0.75"}, "x.fa", 3, a) == [x.replace("5.0x", "0.75x") for x in old]
    p = tmp_path / "p.tsv"
    p.write_text("genome\taccessions\tcumo\tdepth\nG\tA.1\t-\t0\n")
    with pytest.raises(SystemExit, match="depth must be above 0"):
        b.read_panel(p)


def test_read_origins_as_paf(tmp_path):
    import make_read_truth as t
    fq = tmp_path / "r.fastq"
    fq.write_text("@r1 G__c,+strand,10-30 length=21 error-free_length=20 read_identity=90.000%\n" + "A" * 21 + "\n+\n" + "I" * 21 + "\n"
                  "@r2 junk_seq length=5 error-free_length=5 read_identity=90.000%\nAAAAA\n+\nIIIII\n"
                  "@r3 G__c,-strand,90-110 length=20 error-free_length=20 read_identity=100.000%\n" + "A" * 20 + "\n+\n" + "I" * 20 + "\n")
    t.write_origins(str(fq), {"G__c": 100}, "forward", tmp_path / "o.paf")
    got = [x.split("\t") for x in (tmp_path / "o.paf").read_text().splitlines()]
    # junk has no origin; r3 runs past the end of a circular contig and has two
    assert [(x[0], x[4], x[5], x[7], x[8], x[9], x[10]) for x in got] == [
        ("r1", "+", "G__c", "10", "30", "18", "20"), ("r3", "-", "G__c", "90", "100", "10", "10"), ("r3", "-", "G__c", "0", "10", "10", "10")]


def test_disputed_copies_by_swissprot_family():
    import truth_vs_swissprot as t
    assert t.family("RecName: Full=Copper-containing nitrite reductase; AltName: Full=Cu-NIR [X y]") == ("target:nirK", "Copper-containing nitrite reductase")
    assert t.family("RecName: Full=Multicopper oxidase MmcO; Flags: Precursor [M t]") == ("decoy:MCO", "Multicopper oxidase MmcO")
    assert t.family("RecName: Full=Nitrite reductase [NAD(P)H] [E c]")[0] == "other"          # 'Nitrite reductase' alone is not cd1
    d, k, o = "decoy:MCO", "target:nirK", "other"
    assert t.disputed("nirK", [d, d, o, d, k])                # nirK is only fifth
    assert not t.disputed("nirK", [d, d, d, k])               # among the best four
    assert not t.disputed("nirK", [o, d, d, d])               # best hit is no decoy
    assert t.disputed("nirK", [d, "target:nirS"])             # another target gene does not help
    assert not t.disputed("nirK", [])


@pytest.mark.parametrize("env", m.ENVS)
def test_shipped_panels_follow_their_rules(env):
    panel = b.read_panel(PANELS / f"env_{env}_v1.tsv")
    copies = {}
    for g in m.read_tsv(PANELS / "genes" / f"env_{env}_v1.tsv"):
        copies[g["genome"], g["gene"]] = copies.get((g["genome"], g["gene"]), 0) + 1
    length = {c["genome"]: int(c["length"]) for c in m.read_tsv(PANELS / "env_candidates_v1.tsv")}
    genomes = [r["genome"] for r in panel]
    assert 30 <= len(panel) <= 48
    assert m.depth_ok(genomes, length, [float(r["depth"]) for r in panel], copies)
    seen = {r["taxid"] for r in m.read_tsv(PANELS / "seen_species.tsv")}
    species = {c["genome"]: c["species_taxid"] for c in m.read_tsv(PANELS / "env_candidates_v1.tsv")}
    assert all((r["seen_before"] == "yes") == (species[r["genome"]] in seen) for r in panel)


def test_exact_interval_against_closed_forms():
    import panel_verdicts as v
    # 10 of 10: lower bound 0.025 ** (1/10) = 0.6915; 0 of 10 mirrors it; 5 of 10 is in every table as 0.1871 to 0.8129
    assert v.clopper_pearson(10, 10) == (pytest.approx(0.6915, abs=1e-4), 1.0)
    assert v.clopper_pearson(0, 10) == (0.0, pytest.approx(0.3085, abs=1e-4))
    assert v.clopper_pearson(5, 10) == (pytest.approx(0.1871, abs=1e-4), pytest.approx(0.8129, abs=1e-4))
    assert math.isnan(v.clopper_pearson(0, 0)[0])


def test_panel_verdicts_with_second_look(tmp_path):
    import gzip
    import subprocess
    w = lambda n, t: (tmp_path / n).write_text(t)
    # nirK: 10 true copies on a genome above 3x (one disputed locus gives 2 of them), 1 on a genome below; amoA: KOfam misses it in H
    truth = [(f"r{i}", "nirK", "G__c", 100, 900) for i in range(8)] + [(f"r{i}", "nirK", "G__c", 2000, 2900) for i in range(7, 9)]
    line = lambda t: "s\t" + "\t".join(map(str, t)) + "\t1.000\n"
    head = "sample\tread_id\tgene\tcontig\tgene_start\tgene_end\tcovered_frac\n"
    w("truth_lod.tsv", head + "".join(map(line, truth)))
    w("truth_all.tsv", head + "".join(map(line, truth + [("low", "nirK", "L__c", 1, 1000)])))
    # calls: r0 to r6 found, r7 holds both loci and has one call, r8 missed, low missed, 1 false nirK, 2 amoA calls in H, one not counted
    calls = [(f"r{i}", "nirK", 1) for i in range(8)] + [("x", "nirK", 1), ("h1", "amoA", 1), ("h2", "amoA", 1), ("r8", "nirK", 0)]
    with gzip.open(tmp_path / "calls.tsv.gz", "wt") as o:
        o.write("sample\tread_id\tgene\tcounted\n" + "".join(f"s\t{r}\t{g}\t{c}\n" for r, g, c in calls))
    w("panel.tsv", "genome\tkofam_miss\nG\t-\nL\t-\nH\tamoA\n")
    w("genes.tsv", "contig\tstart\tend\tgene\tprotein\nG__c\t100\t900\tnirK\tG|1\nG__c\t2000\t2900\tnirK\tG|2\nL__c\t1\t1000\tnirK\tL|1\n")
    w("sp.tsv", "protein\tdisputed\nG|1\tno\nG|2\tyes\nL|1\tno\n")
    w("reads.paf", "".join(f"{r}\t9\t0\t9\t+\t{c}\t99\t0\t9\t9\t9\t60\n" for r, c in [("x", "G__c"), ("h1", "H__c"), ("h2", "H__c")]))
    w("summary.md", "Abundance: median |log2 error| 0.100 over 9 carrier genome x gene pairs (max 0.32); log-log slope 0.850 (range [0.9, 1.1]); "
                    "Spearman 0.990 (min 0.95)\n")
    subprocess.run([sys.executable, VAL / "panel_verdicts.py", "--panel", "panel.tsv", "--genes", "genes.tsv", "--origins", "reads.paf", "--score-dir",
                    ".", "--criteria", ROOT / "validation" / "acceptance_criteria.yaml", "--swissprot", "sp.tsv", "--out", "v.tsv"], cwd=tmp_path, check=True)
    lines = [x.split("\t") for x in (tmp_path / "v.tsv").read_text().splitlines()]
    row = {x[0]: dict(zip(lines[0], x)) for x in lines[1:8]}
    k = row["nirK"]
    assert [k[c] for c in ("true", "true_lod", "tp", "fp", "precision", "tp_lod", "fn_lod", "recall", "recall_all_carriers", "verdict")] == [
        "11", "10", "8", "1", "0.8889", "8", "2", "0.8000", "0.7273", "fail"]           # 8/9, 8/10, 8/11
    # without the disputed locus: 8 true copies at 3x or more, all found, r7's call goes to the undisputed one; the false call stays
    assert [k[c] for c in ("tp_2", "fp_2", "tp_lod_2", "fn_lod_2", "recall_2")] == ["8", "1", "8", "0", "1.0000"]
    am = row["amoA"]
    assert [am[c] for c in ("true", "fp", "precision", "verdict", "fp_2", "precision_2")] == ["0", "2", "0.0000", "too few", "0", "-"]
    assert lines[8] == ["# environment", "fail: nirK"] and lines[9][:2] == ["# abundance", "fail"]      # slope below 0.9


def test_abundance_slope_is_one_when_every_count_is_right():
    import pandas as pd

    from mock_report import loglog_slope
    few = pd.Series([1.0, 2.0, 5.0, 20.0])
    assert loglog_slope(few, few) == pytest.approx(1.0)
    # two points by hand: true + 0.5 = 10, 100 and counted + 0.5 = 10, 1000, so 2 decades over 1
    assert loglog_slope(pd.Series([9.5, 99.5]), pd.Series([9.5, 999.5])) == pytest.approx(2.0)
    # the old rule: true 1 and 10, counted 1.5 and 10.5, so log10(7) = 0.8451 although both counts are right
    ten = pd.Series([1.0, 10.0])
    assert loglog_slope(ten, ten, true_offset=0) == pytest.approx(0.8451, abs=1e-4)
