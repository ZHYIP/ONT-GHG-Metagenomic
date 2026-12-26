"""validation/gene_lengths: usual lengths per label, and the judge of every counted copy (README.md there)."""
import csv
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "validation" / "gene_lengths"))
import build_lengths as bl      # noqa: E402
import judge_copies as cmp      # noqa: E402


def test_usual_length_is_that_of_the_shortest_family_of_a_label():
    best = {f"e{i}": "K1" for i in range(12)} | {f"e{i}": "K2" for i in range(12, 18)} | {"e18": "K3"}
    share, fam = bl.families([f"e{i}" for i in range(20)], best)
    assert share == 0.95 and fam["K1"] == pytest.approx(12 / 19) and list(fam) == ["K1", "K2", "K3"]
    assert bl.usual_length(share, ["K1", "K2"], {"K1": 900, "K2": 300}) == 300
    assert bl.usual_length(0.45, ["K1", "K2"], {"K1": 900, "K2": 300}) is None          # most entries fit no model
    assert bl.usual_length(share, ["K1", "K2"], {"K1": 900}) is None                    # nobody knows how short K2 is


def test_only_whole_proteins_of_a_genome_are_measured():
    text = (">a [location=1..30] [gbkey=CDS]\nMKK\nLL\n>b [pseudo=true] [location=40..60]\n\n>c [location=<1..30]\nMK\n>d [partial=5'] [location=1..9]\nMK\n"
            ">e [location=complement(70..99)]\nMV\n")
    assert bl.complete_only(text, "G") == [">G|1\nMKK\nLL\n", ">G|5\nMV\n"]


def test_lengths_come_from_complete_proteins_or_else_from_the_entries(tmp_path):
    (tmp_path / "gene_ko.tsv").write_text("gene\tentries\thit_share\tko\tko_share\tdefinition\nx\t20\t1.00\tK1\t0.80\t-\nx\t20\t1.00\tK2\t0.20\t-\ny\t20\t1.00\tK1\t1.00\t-\nw\t20\t1.00\tK1\t1.00\t-\nz\t20\t0.00\t-\t0.00\t-\n")
    (tmp_path / "kos.txt").write_text("K1\nK2\n")
    (tmp_path / "ko_list").write_text("knum\tthreshold\tscore_type\tmlen\tdefinition\nK1\t50\tfull\t999\t-\nK2\t50\tfull\t999\t-\n")
    size = {"K1": (100, 200, 210, 220, 900), "K2": (90, 90, 90, 90)}
    (tmp_path / "p.faa").write_text("".join(f">G|{k}{i}\n{'M' * n}\n" for k, x in size.items() for i, n in enumerate(x)))
    (tmp_path / "t.tbl").write_text("".join(f"G|{k}{i} - {k} - 0 60 0 0 60 0 0 0 0 0 0 0 0 0 -\n" for k, x in size.items() for i in range(len(x))))
    entries = {"x": range(300, 311), "y": [150] * 11, "w": [50] * 9 + [900], "z": [70] * 4}
    (tmp_path / "db.faa").write_text("".join(f">{g}{i}\n{'M' * n}\n" for g, x in entries.items() for i, n in enumerate(x)))
    (tmp_path / "map").write_text("".join(f"{g}{i}\t{g}\n" for g, x in entries.items() for i in range(len(x))) + "no_sequence\tx\n")
    bl.lengths(tmp_path / "t.tbl", tmp_path / "ko_list", tmp_path / "p.faa", tmp_path / "db.faa", tmp_path / "map", tmp_path)
    # y: shortest of the 5 complete proteins; x: K2 has only 4, so 9 of 10 of its 11 entries; w: nearly all entries are far shorter; z: no model and too few entries
    assert (tmp_path / "all_gene_lengths.tsv").read_text() == "gene\taa_length\tfrom\nw\t50\tcap\nx\t301\tentries\ny\t100\tgenomes\n"


def test_region_of_a_read_is_put_on_the_genome():
    plus, minus = (1, 1000, "+", "c", 5001, 6000), (1, 1000, "-", "c", 5001, 6000)
    assert cmp.project(101, 200, [plus])[:3] == ("c", 5101, 5200)
    assert cmp.project(101, 200, [minus])[:3] == ("c", 5801, 5900)
    assert cmp.project(951, 1100, [plus]) is None                            # only 50 of 150 bases are aligned
    assert cmp.project(101, 200, []) is None


@pytest.mark.parametrize("lo, hi, kos, kind", [
    (101, 700, {"K1"}, "right"),          # genome 5101-5700, the whole K1 gene
    (101, 250, {"K1"}, "right"),          # a short hit, but the read holds the whole gene
    (101, 700, {"K2"}, "wrong"),          # right place, other family
    (751, 850, {"K1"}, "wrong"),          # no gene there
    (901, 1000, {"K2"}, "part"),          # the read ends 100 bases into the 1,000-base K2 gene
    (2001, 2100, {"K1"}, "unplaced"),     # outside the aligned part
    (101, 700, set(), "no_family"),
])
def test_every_counted_copy_is_judged_by_place_and_family(lo, hi, kos, kind):
    genes = cmp.Genes([("c", 5101, 5700, {"K1"}), ("c", 5901, 6900, {"K2"}), ("d", 5101, 5700, {"K1"})])
    assert cmp.judge_copy(lo, hi, kos, [(1, 1000, "+", "c", 5001, 6000)], genes) == kind


def test_a_model_without_a_threshold_confirms_nothing():
    row = {"threshold": "100", "score_type": "domain"}
    assert not cmp.significant(150, 90, row) and cmp.significant(150, 90, row | {"score_type": "full"})
    assert not cmp.significant(999, 999, row | {"threshold": "-"})


def test_verdict_points():
    def arms(now, rule):
        return {"now": Counter(right=now[0], part=now[1], wrong=now[2]), "rule": Counter(right=rule[0], part=rule[1], wrong=rule[2])}
    good = {"s": {"acs": arms((1000, 50, 50), (995, 10, 20)), "x": arms((20, 0, 0), (19, 0, 0))}}
    assert cmp.verdict(good, {"s": True}) == ([], [])
    bad, out = cmp.verdict({"s": {"acs": arms((1000, 5, 5), (980, 0, 0)), "x": arms((20, 0, 0), (18, 0, 0))}}, {"s": False})
    assert out == ["x"] and [b[:2] for b in bad] == ["1,", "2,", "3,"]


def test_the_recorded_verdict_follows_from_the_tables():
    rows = list(csv.DictReader(open(ROOT / "validation" / "gene_lengths" / "counts.tsv"), delimiter="\t"))
    table = {}
    for r in rows:
        table.setdefault(r["sample"], {})[r["gene"]] = {a: Counter({k: int(r[f"{k}_{a}"]) for k in ("right", "part", "wrong")}) for a in ("now", "rule")}
    held_back = table.pop("D6331")
    same = dict.fromkeys(table, True)
    assert list(table) == ["kofam_truth_v1", "msa1002", "d6322"] and cmp.verdict(table, same) == ([], [])
    assert cmp.verdict({"D6331": held_back}, {"D6331": True})[0] == []
    total = sum((arms["now"] for s in (*table.values(), held_back) for arms in s.values()), Counter())
    rule = sum((arms["rule"] for s in (*table.values(), held_back) for arms in s.values()), Counter())
    assert (total["right"], total["right"] - rule["right"], sum(total.values()) - sum(rule.values())) == (27054, 40, 3368)


def length_table(path):
    return {r["gene"]: r for r in csv.DictReader((x for x in open(path) if x[0] != "#"), delimiter="\t")}


def test_the_pipeline_ships_the_table_that_was_tested():
    shipped, tested = length_table(ROOT / "assets" / "ghg_gene_lengths.tsv"), length_table(ROOT / "validation" / "gene_lengths" / "lengths.tsv")
    hand = {g: int(r["aa_length"]) for g, r in shipped.items() if r["source"] == "hand"}
    assert hand == {"mcrA": 550, "pmoA": 250, "amoA": 245, "amoA_A": 215, "amoA_B": 270, "nirK": 360, "nirS": 560, "nirS_unresolved": 560, "norB": 450, "nosZ": 620}
    others = {g: (r["aa_length"], r["source"]) for g, r in shipped.items() if g not in hand}
    assert others == {g: (r["aa_length"], r["from"]) for g, r in tested.items() if g not in hand} and len(others) == 314
    assert not {"frmB", "hcp"} & set(shipped)                       # they lost more than 5 % of their right copies in the test


def test_a_short_piece_of_any_listed_gene_is_not_a_copy(tmp_path):
    # half of narH (485 aa) is 242.5 aa, half of nirS (560 aa) is 280 aa; frmB has no length, so its piece still counts
    hits = [("r1", "narH", 242), ("r2", "narH", 243), ("r3", "nirS", 279), ("r4", "nirS", 280), ("r5", "frmB", 80)]
    (tmp_path / "S1.ghg_hits.tsv").write_text("".join(f"{r}\tdb_{g}\t90.0\t{aa}\t101\t{100 + 3 * aa}\t1\t0\t1e-50\t200\t{aa}\n" for r, g, aa in hits))
    (tmp_path / "id2gene.map").write_text("".join(f"db_{g}\t{g}\n" for g in ("narH", "nirS", "frmB")))
    (tmp_path / "stats.tsv").write_text("sample\tnum_seqs\tsum_len\nS1\t5\t1000000000\n")
    subprocess.run([sys.executable, ROOT / "bin" / "ghg_read_counts.py", "--hits", "S1.ghg_hits.tsv", "--id2gene", "id2gene.map", "--read-stats", "stats.tsv",
                    "--gene-lengths", ROOT / "assets" / "ghg_gene_lengths.tsv", "--per-read-out", "calls.tsv", "--out-prefix", "o"], cwd=tmp_path, check=True)
    calls = {r["read_id"]: (r["counted"], r["note"]) for r in csv.DictReader(open(tmp_path / "calls.tsv"), delimiter="\t")}
    assert calls == {"r1": ("0", "partial"), "r2": ("1", ""), "r3": ("0", "partial"), "r4": ("1", ""), "r5": ("1", "")}
    assert (tmp_path / "o_counts.tsv").read_text().splitlines()[1:] == ["frmB\t1", "narH\t1", "nirS\t1"]
