"""validation/gene_lengths: usual lengths per label, and the judge of every counted copy (README.md there)."""
import sys
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "validation" / "gene_lengths"))
import build_lengths as bl      # noqa: E402
import judge_copies as cmp      # noqa: E402


def test_usual_length_is_that_of_the_shortest_family_of_a_label():
    mlen = {"K1": 900, "K2": 300, "K3": 80}
    best = {f"e{i}": "K1" for i in range(12)} | {f"e{i}": "K2" for i in range(12, 18)} | {"e18": "K3"}
    share, fam = bl.families([f"e{i}" for i in range(20)], best)
    assert share == 0.95 and fam["K1"] == pytest.approx(12 / 19) and list(fam) == ["K1", "K2", "K3"]
    assert bl.usual_length(share, fam, mlen) == (["K1", "K2"], 300)          # K3 holds 1 of 19 entries, below 10 %
    assert bl.usual_length(0.45, fam, mlen) == (["K1", "K2"], None)          # most entries fit no model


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
