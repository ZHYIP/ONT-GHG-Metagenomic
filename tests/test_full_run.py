"""Tests for validation/full_run/score_run.py. All expected values are worked out by hand from the small tables below."""
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "validation" / "full_run"))
import score_run as sr   # noqa: E402


def counts(**mock):
    base = {"mcrA": 1, "norB": 100, "nirS": 0, "nirK": 2, "nosZ": 0, "pmoA": 0, "amoA_A": 1, "amoA_B": 1} | mock
    return pd.DataFrame({"mock": base, "env": {"mcrA": 7}, "env2": {"nosZ": 3}})


@pytest.mark.parametrize("change, ok", [({}, True), ({"mcrA": 0}, False), ({"norB": 99}, False), ({"nirS": 3}, False),
                                        ({"amoA_B": 2}, False)])   # amoA = 1 + 2 = 3, above 2
def test_mock_reads(change, ok):
    g, env, env2 = sr.check_reads(counts(**change))
    assert g[2] is ok
    assert (env[2], env[3]["mcrA"], env2[3]["nosZ"], env2[3]["amoA"]) == (True, 7, 3, 0)


def test_genomes_are_counted_for_the_mock_only():
    rows = [("METAMDBG-SemiBin2-mock.%d" % i, 90, 5) for i in range(4)]
    rows += [("METAMDBG-SemiBin2-mock.4", 89.9, 0), ("METAMDBG-SemiBin2-mock.5", 99, 5.1), ("METAMDBG-SemiBin2-env2.1", 99, 0)]
    q = pd.DataFrame(rows, columns=["Name", "Completeness", "Contamination"])
    assert sr.check_genomes(q) == ("H", "mock", False, {"genomes": 6, "clean": 4})
    q.loc[4, "Completeness"] = 90
    assert sr.check_genomes(q)[2:] == (True, {"genomes": 6, "clean": 5})


def test_genes_in_genomes():
    m = pd.DataFrame({"norB": [2, 0], "nirS": [0, 1], "nosZ": 0, "pmoA-amoA": 0}, index=["a-mock.1", "a-env.1"])
    assert sr.check_mag_genes(m)[2:] == (True, {"norB": 1, "nirS": 0, "nosZ": 0, "pmoA-amoA": 0})   # nirS is in env only
    m.loc["a-mock.1", "nosZ"] = 1
    assert sr.check_mag_genes(m)[2] is False


def test_sums():
    ret = pd.DataFrame([(s, st, b) for s in sr.SAMPLES for st, b in (("raw", 9), ("host_removed", 5))],
                       columns=["sample", "stage", "bases"])
    summ = pd.DataFrame({"clean_bases": [5, 6, 5]}, index=sr.SAMPLES)
    mapp = pd.DataFrame({"binned_pct": [60.0, 60, 60], "unmapped_pct": [40.0, 40, 38]}, index=sr.SAMPLES)
    assert [r[2] for r in sr.check_sums(ret, summ, mapp)] == [True, False, False]   # good; 5 is not 6; 98 is below 99


def test_missing_results_fail_and_do_not_crash(tmp_path):
    (tmp_path / "taxprofiler/kraken2/db").mkdir(parents=True)
    (tmp_path / "taxprofiler/kraken2/db/env2_run1.kraken2.report.txt").touch()
    got = [(c, s, ok) for c, s, ok, _ in sr.score(tmp_path)]
    assert got == [("E", "env", False), ("E", "mock", False), ("E", "env2", True), ("G+J", "all", False),
                   ("H", "all", False), ("I", "all", False), ("K", "all", False)]
