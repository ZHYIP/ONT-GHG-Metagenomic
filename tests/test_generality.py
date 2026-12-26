"""validation/generality (P10): the frozen tables follow the rules of its README, and the published way of counting is what SCycDB's script does."""
import csv
import subprocess
import sys
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
G = ROOT / "validation" / "generality"


def rows(name):
    return list(csv.DictReader((x for x in open(G / name) if x[0] != "#"), delimiter="\t"))


def test_no_label_is_merged_or_renamed_by_hand():
    # an alias = a label of which more than half of the sampled entries fit the family of a marker best, no more and no fewer
    marker = {r["ko"]: r["gene"] for r in rows("sulfur_ko.tsv")}
    want = {r["gene"]: marker[r["ko"]] for r in rows("sulfur_gene_ko.tsv") if r["ko"] in marker and float(r["ko_share"]) > 0.5 and r["gene"] != marker[r["ko"]]}
    assert {r["from"]: r["to"] for r in rows("sulfur_aliases.tsv")} == want == {"rdsr": "dsrB", "psrA": "phsA"}
    assert rows("no_relabel.tsv") == []


def test_marks_of_the_sulfur_genes_are_the_lowest_of_the_seven():
    own, seven = (yaml.safe_load(open(p)) for p in (G / "sulfur_criteria.yaml", ROOT / "validation" / "acceptance_criteria.yaml"))
    lowest = {k: min(g[k] for g in seven["read_level"].values()) for k in ("precision_min", "recall_min")}
    assert list(own["read_level"].values()) == [lowest] * 10 and own["abundance"] == seven["abundance"]
    assert set(own["read_level"]) == {r["gene"] for r in rows("sulfur_ko.tsv")} <= {r["gene"] for r in rows("sulfur_gene_lengths.tsv")}


def test_truth_lies_on_the_listed_genomes():
    genomes = {r["file"].removesuffix(".fasta") for r in rows("refs_mock001.tsv")}
    assert len(genomes) == 71 and {r["assembly"] for r in rows("refs_mock001.tsv")} == {r["assembly"] for r in rows("strains_mock001.tsv")}
    for name, n in (("genes_mock001_seven.tsv", 51), ("genes_mock001_sulfur.tsv", 176)):
        genes = rows(name)
        assert len(genes) == n and {r["genome"] for r in genes} <= genomes and all(float(r["score"]) >= float(r["threshold"]) for r in genes)


def test_published_profiler_counts_one_label_per_read(tmp_path):
    # r1: the stronger of two hits; r2: an entry without a label counts nothing; r3: two genes on one read, one is counted
    hit = "{}\t{}\t90\t100\t{}\t{}\t1\t100\t1e-50\t{}\t400\n"
    (tmp_path / "k1.tsv").write_text(hit.format("r1", "a", 1, 300, 200) + hit.format("r1", "b", 1, 300, 210) + hit.format("r2", "x", 1, 300, 300)
                                     + hit.format("r3", "a", 1, 300, 250) + hit.format("r3", "b", 900, 600, 240))
    (tmp_path / "map").write_text("a\tdsrA\nb\trdsr\n")
    subprocess.run([sys.executable, G / "profiler_calls.py", "S", "k1.tsv", "map", G / "sulfur_aliases.tsv", "o.tsv.gz"], cwd=tmp_path, check=True)
    c = pd.read_csv(tmp_path / "o.tsv.gz", sep="\t", keep_default_na=False)
    assert c[["sample", "read_id", "gene", "counted"]].values.tolist() == [["S", "r1", "dsrB", 1], ["S", "r3", "dsrA", 1]]
