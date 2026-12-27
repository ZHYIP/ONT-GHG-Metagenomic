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


def test_second_look_names_what_a_false_and_a_missed_call_is(tmp_path):
    """One contig, 100 kb, reads aligned end to end on the + strand from position 1 (read position = genome position), r2 on the - strand."""
    (tmp_path / "s").mkdir()
    (tmp_path / "score").mkdir()
    prot = {"dsr": (1001, 2000), "weak": (3001, 4000), "nap": (5001, 6000), "unk": (7001, 8000), "far": (19501, 21500)}
    (tmp_path / "s" / "refs.coords.tsv").write_text("protein\tgenome\tcontig\tstart\tend\tstrand\taa_len\n" + "".join(
        f"{p}\tG\tG__c\t{a}\t{b}\t+\t333\n" for p, (a, b) in prot.items()))
    paf = "{}\t20000\t0\t20000\t{}\tG__c\t100000\t0\t20000\t20000\t20000\t{}\ttp:A:P\n"
    (tmp_path / "s" / "reads.paf").write_text(paf.format("r1", "+", 60) + paf.format("r2", "-", 60) + paf.format("r3", "+", 5))
    (tmp_path / "ko_list").write_text("knum\tthreshold\tscore_type\tdefinition\nK1\t100\tfull\tdissimilatory\nK2\t50\tfull\tnitrate\n")
    tbl = "s~{} - {} - 1e-9 {} 0 1e-9 {} 0 1 1 0 0 1 1 1 1 -\n"
    (tmp_path / "refs.tbl").write_text(tbl.format("dsr", "K1", 300, 300) + tbl.format("weak", "K1", 80, 80) + tbl.format("nap", "K2", 200, 200)
                                       + tbl.format("far", "K1", 300, 300) + tbl.format("unk", "K2", 20, 20))
    call = "s\t{}\t{}\t{}\t{}\te{}\t70\t200\t{}\t{}\n"
    head = "sample\tread_id\tqstart\tqend\tgene\tsseqid\tpident\tbitscore\tcounted\tnote\n"
    (tmp_path / "calls.tsv").write_text(head + "".join(call.format("r1", a, b, "dsrA", i, 1, "") for i, (a, b) in enumerate(
        [(1001, 2000), (1001, 1400), (3001, 4000), (5001, 6000), (7001, 8000), (9001, 9900), (19501, 20000)]))
        + call.format("r2", 18001, 18300, "dsrA", 8, 0, "partial")            # the true copy at 1001-2000, seen from the other strand
        + call.format("r3", 1001, 2000, "dsrA", 9, 1, ""))                    # no unique place: not scored, not explained
    truth = "sample\tread_id\tgene\tcontig\tgene_start\tgene_end\tcovered_frac\n" + "".join(f"s\t{r}\tdsrA\tG__c\t1001\t2000\t1\n" for r in ("r1", "r2"))
    for name in ("truth_all.tsv", "truth_lod.tsv"):
        (tmp_path / "score" / name).write_text(truth)
    (tmp_path / "genes.tsv").write_text("protein\tgene\ndsr\tdsrA\nfar\tdsrA\n")
    (tmp_path / "ko.tsv").write_text("ko\tgene\nK1\tdsrA\n")
    (tmp_path / "map").write_text("".join(f"e{i}\tdsrA\n" for i in range(10)))
    subprocess.run([sys.executable, G / "explain_calls.py", ".", "s", "calls.tsv", "score", "genes.tsv", "ko.tsv", "map", "out"], cwd=tmp_path, check=True)
    false, missed = (pd.read_csv(tmp_path / "out" / f"{n}.tsv", sep="\t", keep_default_na=False) for n in ("false", "missed"))
    assert dict(zip(false.entry, false.kind)) == {"e1": "second_call", "e2": "below_threshold", "e3": "other_family", "e4": "no_family", "e5": "no_gene", "e6": "short_piece"}
    assert false.set_index("entry").loc["e2", "own_score/threshold"] == "80.0/100"
    assert missed[["read_id", "gene", "kind", "entry"]].values.tolist() == [["r2", "dsrA", "partial", "e8"]]


def test_identity_limit_finds_each_true_copy_once_and_by_place(tmp_path):
    """Two dsrA genes, 1001-2000 (nearest entry 55 % identical) and 5001-6000 (90 %); a third at 9001-10000 is never hit on the accurate reads and has no identity."""
    paf = "{}\t20000\t0\t20000\t+\tc\t100000\t0\t20000\t20000\t20000\t60\ttp:A:P\n"
    calls = {"good": [("r1", 1001, 2000, 55, 1), ("r2", 1101, 1900, 57, 1), ("r1", 5001, 6000, 90, 1), ("r2", 5001, 6000, 90, 1), ("r2", 5001, 5900, 90, 1), ("r2", 15001, 16000, 99, 1)],
             "noisy": [("r1", 1001, 2000, 50, 0), ("r1", 5001, 6000, 85, 1)]}
    for s, x in calls.items():
        for d in ("score", "ghg"):
            (tmp_path / s / "sulfur" / d).mkdir(parents=True)
        (tmp_path / s / "reads.paf").write_text(paf.format("r1") + paf.format("r2"))
        (tmp_path / s / "sulfur" / "score" / "truth_all.tsv").write_text("read_id\tgene\tcontig\tgene_start\tgene_end\n" + "".join(
            f"{r}\tdsrA\tc\t{a}\t{a + 999}\n" for r in ("r1", "r2") for a in (1001, 5001, 9001)))
        pd.DataFrame(x, columns=["read_id", "qstart", "qend", "pident", "counted"]).assign(gene="dsrA").to_csv(tmp_path / s / "sulfur" / "ghg" / "ghg_reads_calls.tsv.gz", sep="\t", index=False)
    p = subprocess.run([sys.executable, G / "identity_limit.py", "good", "noisy", "sulfur", "o.tsv"], cwd=tmp_path, check=True, capture_output=True, text=True)
    assert pd.read_csv(tmp_path / "o.tsv", sep="\t").values.tolist() == [[56.0, "c", 1001, 2000, "dsrA", 2, 2, 0, 2], [90.0, "c", 5001, 6000, "dsrA", 2, 2, 1, 2]]
    assert p.stdout.splitlines()[0] == "50-60 % identity: 1 genes, found 2 of 2 on good, 0 of 2 on noisy"
