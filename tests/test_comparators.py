"""Outside tools in the read-level benchmark: converters (comparator_calls.py) and --outside-calls.

The native outputs below are in the format the tools really write (DIAMOND 2.1.10 --outfmt 6 with --long-reads,
hmmsearch 3.4 --tblout on Prodigal proteins, bathsearch 2.0 --fs --tblout); every number is worked out by hand.
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
VAL = ROOT / "validation" / "scripts"
CONVERT = VAL / "comparator_calls.py"
LENGTHS = ROOT / "assets" / "ghg_gene_lengths.tsv"


def run(script, *args, cwd, ok=True):
    p = subprocess.run([sys.executable, str(script), *map(str, args)], cwd=cwd, capture_output=True, text=True)
    assert (p.returncode == 0) == ok, p.stderr
    return p.stderr


def rows(path):
    return [line.split("\t") for line in path.read_text().splitlines()]


def test_marker_fasta_names_carry_the_gene(tmp_path):
    files = {"Methyl_CoM_reductase_McrA_Feb2024.faa": "mcrA", "Reverse_methyl_CoM_reductase_rMcrA_Feb2024.faa": "mcrA",
             "Particulate_methane_monooxygenase_PmoA_Feb2024.faa": "pmoA", "Ammonia_monooxygenase_AmoA_Feb2024.faa": "amoA",
             "Copper containing nitrite reductase NirK sequences.fasta": "nirK",
             "Cytochrome cd1 nitrite reductase NirS sequence.fasta": "nirS",
             "Nitric oxide reductase NorB sequences.fasta": "norB", "Nitrous oxide reductase NosZ sequences.fasta": "nosZ",
             "pMMO-like_CUMMO_PxmA_Feb2024.faa": "other", "Nitrite oxidoreductase NxrA.fasta": "other"}
    for i, f in enumerate(files):
        (tmp_path / f).write_text(f">P{i} some name\nMK-L\nAV*\n")
    run(CONVERT, "refs", *files, "--out", "m.faa", cwd=tmp_path)
    want = "".join(f">{g}__{i + 1} P{i} some name\nMKL\nAV\n" for i, g in enumerate(files.values()))
    assert (tmp_path / "m.faa").read_text() == want
    err = run(CONVERT, "refs", *[f for f in files if "NosZ" not in f], "--out", "n.faa", cwd=tmp_path, ok=False)
    assert "no marker file for: nosZ" in err


def test_diamond_hits_become_one_row_per_copy(tmp_path):
    def hit(read, ref, pident, qstart, qend, bits, slen):
        aa = (abs(qend - qstart) + 1) // 3
        return "\t".join(map(str, [read, ref, pident, aa, qstart, qend, 1, 0, "1e-50", bits, slen])) + "\n"
    (tmp_path / "d.tsv").write_text(
        # two genes, the second on the minus strand; weaker hits to the same places are the same copies
        hit("two", "nirS__1", 80, 101, 1780, 900, 560) + hit("two", "norB__9", 75, 5350, 4001, 700, 450)
        + hit("two", "nirS__2", 70, 110, 1780, 850, 560) + hit("two", "norB__8", 70, 5350, 4100, 650, 450)
        # two equal references: one copy
        + hit("tie", "nosZ__1", 90, 1, 1890, 1200, 630) + hit("tie", "nosZ__2", 90, 1, 1890, 1200, 630)
        # an oxidase wins the place of a weaker NorB
        + hit("decoy", "other__5", 60, 1, 1500, 800, 520) + hit("decoy", "norB__9", 51, 100, 1450, 400, 450)
        # the same gene twice, 60 and 45 percent of the reference: the first passes at 50, neither at 80
        + hit("part", "nosZ__1", 90, 1, 1134, 700, 630) + hit("part", "nosZ__1", 90, 4000, 3150, 500, 630)
        # AmoA needs 60 percent identity, PmoA 50
        + hit("amo", "amoA__3", 59.9, 1, 735, 300, 245) + hit("amo", "pmoA__4", 50, 2000, 2749, 300, 250)
        # a chain: nirK drops the oxidase (601 of 1101 bases), so the oxidase cannot drop nirS (501 of 701 bases)
        + hit("chain", "nirK__1", 80, 1, 1000, 900, 340) + hit("chain", "other__5", 80, 400, 1500, 800, 520)
        + hit("chain", "nirS__1", 80, 1000, 1700, 700, 250)
        # opposite strands of one place do not dominate each other (a fold-back read stays two copies)
        + hit("both", "mcrA__1", 95, 1, 1650, 1000, 550) + hit("both", "mcrA__1", 94, 1650, 1, 990, 550))
    run(CONVERT, "diamond", "d.tsv", "--min-subject-cover", 50, "--sample", "S", "--out", "c50.tsv", cwd=tmp_path)
    run(CONVERT, "diamond", "d.tsv", "--min-subject-cover", 80, "--sample", "S", "--out", "c80.tsv", cwd=tmp_path)
    full = [["two", "nirS"], ["two", "norB"], ["tie", "nosZ"]]
    rest = [["amo", "pmoA"], ["chain", "nirK"], ["chain", "nirS"], ["both", "mcrA"], ["both", "mcrA"]]
    head = [["sample", "read_id", "gene"]]
    assert rows(tmp_path / "c50.tsv") == head + [["S", *r] for r in full + [["part", "nosZ"]] + rest]
    assert rows(tmp_path / "c80.tsv") == head + [["S", *r] for r in full + rest]


TBL_HEAD = ("#                                                               --- full sequence ---- --- best 1 domain ----\n"
            "# target name        accession  query name           accession    E-value  score  bias   E-value  score  bias\n")


def tbl(protein, model, score, start, end, strand):
    return (f"{protein:<20} -          {model:<20} -            1e-90  {score}   0.1   1e-90  {score}   0.1   1.0"
            f"   1   0   0   1   1   1   1 # {start} # {end} # {strand} # ID=1_1;partial=00;start_type=ATG;rbs_motif=None\n")


def test_hmmsearch_table_and_mapping_become_calls(tmp_path):
    (tmp_path / "h.tbl").write_text(
        TBL_HEAD
        + tbl("contig_1_1", "TIGR02376", 200.0, 1001, 2000, 1)          # nirK between its two cutoffs
        + tbl("contig_1_2", "norB_alignment", 300.0, 5001, 6500, -1)    # minus strand
        + tbl("contig_1_3", "norB_alignment", 78.9, 8001, 9000, 1)      # below the cutoff
        + tbl("ctg7_1", "CH4_NH3mon_ox_A", 400.0, 1, 740, 1)            # pmoA or amoA: the check models decide
        + tbl("ctg7_2", "CH4_NH3mon_ox_A", 400.0, 901, 1650, 1)
        + tbl("ctg7_3", "CH4_NH3mon_ox_A", 400.0, 2001, 2700, 1)        # no check model hit: no gene
        + tbl("ctg7_4", "nitrous_NosZ_RR", 700.0, 3001, 4900, 1) + tbl("ctg7_4", "TIGR04246", 560.0, 3001, 4900, 1)
        + tbl("ctg7_1", "pmoA_all_mafft", 90.0, 1, 740, 1) + tbl("ctg7_1", "amoA_all_mafft", 250.0, 1, 740, 1)
        + tbl("ctg7_2", "pmoA_all_mafft", 260.0, 901, 1650, 1) + tbl("ctg7_2", "amoA_all_mafft", 95.0, 901, 1650, 1))
    for c in ("loose", "strict"):
        run(CONVERT, "hmmgenes", "h.tbl", "--cutoffs", c, "--out", f"{c}.tsv", cwd=tmp_path)
    nirk = [["contig_1", "1001", "2000", "nirK", "contig_1_1"]]
    want = [["contig_1", "5001", "6500", "norB", "contig_1_2"], ["ctg7", "1", "740", "amoA", "ctg7_1"],
            ["ctg7", "901", "1650", "pmoA", "ctg7_2"], ["ctg7", "3001", "4900", "nosZ", "ctg7_4"]]
    head = [["contig", "start", "end", "gene", "protein"]]
    assert rows(tmp_path / "loose.tsv") == head + nirk + want
    assert rows(tmp_path / "strict.tsv") == head + want

    # reads on contigs (PAF, 0-based half-open): r1 holds nirK and norB, r2 (minus strand, MAPQ 0) 499 of 1000 nirK
    # bases, r3 exactly half of them, r4 is a secondary alignment
    def paf(read, strand, contig, s, e, mapq, kind):
        n = e - s
        return "\t".join(map(str, [read, n, 0, n, strand, contig, 10000, s, e, n, n, mapq, f"tp:A:{kind}"])) + "\n"
    (tmp_path / "m.paf").write_text(
        paf("r1", "+", "contig_1", 500, 7000, 60, "P") + paf("r2", "-", "contig_1", 0, 1499, 0, "P")
        + paf("r3", "-", "contig_1", 0, 1500, 0, "P") + paf("r4", "+", "ctg7", 0, 5000, 0, "S"))
    run(VAL / "make_read_truth.py", "--mode", "paf", "--input", "m.paf", "--genes", "loose.tsv", "--sample", "S",
        "--min-mapq", 0, "--min-gene-cov", 0.5, "--out", "calls.tsv", cwd=tmp_path)
    calls = rows(tmp_path / "calls.tsv")
    assert calls[0][:3] == ["sample", "read_id", "gene"]
    assert sorted(r[:3] for r in calls[1:]) == [["S", "r1", "nirK"], ["S", "r1", "norB"], ["S", "r3", "nirK"]]


def test_bath_table_becomes_calls(tmp_path):
    def hit(read, model, hmm_len, h_from, h_to, a, b, score):
        return (f"       1 {read:<20} -          {model:<20} -     {hmm_len}  {h_from}  {h_to}  9000  {a}  {b}"
                f"  1e-99  {score}   0.7 60.31       2      0 -\n")
    head = "# hit ID  target name         accession  query name           accession   hmm len  hmm from    hmm to   seq len\n"
    (tmp_path / "b1.tbl").write_text(
        head + hit("two", "TIGR02376", 326, 4, 321, 1904, 947, 486.0)          # nirK, minus strand
        + hit("two", "norB_alignment", 750, 300, 740, 3001, 4350, 350.0)
        + hit("cut", "norB_alignment", 750, 1, 224, 1, 672, 150.0)             # 224 of 450 aa: under half
        + hit("half", "norB_alignment", 750, 1, 225, 1, 675, 150.0)            # 225 of 450 aa
        + hit("z", "TIGR04246", 578, 3, 577, 100, 1830, 560.0)
        + hit("z", "nitrous_NosZ_RR", 627, 5, 620, 90, 1850, 800.0))
    (tmp_path / "b2.tbl").write_text(
        head + hit("amo", "CH4_NH3mon_ox_A", 243, 1, 243, 2000, 1271, 330.0)   # pmoA on the minus strand ...
        + hit("amo", "Archaeal_AmoA", 183, 1, 183, 4001, 4549, 25.0)           # ... archaeal amoA between its cutoffs
        + hit("amo", "pmoA_all_mafft", 247, 1, 247, 2000, 1260, 300.0)
        + hit("amo", "amoA_all_mafft", 250, 1, 250, 2000, 1260, 90.0)
        + hit("amo", "amoA_all_mafft", 250, 30, 215, 4001, 4549, 60.0))
    for c in ("loose", "strict"):
        run(CONVERT, "bath", "b1.tbl", "b2.tbl", "--cutoffs", c, "--gene-lengths", LENGTHS, "--sample", "S",
            "--out", f"{c}.tsv", cwd=tmp_path)
    head = [["sample", "read_id", "gene"]]
    same = [["S", "two", "nirK"], ["S", "two", "norB"], ["S", "half", "norB"], ["S", "z", "nosZ"], ["S", "amo", "pmoA"]]
    assert rows(tmp_path / "loose.tsv") == head + same + [["S", "amo", "amoA"]]
    assert rows(tmp_path / "strict.tsv") == head + same


# ---------------------------------------------------------------- benchmark_read_level.py --outside-calls

# written by benchmark_read_level.py of commit 53a40d5, before the option existed
SCORES = """\
method\tgene\ttp\tfp\tfn\tprecision\tprecision_ci\trecall\trecall_ci\tf1\tprecision_min\trecall_min\tverdict
ont_ghg_meta\tamoA\t0\t0\t0\t\tnan-nan\t\tnan-nan\t\t0.9500\t0.8500\tno_data
ont_ghg_meta\tmcrA\t1\t0\t0\t1.0000\t1.000-1.000\t1.0000\t1.000-1.000\t1.0000\t0.9800\t0.9000\tpass
ont_ghg_meta\tnirK\t1\t0\t0\t1.0000\t1.000-1.000\t1.0000\t1.000-1.000\t1.0000\t0.9000\t0.8500\tpass
ont_ghg_meta\tnirS\t0\t1\t0\t0.0000\t0.000-0.000\t\tnan-nan\t\t0.9500\t0.9000\tfail
ont_ghg_meta\tnorB\t1\t0\t0\t1.0000\t1.000-1.000\t1.0000\t1.000-1.000\t1.0000\t0.9000\t0.8500\tpass
ont_ghg_meta\tnosZ\t0\t0\t0\t\tnan-nan\t\tnan-nan\t\t0.9500\t0.8000\tno_data
ont_ghg_meta\tpmoA\t0\t0\t0\t\tnan-nan\t\tnan-nan\t\t0.9500\t0.8500\tno_data
per_read_best_hit\tamoA\t0\t0\t0\t\tnan-nan\t\tnan-nan\t\t0.9500\t0.8500\tno_data
per_read_best_hit\tmcrA\t1\t0\t0\t1.0000\t1.000-1.000\t1.0000\t1.000-1.000\t1.0000\t0.9800\t0.9000\tpass
per_read_best_hit\tnirK\t1\t0\t0\t1.0000\t1.000-1.000\t1.0000\t1.000-1.000\t1.0000\t0.9000\t0.8500\tpass
per_read_best_hit\tnirS\t0\t1\t0\t0.0000\t0.000-0.000\t\tnan-nan\t\t0.9500\t0.9000\tfail
per_read_best_hit\tnorB\t0\t0\t1\t\tnan-nan\t0.0000\t0.000-0.000\t\t0.9000\t0.8500\tfail
per_read_best_hit\tnosZ\t0\t0\t0\t\tnan-nan\t\tnan-nan\t\t0.9500\t0.8000\tno_data
per_read_best_hit\tpmoA\t0\t0\t0\t\tnan-nan\t\tnan-nan\t\t0.9500\t0.8500\tno_data
"""
COPIES = """\
method\tgene\tcalled_copies\ttrue_copies\tratio
ont_ghg_meta\tmcrA\t1\t1\t1.0000
ont_ghg_meta\tnirK\t1\t1\t1.0000
ont_ghg_meta\tnirS\t1\t0\t
ont_ghg_meta\tnorB\t1\t1\t1.0000
per_read_best_hit\tmcrA\t1\t1\t1.0000
per_read_best_hit\tnirK\t1\t1\t1.0000
per_read_best_hit\tnirS\t1\t0\t
per_read_best_hit\tnorB\t0\t1\t0.0000
"""


def benchmark(tmp_path, out, *extra, ok=True):
    (tmp_path / "id2gene.map").write_text("e_mcrA\tmcrA\ne_nirS\tnirS\ne_nirK\tnirK\ne_norB\tnorB\n")
    (tmp_path / "S.ghg_hits.tsv").write_text(
        "r1\te_mcrA\t90\t550\t1\t1650\t1\t0\t1e-100\t900\t550\n"        # true
        "r4\te_nirS\t85\t560\t1\t1680\t1\t0\t1e-90\t800\t560\n"         # false
        "r5\te_nirK\t88\t360\t1\t1080\t1\t0\t1e-90\t700\t360\n"         # two genes on one read, both true
        "r5\te_norB\t87\t450\t4350\t3001\t1\t0\t1e-90\t650\t450\n")
    (tmp_path / "truth.tsv").write_text("sample\tread_id\tgene\nS\tr1\tmcrA\nS\tr5\tnirK\nS\tr5\tnorB\n")
    return run(VAL / "benchmark_read_level.py", "--hits", "S.ghg_hits.tsv", "--id2gene", "id2gene.map",
               "--gene-lengths", LENGTHS, "--truth", "truth.tsv",
               "--criteria", ROOT / "validation/acceptance_criteria.yaml", "--methods", "ont_ghg_meta",
               "per_read_best_hit", "--n-boot", 20, "--out-dir", out, *extra, cwd=tmp_path, ok=ok)


def test_outside_calls_are_scored_and_change_nothing_else(tmp_path):
    benchmark(tmp_path, "old")
    assert (tmp_path / "old/benchmark_scores.tsv").read_text() == SCORES
    assert (tmp_path / "old/benchmark_copies.tsv").read_text() == COPIES
    assert sorted(p.name for p in (tmp_path / "old").rglob("*.tsv")) == [
        "benchmark_copies.tsv", "benchmark_scores.tsv", "ont_ghg_meta.tsv", "per_read_best_hit.tsv"]

    # the outside tool: mcrA found, norB found twice, nirK missed, one false nosZ, one gene without criteria;
    # more columns than needed, as make_read_truth.py writes them
    (tmp_path / "x.tsv").write_text("sample\tread_id\tgene\tcontig\nS\tr1\tmcrA\tc\nS\tr5\tnorB\tc\nS\tr5\tnorB\tc\n"
                                    "S\tr9\tnosZ\tc\nS\tr9\tnarG\tc\n")
    (tmp_path / "none.tsv").write_text("sample\tread_id\tgene\n")
    benchmark(tmp_path, "new", "--outside-calls", "tool_x=x.tsv", "nothing=none.tsv")
    for name, old in (("benchmark_scores.tsv", SCORES), ("benchmark_copies.tsv", COPIES)):
        new = (tmp_path / "new" / name).read_text()
        assert new.startswith(old) and len(new) > len(old)
    for name in ("ont_ghg_meta.tsv", "per_read_best_hit.tsv"):
        assert (tmp_path / "old/calls" / name).read_bytes() == (tmp_path / "new/calls" / name).read_bytes()
    s = pd.read_csv(tmp_path / "new/benchmark_scores.tsv", sep="\t").set_index(["method", "gene"])
    got = {g: s.loc[("tool_x", g), ["tp", "fp", "fn"]].tolist() for g in ("mcrA", "norB", "nirK", "nosZ", "nirS")}
    assert got == {"mcrA": [1, 0, 0], "norB": [1, 1, 0], "nirK": [0, 0, 1], "nosZ": [0, 1, 0], "nirS": [0, 0, 0]}
    assert s.loc[("tool_x", "norB"), ["precision", "recall", "f1"]].tolist() == [0.5, 1.0, 0.6667]
    assert s.xs("nothing")[["tp", "fp", "fn"]].sum().tolist() == [0, 0, 3]
    c = pd.read_csv(tmp_path / "new/benchmark_copies.tsv", sep="\t").set_index(["method", "gene"])
    assert c.loc[("tool_x", "norB")].tolist() == [2, 1, 2.0] and c.loc[("tool_x", "nirK")].tolist() == [0, 1, 0.0]
    assert "narG" not in c.index.get_level_values("gene")

    # only reads that can be judged are scored, for outside tools too
    (tmp_path / "scored.txt").write_text("r1\nr4\nr5\n")
    benchmark(tmp_path, "some", "--outside-calls", "tool_x=x.tsv", "--scored-reads", "scored.txt")
    u = pd.read_csv(tmp_path / "some/benchmark_unscored.tsv", sep="\t")
    assert u.values.tolist() == [["tool_x", "nosZ", 1]]


def test_outside_calls_refuse_what_would_score_wrongly(tmp_path):
    (tmp_path / "x.tsv").write_text("sample\tread_id\tgene\nother\tr1\tmcrA\n")
    assert "sample not in the truth table: other" in benchmark(tmp_path, "a", "--outside-calls", "x=x.tsv", ok=False)
    for spec in ("x.tsv", "ont_ghg_meta=x.tsv", "no name=x.tsv"):
        assert "is not NAME=TABLE" in benchmark(tmp_path, "b", "--outside-calls", spec, ok=False)


def test_reads_for_metamdbg_hold_only_acgt():
    # metaMDBG 1.4 crashes on any other letter; names and qualities must stay as they are
    line = next(x for x in (VAL / "run_comparators.sh").read_text().splitlines() if x.startswith("acgt_only()"))
    reads = "@r1 RYN\nACGTRYSWKMBDHVN\n+\nRYSWKMBDHVNACGT\n@r2\nTTGCA\n+\nNNNNN\n"
    out = subprocess.run(["bash", "-c", line + "\nacgt_only"], input=reads, capture_output=True, text=True, check=True).stdout
    assert out == reads.replace("ACGTRYSWKMBDHVN", "ACGTACCAGACAAAA")


def test_comparison_verdict_follows_the_fixed_rules():
    sys.path.insert(0, str(VAL))
    from comparator_verdict import verdicts
    s, c = [], []

    def add(method, gene, f1, p_ci, r_ci, called, true, fp=0):
        s.append((method, gene, fp, p_ci, r_ci, f1))
        c.append((method, gene, called, true))
    for g, true in (("mcrA", 100), ("nirK", 100), ("norB", 100), ("nosZ", 100)):
        add("ont_ghg_meta", g, 0.9, "0.850-0.950", "0.850-0.950", 80, true)            # ratio error log2(100/80) = 0.322
    add("ont_ghg_meta", "nirS", 0.5, "0.100-0.900", "0.100-0.900", 9, 19)              # 19 copies: not judged
    add("ont_ghg_meta", "amoA", float("nan"), "-", "-", 3, 0, fp=3)
    s.append(("ont_ghg_meta", "pmoA", 0, "-", "-", float("nan")))                      # no true copy, no call: no copy row
    # tool_a: 2 of 4 genes at least as good, so "not better", although its gene ratios are worse
    add("tool_a", "mcrA", 0.9, "0.850-0.950", "0.850-0.950", 50, 100)                  # same F1
    add("tool_a", "nirK", 0.97, "0.960-0.990", "0.900-0.990", 50, 100)                 # higher, precision interval wholly above
    add("tool_a", "norB", 0.5, "0.900-1.000", "0.300-0.500", 50, 100)                  # lower, recall interval wholly below
    add("tool_a", "nosZ", 0.88, "0.800-0.940", "0.800-0.940", 50, 100)                 # lower, intervals overlap
    add("tool_a", "nirS", 1.0, "1.000-1.000", "1.000-1.000", 19, 19)
    add("tool_a", "amoA", float("nan"), "-", "-", 1, 0, fp=1)
    # tool_b: one gene higher without separate intervals, one gene never called; its ratios are right in three of four
    add("tool_b", "mcrA", 0.92, "0.860-0.960", "0.860-0.960", 100, 100)
    add("tool_b", "nirK", 0.1, "0.050-0.200", "0.050-0.200", 100, 100)
    add("tool_b", "norB", 0.1, "0.050-0.200", "0.050-0.200", 100, 100)
    add("tool_b", "nosZ", float("nan"), "-", "0.000-0.000", 0, 100)
    add("tool_b", "nirS", 0.0, "-", "-", 0, 19)
    add("tool_b", "amoA", float("nan"), "-", "-", 7, 0, fp=7)
    s.append(("tool_a", "pmoA", 0, "-", "-", float("nan")))
    add("tool_b", "pmoA", float("nan"), "-", "-", 2, 0, fp=2)                          # counted although the pipeline has none
    add("no_curation", "mcrA", 1.0, "1.000-1.000", "1.000-1.000", 100, 100)             # not an outside tool: no row
    v = verdicts(pd.DataFrame(s, columns=["method", "gene", "fp", "precision_ci", "recall_ci", "f1"]),
                 pd.DataFrame(c, columns=["method", "gene", "called_copies", "true_copies"])).set_index("method")
    assert list(v.index) == ["tool_a", "tool_b"] and set(v.genes) == {4} and "nirS" not in v.columns
    a, b = v.loc["tool_a"], v.loc["tool_b"]
    assert (a.f1_same_or_higher, a.overall, a.ratio_error, a.pipeline_ratio_error, a.ratios) == (2, "not better", 1.0, 0.322, "ahead")
    assert [a[g] for g in ("mcrA", "nirK", "norB", "nosZ")] == ["no difference shown", "worse", "better", "no difference shown"]
    assert (b.f1_same_or_higher, b.overall, b.ratio_error, b.ratios) == (1, "ahead", 0.0, "not better")
    assert [b[g] for g in ("mcrA", "nirK", "norB", "nosZ")] == ["outside F1 higher", "better", "better", "better"]
    assert (a.false_calls_absent_genes, b.false_calls_absent_genes, a.pipeline_false_calls_absent_genes) == (1, 9, 3)


def test_committed_comparison_verdicts_follow_from_the_committed_scores():
    sys.path.insert(0, str(VAL))
    from comparator_verdict import verdicts
    folder, got = ROOT / "validation" / "comparators", {}
    for d in ("panel", "d6331"):
        read = lambda name: pd.read_csv(folder / d / f"{name}.tsv", sep="\t")
        v = verdicts(read("benchmark_scores"), read("benchmark_copies"))
        pd.testing.assert_frame_equal(v.reset_index(drop=True), read("verdict"), check_dtype=False)
        assert len(v) == 8
        got[d] = set(v[v.overall == "not better"].method)
        for variant in ("max_hsps0", "labels_0.6.1") if d == "panel" else ("max_hsps0",):     # the pipeline's rows replaced
            p, s, c = read(f"pipeline_scores_{variant}"), read("benchmark_scores"), read("benchmark_copies")
            q = p[p.gene.isin(c[c.method == "ont_ghg_meta"].gene)]
            q = pd.DataFrame(dict(method=q.method, gene=q.gene, called_copies=q.tp + q.fp, true_copies=q.tp + q.fn))
            w = verdicts(pd.concat([p, s[s.method != "ont_ghg_meta"]]), pd.concat([q, c[c.method != "ont_ghg_meta"]]))
            pd.testing.assert_frame_equal(w.reset_index(drop=True), read(f"verdict_{variant}"), check_dtype=False)
            assert set(w[w.overall == "not better"].method) == got[d]
    assert got == {"panel": {"bath_loose"}, "d6331": {"dmnd_markers_50", "metaflye_loose", "metaflye_strict",
                                                      "metamdbg_loose", "metamdbg_strict"}}
