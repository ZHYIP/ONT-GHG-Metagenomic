"""validation/strands: the made inverted pairs, the reads that hold both copies, and rule A, on cases worked out by hand."""
import random
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "validation"), str(ROOT / "validation" / "strands")]
import strands.compare as cs  # noqa: E402
from make_pairs import inverted_pair, rc, read_fasta  # noqa: E402

GENE = "ATG" + "GCTGAAAAACTG" * 25 + "TAA"      # 306 bp, no stop in frame before the last codon


def genome(gene=GENE, at=5000, n=12000):
    s = "".join(random.Random(3).choices("ACGT", k=n))
    return s[:at] + gene + s[at + len(gene):]


def test_inverted_pair():
    contig, a, b = inverted_pair(genome(), 5001, 5306)
    assert contig[a[0] - 1:a[1]] == GENE and contig[b[0] - 1:b[1]] == rc(GENE)
    assert a == (3501, 3806) and b == (6807, 7112)           # 3000 + 500 + 306 + 500 + 2000 + 500
    assert len(contig) == 3000 + 1306 + 2000 + 1306 + 3000
    # it needs 3,500 bases before the gene and 5,500 after it, so a gene that ends at 5,306 needs 10,806 bases
    assert inverted_pair(genome(at=3499), 3500, 3805) is None and inverted_pair(genome(at=3500), 3501, 3806) is not None
    assert inverted_pair(genome(n=10805), 5001, 5306) is None and inverted_pair(genome(n=10806), 5001, 5306) is not None


def test_genes_with_a_neighbour_are_left_out(tmp_path):
    (tmp_path / "r.fa").write_text(f">c1 circular=true\n{genome()}\n>c2\n{genome()}\n")
    (tmp_path / "g.tsv").write_text("contig\tstart\tend\tgene\tgenome\nc1\t5001\t5306\tnirK\tG1\nc2\t5001\t5306\tnosZ\tG2\nc2\t9000\t9300\tnorB\tG2\n")
    r = subprocess.run([sys.executable, ROOT / "validation/strands/make_pairs.py", tmp_path / "r.fa", tmp_path / "g.tsv", tmp_path / "o"],
                       capture_output=True, text=True, check=True)
    assert r.stdout.startswith("1 inverted pairs, 2 genes left out: G2 nosZ, G2 norB")
    assert (tmp_path / "o/genes.tsv").read_text() == ("contig\tstart\tend\tgene\tgenome\nG1__pair0\t3501\t3806\tnirK\tG1\n"
                                                      "G1__pair0\t6807\t7112\tnirK\tG1\n")
    assert list(read_fasta(tmp_path / "o/refs.fasta")) == ["G1__pair0"]


def test_reads_with_two_copies():
    seqs = {"c": GENE + "A" * 94 + rc(GENE) + "A" * 94 + GENE}                # copies at 1, 401 (reversed) and 801
    row = lambda read, start: (read, "nirK", "c", str(start), str(start + 305))
    truth = pd.DataFrame([row("r1", 1), row("r1", 401), row("r2", 1), row("r2", 801), row("r3", 1), row("r4", 1), row("r4", 1)],
                         columns=["read_id", "gene", "contig", "gene_start", "gene_end"])
    assert cs.pair_reads(truth, seqs) == ({("r1", "nirK")}, {("r2", "nirK")})


def test_orientation_without_stops_on_either_strand():
    gene = "ATG" + "GCC" * 60 + "TAA"                                         # neither strand has a stop codon before its last codon
    assert (cs.orientation(gene), cs.orientation(rc(gene))) == (1, -1)
    shut = "ATG" + "GCC" * 60 + "CTA" + "TAA"                                 # its reverse complement starts TTA TAG: one stop on the way
    assert (cs.orientation(shut), cs.orientation(rc(shut))) == (1, -1)


def test_rule_a():
    assert cs.needed(100, {"pipeline": 60, "strands": 80}) == []              # 20 of 40 missed: just half
    assert [x[0] for x in cs.needed(100, {"pipeline": 60, "strands": 79})] == ["A"]
    assert "95 %" in cs.needed(100, {"pipeline": 95, "strands": 100})[0]
