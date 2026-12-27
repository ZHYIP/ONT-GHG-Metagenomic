"""validation/scripts/diamond_in_blocks.py: same arguments, blocks in read order, finished blocks kept."""
import gzip
import os
import subprocess
import sys
from pathlib import Path

import pytest

TOOL = Path(__file__).resolve().parents[1] / "validation" / "scripts" / "diamond_in_blocks.py"
# writes one line per read (id and length) and notes how it was called
FAKE = """#!{python}
import os, sys
a = sys.argv[1:]
with open({calls!r}, "a") as fh:
    fh.write(" ".join(os.path.basename(x) for x in a) + "\\n")
if a[0] == "blastx":
    lines = open(a[a.index("-q") + 1]).read().splitlines()
    with open(a[a.index("-o") + 1], "w") as fh:
        fh.writelines(f"{{h[1:]}}\\t{{len(s)}}\\n" for h, s in zip(lines[::4], lines[1::4]))
    print("Algorithm: " + os.environ.get("FAKE_ALGORITHM", "Double-indexed"))
"""


@pytest.fixture
def run(tmp_path):
    fake, calls = tmp_path / "real_diamond", tmp_path / "calls.txt"
    fake.write_text(FAKE.format(python=sys.executable, calls=str(calls)))
    fake.chmod(0o755)
    with gzip.open(tmp_path / "reads.fastq.gz", "wt") as fh:      # 6, 6, 6, 6 and 2 bases
        fh.writelines(f"@r{i}\n{'A' * n}\n+\n{'I' * n}\n" for i, n in enumerate([6, 6, 6, 6, 2], 1))
    (tmp_path / "db.dmnd").write_text("db")

    def go(*args, **env):
        calls.write_text("")
        e = {**os.environ, "REAL_DIAMOND": str(fake), "DIAMOND_BLOCKS": str(tmp_path / "blocks"), "BLOCK_BASES": "10", **env}
        p = subprocess.run([sys.executable, str(TOOL), *args], cwd=tmp_path, env=e, capture_output=True, text=True)
        return p, calls.read_text().splitlines()
    go.dir = tmp_path
    return go


SEARCH = ("blastx", "-q", "reads.fastq.gz", "-d", "db.dmnd", "-o", "out.tsv", "--long-reads", "--id", "50")


def test_blocks_are_joined_in_read_order_with_the_same_arguments(run):
    p, calls = run(*SEARCH)
    assert p.returncode == 0, p.stderr
    # 6 + 6 >= 10 closes a block; the rest of 2 bases is under half a block and joins block 2
    plan = next((run.dir / "blocks").glob("*/plan.tsv"))
    assert plan.read_text() == "1\t1\t2\n2\t3\t5\n"
    assert (run.dir / "out.tsv").read_text() == "r1\t6\nr2\t6\nr3\t6\nr4\t6\nr5\t2\n"
    assert calls == ["blastx -q part_1.fastq -d db.dmnd -o part_1.tsv.tmp --long-reads --id 50",
                     "blastx -q part_2.fastq -d db.dmnd -o part_2.tsv.tmp --long-reads --id 50"]


def test_a_restart_runs_only_the_missing_block(run):
    run(*SEARCH)
    want = (run.dir / "out.tsv").read_text()
    next((run.dir / "blocks").glob("*/part_2.tsv")).unlink()
    (run.dir / "out.tsv").unlink()
    p, calls = run(*SEARCH)
    assert p.returncode == 0 and len(calls) == 1 and "part_2.fastq" in calls[0]
    assert (run.dir / "out.tsv").read_text() == want
    p, calls = run(*SEARCH[:-1], "60")          # other options are another search
    assert p.returncode == 0 and len(calls) == 2


def test_another_algorithm_stops_the_run(run):
    p, calls = run(*SEARCH, FAKE_ALGORITHM="Query-indexed")
    assert p.returncode != 0 and "double-indexed" in p.stderr and len(calls) == 1
    assert not (run.dir / "out.tsv").exists()


def test_a_single_block_is_the_whole_search_so_any_algorithm_is_fine(run):
    p, calls = run(*SEARCH, FAKE_ALGORITHM="Query-indexed", BLOCK_BASES="100")
    assert p.returncode == 0 and len(calls) == 1
    assert (run.dir / "out.tsv").read_text().count("\n") == 5


def test_other_commands_pass_through(run):
    p, calls = run("makedb", "--in", "x.faa", "--db", "x")
    assert p.returncode == 0 and calls == ["makedb --in x.faa --db x"]


def test_a_fasta_query_is_one_plain_search(run):
    """The pipeline's guild step: a small FASTA of read pieces, and a database named without its suffix."""
    (run.dir / "pieces.fna").write_text(">s1\nACGT\n>s2\nACGTAC\n>s3\nAC\n")
    args = ("blastx", "-q", "pieces.fna", "-d", "db", "-o", "out.tsv", "-k0")
    p, calls = run(*args)
    assert p.returncode == 0 and calls == [" ".join(args)]
    assert not (run.dir / "blocks").exists()


def test_a_database_may_be_named_without_its_suffix(run):
    p, calls = run(*("db" if x == "db.dmnd" else x for x in SEARCH))
    assert p.returncode == 0 and len(calls) == 2
    p, calls = run(*SEARCH)                      # the same database under its full name: the same blocks
    assert p.returncode == 0 and calls == []
