"""The data behind -profile test: shipped files are what the generator makes, and the profile names existing files."""
import gzip
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "testdata"


def test_profile_names_files_that_exist_and_stay_small():
    text = (ROOT / "conf" / "test_profile.config").read_text()
    paths = re.findall(r"\$\{projectDir\}/([^\",]+)", text)
    assert len(paths) == 16
    for p in paths:
        assert list(ROOT.glob(p)), f"{p}: not in the repository"
    assert sum(f.stat().st_size for f in DATA.rglob("*") if f.is_file()) < 500_000


def test_shipped_files_are_tracked():
    """*.fastq.gz is ignored in general; a clone without the reads would break the first run of every new user."""
    if not (ROOT / ".git").exists() or not shutil.which("git"):
        pytest.skip("not a git checkout")
    r = subprocess.run(["git", "check-ignore", *map(str, DATA.rglob("*"))], cwd=ROOT, capture_output=True, text=True)
    assert r.stdout == ""


@pytest.mark.skipif(not shutil.which("hmmbuild"), reason="needs HMMER (tests/environment.yml)")
def test_shipped_data_equal_the_generator(tmp_path):
    out = tmp_path / "d"
    subprocess.run([sys.executable, ROOT / "tests" / "minidata" / "make_minidata.py", out], check=True, capture_output=True)
    shipped = sorted(str(f.relative_to(DATA)) for f in DATA.rglob("*") if f.is_file())
    assert len(shipped) == 28
    for name in shipped:
        want, got = (out / name).read_bytes(), (DATA / name).read_bytes()
        if name.endswith(".gz"):                                   # gzip writes the time of day into its header
            want, got = gzip.decompress(want), gzip.decompress(got)
        if name.endswith(".hmm"):                                  # hmmbuild writes the time of day into its file
            want, got = (re.sub(rb"(?m)^DATE .*$", b"", x) for x in (want, got))
        assert want.replace(f"{out}/".encode(), b"") == got, name  # the generator writes absolute paths


def test_sheet_paths_fall_back_to_the_folder_of_the_sheet(tmp_path):
    """A user starts the test profile anywhere, so its relative paths cannot depend on the launch folder."""
    (tmp_path / "S2.fastq.gz").write_text("x")                     # a file in the launch folder wins
    r = subprocess.run([sys.executable, ROOT / "bin" / "validate_samplesheet.py", "--input", DATA / "samplesheet.csv",
                        "--hosts", DATA / "hosts.csv", "--base-dir", tmp_path, "--sheet-dir", DATA,
                        "--out", "out.csv", "--hosts-out", "hosts_out.csv"], cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert (tmp_path / "out.csv").read_text().split() == [
        "sample,group,fastq,host", f"S1,0,{DATA}/S1.fastq.gz,cow", f"S2,1,{tmp_path}/S2.fastq.gz,none"]
    assert (tmp_path / "hosts_out.csv").read_text().split() == ["host,fasta", f"cow,{DATA}/host.fa"]


@pytest.mark.skipif(not shutil.which("diamond"), reason="needs diamond")
def test_read_search_of_the_shipped_reads_is_the_same_every_time(tmp_path):
    """The pipeline searches each strand by itself: in one search of both, thread timing decides between two equal strands (G4 failed on it)."""
    db = tmp_path / "db"
    subprocess.run(["diamond", "makedb", "--in", DATA / "ghg.faa", "-d", db, "--quiet"], check=True)
    for sample, hits in (("S1", 9), ("S2", 14)):
        found = set()
        for threads in ["1"] + ["4"] * 25:
            lines = []
            for strand in ("plus", "minus"):
                r = subprocess.run(["diamond", "blastx", "-q", DATA / f"{sample}.fastq.gz", "-d", db, "--strand", strand, "--long-reads", "--max-hsps", "0",
                                    "--evalue", "1e-10", "--id", "50", "--subject-cover", "50", "-b", "0.4", "-c", "1", "--threads", threads, "--quiet"],
                                   check=True, capture_output=True, text=True)
                lines += r.stdout.splitlines(True)
            found.add("".join(sorted(lines)))
        assert len(found) == 1, f"{sample}: {len(found)} different results"
        assert len(found.pop().splitlines()) == hits
