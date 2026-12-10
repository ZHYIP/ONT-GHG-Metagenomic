"""Negative tests for input validation, static resource-propagation checks, and audit integrity."""
import csv
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
VALIDATOR = ROOT / "bin" / "validate_samplesheet.py"


def make_case(tmp_path, rows, header="sample,group,fastq,host", hosts="host,fasta\ncow,host.fa\n"):
    for f in ("a.fastq.gz", "b.fastq.gz", "host.fa"):
        (tmp_path / f).write_text("x")
    (tmp_path / "hosts.csv").write_text(hosts)
    (tmp_path / "ss.csv").write_text(header + "\n" + "\n".join(rows) + "\n")
    return subprocess.run(
        [sys.executable, VALIDATOR, "--input", "ss.csv", "--hosts", "hosts.csv",
         "--base-dir", str(tmp_path), "--default-host", "cow",
         "--out", "out.csv", "--hosts-out", "hosts_used.csv"],
        cwd=tmp_path, capture_output=True, text=True)


def test_valid_sheet_resolves_paths_and_default_host(tmp_path):
    r = make_case(tmp_path, ["A,0,a.fastq.gz,", "B,1,b.fastq.gz,none"])
    assert r.returncode == 0, r.stderr
    rows = list(csv.DictReader(open(tmp_path / "out.csv")))
    assert [x["host"] for x in rows] == ["cow", "none"]
    assert all(Path(x["fastq"]).is_absolute() for x in rows)
    used = list(csv.DictReader(open(tmp_path / "hosts_used.csv")))
    assert [u["host"] for u in used] == ["cow"] and Path(used[0]["fasta"]).is_absolute()


@pytest.mark.parametrize("rows,needle", [
    (["A,0,a.fastq.gz,", "A,1,b.fastq.gz,"], "duplicate sample id"),
    (["A b,0,a.fastq.gz,"], "invalid sample id"),
    (["A,x,a.fastq.gz,"], "group must be an integer"),
    (["A,0,missing.fastq.gz,"], "fastq not found"),
    (["A,0,a.txt,"], "fastq must end with"),
    (["A,0,a.fastq.gz,", "B,0,a.fastq.gz,"], "fastq already used"),
    (["A,0,a.fastq.gz,goat"], "host 'goat' not in hosts table"),
])
def test_invalid_rows_fail_with_clear_message(tmp_path, rows, needle):
    r = make_case(tmp_path, rows)
    assert r.returncode != 0
    assert needle in r.stderr


def test_missing_column_and_missing_host_genome(tmp_path):
    r = make_case(tmp_path, ["A,0"], header="sample,group")
    assert r.returncode != 0 and "missing required column(s): fastq" in r.stderr
    r = make_case(tmp_path, ["A,0,a.fastq.gz,cow"], hosts="host,fasta\ncow,nope.fa\n")
    assert r.returncode != 0 and "genome for host 'cow' not found" in r.stderr


def test_all_errors_reported_together(tmp_path):
    r = make_case(tmp_path, ["A,x,a.fastq.gz,goat", "A,0,missing.fastq.gz,"])
    assert r.returncode != 0
    assert "4 problem(s)" in r.stderr


# ---------------------------------------------------------------- resource propagation (static)

THREADED = {
    "minimap2": r"-t \$\{task\.cpus\}",
    "chopper": r"-t \$\{task\.cpus\}",
    "diamond blastx": r"--threads \$\{task\.cpus\}",
    "diamond makedb": r"-p \$\{task\.cpus\}",
    "galah cluster": r"--threads \$\{task\.cpus\}",
    "coverm genome": r"-t \$\{task\.cpus\}",
    "exec_annotation": r"--cpu \$\{task\.cpus\}",
}


def process_scripts():
    text = (ROOT / "main.nf").read_text()
    for m in re.finditer(r"process (\w+) \{(.*?)\n\}", text, re.S):
        name, body = m.group(1), m.group(2)
        script = body.split("script:", 1)[-1].split("stub:", 1)[0]
        yield name, script.replace("\\\\\n", " ")


def test_every_threaded_tool_receives_task_cpus():
    checked = 0
    for name, script in process_scripts():
        for tool, pat in THREADED.items():
            for line in script.splitlines():
                if tool in line and not line.strip().startswith("//"):
                    checked += 1
                    assert re.search(pat, line), f"{name}: '{tool}' does not get task.cpus: {line.strip()}"
    assert checked >= 7


# ---------------------------------------------------------------- audit integrity

def test_audit_rows_point_at_existing_tests():
    rows = list(csv.DictReader(open(ROOT / "docs" / "audit.tsv"), delimiter="\t"))
    assert rows
    for r in rows:
        assert r["status"] in {"tested", "partly tested", "untested"}, r
        if r["status"] == "untested":
            assert r["test"] == "-", r
        else:   # one or more tests, "; "-separated, each path[::function] with an optional "(note)"
            for t in r["test"].split(";"):
                path, _, func = t.split("(")[0].strip().partition("::")
                f = ROOT / path
                assert f.exists(), f"audit test file missing: {path} ({r['id']})"
                if func:
                    assert f"def {func}(" in f.read_text(), f"audit test missing: {t.strip()} ({r['id']})"
