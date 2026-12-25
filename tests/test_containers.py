"""Every process with a conda line has a container line, and both name the same versions (containers/README.md)."""
import csv
import re
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
BIOCONTAINERS = "quay.io/biocontainers/"


def processes():
    """{process: (conda packages {name: version}, container)} from main.nf."""
    out = {}
    for name, body in re.findall(r"^process (\w+) \{(.*?)^\}", (ROOT / "main.nf").read_text(), re.S | re.M):
        conda = re.findall(r"^    conda '([^']+)'$", body, re.M)
        container = re.findall(r"^    container '([^']+)'$", body, re.M)
        assert len(conda) == 1 and len(container) == 1, f"{name}: conda {conda}, container {container}"
        specs = [s.split("::")[1] for s in conda[0].split()]
        assert all("=" in s for s in specs), f"{name}: unpinned package in {specs}"
        out[name] = (dict(s.split("=") for s in specs), container[0])
    return out


def image_versions(image):
    """{package: version} an image name promises; the tools image promises containers/environment.yml."""
    if image.startswith(BIOCONTAINERS):
        tool, tag = image[len(BIOCONTAINERS):].split(":")
        return {tool: tag.split("--")[0]}
    env = yaml.safe_load((ROOT / "containers" / "environment.yml").read_text())
    return dict(d.split("=") for d in env["dependencies"])


def test_conda_and_container_lines_name_the_same_versions():
    procs = processes()
    assert len(procs) == 20
    for name, (conda, image) in procs.items():
        have = image_versions(image)
        assert {p: have.get(p) for p in conda} == conda, f"{name}: {image} against {conda}"


def test_one_tools_tag_everywhere():
    tools = {image for _, image in processes().values() if not image.startswith(BIOCONTAINERS)}
    assert len(tools) == 1
    tag = tools.pop()
    for f in ("containers/Dockerfile", "containers/README.md"):
        found = set(re.findall(r"ghcr\.io/[\w./-]+:[\d.]+\d", (ROOT / f).read_text()))
        assert found == {tag}, f"{f}: {found} against {tag}"


def test_readme_table_lists_every_image_and_its_processes():
    rows = re.findall(r"^\| `([^`]+)` \| ([A-Z_, ]+) \|", (ROOT / "containers" / "README.md").read_text(), re.M)
    table = {(p, image) for image, procs in rows for p in procs.split(", ")}
    assert table == {(name, image) for name, (_, image) in processes().items()}


def test_environment_matches_the_tested_one():
    """The tools image holds the versions that gate G4 runs with (tests/environment.yml)."""
    def versions(path):
        deps = yaml.safe_load((ROOT / path).read_text())["dependencies"]
        return {d.split("=")[0]: d.split("=")[1] for d in deps if "=" in d}
    image, tested = versions("containers/environment.yml"), versions("tests/environment.yml")
    shared = set(image) & set(tested)
    assert len(shared) == 11
    assert {p: image[p] for p in shared} == {p: tested[p] for p in shared}


def test_validator_takes_the_list_of_files_it_cannot_see(tmp_path):
    """In a container the FASTQ and the host genome are out of sight; the workflow lists those that exist."""
    (tmp_path / "ss.csv").write_text("sample,group,fastq,host\nA,0,reads/a.fastq.gz,cow\nB,0,reads/b.fastq.gz,none\n")
    (tmp_path / "hosts.csv").write_text("host,fasta\ncow,cow.fa\n")
    cmd = [sys.executable, ROOT / "bin" / "validate_samplesheet.py", "--input", "ss.csv", "--hosts", "hosts.csv",
           "--hosts-dir", "/elsewhere/config", "--base-dir", "/elsewhere/run", "--files-found", "found.txt",
           "--out", "out.csv", "--hosts-out", "hosts_out.csv"]
    seen = ["/elsewhere/run/reads/a.fastq.gz", "/elsewhere/config/cow.fa"]
    (tmp_path / "found.txt").write_text("\n".join(seen) + "\n")
    r = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 1 and "1 problem(s)" in r.stderr and "fastq not found: reads/b.fastq.gz" in r.stderr
    (tmp_path / "found.txt").write_text("\n".join(seen + ["/elsewhere/run/reads/b.fastq.gz"]) + "\n")
    r = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rows = list(csv.DictReader(open(tmp_path / "out.csv")))
    assert [x["fastq"] for x in rows] == [seen[0], "/elsewhere/run/reads/b.fastq.gz"]


def test_kofam_subset_holds_files_not_links(tmp_path):
    """A link to the user's profile folder would dangle in the KOFAMSCAN container."""
    (tmp_path / "prof").mkdir()
    (tmp_path / "prof" / "K00399.hmm").write_text("HMM\n")
    (tmp_path / "kos.tsv").write_text("ko\tgene\nK00399\tmcrA\n")
    (tmp_path / "ko_list").write_text("knum\nK00399\t1\n")
    subprocess.run([ROOT / "bin" / "kofam_subset.sh", "kos.tsv", "ko_list", "prof", "out"], cwd=tmp_path, check=True)
    assert (tmp_path / "out" / "ghg.hal").read_text() == "K00399.hmm\n"
    hmm = tmp_path / "out" / "K00399.hmm"
    assert not hmm.is_symlink() and hmm.read_text() == "HMM\n"
