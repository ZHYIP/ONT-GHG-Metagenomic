"""Every process with a conda line has a container line, and both name the same versions (containers/README.md)."""
import re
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
    assert len(procs) == 17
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
