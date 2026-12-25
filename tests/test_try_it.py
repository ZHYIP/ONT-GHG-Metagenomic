"""docs/try_it.md as a newcomer meets it: every option, file and number on the page is real."""
import json
import os
import re
import subprocess
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
PAGE = (ROOT / "docs" / "try_it.md").read_text()
CODE = "\n".join(re.findall(r"```bash\n(.*?)```", PAGE, re.S))


def test_options_and_profiles_exist():
    schema = json.loads((ROOT / "nextflow_schema.json").read_text())
    params = {n for g in schema["$defs"].values() for n in g["properties"]}
    used = set(re.findall(r"--(\w+)", CODE))
    assert used == {"stage", "input", "ghg_fasta", "ghg_id2gene", "ghg_diamond_block", "outdir"} and used <= params
    config = (ROOT / "nextflow.config").read_text()
    for profile in {p for group in re.findall(r"-profile (\S+)", CODE) for p in group.split(",")}:
        assert re.search(rf"^    {profile} \{{", config, re.M), profile


def test_expected_table_is_the_known_answer():
    answer = json.loads((ROOT / "tests" / "testdata" / "expected.json").read_text())
    lines = re.search(r"```\n(gene\t.*?)```", PAGE, re.S).group(1).splitlines()
    assert lines[0].split("\t") == ["gene", *answer]
    genes = sorted({g for e in answer.values() for g, n in e["genes"].items() if n})        # the table has no empty rows
    assert [x.split("\t") for x in lines[1:]] == [[g, *(str(e["genes"].get(g, 0)) for e in answer.values())] for g in genes]


def test_files_on_the_page_exist_or_are_outputs():
    for link in re.findall(r"\]\((?!http)([^)#]+)\)", PAGE):
        assert (ROOT / "docs" / link).exists(), link
    build = (ROOT / "scripts" / "build_curated_db.sh").read_text()
    for f in set(re.findall(r" db/(\S+)", CODE)):
        assert f'"$OUT/{f}"' in build, f
    outputs = set(yaml.safe_load((ROOT / "assets" / "contracts.yaml").read_text())["outputs"])
    outputs.add("ghg/ghg_reads_counts.tsv")                       # written by ghg_read_counts.py, checked by G4
    named = set(re.findall(r"out_(?:mine|test)/((?:ghg|preprocess)/[\w./]+)", PAGE))
    assert len(named) == 5 and named <= outputs, named - outputs
    assert "run_info_${stage}.txt" in (ROOT / "main.nf").read_text()
    form = yaml.safe_load((ROOT / ".github" / "ISSUE_TEMPLATE" / "run_report.yml").read_text())
    ids = [b["id"] for b in form["body"] if "id" in b]
    assert "run_report.yml" in PAGE and ids == ["outcome", "run_info", "platform", "chemistry", "basecaller", "sample_type",
                                               "reads", "resources", "problems", "public"]


def test_wrapper_stops_before_any_work_if_a_database_is_missing(tmp_path):
    fake = tmp_path / "bin" / "nextflow"
    fake.parent.mkdir()
    fake.write_text(f"#!/bin/sh\necho started >> {tmp_path}/started\n")
    fake.chmod(0o755)
    from test_validation_and_contracts import clean_env
    env = clean_env() | {"PATH": f"{fake.parent}:{os.environ['PATH']}", "RUN_DIR": str(tmp_path / "runs"),
                        "OUT": str(tmp_path / "out"), "DB": str(tmp_path / "db")}

    (tmp_path / "db" / "ghg").mkdir(parents=True)
    (tmp_path / "db" / "ghg" / "NCyc_MCyc_id2gene.map").write_text("x")
    r = subprocess.run([ROOT / "run_pipeline.sh", "all"], env=env, capture_output=True, text=True, cwd=tmp_path)
    assert r.returncode == 1 and not (tmp_path / "started").exists()
    assert re.findall(r"^Not found: .*/db/(.*)$", r.stdout, re.M) == [
        "ghg/NCyc_MCyc_combined.faa", "kofam/profiles", "kofam/ko_list"]
