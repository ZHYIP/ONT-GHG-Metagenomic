"""nextflow_schema.json says the same as nextflow.config, and docs/parameters.md is made from it."""
import json
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
SCHEMA = json.loads((ROOT / "nextflow_schema.json").read_text())
PROPS = {n: p for g in SCHEMA["$defs"].values() for n, p in g["properties"].items()}


def value(text):
    text = text.strip()
    if text[0] in "'\"":
        return text[1:-1]
    return {"null": None, "true": True, "false": False}[text] if text.isalpha() else float(text)


def config_params(path):
    block = re.search(r"^params \{\n(.*?)^\}", (ROOT / path).read_text(), re.S | re.M).group(1)
    rows = re.findall(r"^    (\w+)\s*= ('[^']*'|\"[^\"]*\"|\S+)", block, re.M)
    assert len(rows) == len(re.findall(r"^    \w", block, re.M))      # no line was skipped
    return {n: value(v) for n, v in rows}


def test_same_parameters_and_defaults_as_the_config():
    config = config_params("nextflow.config")
    assert len(config) == 37
    assert {n: p.get("default") for n, p in PROPS.items()} == config


def test_schema_is_valid_and_accepts_what_we_ship():
    jsonschema = pytest.importorskip("jsonschema")
    check = jsonschema.Draft202012Validator
    check.check_schema(SCHEMA)
    test_run = config_params("nextflow.config") | config_params("conf/test_profile.config")
    test_run = {n: int(v) if isinstance(v, float) and v.is_integer() else v for n, v in test_run.items() if v is not None}
    assert not list(check(SCHEMA).iter_errors(test_run))
    bad = test_run | {"stage": "everything", "ghg_min_id": 150, "min_q": "ten"}
    assert sorted(e.absolute_path[0] for e in check(SCHEMA).iter_errors(bad)) == ["ghg_min_id", "min_q", "stage"]
    assert len(list(check(SCHEMA).iter_errors({"outdir": "x"}))) == 1      # --input is missing


def test_stages_are_those_the_workflow_knows():
    stages = re.search(r"params\.stage in \[('validate'[^\]]+)\]\)\)", (ROOT / "main.nf").read_text()).group(1)
    assert re.findall(r"'(\w+)'", stages) == PROPS["stage"]["enum"]


def test_parameter_page_is_current():
    from parameters_md import table
    assert (ROOT / "docs" / "parameters.md").read_text() == table(SCHEMA), "run scripts/parameters_md.py"
