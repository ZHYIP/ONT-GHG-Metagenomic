#!/usr/bin/env python3
"""Write docs/parameters.md from nextflow_schema.json. Run it after every change of the schema."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def table(schema):
    out = ["# Parameters", "",
           "Made from `nextflow_schema.json` by `scripts/parameters_md.py`; do not edit by hand. Give a parameter as",
           "`--name value`. `${projectDir}` is the folder of the pipeline."]
    for ref in schema["allOf"]:
        group = schema["$defs"][ref["$ref"].split("/")[-1]]
        out += ["", f"## {group['title']}", "", "| Parameter | Type | Default | Description |", "| --- | --- | --- | --- |"]
        for name, p in group["properties"].items():
            default = f"`{json.dumps(p['default']).strip(chr(34))}`" if "default" in p else "not set"
            text = p["description"] + (" One of: " + ", ".join(f"`{v}`" for v in p["enum"]) + "." if "enum" in p else "")
            text += " **Required.**" if name in group.get("required", []) else ""
            out.append(f"| `--{name}` | {p['type']} | {default} | {text} |")
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    page = table(json.loads((ROOT / "nextflow_schema.json").read_text()))
    (ROOT / "docs" / "parameters.md").write_text(page)
