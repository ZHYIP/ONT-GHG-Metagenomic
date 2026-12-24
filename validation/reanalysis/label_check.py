#!/usr/bin/env python3
"""
Independent check of the label changes with NCBI's conserved domain models (rules: README.md, section 4).

  controls  RPS-BLAST output of seven known proteins (controls.faa): stops when one is judged wrong
  pick      a fixed random sample of reads per study, gene and kind of change -> picked.tsv, reads.fna, entries.faa
  judge     RPS-BLAST output of both -> check.tsv (gene x group: how often the gene's own model wins) and judged.tsv

CDD had no part in NCycDB, MCycDB or assets/ghg_db_relabel.tsv. KOfam is not used here.
"""
import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import count_labels as cl             # noqa: E402

SEED, PER_CELL, MARGIN = "20261223", 40, 5.0          # reads per study x gene x cell; bits
GROUPS = {"removed": ["contradicted", "unsupported"], "contradicted": ["contradicted"], "unsupported": ["unsupported"],
          "doubtful": ["doubtful"], "gained": ["gained"], "kept": ["kept"]}


def pick(h, per_cell=PER_CELL):
    """The reads with the lowest md5(seed|run|read|gene) of each study x gene x cell. Contradicted and unsupported share
    one cell, removed, so they are drawn in the proportion they have in the data."""
    key = [hashlib.md5(f"{SEED}|{r.run}|{r.qseqid}|{r.gene}".encode()).hexdigest() for r in h.itertuples()]
    h = h.assign(key=key, cell=h["cls"].replace(GROUPS["removed"], "removed")).sort_values("key")
    return (h.groupby(["study", "gene", "cell"], sort=False).head(per_cell)
            .sort_values(["study", "gene", "cell", "key"]).drop(columns=["key", "cell"]))


def judge(hits, gene, models):
    """target | look_alike | unclear | no_model for one sequence. hits: {model: bits}, models: {(gene, model): role}.
    The role of the best model of this gene; unclear when the best of another role is less than MARGIN bits behind."""
    best = {}
    for m, bits in hits.items():
        role = models.get((gene, m))
        if role:
            best[role] = max(bits, best.get(role, 0.0))
    if not best:
        return "no_model"
    order = sorted(best, key=best.get, reverse=True)
    return "unclear" if len(order) > 1 and best[order[0]] - best[order[1]] < MARGIN else order[0]


def wilson(k, n, z=1.96):
    if n == 0:
        return float("nan"), float("nan")
    p, d = k / n, 1 + z * z / n
    mid, half = (p + z * z / (2 * n)) / d, z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return mid - half, mid + half


def summary(judged):
    """One row per level (entry, read), gene and group: verdict counts and the share confirmed as the gene."""
    out = []
    for level in ("entry", "read"):
        for gene in cl.MAIN:
            for group, classes in GROUPS.items():
                v = judged[(judged["gene"] == gene) & judged["cls"].isin(classes)][level].value_counts()
                n = int(v.sum())
                if n:
                    lo, hi = wilson(v.get("target", 0), n)
                    out.append({"level": level, "gene": gene, "group": group, "reads": n,
                                **{k: int(v.get(k, 0)) for k in ("target", "look_alike", "unclear", "no_model")},
                                "confirmed": v.get("target", 0) / n, "ci_low": lo, "ci_high": hi})
    return pd.DataFrame(out)


def load_rps(path):
    """{query: {model: best bits}} from outfmt '6 qseqid stitle bitscore'; the title starts with the model's name."""
    out = {}
    for ln in open(path):
        q, title, bits = ln.rstrip("\n").split("\t")
        m, d = title.split(",")[0], out.setdefault(q, {})
        d[m] = max(float(bits), d.get(m, 0.0))
    return out


def load_models(path):
    t = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    return {(r.gene, r.model): r.role for r in t.itertuples()}


def cmd_pick(a):
    id2gene, relabel = cl.grc.load_id2gene(a.ncyc_map), cl.load_relabel(a.relabel)
    aliases, got = cl.grc.load_table(a.aliases, "from", "to"), []
    for r in pd.read_csv(a.studies, sep="\t", dtype=str).itertuples():
        f = a.hits_dir / f"{r.run}.ncyc.tsv.gz"
        if "ncyc" in r.database.split(",") and f.exists():
            got.append(cl.load_hits(f, id2gene, relabel, aliases, cl.MAIN).assign(study=r.study, run=r.run))
    p = pick(pd.concat(got, ignore_index=True))
    p["read"] = p["run"] + "_" + p["qseqid"] + "_" + p["gene"]
    a.dir.mkdir(parents=True, exist_ok=True)
    p[["study", "run", "read", "gene", "cls", "sseqid", "pident", "bitscore"]].to_csv(a.dir / "picked.tsv", sep="\t",
                                                                                       index=False)
    (a.dir / "reads.fna").write_text("".join(f">{r.read}\n{r.full_qseq}\n" for r in p.itertuples()))
    want, on, seen = set(p["sseqid"]), False, set()
    with open(a.ncyc_faa) as fh, open(a.dir / "entries.faa", "w") as fo:
        for ln in fh:
            if ln[0] == ">":
                i = ln[1:].split()[0] if ln[1:].split() else ""
                on = i in want and i not in seen
                seen.add(i)
            if on:
                fo.write(f">{i}\n" if ln[0] == ">" else ln)
    print(f"{len(p)} reads, {len(want)} entries", file=sys.stderr)


def cmd_controls(a):
    models = load_models(HERE / "cdd_models.tsv")
    ctrl, names = load_rps(a.dir / "controls.rps.tsv"), {}
    for ln in open(HERE / "controls.faa"):
        if ln[0] == ">":
            i, _, gene, role = ln[1:].split()
            names[i] = judge(ctrl.get(i, {}), gene, models), role
    wrong = {i: v for i, v in names.items() if v[0] != v[1]}
    if wrong:
        sys.exit(f"control proteins judged wrong, the check is not valid: {wrong}")
    print(f"{len(names)} control proteins judged right")


def cmd_judge(a):
    cmd_controls(a)
    models = load_models(HERE / "cdd_models.tsv")
    p = pd.read_csv(a.dir / "picked.tsv", sep="\t", dtype=str)
    e, r = load_rps(a.dir / "entries.rps.tsv"), load_rps(a.dir / "reads.rps.tsv")
    p["entry"] = [judge(e.get(x.sseqid, {}), x.gene, models) for x in p.itertuples()]
    p["read"] = [judge(r.get(x.read, {}), x.gene, models) for x in p.itertuples()]
    p.to_csv(a.dir / "judged.tsv", sep="\t", index=False)
    s = summary(p)
    s.to_csv(a.dir / "check.tsv", sep="\t", index=False, float_format="%.4f")
    print(s.to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["controls", "pick", "judge"])
    ap.add_argument("--dir", type=Path, required=True)
    for o in ("studies", "ncyc-map", "ncyc-faa", "relabel", "aliases"):
        ap.add_argument(f"--{o}")
    ap.add_argument("--hits-dir", type=Path)
    a = ap.parse_args()
    {"controls": cmd_controls, "pick": cmd_pick, "judge": cmd_judge}[a.cmd](a)


if __name__ == "__main__":
    main()
