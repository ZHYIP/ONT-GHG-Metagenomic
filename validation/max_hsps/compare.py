#!/usr/bin/env python3
"""compare.py <workdir> <acceptance_criteria.yaml> <outdir>: counts of both arms, differing calls, and the verdict by README.md."""
import csv
import sys
from pathlib import Path

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from panel_verdicts import GENES, counts          # noqa: E402
from score_read_level import load_calls           # noqa: E402

SAMPLES = ("kofam_truth_v1", "msa1002", "d6322")


def judge(rows, seconds, memory, precision_min):
    """rows: gene -> ((tp, fp) default, (tp, fp) hsps0); seconds and memory: (default, hsps0). Returns the failed points."""
    bad = [f"1: {g} has fewer right copies" for g, (a, b) in rows.items() if b[0] < a[0]]
    tp, fp = (sum(b[i] - a[i] for a, b in rows.values()) for i in (0, 1))
    if fp > 0 and (fp > 0.01 * sum(sum(a) for a, _ in rows.values()) or fp > tp):
        bad.append(f"2: {fp} more false calls, {tp} more right ones")
    ok = lambda x, g: not sum(x) or x[0] / sum(x) >= precision_min[g]
    bad += [f"3: {g} falls below its precision minimum" for g, (a, b) in rows.items() if ok(a, g) and not ok(b, g)]
    if seconds[1] > 1.5 * seconds[0]:
        bad.append(f"4: {seconds[1] / seconds[0]:.2f} times as long")
    if memory[1] > 1.2 * memory[0]:
        bad.append(f"4: {memory[1] / memory[0]:.2f} times the memory")
    return bad


def main():
    w, out = Path(sys.argv[1]), Path(sys.argv[3])
    pmin = {g: c["precision_min"] for g, c in yaml.safe_load(open(sys.argv[2]))["read_level"].items()}
    table, runs, diff, failed = [], [], [], []
    for s in SAMPLES:
        truth = pd.read_csv(w / s / "truth/truth.tsv", sep="\t", dtype=str)
        truth = truth[truth["gene"].isin(GENES)].assign(disputed=False)
        paf = (line.split("\t", 12) for line in open(w / s / "truth/reads.paf"))
        placed = {f[0] for f in paf if int(f[11]) >= 20}
        c, sec, mem = {}, {}, {}
        for a in ("default", "hsps0"):
            calls = load_calls(w / s / a / "calls.tsv.gz")
            c[a] = calls[calls["gene"].isin(GENES) & calls["read_id"].isin(placed)]
            t, f = (next(csv.DictReader(open(w / s / a / n), delimiter="\t")) for n in ("time.tsv", "time_foldback.tsv"))
            sec[a], mem[a] = float(t["seconds"]), float(t["peak_GB"])
            hits = sum(1 for _ in open(w / s / a / f"{s}.ghg_hits.tsv"))
            runs.append([s, a, t["seconds"], t["peak_GB"], hits, f["seconds"], len(calls)])
        n = {a: counts(c[a], truth) for a in c}
        table += [[s, g, *n["default"][g][:3], *n["hsps0"][g][:3]] for g in GENES if any(n["default"][g] + n["hsps0"][g])]
        size = {a: c[a].groupby(["read_id", "gene"]).size() for a in c}
        size["true"] = truth.groupby(["read_id", "gene"]).size()
        d = pd.DataFrame(size).fillna(0).astype(int)
        diff += [[s, *k, *v] for k, v in zip(d.index, d[["true", "default", "hsps0"]].values.tolist()) if v[1] != v[2]]
        failed += [f"{s}, {x}" for x in judge({g: (n["default"][g][:2], n["hsps0"][g][:2]) for g in GENES},
                                              (sec["default"], sec["hsps0"]), (mem["default"], mem["hsps0"]), pmin)]
    for name, head, rows in (("counts.tsv", "sample gene tp_default fp_default fn_default tp_hsps0 fp_hsps0 fn_hsps0", table),
                             ("runs.tsv", "sample arm seconds peak_GB hits foldback_seconds calls", runs),
                             ("changed.tsv", "sample read_id gene true default hsps0", diff)):
        pd.DataFrame(rows, columns=head.split()).to_csv(out / name, sep="\t", index=False)
    print("recommended" if not failed else "not recommended:\n" + "\n".join(failed))


if __name__ == "__main__":
    main()
