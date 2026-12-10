#!/usr/bin/env python3
"""Compare a real mini run against expected.json, exactly.

Checks: read counts per stage, host assignment, gene copies per sample,
per-Gb normalisation against host_removed bases, decoy exclusion, and that
configured threads reached the multi-threaded tools (via each task's .command.sh).
"""
import gzip
import json
import re
import sys
from pathlib import Path

import pandas as pd

results, expected_json, workdir, cpus = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
exp = json.load(open(expected_json))
res = Path(results)
fails = []


def check(cond, msg):
    if not cond:
        fails.append(msg)


rr = pd.read_csv(res / "preprocess/read_retention.tsv", sep="\t")
for s, e in exp.items():
    row = rr[rr["sample"] == s].set_index("stage")
    check(row.loc["raw", "reads"] == e["raw_reads"], f"{s} raw reads {row.loc['raw', 'reads']} != {e['raw_reads']}")
    check(row.loc["qc_pass", "reads"] == e["qc_pass_reads"], f"{s} qc_pass reads {row.loc['qc_pass', 'reads']} != {e['qc_pass_reads']}")
    check(row.loc["host_removed", "reads"] == e["host_removed_reads"], f"{s} host_removed reads {row.loc['host_removed', 'reads']} != {e['host_removed_reads']}")
    check(row.loc["host_removed", "bases"] == e["host_removed_bases"], f"{s} host_removed bases {row.loc['host_removed', 'bases']} != {e['host_removed_bases']}")
    check(set(row["host"]) == {e["host"]}, f"{s} host {set(row['host'])} != {e['host']}")

counts = pd.read_csv(res / "ghg/ghg_reads_counts.tsv", sep="\t", index_col=0)
per_gb = pd.read_csv(res / "ghg/ghg_reads_per_Gb.tsv", sep="\t", index_col=0)
for s, e in exp.items():
    for gene, n in e["genes"].items():
        got = int(counts.loc[gene, s]) if gene in counts.index else 0
        check(got == n, f"{s} {gene} copies {got} != expected {n}")
        if n:
            want = round(n / (e["host_removed_bases"] / 1e9), 3)
            check(abs(per_gb.loc[gene, s] - want) < 1e-3 * max(1, want),
                  f"{s} {gene} per_Gb {per_gb.loc[gene, s]} != {want} (host_removed denominator)")
check("decoy" not in counts.index, "decoy appeared as a gene")
calls = pd.read_csv(res / "ghg/ghg_reads_calls.tsv.gz", sep="\t")
on_fb = (calls["sample"] == "S2") & (calls["read_id"] == "S2_m5")      # the fold-back read, checked below
check((calls.loc[~on_fb, "gene"] == "non_target").sum() == 2, "expected 2 non_target (decoy) regions in S2")
# counting unit: the S1 read holding 36% of nirK (all of nirK_frag) is reported but not counted
check("counted" in calls.columns, "calls table lacks the 'counted' column")
if "counted" in calls.columns:
    partial = calls[(calls["sample"] == "S1") & (calls["gene"] == "nirK") & (calls["counted"] == 0)]
    check(len(partial) == 1, f"expected 1 uncounted partial nirK region in S1, got {len(partial)}")
    if "note" in calls.columns:
        check(list(partial["note"]) == ["partial"], f"partial nirK region note {list(partial['note'])} != ['partial']")
    # fold-back read (R37): S2_m5 holds one mcrA copy, read there and back, and counts once. The mini DB has a
    # single mcrA protein and DIAMOND reports one HSP per read and DB entry, so which half gets the mcrA hit
    # varies between machines; the other half then shows as a second mcrA region (note = foldback) or, when
    # its best remaining hit is the decoy, as non_target. Either way exactly one mcrA copy counts. The strand
    # convention itself is tested in G0 (test_diamond_strand_convention_and_foldback).
    fbr = calls[on_fb]
    fb = fbr[fbr["gene"] == "mcrA"]
    check(len(fbr) in (1, 2), f"fold-back read: expected 1 or 2 regions, got {len(fbr)}")
    check(int(fb["counted"].sum()) == 1, f"fold-back read: {int(fb['counted'].sum())} mcrA copies counted, expected 1")
    check(int(fbr["counted"].sum()) == 1, f"fold-back read: {int(fbr['counted'].sum())} regions counted, expected 1")
    if "note" in calls.columns:
        extra = fbr[fbr["counted"] == 0]
        ok = all((r.gene == "mcrA" and r.note == "foldback") or r.gene == "non_target" for r in extra.itertuples())
        check(ok, f"fold-back read: uncounted region(s) {extra[['gene', 'note']].values.tolist()}")
check("note" in calls.columns, "calls table lacks the 'note' column")

# thread propagation: every real command of these tools must carry the configured cpus
patterns = {"minimap2 -ax": rf"-t {cpus}\b", "chopper": rf"-t {cpus}\b", "diamond blastx": rf"--threads {cpus}\b"}
seen = {k: 0 for k in patterns}
for sh in Path(workdir).rglob(".command.sh"):
    text = sh.read_text()
    for tool, pat in patterns.items():
        for line in [l for l in text.splitlines() if tool in l]:
            seen[tool] += 1
            if tool == "minimap2 -ax" or tool == "chopper":
                check(re.search(pat, line), f"{tool} not run with {cpus} threads: {line.strip()[:120]}")
        if tool == "diamond blastx" and tool in text:
            check(re.search(pat, text), f"diamond not run with {cpus} threads")
            # memory controls passed by run_minidata_test.sh (--ghg_diamond_block 0.4 --ghg_diamond_chunks 1)
            check(re.search(r"-b 0\.4\b", text) and re.search(r"-c 1\b", text),
                  "diamond not run with the requested block size / index chunks")
for tool, n in seen.items():
    check(n > 0, f"no task ran {tool}")

if fails:
    print("MINI RUN FAILED:", *fails, sep="\n  - ", file=sys.stderr)
    sys.exit(1)
print("Mini run matches expected outputs exactly; threads propagated", file=sys.stderr)
