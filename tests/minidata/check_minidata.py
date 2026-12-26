#!/usr/bin/env python3
"""Compare a real mini run against expected.json, exactly.

Checks: read counts per stage, host assignment, gene copies per sample,
per-Gb normalisation against host_removed bases less those read twice, decoy exclusion, and that
configured threads reached the multi-threaded tools (via each task's .command.sh).
"""
import gzip
import json
import math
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
            want = round(n / ((e["host_removed_bases"] - e["returned_bases"]) / 1e9), 3)
            check(abs(per_gb.loc[gene, s] - want) < 1e-3 * max(1, want),
                  f"{s} {gene} per_Gb {per_gb.loc[gene, s]} != {want} (host_removed bases less those read twice)")
    share = pd.read_csv(res / f"ghg/foldback/{s}.returned_share.tsv", sep="\t").iloc[0]
    got = tuple(int(share[k]) for k in ("reads_tested", "bases_tested", "returned_bases"))
    check(got == (e["host_removed_reads"], e["host_removed_bases"], e["returned_bases"]), f"{s} returned share: {got}")
check("decoy" not in counts.index, "decoy appeared as a gene")

# read-level indices (written out here, not imported from bin/ghg_indices.py): CuMMO = pmoA + amoA per Gb,
# CH4 = log2((mcrA + 0.5) / (CuMMO + 0.5)), N2O = log2((nosZ + 0.5) / (nirK + nirS + 0.5)), all per Gb
idx = pd.read_csv(res / "ghg/ghg_reads_indices.tsv", sep="\t", index_col=0)
check(sorted(idx.index) == sorted(exp), f"indices samples {sorted(idx.index)} != {sorted(exp)}")
for s, e in exp.items():
    if s not in idx.index:
        continue
    g = {k: v / ((e["host_removed_bases"] - e["returned_bases"]) / 1e9) for k, v in e["genes"].items()}
    cummo = g.get("pmoA", 0) + g.get("amoA", 0)
    want = {"CuMMO_pmoA_amoA_per_Gb": cummo,
            "CH4_balance_index": math.log2((g.get("mcrA", 0) + 0.5) / (cummo + 0.5)),
            "N2O_reduction_index": math.log2((g.get("nosZ", 0) + 0.5) / (g.get("nirK", 0) + g.get("nirS", 0) + 0.5))}
    for col, w in want.items():
        check(abs(idx.loc[s, col] - round(w, 4)) < 1e-4, f"{s} {col} {idx.loc[s, col]} != {round(w, 4)}")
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
    # fused entry (R32): the read with the whole fused gene counts; the read with only its other domain does
    # hit nirK_fused (62% of the entry, past --subject-cover 50) and must leave no nirK region at all
    hits = pd.read_csv(res / "ghg/diamond_hits/S2.ghg_hits.tsv", sep="\t", header=None)
    fused = {r: sorted(set(hits.loc[hits[0] == r, 1])) for r in ("S2_m7", "S2_m8")}
    check(fused == {"S2_m7": ["nirK_fused"], "S2_m8": ["nirK_fused"]}, f"DIAMOND hits of the ctgE reads: {fused}")
    ce = calls[(calls["sample"] == "S2") & calls["read_id"].isin(["S2_m7", "S2_m8"])]
    check(ce[["read_id", "gene", "counted"]].values.tolist() == [["S2_m7", "nirK", 1]],
          f"ctgE reads: calls {ce[['read_id', 'gene', 'counted']].values.tolist()} != [['S2_m7', 'nirK', 1]]")
    # fold-back read (R37): S2_m5 holds one mcrA copy, read there and back. Both halves hit mcrA_ref,
    # so the read shows two mcrA regions on opposite strands: one counts, the other is marked foldback.
    fbr = calls[on_fb]
    got = sorted(fbr[["gene", "counted", "note"]].fillna("").values.tolist()) if "note" in calls.columns else []
    check(got == [["mcrA", 0, "foldback"], ["mcrA", 1, ""]], f"fold-back read S2_m5: regions {got}")
check("note" in calls.columns, "calls table lacks the 'note' column")

# inverted pair (R38): S1_m6 holds two real mcrA copies in opposite orientation, 2 kb apart. It shows mcrA on
# both strands, so FOLDBACK_READS checks it, finds no stretch that is its own reverse complement, and both count.
fbt = {s: pd.read_csv(res / f"ghg/foldback/{s}.foldback.tsv", sep="\t", dtype={"read_id": str})
       for s in ("S1", "S2") if (res / f"ghg/foldback/{s}.foldback.tsv").exists()}
check(set(fbt) == {"S1", "S2"}, f"fold-back tables missing: have {sorted(fbt)}")
if "S1" in fbt:
    row = fbt["S1"][fbt["S1"]["read_id"] == "S1_m6"]
    check(len(row) == 1 and int(row["foldback"].iloc[0]) == 0,
          f"inverted pair S1_m6: expected one fold-back row with foldback = 0, got {row.to_dict('records')}")
    check(set(fbt["S1"]["read_id"]) == {"S1_m6"},
          f"S1 fold-back candidates {sorted(fbt['S1']['read_id'])} != ['S1_m6']")
# side by side (R50): S2_m10 holds two genes for the same nirK protein on one strand, at bases 1001-1900 and 2501-3400
tan = calls[(calls["sample"] == "S2") & (calls["read_id"] == "S2_m10")]
got = sorted(tan.loc[(tan["gene"] == "nirK") & (tan["counted"] == 1), ["qstart", "qend"]].values.tolist())
check(got == [[1001, 1900], [2501, 3400]], f"neighbouring nirK copies on S2_m10: counted at {got}")
# inverted pair of one protein (R51): S2_m11 holds the same nosZ protein on both strands, at bases 1001-1900 and 3901-4800
one = calls[(calls["sample"] == "S2") & (calls["read_id"] == "S2_m11")]
got = sorted(one.loc[(one["gene"] == "nosZ") & (one["counted"] == 1), ["qstart", "qend"]].values.tolist())
check(got == [[1001, 1900], [3901, 4800]], f"nosZ copies in opposite orientation on S2_m11: counted at {got}")
inv = calls[(calls["sample"] == "S1") & (calls["read_id"] == "S1_m6")]
check(int(inv.loc[inv["gene"] == "mcrA", "counted"].sum()) == 2,
      f"inverted pair S1_m6: {int(inv.loc[inv['gene'] == 'mcrA', 'counted'].sum())} mcrA copies counted, expected 2")
if "note" in calls.columns:
    check(not (inv["note"] == "foldback").any(), "inverted pair S1_m6 has a region marked foldback")
if "S2" in fbt:   # the fold-back read shows hits on both strands and must be flagged
    row = fbt["S2"][fbt["S2"]["read_id"] == "S2_m5"]
    check(len(row) == 1 and int(row["foldback"].iloc[0]) == 1,
          f"fold-back read S2_m5 checked but not flagged: {row.to_dict('records')}")
    got = dict(zip(fbt["S2"]["read_id"], fbt["S2"]["foldback"]))
    check(got == {"S2_m5": 1, "S2_m11": 0}, f"S2 reads with hits on both strands: {got}")

# guilds (R47): the copies of a gene split by carrier, nothing added or lost; S1_m8 holds the only ANME mcrA and the only nosZ of S1
gt = pd.read_csv(res / "ghg/ghg_reads_guilds.tsv", sep="\t")
for s, e in exp.items():
    for gene, want in e["guilds"].items():
        got = gt[(gt["sample"] == s) & (gt["gene"] == gene)].set_index("guild")["copies"].to_dict()
        check(got == want, f"{s} {gene} guilds {got} != {want}")
        check(sum(got.values()) == e["genes"][gene], f"{s} {gene}: guilds add up to {sum(got.values())}, counted are {e['genes'][gene]}")
gc = pd.read_csv(res / "ghg/ghg_reads_guild_calls.tsv.gz", sep="\t")
got = gc.loc[gc["read_id"] == "S1_m8", ["qstart", "qend", "gene", "guild"]].values.tolist()
check(sorted(got) == [[1001, 1900, "mcrA", "anme"], [3501, 4400, "nosZ", "clade_I"]], f"S1_m8: guild calls {got}")

# thread propagation: every real command of these tools must carry the configured cpus
patterns = {"minimap2 -ax": rf"-t {cpus}\b", "chopper": rf"-t {cpus}\b", "diamond blastx": rf"--threads {cpus}\b",
            "seqkit stats": rf"-j {cpus}\b", "samtools fastq": rf"-@ {cpus}\b", "pigz": rf"pigz -p {cpus}\b"}
patterns.update({"galah cluster": rf"--threads {cpus}\b", "exec_annotation": rf"--cpu {cpus}\b",
                 "coverm genome": rf"-t {cpus}\b"})
seen = {k: 0 for k in patterns}
for sh in Path(workdir).rglob(".command.sh"):
    text = sh.read_text().replace("\\\n", " ")     # one line per command
    for tool, pat in patterns.items():
        for line in [l for l in text.splitlines() if tool in l]:
            seen[tool] += 1
            if tool != "diamond blastx":
                check(re.search(pat, line), f"{tool} not run with {cpus} threads: {line.strip()[:120]}")
        if tool == "diamond blastx" and tool in text:
            check(re.search(pat, text), f"diamond not run with {cpus} threads")
            # memory controls passed by run_minidata_test.sh (--ghg_diamond_block 0.4 --ghg_diamond_chunks 1)
            check(re.search(r"-b 0\.4\b", text) and re.search(r"-c 1\b", text),
                  "diamond not run with the requested block size / index chunks")
for tool, n in seen.items():
    check(n > 0, f"no task ran {tool}")

# ---- MAG level (R16-R24) and ENV_LINK: expectations from make_minidata.py, known by construction
mx = json.load(open(Path(expected_json).with_name("expected_mag.json")))
reps = sorted(re.sub(r"\.fa\.gz$", "", f.name) for f in (res / "ghg/mags/reps").glob("*.fa.gz"))
check(reps == mx["reps"], f"dereplicated MAGs {reps} != {mx['reps']}")                       # R18
cl = pd.read_csv(res / "ghg/mags/galah_clusters.tsv", sep="\t", header=None, names=["rep", "member"])
cl = {Path(m).name.replace(".fa.gz", ""): Path(r).name.replace(".fa.gz", "") for r, m in cl.values}
check(cl.get("M_methanogen_dup") == "M_methanogen", f"M_methanogen_dup clustered with {cl.get('M_methanogen_dup')}")
check("M_low" not in cl, "M_low (40% complete) reached galah")
g = pd.read_csv(res / "ghg/mag_ghg_genes.tsv", sep="\t", index_col=0, keep_default_na=False)
check(sorted(g.index) == mx["reps"], f"mag_ghg_genes rows {sorted(g.index)} != {mx['reps']}")
for mag, gc in mx["genes"].items():                                                        # R22, R23
    for gene, n in gc.items():
        got = int(g.at[mag, gene]) if mag in g.index and gene in g.columns else None
        check(got == n, f"{mag} {gene} copies {got} != {n}")
for mag, dom in mx["domain"].items():          # taxonomy from both summaries (bac120 + ar53) reached the table
    got = g.at[mag, "gtdb_classification"].split(";")[0] if mag in g.index else None
    check(got == dom, f"{mag} GTDB domain '{got}' != '{dom}'")
for mag, role in mx["role"].items():                                                       # R20
    got = g.at[mag, "role"] if mag in g.index else None
    check(got == role, f"{mag} role '{got}' != '{role}'")
for mag, fl in mx["flags"].items():                                                        # R19
    for flag, v in fl.items():
        got = int(g.at[mag, flag]) if mag in g.index else None
        check(got == v, f"{mag} {flag} {got} != {v}")
for mag in mx["no_proteins"]:      # Prodigal called nothing, KOFAMSCAN still produced an (empty) table
    faa = [f for f in Path(workdir).rglob(f"{mag}.faa") if f.is_file()]
    check(faa and all(f.stat().st_size == 0 for f in faa), f"{mag}: expected an empty Prodigal .faa, got {faa}")
ab = pd.read_csv(res / "ghg/mag_abundance.tsv", sep="\t", index_col=0, keep_default_na=False)
samples = [c for c in ab.columns if c != "gtdb_classification"]
check(samples == ["S1", "S2"], f"mag_abundance samples {samples} != ['S1', 'S2']")             # R24
for s in samples:
    got = sorted(ab.index[ab[s].astype(float) > 0])
    check(got == mx["covered"][s], f"{s}: MAGs with CoverM abundance {got} != {mx['covered'][s]}")
    total = ab[s].astype(float).sum()      # CoverM rounds each value: allow 1e-3 above 100
    check(0 < total <= 100 + 1e-3, f"{s}: MAG abundance sum {total} not in (0, 100]")
pot = pd.read_csv(res / "ghg/mag_ghg_sample_potential.tsv", sep="\t", index_col=0)
carriers = (g.drop(columns=["gtdb_classification", "role"]) .astype(int) > 0).astype(int)
want = carriers.T.dot(ab[samples].astype(float))
for feat in ("mcrA", "nirK", "methanogen", "anaerobic_methanotroph", "N2O_source_no_nosZ"):
    for s in samples:
        check(abs(pot.at[feat, s] - want.at[feat, s]) < 1e-3,
              f"potential {feat} {s} {pot.at[feat, s]} != carriers x abundance {want.at[feat, s]:.4f}")
env = pd.read_csv(res / "ghg/env_associations.tsv", sep="\t")                                # R30 wiring
got = env["verdict"].value_counts().to_dict()
check(got == mx["env_verdicts"], f"ENV_LINK verdicts {got} != {mx['env_verdicts']}")

# MAG mapping summary (R41): binned_pct matches summed MAG abundance and binned_pct + unmapped_pct ~= 100
ms = pd.read_csv(res / "ghg/mag_mapping_summary.tsv", sep="\t").set_index("sample")
check(list(ms.index) == ["S1", "S2"], f"mag_mapping_summary samples {list(ms.index)} != ['S1', 'S2']")
for s in samples:
    want_binned = round(float(ab[s].astype(float).sum()), 4)
    check(abs(float(ms.at[s, "binned_pct"]) - want_binned) < 1e-3,
          f"{s}: binned_pct {ms.at[s, 'binned_pct']} != {want_binned}")
    check(abs(float(ms.at[s, "binned_pct"]) + float(ms.at[s, "unmapped_pct"]) - 100.0) < 0.05,
          f"{s}: binned_pct + unmapped_pct != 100")
    check(int(ms.at[s, "n_mags_detected"]) == len(mx["covered"][s]),
          f"{s}: n_mags_detected {ms.at[s, 'n_mags_detected']} != {len(mx['covered'][s])}")

# Offline HTML run report (R42): rendered with all sections from real outputs
rep_path = res / "ghg/report.html"
check(rep_path.exists() and rep_path.stat().st_size > 0, "ghg/report.html missing or empty")
if rep_path.exists():
    rep_html = rep_path.read_text(encoding="utf-8")
    for needle in ("ont-ghg-meta", "Read retention", "Read-level GHG genes", "MAG-level GHG genes",
                   "Environment associations", "M_methanogen", "M_anme", "anaerobic_methanotroph"):
        check(needle in rep_html, f"ghg/report.html missing expected text '{needle}'")

if fails:
    print("MINI RUN FAILED:", *fails, sep="\n  - ", file=sys.stderr)
    sys.exit(1)
print("Mini run matches expected outputs exactly (read and MAG level, ENV_LINK, report); threads propagated",
      file=sys.stderr)
