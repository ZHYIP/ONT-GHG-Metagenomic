#!/usr/bin/env python3
"""Draw the ont-ghg-meta workflow illustration (docs/images/workflow.png/.svg/.pdf).

usage: python3 docs/images/make_workflow_figure.py   (needs matplotlib)
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

OUT = os.path.dirname(os.path.abspath(__file__))
INK, INK2, MUTED, SURFACE = "#0b0b0b", "#52514e", "#8a8984", "#fcfcfb"
OURS_FILL, OURS_EDGE = "#e8f1fc", "#2a78d6"          # stages written in this repository
NFC_FILL, NFC_EDGE = "#efeeea", "#8a8984"             # nf-core pipelines this repository wraps
OUT_FILL, OUT_EDGE = "#fff6e8", "#eda100"             # output files
SOURCE, SINK = "#eb6834", "#1baf7a"                   # gas produced / gas consumed
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK})

fig = plt.figure(figsize=(16, 10.2))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100)
ax.set_ylim(0, 64)
ax.axis("off")
fig.patch.set_facecolor(SURFACE)


def box(x, y, w, h, title, lines=(), fill=OURS_FILL, edge=OURS_EDGE, tsize=10.5, lsize=8.3, step=None):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25,rounding_size=0.8", fc=fill, ec=edge,
                                lw=1.4, zorder=2))
    tx = x + 0.9
    if step is not None:
        ax.add_patch(plt.Circle((x + 1.6, y + h - 1.6), 1.15, color=edge, zorder=3))
        ax.text(x + 1.6, y + h - 1.62, step, ha="center", va="center", color="white", fontsize=9,
                fontweight="bold", zorder=4)
        tx = x + 3.3
    ax.text(tx, y + h - 1.6, title, ha="left", va="center", fontsize=tsize, fontweight="bold", zorder=4)
    for i, line in enumerate(lines):
        ax.text(x + 0.9, y + h - 3.9 - i * 1.75, line, ha="left", va="center", fontsize=lsize, color=INK2,
                zorder=4)


def arrow(x1, y1, x2, y2, color=MUTED, rad=0.0, lw=1.5):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=13, color=color, lw=lw,
                                 connectionstyle=f"arc3,rad={rad}", zorder=1, shrinkA=2, shrinkB=2))


# ---------------------------------------------------------------- title and key
ax.text(1.5, 62.3, "ont-ghg-meta", fontsize=20, fontweight="bold", va="center")
ax.text(17.8, 62.3, "Oxford Nanopore metagenomics for methane (CH₄) and nitrous oxide (N₂O) cycling genes in "
        "environmental samples", fontsize=11.5, color=INK2, va="center")
for i, (fill, edge, lab) in enumerate([(OURS_FILL, OURS_EDGE, "stage in this repository"),
                                       (NFC_FILL, NFC_EDGE, "nf-core pipeline it runs"),
                                       (OUT_FILL, OUT_EDGE, "output file")]):
    x0 = 1.5 + i * 15
    ax.add_patch(FancyBboxPatch((x0, 58.6), 2.2, 1.3, boxstyle="round,pad=0.1,rounding_size=0.3", fc=fill, ec=edge,
                                lw=1.2))
    ax.text(x0 + 3, 59.25, lab, fontsize=8.8, color=INK2, va="center")

# ---------------------------------------------------------------- column 1: inputs
box(1.2, 28.5, 13.3, 26.5, "Inputs", ["ONT R10.4.1 reads", "(FASTQ, 3-5 Gb/sample)", "",
                                  "samplesheet.csv", "sample, group, fastq, host", "",
                                  "environment preset", "soil · paddy · sediment ·", "water · wastewater ·",
                                  "digester · compost · manure", "",
                                  "optional: site metadata", "(fluxes, chemistry, qPCR)"],
    fill="#ffffff", edge=INK2)

# ---------------------------------------------------------------- column 2: validate, preprocess
box(18, 47, 14.5, 8, "Validate", ["samplesheet schema,", "all errors at once"], step="0")
box(18, 30, 14.5, 14.5, "Preprocess", ["chopper QC", "(mean Q ≥ 10, length ≥ 1 kb)", "host-read removal",
                                       "(minimap2; cattle, pig,", "chicken, human, rice, none)",
                                       "raw → qc_pass → host_removed"], step="1")
arrow(14.8, 51, 17.7, 51)
arrow(25.25, 46.7, 25.25, 44.8)

# ---------------------------------------------------------------- column 3: taxonomy, MAGs, read-level GHG
box(37, 48.5, 21, 7, "Read taxonomy", ["Kraken2 profiles, Krona", "(nf-core/taxprofiler)"], fill=NFC_FILL,
    edge=NFC_EDGE, step="2")
box(37, 32, 21, 14, "Assembly and MAGs", ["metaMDBG assembly", "MetaBAT2 + SemiBin2 → DAS Tool",
                                          "CheckM2 quality, GTDB-Tk taxonomy", "(nf-core/mag)"],
    fill=NFC_FILL, edge=NFC_EDGE, step="3")
box(37, 9.5, 21, 20, "GHG genes: read level", ["DIAMOND blastx --long-reads", "vs NCycDB + MCycDB (with decoys)",
                                               "fold-back check: read vs its reverse",
                                               "complement (minimap2), counted once",
                                               "one copy = read region covering", "≥ 50% of the gene",
                                               "curated DB labels, amoA merged",
                                               "copies per Gb of clean reads"], step="4a")
for y in (52, 39, 19.5):
    arrow(32.8, 37.25, 36.7, y, rad=0.0)

# ---------------------------------------------------------------- column 4: MAG roles, env link
box(62, 32, 18, 14, "GHG genes: MAG level", ["galah dereplication", "Prodigal → KofamScan", "CoverM abundance",
                                             "lineage role from GTDB:", "e.g. methanogen vs ANME"], step="4b")
box(62, 9.5, 18, 15.5, "Environment link", ["optional (--env_metadata)", "gene per Gb vs fluxes,",
                                            "chemistry, qPCR", "within-environment Spearman,",
                                            "site bootstrap, BH q", "vs pre-registered expectations"],
    step="4c")
arrow(58.3, 39, 61.7, 39)
arrow(58.3, 17, 61.7, 17)

# ---------------------------------------------------------------- column 5: outputs
outs = [(48.5, 7, "Taxonomic profiles", ["taxprofiler/"]),
        (36, 10, "MAG gene × role table", ["mag_ghg_genes.tsv", "mag_ghg_sample_potential.tsv",
                                          "(% of community per role)"]),
        (21.5, 12, "Gene copies per Gb", ["ghg_reads_per_Gb.tsv", "ghg_reads_counts.tsv",
                                         "ghg_reads_calls.tsv.gz", "(every read call)", "ghg/foldback/"]),
        (9.5, 9.5, "Gene ↔ environment", ["env_associations.tsv", "(supported / contradicted /", "below detection)"])]
for y, h, t, ls in outs:
    box(84, y, 15, h, t, ls, fill=OUT_FILL, edge=OUT_EDGE, tsize=9.6, lsize=8)
arrow(58.3, 52, 83.7, 52)
arrow(80.3, 39, 83.7, 41)
arrow(58.3, 27.5, 83.7, 27.5)
arrow(80.3, 15, 83.7, 15)
ax.text(30.5, 4.1, "", fontsize=1)

# ---------------------------------------------------------------- bottom: what the genes mark
ax.plot([1.2, 98.8], [7.2, 7.2], color="#e6e5e0", lw=1)
ax.text(1.5, 5.6, "What the genes mark", fontsize=10.5, fontweight="bold", va="center")


def chain(y, items):
    """items: list of (molecule, gene, kind) where gene/kind label the arrow AFTER the molecule."""
    x = 15.5
    for mol, gene, kind in items:
        ax.text(x, y, mol, fontsize=9.6, va="center", ha="left", fontweight="bold")
        x += 0.62 * len(mol) + 1.2
        if gene:
            c = SOURCE if kind == "source" else (SINK if kind == "sink" else MUTED)
            ax.add_patch(FancyArrowPatch((x, y), (x + 7.2, y), arrowstyle="-|>", mutation_scale=11, color=c, lw=2))
            ax.text(x + 3.6, y + 0.95, gene, fontsize=8.6, ha="center", va="center", color=c, fontweight="bold",
                    style="italic")
            x += 8.6


chain(4.9, [("CO₂ / acetate / methyl", "mcrA", "source"), ("CH₄", "pmoA", "sink"), ("CO₂", None, None)])
chain(1.6, [("NH₄⁺", "amoA", "other"), ("NH₂OH → NO₂⁻", "nirK / nirS", "other"), ("NO", "norB", "source"),
            ("N₂O", "nosZ", "sink"), ("N₂", None, None)])
for i, note in enumerate(["orange = step that produces the gas, green = step that removes it",
                          "read level = genetic potential (gene copies per Gb);",
                          "the MAG lineage decides the role, e.g. mcrA in ANME oxidises CH₄"]):
    ax.text(73, 5.2 - i * 1.75, note, fontsize=8, color=INK2, va="center")

for ext in ("png", "svg", "pdf"):
    fig.savefig(os.path.join(OUT, f"workflow.{ext}"), dpi=200, facecolor=SURFACE)
print("written", OUT)
