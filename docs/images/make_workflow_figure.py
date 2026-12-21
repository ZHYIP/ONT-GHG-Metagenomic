#!/usr/bin/env python3
"""Draw the ont-ghg-meta workflow figure (docs/images/workflow.png/.svg/.pdf), shown in the README.

usage: python3 docs/images/make_workflow_figure.py   (needs matplotlib)
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

INK, INK2, MUTED, SURFACE = "#0b0b0b", "#52514e", "#8a8984", "#fcfcfb"
OURS_FILL, OURS_EDGE = "#e8f1fc", "#2a78d6"
NFC_FILL, NFC_EDGE = "#efeeea", "#8a8984"
OUT_FILL, OUT_EDGE = "#fff6e8", "#eda100"
NEW_FILL, NEW_EDGE = "#e6f6ef", "#1baf7a"
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK})

fig = plt.figure(figsize=(14, 16))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100)
ax.set_ylim(0, 124)
ax.axis("off")
fig.patch.set_facecolor(SURFACE)
LS = 2.05  # line spacing


def box(x, y, w, h, title, lines=(), fill=OURS_FILL, edge=OURS_EDGE, step=None, tsize=11, lsize=9, lw=1.6,
        bold_lines=()):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.2,rounding_size=0.8", fc=fill, ec=edge,
                                lw=lw, zorder=2))
    tx = x + 1.2
    if step:
        ax.add_patch(plt.Circle((x + 2.2, y + h - 2.1), 1.35, color=edge, zorder=3))
        ax.text(x + 2.2, y + h - 2.1, step, ha="center", va="center", color="white", fontsize=8.5,
                fontweight="bold", zorder=4)
        tx = x + 4.3
    ax.text(tx, y + h - 2.1, title, fontsize=tsize, fontweight="bold", va="center", zorder=4)
    for i, ln in enumerate(lines):
        ax.text(x + 1.2, y + h - 5.0 - i * LS, ln, fontsize=lsize, color=INK if i in bold_lines else INK2,
                va="center", zorder=4, fontweight="bold" if i in bold_lines else "normal")


def arrow(x1, y1, x2, y2, color=MUTED, ls="-"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=13, color=color, lw=1.4,
                                 linestyle=ls, zorder=1, shrinkA=0, shrinkB=1))


def line(xs, ys, color=MUTED, ls="-"):
    ax.plot(xs, ys, color=color, lw=1.4, ls=ls, zorder=1, solid_capstyle="butt")


# ---------------------------------------------------------------- title and legend
ax.text(2, 121.2, "ont-ghg-meta 0.6.0", fontsize=20, fontweight="bold", va="center")
ax.text(29, 121.2, "ONT metagenomics for CH₄ and N₂O cycling genes", fontsize=12, color=INK2, va="center")
for i, (f, e, t) in enumerate([(OURS_FILL, OURS_EDGE, "step in this repository"),
                               (NFC_FILL, NFC_EDGE, "nf-core pipeline it runs"),
                               (NEW_FILL, NEW_EDGE, "new in 0.6.0"),
                               (OUT_FILL, OUT_EDGE, "output")]):
    x = 2 + i * 24
    ax.add_patch(FancyBboxPatch((x, 116.6), 3.2, 1.9, boxstyle="round,pad=0.1,rounding_size=0.4", fc=f, ec=e,
                                lw=1.4))
    ax.text(x + 4.4, 117.55, t, fontsize=9.5, color=INK2, va="center")

# ---------------------------------------------------------------- inputs, validate, preprocess
box(2, 102.5, 22, 11, "Raw ONT reads", ["R10.4.1 FASTQ", "samplesheet.csv"], fill="white", edge=INK2)
box(76, 102.5, 22, 11, "Preset per environment", ["soil · paddy · sediment · water", "wastewater · digester",
                                                 "compost · manure"], fill="white", edge=INK2, lsize=8.6)
box(32, 106, 36, 7.5, "Validate", ["samplesheet + hosts, all errors at once"], step="0")
box(32, 90, 36, 12, "Preprocess", ["chopper QC (mean Q ≥ 10, length ≥ 1 kb)",
                                   "host removal (minimap2, per sample)", "raw → qc_pass → host_removed"], step="1")
arrow(24.4, 109.75, 31.6, 109.75)
arrow(50, 105.6, 50, 102.4)
line([75.6, 72, 72], [109, 109, 96], ls=(0, (3, 2)))
arrow(72, 96, 68.4, 96, ls=(0, (3, 2)))
ax.text(73, 98.6, "preset", fontsize=8, color=MUTED, style="italic")

# branch to the three columns
ax.text(51.2, 86.9, "clean reads + auto-generated samplesheets", fontsize=9, color=INK2, style="italic",
        va="center")
line([50, 50], [89.6, 84.5])
line([13, 77], [84.5, 84.5])
for x in (13, 40, 77):
    arrow(x, 84.5, x, 82.6)

# ---------------------------------------------------------------- column 1: taxprofiler
box(2, 71, 22, 11.2, "nf-core/taxprofiler", ["Kraken2 read taxonomy", "Krona plots"], fill=NFC_FILL,
    edge=NFC_EDGE, step="2", tsize=10.5)

# ---------------------------------------------------------------- column 2: mag + MAG-level genes
box(27, 62, 26, 20.2, "nf-core/mag 5.5.0", ["metaMDBG assembly", "MetaBAT2 + SemiBin2", "→ DAS Tool",
                                            "CheckM2 quality", "GTDB-Tk taxonomy"], fill=NFC_FILL, edge=NFC_EDGE,
    step="3", tsize=10.5)
box(27, 33, 26, 23, "GHG genes: MAG level", ["galah dereplication", "Prodigal → KofamScan", "CoverM abundance",
                                             "lineage role from GTDB:", "methanogen vs ANME,",
                                             "methanotroph vs ammonia", "oxidiser"], step="4b", tsize=10.5)
arrow(40, 61.6, 40, 56.4)

# ---------------------------------------------------------------- column 3: read-level genes (4a)
ax.add_patch(FancyBboxPatch((56, 30), 42, 52.2, boxstyle="round,pad=0.2,rounding_size=0.8", fc="#f4f8fd",
                            ec=OURS_EDGE, lw=1.6, zorder=0))
ax.add_patch(plt.Circle((58.2, 80.1), 1.35, color=OURS_EDGE, zorder=3))
ax.text(58.2, 80.1, "4a", ha="center", va="center", color="white", fontsize=8.5, fontweight="bold", zorder=4)
ax.text(60.3, 80.1, "GHG genes: read level", fontsize=11, fontweight="bold", va="center")

box(58.5, 66.5, 37, 10.5, "MAKE_GHG_DB → DIAMOND_READS", ["NCycDB + MCycDB proteins, with decoys",
                                                          "DIAMOND blastx --long-reads on every read"],
    tsize=9.8, lsize=8.8)
arrow(77, 66.1, 77, 61.9)
ax.text(78, 64.0, "hits", fontsize=8.5, color=MUTED, style="italic", va="center")
box(58.5, 44.45, 37, 17.15, "FOLDBACK_READS", ["reads with hits on both strands",
                                               "→ self vs reverse complement (minimap2/mappy)",
                                               "fold-back (one molecule read there and back)",
                                               "   → gene counted once",
                                               "inverted gene pair → both copies count",
                                               "   (if > ~500 bp apart)"],
    tsize=9.8, lsize=8.8, bold_lines=(2, 4))
arrow(77, 44.05, 77, 42.45)
box(58.5, 30.8, 37, 11.45, "GHG_READ_TABLE   ★ new indices", ["one copy = read region covering ≥ 50% of the gene",
                                                             "gene copies per Gb of clean reads",
                                                             "CH₄ / N₂O indices per sample (pmoA + amoA)"],
    fill=NEW_FILL, edge=NEW_EDGE, tsize=9.8, lsize=8.8, lw=2.0, bold_lines=(2,))

# ---------------------------------------------------------------- 4c env link
box(70, 13.5, 28, 14, "Environment link (optional)", ["gene per Gb vs fluxes, chemistry, qPCR",
                                                      "within-environment Spearman,", "site bootstrap, BH q",
                                                      "vs pre-registered expectations"], step="4c", tsize=10,
    lsize=8.6)
arrow(88, 32.1, 88, 27.9)

# ---------------------------------------------------------------- outputs
outs = [(2, 22, "Taxonomic profiles", ["taxprofiler/"]),
        (27, 26, "MAG × gene × role table", ["mag_ghg_genes.tsv", "community potential (%)"]),
        (56, 12.5, "Read-level genes", ["ghg_reads_per_Gb.tsv", "ghg_reads_counts.tsv",
                                        "ghg_reads_calls.tsv.gz", "ghg_reads_indices.tsv", "ghg/foldback/*.tsv"]),
        ]
for x, w, t, ls in outs:
    box(x, 1.5, w, 14.5 if x == 56 else 10.5, t, ls, fill=OUT_FILL, edge=OUT_EDGE, tsize=9.8, lsize=8.6)
box(70, 1.5, 28, 8.8, "Gene ↔ environment", ["env_associations.tsv: supported /", "contradicted / below detection"],
    fill=OUT_FILL, edge=OUT_EDGE, tsize=9.8, lsize=8.4)
arrow(13, 70.6, 13, 12.4)
arrow(40, 32.6, 40, 12.4)
line([62, 62], [32.1, 20])
arrow(62, 20, 62, 16.4)
arrow(84, 13.1, 84, 10.6)

OUT = os.path.dirname(os.path.abspath(__file__))
for ext in ("png", "svg", "pdf"):
    fig.savefig(os.path.join(OUT, f"workflow.{ext}"), dpi=200, facecolor=SURFACE)
print("written", OUT)
