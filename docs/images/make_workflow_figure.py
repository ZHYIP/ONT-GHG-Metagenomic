#!/usr/bin/env python3
"""Draw the ont-ghg-meta workflow figure (docs/images/workflow.png/.svg/.pdf), shown in the README.

usage: python3 docs/images/make_workflow_figure.py   (needs matplotlib)
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

# Colour-blind-friendly semantic palette:
#   blue       = step in this repository
#   grey       = nf-core pipeline it runs
#   teal-green = new in 0.7 (HiFi reads, search of each strand, guild calls)
#   amber      = output
INK, INK2, MUTED, SURFACE = "#111315", "#43464b", "#6e7278", "#fcfcfb"
OURS_FILL, OURS_EDGE, OURS_BG = "#ebf3fc", "#1d6fd6", "#f5f9fe"
NFC_FILL, NFC_EDGE = "#f0efeb", "#6e6d68"
NEW_FILL, NEW_EDGE, NEW_INK = "#dff4ec", "#0f8a65", "#095c43"
OUT_FILL, OUT_EDGE = "#fff5e4", "#d97706"

plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK})

UP = 10.0  # room for the guild step: all cards above GHG_READ_TABLE sit this much higher
fig = plt.figure(figsize=(14, 16.5 * (128 + UP) / 128))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 100)
ax.set_ylim(0, 128 + UP)
ax.axis("off")
fig.patch.set_facecolor(SURFACE)

LS = 2.30  # standard body line spacing


def pill(x_right, y_center, text, fill=OURS_FILL, edge=OURS_EDGE, text_color=None, fontsize=8.3):
    """Draw a right-aligned rounded stage badge (e.g. ./run_pipeline.sh stage name)."""
    w = max(4.2, len(text) * 0.56 + 1.5)
    h = 2.1
    x = x_right - w
    ax.add_patch(FancyBboxPatch((x, y_center - h / 2), w, h,
                                boxstyle="round,pad=0.08,rounding_size=0.65",
                                fc=fill, ec=edge, lw=1.1, zorder=4))
    ax.text(x + w / 2, y_center, text, ha="center", va="center",
            fontsize=fontsize, fontweight="bold", color=text_color or edge, zorder=5)
    return x


def box(x, y, w, h, title, lines=(), fill=OURS_FILL, edge=OURS_EDGE, step=None, stage=None,
        stage_pos="top", tsize=11, lsize=9.1, lw=1.6, bold_lines=(), line_spacing=LS,
        highlight_rows=None, top_pad=5.35):
    """Draw a rounded workflow card with optional step circle, stage pill, and highlighted rows."""
    highlight_rows = highlight_rows or {}
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.2,rounding_size=0.85",
                                fc=fill, ec=edge, lw=lw, zorder=2))
    hy = y + h - 2.35
    tx = x + 1.3
    if step:
        ax.add_patch(plt.Circle((x + 2.35, hy), 1.4, color=edge, zorder=3))
        ax.text(x + 2.35, hy, step, ha="center", va="center", color="white",
                fontsize=8.6, fontweight="bold", zorder=4)
        tx = x + 4.45
    ax.text(tx, hy, title, fontsize=tsize, fontweight="bold", va="center", zorder=4)
    if stage:
        s_text, s_fill, s_edge, s_ink = stage
        py = hy if stage_pos == "top" else y + 1.95
        pill(x + w - 1.0, py, s_text, fill=s_fill, edge=s_edge, text_color=s_ink)
    for i, ln in enumerate(lines):
        ly = y + h - top_pad - i * line_spacing
        if i in highlight_rows:
            hf, he, hi = highlight_rows[i]
            ax.add_patch(FancyBboxPatch((x + 0.85, ly - 1.05), w - 1.7, 2.1,
                                        boxstyle="round,pad=0.06,rounding_size=0.45",
                                        fc=hf, ec=he, lw=1.2, zorder=3))
            ax.text(x + 1.35, ly, ln, fontsize=lsize, color=hi,
                    va="center", zorder=4, fontweight="bold")
        else:
            ax.text(x + 1.3, ly, ln, fontsize=lsize, color=INK if i in bold_lines else INK2,
                    va="center", zorder=4, fontweight="bold" if i in bold_lines else "normal")


def arrow(x1, y1, x2, y2, color=MUTED, ls="-"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=13,
                                 color=color, lw=1.5, linestyle=ls, zorder=1, shrinkA=0, shrinkB=1))


def line(xs, ys, color=MUTED, ls="-"):
    ax.plot(xs, ys, color=color, lw=1.5, ls=ls, zorder=1, solid_capstyle="butt")


# ---------------------------------------------------------------- title and legend
ax.text(2.0, 125 + UP, "ont-ghg-meta 0.7.0", fontsize=20, fontweight="bold", va="center")
ax.text(29.5, 125 + UP, "Long-read metagenomics for CH₄ and N₂O cycling genes", fontsize=12, color=INK2, va="center")

legend_items = [
    (2.0,  OURS_FILL, OURS_EDGE, "step in this repository"),
    (24.0, NFC_FILL,  NFC_EDGE,  "nf-core pipeline it runs"),
    (46.5, NEW_FILL,  NEW_EDGE,  "new in 0.7"),
    (62.0, OUT_FILL,  OUT_EDGE,  "output"),
]
for lx, f, e, label in legend_items:
    ax.add_patch(FancyBboxPatch((lx, 120.2 + UP), 2.8, 1.9, boxstyle="round,pad=0.1,rounding_size=0.4",
                                fc=f, ec=e, lw=1.4))
    ax.text(lx + 3.8, 121.15 + UP, label, fontsize=9.4, color=INK2, va="center")

pill(82.8, 121.15 + UP, "stage", fill="white", edge=OURS_EDGE, text_color=OURS_EDGE, fontsize=8.3)
ax.text(83.6, 121.15 + UP, "= ./run_pipeline.sh", fontsize=9.0, color=MUTED, style="italic", va="center")

# ---------------------------------------------------------------- inputs, 0 Validate, 1 Preprocess
# Symmetric input cards on left and right (same y and h)
box(2.0, 105.5 + UP, 22.0, 11.8, "Raw long reads",
    ["Nanopore R10.4.1 FASTQ", "or PacBio HiFi FASTQ  ★", "samplesheet.csv"],
    fill="white", edge=INK2, tsize=10.8, lsize=9.2, line_spacing=2.45,
    highlight_rows={1: (NEW_FILL, NEW_EDGE, NEW_INK)})

box(29.5, 109.5 + UP, 41.0, 7.8, "Validate",
    ["Samplesheet + hosts checked, all errors reported at once"],
    step="0", stage=("validate", "white", OURS_EDGE, OURS_EDGE), tsize=11, lsize=9.1)

box(76.0, 105.5 + UP, 22.0, 11.8, "Preset per environment",
    ["soil · paddy · sediment · water", "wastewater · digester", "compost · manure"],
    fill="white", edge=INK2, tsize=10.6, lsize=8.9, line_spacing=2.3)

box(29.5, 93.4 + UP, 41.0, 12.6, "Preprocess",
    ["chopper QC (mean Q ≥ 10, length ≥ 1 kb)",
     "Host removal with minimap2, per sample",
     "raw → qc_pass → host_removed"],
    step="1", stage=("preprocess", "white", OURS_EDGE, OURS_EDGE),
    tsize=11, lsize=9.1, line_spacing=2.35, bold_lines=(2,))

arrow(24.4, 113.4 + UP, 29.1, 113.4 + UP)
arrow(50.0, 109.1 + UP, 50.0, 106.4 + UP)
line([75.6, 73.2, 73.2], [111.4 + UP, 111.4 + UP, 99.7 + UP], ls=(0, (3, 2)))
arrow(73.2, 99.7 + UP, 70.9, 99.7 + UP, ls=(0, (3, 2)))
ax.text(74.0, 102.5 + UP, "preset", fontsize=8.5, color=MUTED, style="italic")

# Branch from 1 Preprocess to the three main tracks
ax.text(51.4, 90.2 + UP, "clean reads + auto-generated samplesheets", fontsize=9.2, color=INK2,
        style="italic", va="center")
line([50.0, 50.0], [93.0 + UP, 88.0 + UP])
line([11.25, 73.75], [88.0 + UP, 88.0 + UP])
for bx in (11.25, 35.0, 73.75):
    arrow(bx, 88.0 + UP, bx, 85.9 + UP)

# ---------------------------------------------------------------- column geometry
#   Col 1 (taxprofiler / Taxonomic profiles):  x=2.0..20.5  (w=18.5, cx=11.25)
#   Col 2 (mag + 4b / MAG table):              x=22.5..47.5 (w=25.0, cx=35.00)
#   Col 3+4 (4a read level):                   x=49.5..98.0 (w=48.5, cx=73.75)
#   Output 3 (Read-level genes):               x=49.5..74.0 (w=24.5, cx=61.75)
#   4c (Environment link):                     x=67.0..98.0 (w=31.0, cx=82.50)
#   Output 4 (Gene <-> environment):           x=76.0..98.0 (w=22.0, cx=87.00)

# ---------------------------------------------------------------- column 1: 2 nf-core/taxprofiler
box(2.0, 73.1 + UP, 18.5, 12.4, "nf-core/taxprofiler",
    ["Kraken2 read taxonomy", "Krona plots"],
    fill=NFC_FILL, edge=NFC_EDGE, step="2",
    stage=("taxprofiler", "white", NFC_EDGE, NFC_EDGE), stage_pos="bottom",
    tsize=10.0, lsize=9.0, line_spacing=2.35)

# ---------------------------------------------------------------- column 2: 3 nf-core/mag + 4b MAG level
box(22.5, 70.5 + UP, 25.0, 15.0, "nf-core/mag 5.5.0",
    ["metaMDBG assembly",
     "MetaBAT2 + SemiBin2 → DAS Tool",
     "CheckM2 quality",
     "GTDB-Tk taxonomy"],
    fill=NFC_FILL, edge=NFC_EDGE, step="3",
    stage=("mag", "white", NFC_EDGE, NFC_EDGE),
    tsize=10.5, lsize=9.0, line_spacing=2.35)

box(22.5, 37.8, 25.0, 28.6 + UP, "GHG genes: MAG level",
    ["galah dereplication",
     "Prodigal → KofamScan",
     "CoverM abundance",
     "Lineage role from GTDB:",
     "  methanogen vs ANME",
     "  methanotroph vs ammonia oxidiser",
     "Methanogen requires an archaeal",
     "  (d__Archaea) GTDB lineage"],
    step="4b", stage=("ghg", "white", OURS_EDGE, OURS_EDGE),
    tsize=10.5, lsize=8.9, line_spacing=3.75, top_pad=6.2, bold_lines=(3,))

arrow(35.0, 70.1 + UP, 35.0, 66.8 + UP)

# ---------------------------------------------------------------- column 3+4: 4a GHG genes: read level
ax.add_patch(FancyBboxPatch((49.5, 37.8), 48.5, 47.7 + UP, boxstyle="round,pad=0.2,rounding_size=0.85",
                            fc=OURS_BG, ec=OURS_EDGE, lw=1.6, zorder=0))
hy_4a = 83.15 + UP
ax.add_patch(plt.Circle((51.85, hy_4a), 1.4, color=OURS_EDGE, zorder=3))
ax.text(51.85, hy_4a, "4a", ha="center", va="center", color="white", fontsize=8.6, fontweight="bold", zorder=4)
ax.text(53.95, hy_4a, "GHG genes: read level", fontsize=11, fontweight="bold", va="center", zorder=4)
x_ghg_reads = pill(97.0, hy_4a, "ghg-reads", fill="white", edge=OURS_EDGE, text_color=OURS_EDGE, fontsize=8.4)
pill(x_ghg_reads - 0.8, hy_4a, "ghg", fill="white", edge=OURS_EDGE, text_color=OURS_EDGE, fontsize=8.4)

# 4a sub-step 1: MAKE_GHG_DB -> DIAMOND_READS
box(51.5, 70.7 + UP, 44.5, 9.8, "MAKE_GHG_DB → DIAMOND_READS",
    ["NCycDB + MCycDB proteins, with decoys",
     "DIAMOND blastx --long-reads, each strand by itself  ★"],
    tsize=9.8, lsize=9.0, line_spacing=2.3, top_pad=5.15,
    highlight_rows={1: (NEW_FILL, NEW_EDGE, NEW_INK)})
arrow(73.75, 70.3 + UP, 73.75, 67.0 + UP)
ax.text(74.8, 68.65 + UP, "hits", fontsize=8.6, color=MUTED, style="italic", va="center")

# 4a sub-step 2: FOLDBACK_READS
box(51.5, 54.4 + UP, 44.5, 12.2, "FOLDBACK_READS",
    ["Reads with hits on both strands vs own reverse complement",
     "Fold-back (one molecule read there & back) → gene counted once",
     "Inverted gene pair (> ~500 bp apart) → both copies count"],
    tsize=9.8, lsize=8.9, line_spacing=2.3, top_pad=5.15, bold_lines=(1, 2))
arrow(73.75, 54.0 + UP, 73.75, 51.8 + UP)

# 4a sub-step 3: GHG_READ_TABLE
box(51.5, 39.0 + UP, 44.5, 12.4, "GHG_READ_TABLE",
    ["One copy = read region covering ≥ 50% of the usual gene length",
     "Copies per Gb of clean reads, each base counted once",
     "CH₄ & N₂O indices per sample (pmoA + amoA as one family)"],
    tsize=9.8, lsize=8.9, line_spacing=2.45, top_pad=5.05)
arrow(73.75, 48.6, 73.75, 46.8)

# 4a sub-step 4: guild calls on the counted copies (new in 0.7)
box(51.5, 39.0, 44.5, 7.4, "Guild of each counted copy  ★",
    ["mcrA: methanogen or ANME · nosZ: clade I or II · else unresolved"],
    fill=NEW_FILL, edge=NEW_EDGE, tsize=9.8, lsize=8.9, top_pad=5.05)

# ---------------------------------------------------------------- 4c Environment link (optional)
box(67.0, 21.8, 31.0, 12.2, "Environment link (optional)",
    ["Genes/Gb + indices vs fluxes, chemistry, qPCR",
     "Within-environment Spearman, site bootstrap, BH q",
     "vs pre-registered expectations"],
    step="4c", tsize=10.0, lsize=8.6, line_spacing=2.3, top_pad=5.25)
# ENV_LINK runs in both stages that take --env_metadata, so both pills, bottom right (the title fills the top row)
x_env_reads = pill(97.0, 21.8 + 1.95, "ghg-reads", fill="white", edge=OURS_EDGE, text_color=OURS_EDGE, fontsize=8.4)
pill(x_env_reads - 0.8, 21.8 + 1.95, "ghg", fill="white", edge=OURS_EDGE, text_color=OURS_EDGE, fontsize=8.4)

# Arrow from 4a to 4c (explicitly labelled per Gb + indices)
arrow(82.5, 37.4, 82.5, 34.4)
ax.text(83.5, 35.85, "per Gb + indices", fontsize=8.7, color=INK2, style="italic", va="center")

# ---------------------------------------------------------------- outputs (all equal height, aligned baseline)
OUT_Y, OUT_H = 1.8, 16.4

box(2.0, OUT_Y, 18.5, OUT_H, "Taxonomic profiles",
    ["taxprofiler/"],
    fill=OUT_FILL, edge=OUT_EDGE, tsize=10.0, lsize=9.0, line_spacing=2.3, top_pad=5.15)

box(22.5, OUT_Y, 25.0, OUT_H, "MAG × gene × role table",
    ["mag_ghg_genes.tsv",
     "mag_abundance.tsv",
     "mag_ghg_sample_potential.tsv",
     "mag_mapping_summary.tsv",
     "(community potential, %)"],
    fill=OUT_FILL, edge=OUT_EDGE, tsize=10.0, lsize=8.9, line_spacing=2.25, top_pad=5.05)

box(49.5, OUT_Y, 24.5, OUT_H, "Read-level genes",
    ["ghg_reads_per_Gb.tsv",
     "ghg_reads_counts.tsv",
     "ghg_reads_calls.tsv.gz",
     "ghg_reads_indices.tsv",
     "ghg_reads_guilds.tsv  ★",
     "ghg/foldback/*.tsv",
     "report.html (all of ghg/)"],
    fill=OUT_FILL, edge=OUT_EDGE, tsize=10.0, lsize=8.6, line_spacing=1.85, top_pad=4.3,
    highlight_rows={4: (NEW_FILL, NEW_EDGE, NEW_INK)})

box(76.0, OUT_Y, 22.0, OUT_H, "Gene ↔ environment",
    ["env_associations.tsv",
     "verdicts: supported,",
     "contradicted, below",
     "detection, not measured"],
    fill=OUT_FILL, edge=OUT_EDGE, tsize=10.0, lsize=8.9, line_spacing=2.3, top_pad=5.15)

# Straight, dead-centered arrows into all four output boxes
arrow(11.25, 72.7 + UP, 11.25, OUT_Y + OUT_H + 0.4)
arrow(35.0,  37.4, 35.0,  OUT_Y + OUT_H + 0.4)
arrow(61.75, 37.4, 61.75, OUT_Y + OUT_H + 0.4)
arrow(87.0,  21.4, 87.0,  OUT_Y + OUT_H + 0.4)

OUT = os.path.dirname(os.path.abspath(__file__))
for ext in ("png", "svg", "pdf"):
    fig.savefig(os.path.join(OUT, f"workflow.{ext}"), dpi=200, facecolor=SURFACE)
print("written", OUT)
