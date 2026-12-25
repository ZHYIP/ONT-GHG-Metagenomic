#!/usr/bin/env python3
"""
Generate a self-contained offline HTML run summary report (ghg/report.html)
combining read retention, read-level GHG gene counts/indices, fold-back stats,
and (when present) MAG-level genes/roles/mapping and environment associations.

Uses only Python stdlib + pandas (no external JS/CSS/CDN dependencies).
"""
import argparse
import html
import os

import pandas as pd

CSS = """
:root { --bg: #fcfcfb; --card: #ffffff; --ink: #111315; --ink2: #4b4f56; --border: #e1e4e8;
        --blue: #1d6fd6; --teal: #0f8a65; --amber: #d97706; --red: #c0392b; --muted: #6e7278; }
* { box-sizing: border-box; }
body { font-family: system-ui, -apple-system, "Segoe UI", sans-serif; background: var(--bg);
       color: var(--ink); margin: 0; padding: 24px; line-height: 1.45; }
main { max-width: 1120px; margin: 0 auto; }
h1 { margin: 0 0 4px; font-size: 1.65rem; }
h2 { margin: 28px 0 10px; font-size: 1.2rem; border-bottom: 2px solid var(--border); padding-bottom: 4px; }
h3 { margin: 18px 0 8px; font-size: 1rem; color: var(--ink2); }
.subtitle { color: var(--ink2); margin: 0 0 16px; }
.banner { background: #fff5e4; border: 1px solid #f0c070; border-left: 4px solid var(--amber);
          border-radius: 6px; padding: 10px 14px; font-size: 0.9rem; margin-bottom: 18px; }
.kpis { display: grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: 12px; margin-bottom: 18px; }
.kpi { background: var(--card); border: 1px solid var(--border); border-radius: 8px; padding: 12px 14px; }
.kpi .label { font-size: 0.78rem; color: var(--muted); text-transform: uppercase; letter-spacing: 0.04em; }
.kpi .value { font-size: 1.4rem; font-weight: 700; margin-top: 2px; color: var(--blue); }
.card { background: var(--card); border: 1px solid var(--border); border-radius: 8px;
        padding: 14px 16px; margin-bottom: 14px; overflow-x: auto; }
table { border-collapse: collapse; width: 100%; font-size: 0.86rem; }
th, td { text-align: left; padding: 6px 10px; border-bottom: 1px solid var(--border); white-space: nowrap; }
th { background: #f4f6f8; font-weight: 600; color: var(--ink2); }
tr:hover td { background: #fafbfc; }
.num { text-align: right; font-variant-numeric: tabular-nums; }
.badge { display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 0.78rem; font-weight: 600; }
.b-ok { background: #dff4ec; color: #095c43; }
.b-warn { background: #fff5e4; color: #9a5200; }
.b-bad { background: #fde8e8; color: #9b1c1c; }
.b-muted { background: #f0efeb; color: #52514e; }
.note { font-size: 0.84rem; color: var(--ink2); margin: 6px 0 0; }
svg { max-width: 100%; height: auto; display: block; }
"""


def esc(val):
    if pd.isna(val):
        return ""
    return html.escape(str(val))


def read_tsv(path):
    if not path or not os.path.isfile(path) or os.path.getsize(path) == 0:
        return None
    return pd.read_csv(path, sep="\t", dtype={"sample": str})   # sample "01" stays "01"


def render_table(df, right_cols=None, badge_col=None):
    if df is None or df.empty:
        return '<p class="note">No rows to display.</p>'
    right_cols = set(right_cols or ())
    headers = "".join(
        f'<th class="{"num" if c in right_cols else ""}">{esc(c)}</th>' for c in df.columns
    )
    body_rows = []
    for _, row in df.iterrows():
        cells = []
        for c in df.columns:
            val = row[c]
            cls = "num" if c in right_cols else ""
            if c == badge_col and pd.notna(val):
                s = str(val)
                bcls = (
                    "b-ok" if s in ("supported", "concordant") else
                    "b-bad" if s in ("contradicted", "pipeline_falsified") else
                    "b-warn" if s in ("weak", "below_detection") else "b-muted"
                )
                cell = f'<span class="badge {bcls}">{esc(s)}</span>'
            elif isinstance(val, float) and pd.notna(val):
                cell = esc(f"{val:g}")
            else:
                cell = esc(val)
            cells.append(f'<td class="{cls}">{cell}</td>')
        body_rows.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table><thead><tr>{headers}</tr></thead><tbody>{''.join(body_rows)}</tbody></table>"


def svg_hbar(items, max_val=None, unit="", color="#1d6fd6"):
    """Render a compact horizontal bar chart as inline SVG."""
    if not items:
        return ""
    max_v = max_val if max_val is not None else max((v for _, v in items), default=0.0)
    if max_v <= 0:
        max_v = 1.0
    row_h, pad_top, label_w, bar_w, right_w = 24, 10, 150, 380, 90
    h = pad_top + len(items) * row_h + 8
    w = label_w + bar_w + right_w
    parts = [f'<svg viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img">']
    for i, (label, val) in enumerate(items):
        y = pad_top + i * row_h
        bw = max(0.0, min(1.0, val / max_v)) * bar_w
        parts.append(
            f'<text x="{label_w - 8}" y="{y + 14}" text-anchor="end" font-size="11" fill="#43464b">{esc(label)}</text>'
            f'<rect x="{label_w}" y="{y + 3}" width="{bar_w}" height="14" rx="3" fill="#eef1f5"/>'
            f'<rect x="{label_w}" y="{y + 3}" width="{bw:.1f}" height="14" rx="3" fill="{color}"/>'
            f'<text x="{label_w + bar_w + 8}" y="{y + 14}" font-size="11" fill="#111315">{val:.2f}{esc(unit)}</text>'
        )
    parts.append("</svg>")
    return "".join(parts)


def load_foldback_summary(paths):
    rows = []
    for p in sorted(paths or []):
        df = read_tsv(p)
        sample = os.path.basename(p).replace(".foldback.tsv", "")
        if df is None or df.empty:
            rows.append({"sample": sample, "dual_strand_candidates": 0, "foldback_flagged": 0})
        else:
            rows.append({
                "sample": sample,
                "dual_strand_candidates": int(len(df)),
                "foldback_flagged": int((df["foldback"] == 1).sum()) if "foldback" in df.columns else 0,
            })
    return pd.DataFrame(rows) if rows else None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--read-retention", required=True)
    ap.add_argument("--read-dir", required=True, help="folder with ghg_reads_*.tsv files")
    ap.add_argument("--foldback", nargs="*", default=[])
    ap.add_argument("--mag-dir", help="optional folder with mag_*.tsv files")
    ap.add_argument("--env-assoc", help="optional env_associations.tsv")
    ap.add_argument("--version", default="", help="pipeline version shown in the title (main.nf passes it)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    name = f"ont-ghg-meta {a.version}".strip()   # no stale default version in the title
    rr = read_tsv(a.read_retention)
    rs = read_tsv(os.path.join(a.read_dir, "ghg_reads_summary.tsv"))
    pg = read_tsv(os.path.join(a.read_dir, "ghg_reads_per_Gb.tsv"))
    idx = read_tsv(os.path.join(a.read_dir, "ghg_reads_indices.tsv"))
    fb = load_foldback_summary(a.foldback)

    mag_genes = read_tsv(os.path.join(a.mag_dir, "mag_ghg_genes.tsv")) if a.mag_dir else None
    mag_map = read_tsv(os.path.join(a.mag_dir, "mag_mapping_summary.tsv")) if a.mag_dir else None
    mag_pot = read_tsv(os.path.join(a.mag_dir, "mag_ghg_sample_potential.tsv")) if a.mag_dir else None
    env = read_tsv(a.env_assoc) if a.env_assoc else None

    n_samples = int(len(rs)) if rs is not None else (int(rr["sample"].nunique()) if rr is not None else 0)
    total_gb = float(rs["clean_Gb"].sum()) if rs is not None and "clean_Gb" in rs.columns else 0.0
    total_copies = int(rs["target_gene_copies"].sum()) if rs is not None and "target_gene_copies" in rs.columns else 0
    total_fb = int(fb["foldback_flagged"].sum()) if fb is not None else 0
    n_mags = int(len(mag_genes)) if mag_genes is not None else None

    kpis = [
        ("Samples", str(n_samples)),
        ("Clean bases", f"{total_gb:.4f} Gb"),
        ("Target gene copies", f"{total_copies:,}"),
        ("Fold-back reads", str(total_fb)),
    ]
    if n_mags is not None:
        kpis.append(("Dereplicated MAGs", str(n_mags)))
    kpi_html = "".join(
        f'<div class="kpi"><div class="label">{esc(k)}</div><div class="value">{esc(v)}</div></div>'
        for k, v in kpis
    )

    sections = []

    # 1. Read retention
    ret_chart = ""
    if rr is not None and {"sample", "stage", "bases_frac_raw"} <= set(rr.columns):
        hr = rr[rr["stage"] == "host_removed"]
        items = [(str(r["sample"]), float(r["bases_frac_raw"]) * 100.0) for _, r in hr.iterrows()]
        ret_chart = "<h3>Clean bases retained (% of raw)</h3>" + svg_hbar(items, max_val=100.0, unit="%", color="#1d6fd6")
    sections.append(
        f"<h2>Read retention</h2><div class=\"card\">{ret_chart}"
        f"{render_table(rr, right_cols={'reads', 'bases', 'reads_frac_raw', 'bases_frac_raw'})}</div>"
    )

    # 2. Read-level GHG genes
    gene_chart = ""
    if pg is not None and len(pg) > 0 and len(pg.columns) > 1:
        sample_cols = list(pg.columns[1:])
        means = pg[sample_cols].apply(pd.to_numeric, errors="coerce").mean(axis=1)
        items = [(str(g), float(v)) for g, v in zip(pg.iloc[:, 0], means) if pd.notna(v)]
        gene_chart = "<h3>Mean marker gene copies per Gb across samples</h3>" + svg_hbar(items, unit=" /Gb", color="#0f8a65")
    fb_html = ""
    if fb is not None:
        fb_html = "<h3>Fold-back read check</h3>" + render_table(
            fb, right_cols={"dual_strand_candidates", "foldback_flagged"}
        )
    sections.append(
        "<h2>Read-level GHG genes</h2>"
        f'<div class="card"><h3>Per-sample summary</h3>'
        f"{render_table(rs, right_cols={'clean_reads', 'clean_bases', 'clean_Gb', 'returned_share', 'unique_Gb', 'target_gene_copies', 'non_target_regions'})}"
        f"{gene_chart}"
        f"<h3>Copies per Gb of host-removed reads (bases read twice left out: unique_Gb)</h3>"
        f"{render_table(pg, right_cols=set(pg.columns[1:]) if pg is not None else set())}"
        f"<h3>Read-level CH&#8324; and N&#8322;O indices</h3>"
        f"{render_table(idx, right_cols={'CuMMO_pmoA_amoA_per_Gb', 'CH4_balance_index', 'N2O_reduction_index'})}"
        '<p class="note">CuMMO = pmoA + amoA (reads cannot reliably split them). '
        "CH4_balance_index = log2((mcrA + 0.5) / (pmoA + amoA + 0.5)); "
        "N2O_reduction_index = log2((nosZ + 0.5) / (nirK + nirS + 0.5)).</p>"
        f"{fb_html}</div>"
    )

    # 3. MAG-level section (optional)
    if mag_genes is not None or mag_map is not None or mag_pot is not None:
        map_chart = ""
        if mag_map is not None and {"sample", "binned_pct"} <= set(mag_map.columns):
            items = [(str(r["sample"]), float(r["binned_pct"])) for _, r in mag_map.iterrows()]
            map_chart = "<h3>Clean reads mapped to dereplicated MAGs (%)</h3>" + svg_hbar(
                items, max_val=100.0, unit="%", color="#d97706"
            )
        sections.append(
            "<h2>MAG-level GHG genes &amp; mapping</h2>"
            '<div class="card">'
            f"{map_chart}"
            f"<h3>MAG mapping summary</h3>"
            f"{render_table(mag_map, right_cols={'binned_pct', 'unmapped_pct', 'n_mags_detected'})}"
            '<p class="note">MAG sample potential below is summed relative abundance (%) of all clean reads '
            "mapping to carrier MAGs; interpret alongside binned_pct above.</p>"
            f"<h3>MAG functional roles &amp; gene copies</h3>"
            f"{render_table(mag_genes, right_cols=set(mag_genes.columns) - {'mag', 'gtdb_classification', 'role'} if mag_genes is not None else set())}"
            f"<h3>Community potential (% of clean reads in carrier MAGs)</h3>"
            f"{render_table(mag_pot, right_cols=set(mag_pot.columns[1:]) if mag_pot is not None else set())}"
            "</div>"
        )

    # 4. Environment associations (optional)
    if env is not None:
        sections.append(
            "<h2>Environment associations</h2>"
            '<div class="card">'
            f"{render_table(env, right_cols={'n', 'n_sites', 'rho', 'ci_low', 'ci_high', 'p_perm', 'q_bh'}, badge_col='verdict')}"
            "</div>"
        )

    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(name)} — Run Report</title>
<style>{CSS}</style>
</head>
<body>
<main>
  <h1>{esc(name)}</h1>
  <p class="subtitle">ONT long-read metagenomics summary for CH&#8324; and N&#8322;O cycling genes</p>
  <div class="banner">
    <strong>Scope reminder:</strong> DNA counts measure genetic potential, not gas flux or activity.
    At read level, <code>pmoA</code> and <code>amoA</code> are reported as one CuMMO family;
    lineage roles (methanogen vs ANME, methanotroph vs ammonia oxidiser) require MAG GTDB-Tk taxonomy.
  </div>
  <div class="kpis">{kpi_html}</div>
  {''.join(sections)}
</main>
</body>
</html>
"""
    with open(a.out, "w", encoding="utf-8") as fh:
        fh.write(doc)


if __name__ == "__main__":
    main()
