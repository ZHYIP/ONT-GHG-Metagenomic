#!/usr/bin/env python3
"""
Turn a published table into the metadata CSV that --env_metadata / bin/ghg_env_link.py reads, and list the runs to fetch.
Rules, sources and commands: validation/external_evidence/README.md. Nothing is downloaded here.

  external_metadata.py wetland   --table MOESM12.xlsx --runs PRJEB44414.tsv  --out meta.csv --run-list runs.tsv
      Sheet 'Fig1b-d' of doi:10.1038/s41467-022-29161-3. One row per site: N2O_flux = mean of its samples that have reads.
  external_metadata.py antarctic --table MOESM7.xlsx  --runs PRJNA855145.tsv --out meta.csv --run-list runs.tsv
      Sheet 'Fig. 1' of doi:10.1038/s41467-024-47392-4. One row per sample: qpcr_<gene> in copies per Gb of DNA
      (copies per ng / 926). Values above MAX_PER_NG are impossible and are left empty.
  external_metadata.py copies    --reads ghg_reads_per_Gb.tsv --gene-lengths assets/ghg_gene_lengths.tsv --out copies.tsv
      Short reads: reads per Gb x read length / gene length = gene copies per Gb.

--runs is an ENA filereport with run_accession, sample_alias, sample_title, library_strategy, base_count, fastq_ftp.
A sample is matched by its full name only: Y146 and Y146B are two samples.
"""
import argparse
import re
import sys
import zipfile
from xml.etree import ElementTree

import pandas as pd

BP_PER_NG = 9.26e11                   # double-stranded DNA, 650 g/mol per bp
MAX_PER_NG = BP_PER_NG / 2e6          # one copy in every genome of 2 Mb
QPCR = {"Denitrification-nirK": "qpcr_nirK", "Denitrification-nirS": "qpcr_nirS", "Denitrification-nosZ": "qpcr_nosZ"}
MAIN = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"


def read_sheet(path, name):
    """Rows (lists of text) of one xlsx sheet, standard library only."""
    with zipfile.ZipFile(path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            shared = ["".join(t.text or "" for t in si.iter(MAIN + "t"))
                      for si in ElementTree.fromstring(z.read("xl/sharedStrings.xml"))]
        targets = {r.get("Id"): r.get("Target") for r in ElementTree.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        book = ElementTree.fromstring(z.read("xl/workbook.xml"))
        ids = {s.get("name"): s.get(REL + "id") for s in book.iter(MAIN + "sheet")}
        if name not in ids:
            sys.exit(f"external_metadata.py: no sheet '{name}' in {path}")
        rows = []
        for r in ElementTree.fromstring(z.read("xl/" + targets[ids[name]].removeprefix("/xl/"))).iter(MAIN + "row"):
            row = []
            for c in r.iter(MAIN + "c"):
                i = 0
                for ch in re.match("[A-Z]+", c.get("r")).group():
                    i = i * 26 + ord(ch) - 64
                row += [""] * (i - len(row))
                v = c.find(MAIN + "v")
                text = "" if v is None else v.text or ""
                row[i - 1] = shared[int(text)] if c.get("t") == "s" and text else text
            rows.append(row)
    return rows


def wetland_samples(rows):
    """sample, site, N2O_flux from sheet 'Fig1b-d' (first column: sample id, its header is empty)."""
    if rows[0][1:6] != ["Site", "Latitude", "N2O", "Archaeal_amoA", "nir"]:
        sys.exit("external_metadata.py: unexpected header in sheet 'Fig1b-d'")
    df = pd.DataFrame([r[:4] for r in rows[1:] if r and r[0]], columns=["sample", "site", "lat", "N2O_flux"])
    return df.drop(columns="lat").assign(N2O_flux=pd.to_numeric(df["N2O_flux"]))


def antarctic_samples(rows):
    """sample x qpcr_<gene> in copies per Gb of DNA; the sheet holds two regions side by side (columns 0 and 9)."""
    out = {}
    for first in (0, 9):
        gene = ""
        for r in rows:
            r = r + [""] * (first + 6 - len(r))
            gene = r[first].strip() or gene
            sample, per_ng = r[first + 1].strip(), pd.to_numeric(r[first + 5], errors="coerce")
            if gene not in QPCR or not sample or pd.isna(per_ng):
                continue
            if per_ng > MAX_PER_NG:
                print(f"left empty: {sample} {QPCR[gene]} {per_ng:.3g} copies per ng (limit {MAX_PER_NG:.3g})",
                      file=sys.stderr)
                per_ng = None
            out.setdefault(sample, {})[QPCR[gene]] = None if per_ng is None else per_ng * 1e9 / BP_PER_NG
    return pd.DataFrame.from_dict(out, orient="index").rename_axis("sample").reset_index()


def match_runs(samples, runs, name_column, prefix=""):
    """Shotgun runs of the samples in the table, by exact name. Reports what has no partner."""
    runs = runs[runs["library_strategy"] == "WGS"]
    runs = runs.assign(sample=runs[name_column].str.removeprefix(prefix))
    hit = runs[runs["sample"].isin(samples["sample"])]
    for what, names in (("table only", set(samples["sample"]) - set(hit["sample"])),
                        ("archive only", set(runs["sample"]) - set(hit["sample"]))):
        print(f"{what}: {', '.join(sorted(names)) or 'none'}", file=sys.stderr)
    if hit["sample"].duplicated().any():
        sys.exit("external_metadata.py: more than one run for a sample")
    return hit


def run_list(hit, unit):
    """run, unit (name used in the metadata), R1 address, R1 bases expected."""
    return pd.DataFrame({"run": hit["run_accession"], "sample": hit["sample"].map(unit),
                         "r1_url": "https://" + hit["fastq_ftp"].str.split(";").str[0],
                         "r1_bases": pd.to_numeric(hit["base_count"]) // 2}).sort_values(["sample", "run"])


def wetland(rows, runs):
    s = wetland_samples(rows)
    hit = match_runs(s, runs, "sample_title", "Sample_SE-2178-")
    s = s[s["sample"].isin(hit["sample"])]
    meta = s.groupby("site", as_index=False)["N2O_flux"].mean()
    meta.insert(0, "environment", "wetland")
    meta.insert(0, "sample", meta["site"])
    return meta, run_list(hit, dict(zip(s["sample"], s["site"])))


def antarctic(rows, runs):
    s = antarctic_samples(rows)
    hit = match_runs(s, runs, "sample_alias")
    s = s[s["sample"].isin(hit["sample"])].sort_values("sample")
    s.insert(1, "environment", "antarctic")
    return s, run_list(hit, dict(zip(s["sample"], s["sample"])))


def copies(reads_per_gb, gene_aa, read_bp):
    """Gene copies per Gb from short reads per Gb. Genes without a canonical length are left out."""
    genes = [g for g in reads_per_gb.index if g in gene_aa.index]
    return reads_per_gb.loc[genes].mul(read_bp / (3 * gene_aa[genes]), axis=0)


def whole_gene_lengths(path):
    """Gene -> aa. Of assets/ghg_gene_lengths.tsv only the rows set by hand: the others are lower bounds for counting long reads."""
    t = pd.read_csv(path, sep="\t", comment="#", index_col="gene")
    return (t[t["source"] == "hand"] if "source" in t else t)["aa_length"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="what", required=True)
    for name in ("wetland", "antarctic"):
        p = sub.add_parser(name)
        for arg in ("--table", "--runs", "--out", "--run-list"):
            p.add_argument(arg, required=True)
    p = sub.add_parser("copies")
    for arg in ("--reads", "--gene-lengths", "--out"):
        p.add_argument(arg, required=True)
    p.add_argument("--read-bp", type=float, default=150)
    a = ap.parse_args()
    if a.what == "copies":
        copies(pd.read_csv(a.reads, sep="\t", index_col=0), whole_gene_lengths(a.gene_lengths), a.read_bp).to_csv(a.out, sep="\t")
        return
    load, sheet = {"wetland": (wetland, "Fig1b-d"), "antarctic": (antarctic, "Fig. 1")}[a.what]
    meta, runs = load(read_sheet(a.table, sheet), pd.read_csv(a.runs, sep="\t", dtype=str))
    meta.to_csv(a.out, index=False)
    runs.to_csv(a.run_list, sep="\t", index=False)
    print(f"{len(meta)} metadata rows, {len(runs)} runs", file=sys.stderr)


if __name__ == "__main__":
    main()
