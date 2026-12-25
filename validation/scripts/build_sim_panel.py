#!/usr/bin/env python3
"""Rebuild a simulated read panel from a table of accessions, with truth independent of the pipeline's DB.

Panel table (validation/panels/*.tsv): genome, accessions (comma-separated NCBI nuccore), cumo, kofam_miss, why.
`cumo` says whether the organism is known to have pmoA, amoA or neither ('-'). It never sets the truth: it checks
KOfam's, and the build stops when the two disagree, because a truth table that misses a known gene would score
every correct call of it as false. `kofam_miss` names a known gene that KOfam scores below its own threshold:
the truth stays KOfam's, so calls of that gene there count as false, and the table shows the case.
An optional column `depth` gives each genome its own depth (x); without it every genome gets --depth.

  1. genomes from NCBI by accession.version          refs/<genome>.fasta, refs/refs.tsv (md5 per genome)
  2. truth genes: pyrodigal + KofamScan above the KO's own threshold (annotate_mock_refs.py)   genes.tsv
  3. whole genomes simulated with Badread, so every look-alike gene is read as often as a
     real one and nobody chooses which to include                                    reads.fastq.gz
     (--truth-only stops before this step)

Same table, seed and tool versions give the same reads. Run where badread, exec_annotation and a python
with pyrodigal are installed.

The read model is Badread's nanopore2023 (R10.4.1) with --identity as given: it is not fitted to any real
run, so use real mocks for claims about real error profiles.
"""
import argparse
import csv
import gzip
import hashlib
import subprocess
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import annotate_mock_refs as amr       # noqa: E402

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="


def read_panel(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    seen = set()
    for r in rows:
        g = r["genome"]
        if g in seen or "." in g or " " in g or "__" in g:
            sys.exit(f"{path}: genome name '{g}' is repeated or holds a dot, space or double underscore")
        if r["cumo"] not in ("pmoA", "amoA", "-"):
            sys.exit(f"{path}: {g}: cumo must be pmoA, amoA or -")
        if "depth" in r and not float(r["depth"]) > 0:
            sys.exit(f"{path}: {g}: depth must be above 0")
        seen.add(g)
    return rows


def prefixed(genome, fasta_text, accessions):
    """FASTA text with <genome>__<accession.version> headers; every requested accession must be there."""
    lines, got = [], []
    for line in fasta_text.splitlines():
        if line.startswith(">"):
            got.append(line[1:].split()[0])
            line = f">{genome}__{got[-1]}"
        if line:
            lines.append(line)
    if sorted(got) != sorted(accessions):
        sys.exit(f"{genome}: asked NCBI for {accessions}, got {got}")
    return "\n".join(lines) + "\n"


def fetch(row, refs):
    out = refs / f"{row['genome']}.fasta"
    if not out.exists():
        acc = row["accessions"].split(",")
        for i in range(5):
            try:
                text = ""
                for j in range(0, len(acc), 100):       # draft genomes have more contigs than one address can hold
                    with urllib.request.urlopen(EFETCH + ",".join(acc[j:j + 100]), timeout=180) as r:
                        text += r.read().decode()
                    time.sleep(0.5)
                break
            except OSError:
                if i == 4:
                    raise
                time.sleep(3 * (i + 1))
        out.write_text(prefixed(row["genome"], text, acc))
        time.sleep(2)                   # well under the 3 requests a second NCBI allows
    return out


def check_cumo(genes_tsv, panel):
    """Stop unless KOfam finds pmoA / amoA in exactly the genomes the panel names; returns the number of copies."""
    with open(genes_tsv) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    wrong = []
    for r in panel:
        found = {g["gene"] for g in rows if g["genome"] == r["genome"]} & {"pmoA", "amoA"}
        miss = r.get("kofam_miss", "-")
        if found != {r["cumo"]} - {"-", miss}:
            wrong.append(f"{r['genome']}: panel says {r['cumo']} (kofam_miss {miss}), KOfam finds {'+'.join(sorted(found)) or 'neither'}")
    if wrong:
        sys.exit("pmoA/amoA truth does not match the panel:\n  " + "\n  ".join(wrong))
    return len(rows)


def badread_command(row, fasta, seed, a):
    return [a.badread, "simulate", "--reference", str(fasta), "--quantity", f"{float(row.get('depth', a.depth))}x", "--seed", str(seed),
            "--error_model", "nanopore2023", "--qscore_model", "nanopore2023",
            "--identity", a.identity, "--length", a.length]


def simulate(job):
    row, fasta, out, seed, a = job
    genome, cmd = row["genome"], badread_command(row, fasta, seed, a)
    if out.exists():                        # finished before the run was stopped
        return
    tmp = Path(str(out) + ".tmp")
    with gzip.open(tmp, "wb", compresslevel=1) as o, open(str(out) + ".log", "w") as log:
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log)
        for chunk in iter(lambda: p.stdout.read(1 << 20), b""):
            o.write(chunk)
        if p.wait():
            sys.exit(f"badread failed for {genome}; see {out}.log")
    tmp.rename(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--kofam-profiles", required=True)
    ap.add_argument("--ko-list", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--depth", type=float, default=5)
    ap.add_argument("--identity", default="98,99.9,2", help="badread --identity (mean,max,stdev)")
    ap.add_argument("--length", default="8000,7000", help="badread --length (mean,stdev)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--badread", default="badread")
    ap.add_argument("--truth-only", action="store_true", help="stop after genes.tsv, before any read is simulated")
    a = ap.parse_args()
    out = Path(a.out_dir)
    refs, sim = out / "refs", out / "sim"
    for d in (refs, sim):
        d.mkdir(parents=True, exist_ok=True)
    panel = read_panel(a.panel)
    missing = [k for k in amr.KO_GENE if not (Path(a.kofam_profiles) / f"{k}.hmm").exists()]
    if missing:
        sys.exit(f"{a.kofam_profiles} lacks {', '.join(missing)}; use KOfam of 2026-11-30 or later")

    fastas = [fetch(r, refs) for r in panel]
    with open(refs / "refs.tsv", "w") as o:
        o.write("genome\taccessions\tmd5\n")
        for r, f in zip(panel, fastas):
            o.write(f"{r['genome']}\t{r['accessions']}\t{hashlib.md5(f.read_bytes()).hexdigest()}\n")
    (out / "refs.fasta").write_text("".join(f.read_text() for f in fastas))

    amr.proteins([str(f) for f in fastas], str(out / "refs.faa"), str(out / "refs.coords.tsv"))
    subprocess.run(["exec_annotation", "-p", a.kofam_profiles, "-k", a.ko_list, "--cpu", str(a.threads),
                    "--tmp-dir", str(out / "kofam_tmp"), "-f", "detail-tsv", "-o", str(out / "refs.kofam.tsv"),
                    str(out / "refs.faa")], check=True)
    amr.genes(str(out / "refs.coords.tsv"), str(out / "refs.kofam.tsv"), str(out / "genes.tsv"))
    n = check_cumo(out / "genes.tsv", panel)

    if a.truth_only:
        print(f"{len(panel)} genomes, {n} true gene copies; no reads simulated", file=sys.stderr)
        return

    jobs = [(r, f, sim / f"{r['genome']}.fastq.gz", a.seed + i, a)
            for i, (r, f) in enumerate(zip(panel, fastas))]
    with ThreadPoolExecutor(a.threads) as ex:
        list(ex.map(simulate, jobs))
    with open(out / "reads.tmp", "wb") as o:           # gzip members can be joined
        for j in jobs:
            o.write(j[2].read_bytes())
    (out / "reads.tmp").rename(out / "reads.fastq.gz")
    print(f"{len(panel)} genomes, {n} true gene copies, reads in {out / 'reads.fastq.gz'}", file=sys.stderr)


if __name__ == "__main__":
    main()
