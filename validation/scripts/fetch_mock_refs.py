#!/usr/bin/env python3
"""Resolve a mock community's reference records to full NCBI assemblies and download them.

usage: fetch_mock_refs.py --strains strains.tsv --outdir refs/ [--email you@example.org]

strains.tsv needs columns species and refseq (a RefSeq nucleotide record per strain, as listed
by the mock's supplier). Each record is linked to its assembly (E-utilities elink nuccore ->
assembly), and the whole assembly is downloaded (all replicons or contigs, genomic FASTA).
Writes refs/<Genus_species>.fasta (headers <Genus_species>__<contig>) and refs/refs.tsv with the
assembly accession, contig count, length and md5 of each file. Commit refs.tsv with the
mock's EXPECTED.md before any read is run.
"""
import argparse
import gzip
import hashlib
import io
import json
import time
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{}/download?include_annotation_type=GENOME_FASTA"


def get(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(3 * (i + 1))


def assembly_of(nuccore, email):
    q = urllib.parse.urlencode({"dbfrom": "nuccore", "db": "assembly", "id": nuccore,
                                "retmode": "json", "email": email})
    links = json.loads(get(EUTILS + "elink.fcgi?" + q))["linksets"][0].get("linksetdbs", [])
    uids = [u for l in links if l["linkname"] == "nuccore_assembly" for u in l["links"]]
    if not uids:
        raise SystemExit(f"{nuccore}: no linked assembly; resolve it by hand and add an 'assembly' column")
    q = urllib.parse.urlencode({"db": "assembly", "id": ",".join(uids), "retmode": "json", "email": email})
    res = json.loads(get(EUTILS + "esummary.fcgi?" + q))["result"]
    accs = sorted(res[u]["assemblyaccession"] for u in res["uids"])
    gcf = [a for a in accs if a.startswith("GCF_")]
    return (gcf or accs)[-1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--strains", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--email", default="anonymous@example.org")
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    s = pd.read_csv(a.strains, sep="\t", dtype=str)
    rows = []
    for r in s.itertuples():
        name = r.species.replace(" ", "_")
        asm = getattr(r, "assembly", None) if "assembly" in s.columns and isinstance(getattr(r, "assembly", None), str) \
            else assembly_of(r.refseq, a.email)
        z = zipfile.ZipFile(io.BytesIO(get(DATASETS.format(asm))))
        fna = [n for n in z.namelist() if n.endswith((".fna", ".fna.gz"))]
        text = b"".join(gzip.decompress(z.read(n)) if n.endswith(".gz") else z.read(n) for n in fna).decode()
        n_contigs, total, lines = 0, 0, []
        for line in text.splitlines():
            if line.startswith(">"):
                n_contigs += 1
                lines.append(f">{name}__{line[1:].split()[0]}")
            else:
                total += len(line.strip())
                lines.append(line.strip())
        path = out / f"{name}.fasta"
        path.write_text("\n".join(lines) + "\n")
        rows.append({"species": r.species, "refseq_listed": r.refseq, "assembly": asm, "contigs": n_contigs,
                     "length": total, "file": path.name, "md5": hashlib.md5(path.read_bytes()).hexdigest()})
        print(f"{r.species}: {asm}, {n_contigs} sequences, {total:,} bp")
        time.sleep(0.4)
    pd.DataFrame(rows).to_csv(out / "refs.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
