#!/usr/bin/env python3
"""Download a mock community's reference assemblies from NCBI.

usage: fetch_mock_refs.py --strains strains.tsv --outdir refs/

strains.tsv needs columns species, refseq (the record the mock's supplier lists) and assembly (the
GCF_/GCA_ accession to use, chosen before any read is run). All sequences of the assembly are
downloaded with efetch and sorted by accession; their summed length must equal the assembly's.
Only eutils.ncbi.nlm.nih.gov is contacted.
Writes refs/<Genus_species>.fasta (headers <Genus_species>__<contig>) and refs/refs.tsv with the
strain NCBI names, contig count, length and md5 of each file. Commit refs.tsv with the mock's
EXPECTED.md before any read is run.
"""
import argparse
import hashlib
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ENA_XML = "https://www.ebi.ac.uk/ena/browser/api/xml/"


def get(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(3 * (i + 1))


def ejson(tool, **q):
    return json.loads(get(EUTILS + tool + ".fcgi?" + urllib.parse.urlencode({**q, "retmode": "json"})))


def linked(uid, dbfrom, db, linkname):
    sets = ejson("elink", dbfrom=dbfrom, db=db, id=uid)["linksets"][0].get("linksetdbs", [])
    return [str(u) for x in sets if x["linkname"] == linkname for u in x["links"]]


def assembly(acc):
    """(uid, strain, total length) of one assembly accession; a GCA_ accession may be filed under its GCF_ copy."""
    uids = ejson("esearch", db="assembly", term=f"{acc}[Assembly Accession]")["esearchresult"]["idlist"]
    res = ejson("esummary", db="assembly", id=",".join(uids))["result"] if uids else {"uids": []}
    for u in res["uids"]:
        d = res[u]
        if acc in (d["assemblyaccession"], d["synonym"].get("genbank"), d["synonym"].get("refseq")):
            strain = "; ".join(x["sub_value"] for x in d["biosource"].get("infraspecieslist", []))
            m = re.search(r'category="total_length" sequence_tag="all">(\d+)<', d["meta"])
            return u, strain, int(m.group(1))
    raise SystemExit(f"{acc}: NCBI has no such assembly")


def sequences(uid, acc, total):
    """[(accession, sequence)] of the whole assembly, sorted, checked against the assembly's own length."""
    ids = linked(uid, "assembly", "nuccore", "assembly_nuccore_refseq" if acc.startswith("GCF_") else "assembly_nuccore_insdc")
    if not ids and acc.startswith("GCA_"):      # NCBI links some assemblies to no sequence (GCA_000016085.1); ENA lists their replicons
        ids = re.findall(r'<CHROMOSOME accession="([^"]+)"', get(ENA_XML + acc).decode())
    seqs = {}
    for i in range(0, len(ids), 100):
        name = None
        for line in get(EUTILS + "efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id=" + ",".join(ids[i:i + 100])).decode().splitlines():
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif line.strip():
                seqs[name].append(line.strip())
        time.sleep(0.4)
    seqs = {k: "".join(v) for k, v in seqs.items()}
    got = sum(map(len, seqs.values()))
    if got != total:
        raise SystemExit(f"{acc}: {len(seqs)} sequences add up to {got:,} bp, the assembly has {total:,}")
    return sorted(seqs.items())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--strains", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    s = pd.read_csv(a.strains, sep="\t", dtype=str)
    rows = []
    for r in s.itertuples():
        name = r.species.replace(" ", "_")
        uid, strain, total = assembly(r.assembly)
        seqs = sequences(uid, r.assembly, total)
        path = out / f"{name}.fasta"
        path.write_text("".join(f">{name}__{k}\n{v}\n" for k, v in seqs))
        rows.append({"species": r.species, "refseq_listed": r.refseq, "assembly": r.assembly, "strain": strain, "contigs": len(seqs),
                     "length": total, "file": path.name, "md5": hashlib.md5(path.read_bytes()).hexdigest()})
        print(f"{r.species}: {r.assembly} ({strain}), {len(seqs)} sequences, {total:,} bp")
        time.sleep(0.4)
    pd.DataFrame(rows).to_csv(out / "refs.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
