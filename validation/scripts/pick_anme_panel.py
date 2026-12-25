#!/usr/bin/env python3
"""Pick the ANME and alkane-oxidiser add-on panel. Rules: validation/guilds/README.md, section 5a.

usage: pick_anme_panel.py --kofam-profiles DIR --ko-list FILE --known blz2.faa --work DIR --candidates OUT --panel OUT
Names, dates and assembly sizes come from NCBI (assembly), sequences from NCBI (nuccore), mcrA from pyrodigal + KofamScan.
NCBI adds records over time, so a later run can list more candidates; the committed table is the list of 2026-12-25.
Needs a python with pyrodigal, and exec_annotation and diamond on PATH.
"""
import argparse
import csv
import json
import re
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import annotate_mock_refs as amr       # noqa: E402

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
LINEAGES = [                            # lineage, guild, NCBI name searched, text the organism name must hold
    ("ANME-1", "anme", "Methanophagales", ""),
    ("ANME-2ab", "anme", "Methanocomedenaceae", ""),
    ("ANME-2c", "anme", "Methanogasteraceae", ""),
    ("ANME-2d", "anme", "Methanoperedenaceae", "Methanoperedens"),
    ("Syntropharchaeales", "alkane_oxidiser", "Syntropharchaeales", ""),
    ("Alkanophagales", "alkane_oxidiser", "Alkanophagales", ""),
    ("GoM-Arc1", "alkane_oxidiser", "Candidatus Ethanoperedens", "Ethanoperedens")]
MIN_N50, MIN_AA, MAX_IDENTITY, PER_LINEAGE = 10_000, 480, 95.0, 5
COLS = ["lineage", "guild", "assembly", "organism", "released", "contig_n50", "mcrA_copies", "best_mcrA_aa", "closest_identity", "verdict"]


def eutils(tool, **args):
    for i in range(6):
        try:
            data = urllib.parse.urlencode(args).encode()
            with urllib.request.urlopen(EUTILS + tool, data, timeout=120) as r:
                text = r.read().decode()
            time.sleep(0.5)             # under the 3 requests a second NCBI allows
            return text
        except OSError:
            time.sleep(3 * (i + 1))
    sys.exit(f"NCBI does not answer: {tool}")


def candidates():
    """Rows of every record that passes date, name and N50, per lineage from the highest N50 down."""
    out = []
    for lineage, guild, taxon, name in LINEAGES:
        term = f'"{taxon}"[Organism] AND 2022/01/01:2026/12/25[SeqReleaseDate] AND latest[filter]'
        ids = json.loads(eutils("esearch.fcgi", db="assembly", term=term, retmax=500, retmode="json"))["esearchresult"]["idlist"]
        rows = []
        for i in range(0, len(ids), 100):
            docs = json.loads(eutils("esummary.fcgi", db="assembly", id=",".join(ids[i:i + 100]), retmode="json"))["result"]
            for x in (docs[u] for u in docs["uids"]):
                if name in x["organism"] and int(x["contign50"]) >= MIN_N50:
                    rows.append(dict(uid=x["uid"], lineage=lineage, guild=guild, assembly=x["assemblyaccession"],
                                     organism=re.sub(r" \([^)]*\)$", "", x["organism"]), released=x["seqreleasedate"][:10].replace("/", "-"),
                                     contig_n50=int(x["contign50"])))
        out.append(sorted(rows, key=lambda r: (-r["contig_n50"], r["assembly"])))
    return out


def download(row, folder):
    """FASTA of the assembly's INSDC contigs, headers <genome>__<accession.version>."""
    path = folder / f"{genome_name(row)}.fasta"
    if not path.exists():
        links = json.loads(eutils("elink.fcgi", dbfrom="assembly", db="nuccore", id=row["uid"], linkname="assembly_nuccore_insdc", retmode="json"))
        ids = [i for s in links["linksets"] for d in s.get("linksetdbs", []) for i in d["links"]]
        text = "".join(eutils("efetch.fcgi", db="nuccore", rettype="fasta", retmode="text", id=",".join(ids[i:i + 100])) for i in range(0, len(ids), 100))
        if not ids or text.count(">") != len(ids):
            sys.exit(f"{row['assembly']}: {len(ids)} contigs linked, {text.count('>')} received")
        path.write_text("".join(f">{genome_name(row)}__{x.split()[0]}\n" + "".join(x.splitlines(True)[1:]).rstrip("\n") + "\n" for x in text.split(">")[1:]))
    return path


def genome_name(row):
    return f"{row['lineage']}_{row['assembly'].split('.')[0]}"


def annotate(fastas, work, a):
    """genome -> its McrA proteins above KOfam's threshold as (score, protein id, sequence), best first."""
    amr.proteins([str(f) for f in fastas], str(work / "all.faa"), str(work / "all.coords.tsv"))
    subprocess.run(["exec_annotation", "-p", a.kofam_profiles, "-k", a.ko_list, "--cpu", "4", "--tmp-dir", str(work / "kofam_tmp"),
                    "-f", "detail-tsv", "-o", str(work / "all.kofam.tsv"), str(work / "all.faa")], check=True)
    amr.genes(str(work / "all.coords.tsv"), str(work / "all.kofam.tsv"), str(work / "all.genes.tsv"))
    seqs, out = dict(amr.read_fasta(str(work / "all.faa"))), {}
    with open(work / "all.genes.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["gene"] == "mcrA":
                out.setdefault(r["genome"], []).append((float(r["score"]), r["protein"], seqs[r["protein"]].rstrip("*")))
    return {g: sorted(v, reverse=True) for g, v in out.items()}


def identity(query, others, work):
    """Highest identity (%) of a protein to a list of proteins, over at least 80 % of the shorter one; 0 without a hit."""
    if not others:
        return 0.0
    (work / "q.faa").write_text(f">q\n{query}\n")
    (work / "s.faa").write_text("".join(f">s{i}\n{s}\n" for i, s in enumerate(others)))
    hits = subprocess.run(["diamond", "blastp", "-q", str(work / "q.faa"), "-d", str(work / "s.faa"), "--very-sensitive", "--quiet", "-k0",
                           "--outfmt", "6", "pident", "length", "qlen", "slen"], check=True, capture_output=True, text=True).stdout
    rows = [list(map(float, line.split("\t"))) for line in hits.splitlines()]
    return max((r[0] for r in rows if r[1] >= 0.8 * min(r[2], r[3])), default=0.0)


def walk(rows, found, taken_seqs, closest):
    """Verdict per row in order; `closest` is identity(query, others). Appends the best McrA of each genome taken."""
    n = 0
    for r in rows:
        mcra = found.get(genome_name(r))
        best = next((s for _, _, s in mcra or [] if len(s) >= MIN_AA), None)
        r.update(mcrA_copies=len(mcra or []) if n < PER_LINEAGE else "", best_mcrA_aa="", closest_identity="")
        if n >= PER_LINEAGE:
            r["verdict"] = "not needed"
        elif best is None:
            r["verdict"] = "no complete mcrA" if mcra else "no mcrA"
        else:
            near = closest(best, taken_seqs)
            r.update(best_mcrA_aa=len(best), closest_identity=f"{near:.1f}", verdict="taken" if near < MAX_IDENTITY else "same as one taken")
            if near < MAX_IDENTITY:
                taken_seqs.append(best)
                n += 1
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("--kofam-profiles", "--ko-list", "--known", "--work", "--candidates", "--panel"):
        ap.add_argument(x, required=True)
    a = ap.parse_args()
    work = Path(a.work)
    (work / "fasta").mkdir(parents=True, exist_ok=True)
    lists, depth = candidates(), {}
    known = [s.rstrip("*") for _, s in amr.read_fasta(a.known)]
    while True:                         # look at the next 8 of a lineage only when the ones before did not fill it
        opened = [r for rows in lists for r in rows[:depth.setdefault(rows[0]["lineage"], 8)]]
        found = annotate([download(r, work / "fasta") for r in opened], work, a)
        taken, short = list(known), []
        for rows in lists:
            d = depth[rows[0]["lineage"]]
            if walk(rows[:d], found, taken, lambda q, o: identity(q, o, work)) < PER_LINEAGE and d < len(rows):
                short.append(rows[0]["lineage"])
        if not short:
            break
        for x in short:
            depth[x] += 8
    for rows in lists:
        for r in rows[depth[rows[0]["lineage"]]:]:
            r.update(mcrA_copies="", best_mcrA_aa="", closest_identity="", verdict="not needed")
    with open(a.candidates, "w") as o:
        o.write("\t".join(COLS) + "\n")
        for r in (r for rows in lists for r in rows):
            o.write("\t".join(str(r[c]) for c in COLS) + "\n")
    with open(a.panel, "w") as o:
        o.write("genome\taccessions\tcumo\tkofam_miss\trole\tassembly\twhy\n")
        for r in (r for rows in lists for r in rows if r["verdict"] == "taken"):
            heads = [x[1:].split("__")[1].strip() for x in open(work / "fasta" / f"{genome_name(r)}.fasta") if x[0] == ">"]
            o.write(f"{genome_name(r)}\t{','.join(heads)}\t-\t-\t{r['guild']}\t{r['assembly']}\t{r['organism']}, {r['lineage']}, contig N50 {r['contig_n50']}\n")


if __name__ == "__main__":
    main()
