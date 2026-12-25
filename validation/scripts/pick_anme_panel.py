#!/usr/bin/env python3
"""Pick the ANME and alkane-oxidiser add-on panel. Rules: validation/guilds/README.md, sections 5a and 5b.

usage: pick_anme_panel.py --kofam-profiles DIR --ko-list FILE --known blz2.faa --work DIR --out-dir DIR
Writes anme_candidates_v1.tsv, anme_v1.tsv (for build_sim_panel.py), anme_panel_v1.tsv (for score_guilds.py) and anme_genes_v1.tsv
(true genes, for make_read_truth.py) to --out-dir. Names, dates and assembly sizes come from NCBI (assembly), sequences from NCBI (nuccore), mcrA from pyrodigal + KofamScan.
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

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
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
REF_LINEAGES = {"ANME-2ab": ("ANME-2a", "ANME-2b"), "Syntropharchaeales": ("Syntropharchaeum",)}      # names in assets/ghg_guild_refs.tsv
MIN_N50, MIN_AA, MAX_IDENTITY, PER_LINEAGE = 10_000, 480, 95.0, 5
MIN_AAI, MIN_SHARED = 60.0, 200         # genome identity to its lineage: mean over at least this many proteins
ACR_SCORE = 500.0                       # K00399 score of an alkane oxidiser's gene: from here up to the KO's own threshold
COLS = ["lineage", "guild", "assembly", "bioproject", "organism", "released", "contig_n50", "lineage_aai", "gene_copies", "best_gene_aa", "closest_identity", "verdict"]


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
                                     bioproject=",".join(b["bioprojectaccn"] for b in x["gb_bioprojects"]),
                                     contig_n50=int(x["contign50"])))
        out.append(sorted(rows, key=lambda r: (-r["contig_n50"], r["assembly"])))
    return out


def wgs_contigs(master):
    """Accessions of the WGS line of a master record, 'WGS  JAOQIL010000001-JAOQIL010000027'."""
    first, last = re.search(r"^WGS +([A-Z]+\d+)(?:-([A-Z]+\d+))?", master, re.M).groups()
    prefix, digits = re.match(r"([A-Z]+)(\d+)", first).groups()
    return [f"{prefix}{i:0{len(digits)}d}" for i in range(int(digits), int((last or first)[len(prefix):]) + 1)]


def download(row, folder):
    """FASTA of the assembly's contigs, headers <genome>__<accession.version>."""
    path = folder / f"{genome_name(row)}.fasta"
    if not path.exists():
        links = json.loads(eutils("elink.fcgi", dbfrom="assembly", db="nuccore", id=row["uid"], retmode="json"))
        ids = {d["linkname"]: d["links"] for s in links["linksets"] for d in s.get("linksetdbs", [])}
        if "assembly_nuccore_wgsmaster" in ids:         # a draft: its master record names the range of contigs
            ids = wgs_contigs(eutils("efetch.fcgi", db="nuccore", rettype="gb", retmode="text", id=ids["assembly_nuccore_wgsmaster"][0]))
        else:
            ids = ids.get("assembly_nuccore_insdc", [])
        text = "".join(eutils("efetch.fcgi", db="nuccore", rettype="fasta", retmode="text", id=",".join(ids[i:i + 100])) for i in range(0, len(ids), 100))
        if not ids or text.count(">") != len(ids):
            sys.exit(f"{row['assembly']}: {len(ids)} contigs linked, {text.count('>')} received")
        path.write_text("".join(f">{genome_name(row)}__{x.split()[0]}\n" + "".join(x.splitlines(True)[1:]).rstrip("\n") + "\n" for x in text.split(">")[1:]))
    return path


def r_lineage(rows):
    return rows[0]["lineage"]


def genome_name(row):
    return f"{row['lineage']}_{row['assembly'].split('.')[0]}"


def annotate(fastas, guilds, work, a):
    """genome -> its true genes as (score, protein id, sequence, row for the gene table), best first. ANME: K00399 above the KO's
    threshold. Alkane oxidisers: K00399 from ACR_SCORE up to that threshold, because KOfam has no model of acrA (section 5b)."""
    amr.proteins([str(f) for f in fastas], str(work / "all.faa"), str(work / "all.coords.tsv"))
    subprocess.run(["exec_annotation", "-p", a.kofam_profiles, "-k", a.ko_list, "--cpu", "4", "--tmp-dir", str(work / "kofam_tmp"),
                    "-f", "detail-tsv", "-o", str(work / "all.kofam.tsv"), str(work / "all.faa")], check=True)
    seqs, coords, out = dict(amr.read_fasta(work / "all.faa")), {}, {}
    with open(work / "all.coords.tsv") as fh:
        coords = {r["protein"]: r for r in csv.DictReader(fh, delimiter="\t")}
    like = set()                        # everything mcr-like is kept out of the genome comparison
    with open(work / "all.kofam.tsv") as fh:
        for f in (line.rstrip("\n").split("\t") for line in fh if "\tK00399\t" in line):
            pid, limit, score = f[1], float(f[3]), float(f[4])
            c = coords[pid]
            if score >= 100:
                like.add(pid)
            if (score >= limit) if guilds[c["genome"]] == "anme" else (ACR_SCORE <= score < limit):
                row = [c["contig"], c["start"], c["end"], "mcrA", c["genome"], pid, "K00399", str(score), str(limit), c["aa_len"]]
                out.setdefault(c["genome"], []).append((score, pid, seqs[pid], row))
    return {g: sorted(v, reverse=True) for g, v in out.items()}, {p: s for p, s in seqs.items() if p not in like and len(s) >= 100}


def genome_identities(proteins, work):
    """(genome, genome) -> mean identity (%) of the best hits of one genome's proteins in the other, when at least MIN_SHARED have one."""
    (work / "rest.faa").write_text("".join(f">{p}\n{s}\n" for p, s in proteins.items()))
    subprocess.run(["diamond", "makedb", "--in", str(work / "rest.faa"), "-d", str(work / "rest"), "--quiet"], check=True)
    subprocess.run(["diamond", "blastp", "-q", str(work / "rest.faa"), "-d", str(work / "rest"), "-k", "100", "--max-hsps", "1", "--id", "30",
                    "--query-cover", "50", "--subject-cover", "50", "-e", "1e-10", "-p", "4", "-b", "2", "-c", "1", "--quiet",
                    "--outfmt", "6", "qseqid", "sseqid", "pident", "bitscore", "-o", str(work / "rest.tsv")], check=True)
    best, sums = {}, {}
    with open(work / "rest.tsv") as fh:
        for q, s, pident, bits in (line.split("\t") for line in fh):
            key = q, s.split("|")[0]
            if q.split("|")[0] != key[1] and (key not in best or float(bits) > best[key][1]):
                best[key] = float(pident), float(bits)
    for (q, g), (pident, _) in best.items():
        n, total = sums.get((q.split("|")[0], g), (0, 0.0))
        sums[q.split("|")[0], g] = n + 1, total + pident
    return {k: total / n for k, (n, total) in sums.items() if n >= MIN_SHARED}


def lineage_support(rows, aai):
    """genome -> highest identity to a genome of its own lineage from another BioProject; None when there is no such genome."""
    out = {}
    for r in rows:
        others = [x for x in rows if x["lineage"] == r["lineage"] and x["bioproject"] != r["bioproject"]]
        out[genome_name(r)] = max((aai.get((genome_name(r), genome_name(x)), 0.0) for x in others), default=None)
    return out


def identities(query, others, work):
    """Identity (%) of a protein to each of a list, over at least 80 % of the shorter one; 0 without such a hit."""
    if not others:
        return []
    (work / "q.faa").write_text(f">q\n{query}\n")
    (work / "s.faa").write_text("".join(f">s{i}\n{s}\n" for i, s in enumerate(others)))
    hits = subprocess.run(["diamond", "blastp", "-q", str(work / "q.faa"), "-d", str(work / "s.faa"), "--very-sensitive", "--quiet", "-k0",
                           "--outfmt", "6", "sseqid", "pident", "length", "qlen", "slen"], check=True, capture_output=True, text=True).stdout
    out = [0.0] * len(others)
    for name, *rest in (line.split("\t") for line in hits.splitlines()):
        pident, length, qlen, slen = map(float, rest)
        if length >= 0.8 * min(qlen, slen):
            out[int(name[1:])] = max(out[int(name[1:])], pident)
    return out


def walk(rows, found, support, taken_seqs, closest):
    """Verdict per row in order; `closest` gives the highest identity (%) of a protein to a list. Adds the genes of each genome taken."""
    n = 0
    for r in rows:
        genes, near = found.get(genome_name(r), []), support.get(genome_name(r))
        best = next((g[2] for g in genes if len(g[2]) >= MIN_AA), None)
        r.update(lineage_aai="", gene_copies="", best_gene_aa="", closest_identity="")
        if n >= PER_LINEAGE:
            r["verdict"] = "not needed"
            continue
        r.update(lineage_aai="-" if near is None else f"{near:.1f}", gene_copies=len(genes))
        if near is not None and near < MIN_AAI:
            r["verdict"] = "genome is not of this lineage"
        elif best is None:
            r["verdict"] = "no complete gene" if genes else "no gene"
        else:
            same = closest(best, taken_seqs)
            r.update(best_gene_aa=len(best), closest_identity=f"{same:.1f}", verdict="taken" if same < MAX_IDENTITY else "same as one taken")
            if same < MAX_IDENTITY:
                taken_seqs.extend(g[2] for g in genes)
                n += 1
    return n


def guild_rows(taken, refs, near):
    """Rows of the scorer's panel table. taken: (genome, lineage, guild, McrA proteins); refs: rows of ghg_guild_refs.tsv with `seq`;
    near(protein, seqs) -> identities. A reference close to any McrA of the panel is left out for all; a lineage counts as
    'in the references' when one of its references is still there."""
    drop = {}
    for genome, _, _, proteins in taken:
        close = [near(p, [r["seq"] for r in refs]) for p in proteins]
        drop[genome] = [r["ref_id"] for i, r in enumerate(refs) if any(c[i] >= MAX_IDENTITY for c in close)]
    left = [r for r in refs if not any(r["ref_id"] in d for d in drop.values())]
    for genome, lineage, guild, _ in taken:
        names = REF_LINEAGES.get(lineage, (lineage,))
        yield [genome, "mcrA", guild, lineage, "yes" if any(r["lineage"].startswith(names) for r in left) else "no", ",".join(drop[genome]) or "-"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("--kofam-profiles", "--ko-list", "--known", "--work", "--out-dir"):
        ap.add_argument(x, required=True)
    a = ap.parse_args()
    work, out = Path(a.work), Path(a.out_dir)
    (work / "fasta").mkdir(parents=True, exist_ok=True)
    lists = candidates()
    known, depth = [s for _, s in amr.read_fasta(a.known)], {rows[0]["lineage"]: 8 for rows in lists}
    while True:                         # look at the next 8 of a lineage only when the ones before did not fill it
        opened = [r for rows in lists for r in rows[:depth[r_lineage(rows)]]]
        found, rest = annotate([download(r, work / "fasta") for r in opened], {genome_name(r): r["guild"] for r in opened}, work, a)
        support = lineage_support(opened, genome_identities(rest, work))
        taken, short = list(known), []
        for rows in lists:
            d = depth[r_lineage(rows)]
            if walk(rows[:d], found, support, taken, lambda q, o: max(identities(q, o, work), default=0.0)) < PER_LINEAGE and d < len(rows):
                short.append(r_lineage(rows))
        if not short:
            break
        for x in short:
            depth[x] += 8
    for rows in lists:
        for r in rows[depth[r_lineage(rows)]:]:
            r.update(lineage_aai="", gene_copies="", best_gene_aa="", closest_identity="", verdict="not needed")

    def write(name, header, rows):
        (out / name).write_text("".join("\t".join(map(str, r)) + "\n" for r in [header, *rows]))
    panel = [r for rows in lists for r in rows if r["verdict"] == "taken"]
    write("anme_candidates_v1.tsv", COLS, [[r[c] for c in COLS] for rows in lists for r in rows])
    contigs = {genome_name(r): [n.split("__")[1] for n, _ in amr.read_fasta(work / "fasta" / f"{genome_name(r)}.fasta")] for r in panel}
    write("anme_v1.tsv", ["genome", "accessions", "cumo", "kofam_miss", "role", "assembly", "why"],
          [[genome_name(r), ",".join(contigs[genome_name(r)]), "-", "-", r["guild"], r["assembly"],
            f"{r['organism']}, {r['lineage']}, contig N50 {r['contig_n50']}"] for r in panel])
    write("anme_genes_v1.tsv", "contig start end gene genome protein ko score threshold aa_len".split(), [g[3] for r in panel for g in found[genome_name(r)]])
    seqs = dict(amr.read_fasta(HERE.parents[1] / "assets" / "ghg_guild_refs.faa"))
    with open(HERE.parents[1] / "assets" / "ghg_guild_refs.tsv") as fh:
        refs = [dict(r, seq=seqs[r["ref_id"]]) for r in csv.DictReader(fh, delimiter="\t") if r["gene"] == "mcrA"]
    write("anme_panel_v1.tsv", "genome gene guild basis genus_in_refs refs_left_out".split(),
          guild_rows([(genome_name(r), r["lineage"], r["guild"], [g[2] for g in found[genome_name(r)]]) for r in panel], refs, lambda q, s: identities(q, s, work)))


if __name__ == "__main__":
    main()
