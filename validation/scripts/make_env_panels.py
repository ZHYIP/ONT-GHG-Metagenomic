#!/usr/bin/env python3
"""Choose the genomes and depths of the environment panels (validation/panels/env_*_v1.tsv) by rule. No hand picks.

  make_env_panels.py candidates --taxa env_taxa_v1.tsv --seen seen_species.tsv --out candidates.tsv --cache dir/
  make_env_panels.py genes --candidates candidates.tsv --kofam-profiles dir/ --ko-list ko_list --work dir/ --out genes.tsv
  make_env_panels.py panels --taxa env_taxa_v1.tsv --candidates candidates.tsv --genes genes.tsv --out-dir validation/panels

The rules are in validation/panels/README.md. `candidates` asks NCBI and changes when RefSeq changes; the committed
env_candidates_v1.tsv is its answer of the day the panels were made. `panels` is a pure function of its three input files.
"""
import argparse
import csv
import hashlib
import json
import math
import random
import re
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import annotate_mock_refs as amr     # noqa: E402
import build_sim_panel as bsp        # noqa: E402
import fetch_mock_refs as fmr        # noqa: E402

GENES = ["mcrA", "pmoA", "amoA", "nirK", "nirS", "norB", "nosZ"]
ENVS = ["manure", "paddy", "sediment", "wastewater"]
LOD = 3.0                 # x, acceptance_criteria.yaml
MIN_CARRIERS = 4          # genomes per gene and environment
BASE_SIZE = 36            # roles and background; carriers added for a gene come on top
MAX_BASES = 0.8e9
MAX_SHARE = 0.5           # of a gene's expected true copies from one genome
MIN_COPIES = 20           # expected true copies of each gene on carriers at or above the LOD
CAND_COLS = ["taxon", "order", "seen", "genome", "species", "species_taxid", "assembly", "tier", "type", "length", "accessions"]


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tier(d):
    """0 RefSeq reference genome, 1 other RefSeq, 2 GenBank only; None when not complete or without a genus of its own."""
    if d["assemblystatus"] != "Complete Genome" or re.search(r"\b(bacterium|archaeon|uncultured)\b", d["speciesname"]):
        return None
    if not d["assemblyaccession"].startswith("GCF_"):
        return 2
    return 0 if d["refseq_category"] == "reference genome" else 1


def sort_key(d, seen):
    """Unseen species first, then the tier, then type material, then the lowest accession number."""
    return (d["speciestaxid"] in seen, tier(d), d["fromtype"] != "assembly from type material",
            int(re.search(r"_(\d+)", d["assemblyaccession"]).group(1)))


def genome_name(organism):
    """'Candidatus Nitrospira bockiana (bacteria)' -> Nitrospira_bockiana"""
    s = re.sub(r"\([^)]*\)", "", organism).replace("Candidatus ", "").replace("[", "").replace("]", "")
    return re.sub(r"[^A-Za-z0-9-]+", "_", s).strip("_")


def ask(cache, tool, **q):
    """One NCBI answer, kept on disk; one request every 2 seconds."""
    name = re.sub(r"[^A-Za-z0-9]+", "_", tool + "_" + "_".join(f"{k}{v}" for k, v in sorted(q.items())))
    if len(name) > 150:
        name = name[:100] + hashlib.md5(name.encode()).hexdigest()
    p = Path(cache) / (name + ".json")
    if not p.exists():
        part = {"esearch": "esearchresult", "esummary": "result", "elink": "linksets"}[tool]
        for i in range(6):                  # NCBI sometimes answers with an error in place of the result
            time.sleep(2 * (i + 1))
            r = fmr.ejson(tool, **q)
            if r.get(part) and "ERROR" not in r[part]:
                break
        else:
            sys.exit(f"NCBI {tool} {q}: {str(r)[:300]}")
        p.write_text(json.dumps(r))
    return json.loads(p.read_text())


def taxon_id(cache, name, rank):
    term = f'"{name}"[All Names]' + (f" AND {rank}[Rank]" if rank != "any" else "") + " NOT Eukaryota[Organism]"
    ids = ask(cache, "esearch", db="taxonomy", term=term)["esearchresult"]["idlist"]
    return ids[0] if len(ids) == 1 else None


def summaries(cache, taxid, refseq_reference):
    term = f"txid{taxid}[Organism:exp] AND latest[filter] AND \"complete genome\"[filter]"
    if refseq_reference:
        term += ' AND "reference genome"[filter]'
    ids = ask(cache, "esearch", db="assembly", term=term, retmax=400)["esearchresult"]["idlist"]
    out = []
    for i in range(0, len(ids), 100):
        r = ask(cache, "esummary", db="assembly", id=",".join(ids[i:i + 100]))["result"]
        out += [dict(r[u], uid=u) for u in r["uids"]]
    return out


def replicons(cache, d):
    """Accessions and length; the GenBank copy (same sequences) when NCBI links no RefSeq records to the assembly."""
    ids = []
    for link in (["assembly_nuccore_refseq"] if d["assemblyaccession"].startswith("GCF_") else []) + ["assembly_nuccore_insdc"]:
        sets = ask(cache, "elink", dbfrom="assembly", db="nuccore", id=d["uid"], linkname=link)["linksets"][0].get("linksetdbs", [])
        ids = ids or [str(u) for x in sets for u in x["links"]]
        if ids:
            break
    if not ids:
        sys.exit(f"{d['assemblyaccession']}: NCBI links no sequences to it")
    r = ask(cache, "esummary", db="nuccore", id=",".join(ids))["result"]
    total = int(re.search(r'category="total_length" sequence_tag="all">(\d+)<', d["meta"]).group(1))
    got = sum(int(r[u]["slen"]) for u in r["uids"])
    if got != total:
        sys.exit(f"{d['assemblyaccession']}: replicons add up to {got}, the assembly has {total}")
    return sorted(r[u]["accessionversion"] for u in r["uids"]), total


def candidates(a):
    seen = {r["taxid"] for r in read_tsv(a.seen)}
    Path(a.cache).mkdir(parents=True, exist_ok=True)
    want = {}                                       # taxon -> (rank, unseen genomes wanted, seen genomes wanted)
    for r in read_tsv(a.taxa):
        n, s = (1, 0) if r["role"] == "background" else (6, 2) if r["needs"] != "-" else (4, 1) if r["genes"] != "-" else (1, 1)
        old = want.get(r["taxon"], (r["rank"], 0, 0))
        want[r["taxon"]] = (r["rank"], max(n, old[1]), max(s, old[2]))
    with open(a.out, "w") as o:
        o.write("\t".join(CAND_COLS) + "\n")
        for taxon, (rank, n, s) in want.items():
            tid = taxon_id(a.cache, taxon, rank) or taxon_id(a.cache, "Candidatus " + taxon, rank)
            ds = {}
            if tid:
                ds = {d["assemblyaccession"]: d for d in summaries(a.cache, tid, True) if tier(d) is not None}
                if len({d["speciestaxid"] for d in ds.values()} - seen) < n:
                    ds.update((d["assemblyaccession"], d) for d in summaries(a.cache, tid, False) if tier(d) is not None)
            left, species, order = {False: n, True: s}, set(), 0
            for d in sorted(ds.values(), key=lambda d: sort_key(d, seen)):
                old = d["speciestaxid"] in seen
                if not left[old] or d["speciestaxid"] in species or (tier(d) == 2 and s == 0):
                    continue
                left[old] -= 1
                order += 1
                species.add(d["speciestaxid"])
                acc, total = replicons(a.cache, d)
                o.write("\t".join(map(str, [taxon, order, "yes" if old else "no", genome_name(d["organism"]), d["speciesname"], d["speciestaxid"],
                                            d["assemblyaccession"], tier(d), d["fromtype"] or "-", total, ",".join(acc)])) + "\n")
            print(f"{taxon} (taxid {tid}): {order} of {len(ds)}", file=sys.stderr, flush=True)


def candidate_genes(a):
    """KOfam truth genes of every candidate, made as build_sim_panel.py makes a panel's."""
    w = Path(a.work)
    (w / "refs").mkdir(parents=True, exist_ok=True)
    fastas = [str(bsp.fetch(dict(genome=g, accessions=acc), w / "refs"))
              for g, acc in {c["genome"]: c["accessions"] for c in read_tsv(a.candidates)}.items()]
    amr.proteins(fastas, str(w / "refs.faa"), str(w / "refs.coords.tsv"))
    subprocess.run(["exec_annotation", "-p", a.kofam_profiles, "-k", a.ko_list, "--cpu", str(a.threads), "--tmp-dir", str(w / "kofam_tmp"),
                    "-f", "detail-tsv", "-o", str(w / "refs.kofam.tsv"), str(w / "refs.faa")], check=True)
    print(f"{amr.genes(str(w / 'refs.coords.tsv'), str(w / 'refs.kofam.tsv'), a.out)} genes in {len(fastas)} genomes")


def fits(genome, needs, carried):
    return needs == "-" or (needs.lstrip("!") in carried.get(genome, ())) != needs.startswith("!")


def choose(env, taxa, cands, carried):
    """[(role, taxa row, candidate)] of one environment: roles, background, then carriers for genes with too few."""
    picked, names = [], set()

    def take(role, row, needs, seen=("no", "yes")):
        for c in cands.get(row["taxon"], []):
            if c["seen"] in seen and c["species_taxid"] not in names and fits(c["genome"], needs, carried):
                names.add(c["species_taxid"])
                picked.append((role, row, c))
                return True
        return False

    own = [r for r in taxa if r["environment"] == env]
    for r in own:
        if r["role"] != "background":
            take(r["role"], r, r["needs"])
    for r in own:
        if r["role"] == "background" and len(picked) < BASE_SIZE:
            take("background", r, "-")
    other = [r for e in ENVS if e != env for r in taxa if r["environment"] == e]
    for gene in GENES:
        rows = [r for r in own + other if r["role"] != "background" and gene in r["genes"].split(",")]
        while sum(gene in carried.get(c["genome"], ()) for _, _, c in picked) < MIN_CARRIERS:
            if not any(take(f"added_{gene}", r, gene, s) for s in (("no",), ("yes",)) for r in rows):
                sys.exit(f"{env}: no more carriers of {gene}")
    return picked


def draw(n, seed):
    rng = random.Random(seed)
    return [round(LOD * math.exp(rng.gauss(0, 1)), 2) for _ in range(n)]


def depth_ok(genomes, lengths, depths, copies):
    """The depth rule: size; every gene has a carrier below the LOD, enough expected copies above it, and no genome with most of them."""
    if sum(d * lengths[g] for g, d in zip(genomes, depths)) > MAX_BASES:
        return False
    for gene in GENES:
        c = [(d, copies.get((g, gene), 0)) for g, d in zip(genomes, depths) if copies.get((g, gene), 0)]
        if not any(d < LOD for d, _ in c) or sum(d * k for d, k in c if d >= LOD) < MIN_COPIES or sum(d >= LOD for d, _ in c) < 2:
            return False
        if max(d * k for d, k in c) > MAX_SHARE * sum(d * k for d, k in c):
            return False
    return True


def panels(a):
    taxa, cands, copies, carried = read_tsv(a.taxa), {}, {}, {}
    for c in read_tsv(a.candidates):
        cands.setdefault(c["taxon"], []).append(c)
    for g in read_tsv(a.genes):
        copies[g["genome"], g["gene"]] = copies.get((g["genome"], g["gene"]), 0) + 1
        carried.setdefault(g["genome"], set()).add(g["gene"])
    for env in ENVS:
        p = choose(env, taxa, cands, carried)
        genomes = [c["genome"] for _, _, c in p]
        lengths = {c["genome"]: int(c["length"]) for _, _, c in p}
        seed = next((s for s in range(1, 100001) if depth_ok(genomes, lengths, draw(len(p), s), copies)), None)
        if seed is None:
            sys.exit(f"{env}: no seed up to 100000 fits the depth rule")
        with open(Path(a.out_dir) / f"env_{env}_v1.tsv", "w") as o:
            o.write("genome\taccessions\tcumo\tkofam_miss\tdepth\trole\tseen_before\tassembly\tsource\twhy\n")
            for (role, r, c), d in zip(p, draw(len(p), seed)):
                k = carried.get(c["genome"], set()) & {"pmoA", "amoA"}
                miss = r["cumo"] if r["cumo"] != "-" and r["cumo"] not in k else "-"
                o.write("\t".join([c["genome"], c["accessions"], r["cumo"], miss, str(d), role, c["seen"], c["assembly"], r["source"],
                                   f"{r['taxon']}, candidate {c['order']}"]) + "\n")
        print(f"{env}: {len(p)} genomes, depth seed {seed}, {sum(d * lengths[g] for g, d in zip(genomes, draw(len(p), seed))) / 1e6:.0f} Mb; "
              + ", ".join(f"{g} {sum(d * copies.get((n, g), 0) for n, d in zip(genomes, draw(len(p), seed))):.0f}" for g in GENES))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("candidates")
    c.add_argument("--seen", required=True)
    c.add_argument("--out", required=True)
    c.add_argument("--cache", required=True)
    g = sub.add_parser("genes")
    g.add_argument("--candidates", required=True)
    g.add_argument("--kofam-profiles", required=True)
    g.add_argument("--ko-list", required=True)
    g.add_argument("--work", required=True)
    g.add_argument("--out", required=True)
    g.add_argument("--threads", type=int, default=4)
    p = sub.add_parser("panels")
    p.add_argument("--candidates", required=True)
    p.add_argument("--genes", required=True)
    p.add_argument("--out-dir", required=True)
    for s in (c, p):
        s.add_argument("--taxa", required=True)
    a = ap.parse_args()
    {"candidates": candidates, "genes": candidate_genes, "panels": panels}[a.cmd](a)


if __name__ == "__main__":
    main()
