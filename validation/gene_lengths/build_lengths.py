#!/usr/bin/env python3
"""
Usual length of every gene label of NCycDB/MCycDB: the KOfam families that the label's own entries fit best, and how long the complete proteins of these families are. Uses no read.

  build_lengths.py sample  <ghg_markers.faa> <id2gene.map> <out.faa>           20 random entries per label (seed 1), headers <n>|<label>|<id>
  build_lengths.py search  <profiles.tar.gz> <in.faa> <out.tbl> [<KO list>]    hmmsearch of all (or the listed) KOfam models, 4 processes, nothing unpacked to disk
  build_lengths.py assign  <sample.tbl> <ko_list> <sample.faa> <outdir>        gene_ko.tsv (families of each label), kos.txt
  build_lengths.py genomes <out.faa> <refs.coords.tsv of a test sample> ...    NCBI's annotated proteins of the genomes in panels/env_*_v1.tsv, without the species of the test samples
  build_lengths.py lengths <complete.tbl> <ko_list> <complete.faa> <ghg_markers.faa> <id2gene.map> <outdir>    family_lengths.tsv, all_gene_lengths.tsv

A label belongs to every family whose model scores best for at least 10 % of its sampled entries that hit any model (E <= 1e-5). The length of a family is the one that 9 of 10 of its
proteins reach (10th percentile; KofamScan's own thresholds) in the complete genomes. The usual length of a label is that of its SHORTEST family, so a label that mixes a long and a short family keeps
the copies of the short one. When fewer than half of its entries hit any model, or one of its families has fewer than 5 proteins in these genomes, the label gets the length that 9 of 10 of its database
entries reach. A label with fewer than 5 entries gets none. No length is above the one that 1 of 10 database entries of the label reaches (90th percentile), in case the family is the wrong one.
"""
import csv
import random
import re
import subprocess
import sys
import tarfile
import time
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from queue import Queue
from threading import Thread

N, SHARE, MIN_HIT, E, MIN_PROTEINS = 20, 0.10, 0.5, 1e-5, 5
NO_ANNOTATION = {"Methanoperedens_sp_BLZ2"}          # NCBI holds no proteins of OZ412453.1, OZ412454.1 (seen 2026-12-26)
PANELS = Path(__file__).resolve().parents[1] / "panels"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta_cds_aa&retmode=text&id="


def fasta_ids(path):
    for line in open(path):
        if line[0] == ">":
            yield (line[1:].split() or [""])[0]


def sample(faa, id2gene, out):
    have, by = set(fasta_ids(faa)), defaultdict(set)
    for line in open(id2gene):
        i, gene = line.rstrip("\n").split("\t")[:2]
        if i in have:
            by[gene].add(i)
    rnd, want, n, on = random.Random(1), {}, 0, False
    for gene in sorted(by):
        want.update((i, gene) for i in rnd.sample(sorted(by[gene]), min(N, len(by[gene]))))
    with open(faa) as fh, open(out, "w") as o:
        for line in fh:
            if line[0] == ">":
                i = (line[1:].split() or [""])[0]
                on = i in want
                if on:
                    n += 1
                    o.write(f">{n}|{want[i]}|{i}\n")
            elif on:
                o.write(line.replace("*", ""))
    print(f"{n} entries of {len(by)} labels")


def search(archive, faa, out, kos=None):
    want = {k.strip() for k in open(kos)} if kos else None
    parts = [Path(f"{out}.{i}") for i in range(4)]
    jobs = [subprocess.Popen(["hmmsearch", "--cpu", "0", "-E", str(E), "--tblout", p, "-o", "/dev/null", "-", faa], stdin=subprocess.PIPE) for p in parts]
    models, n = Queue(maxsize=32), 0

    def feed(job):                      # each process takes the next model when it is done with the last one
        while (x := models.get()) is not None:
            job.stdin.write(x)
        job.stdin.close()
    feeders = [Thread(target=feed, args=(j,), daemon=True) for j in jobs]
    for f in feeders:
        f.start()
    with tarfile.open(archive, "r|gz") as t:
        for m in t:
            if m.isfile() and m.name.endswith(".hmm") and (want is None or Path(m.name).stem in want):
                models.put(t.extractfile(m).read())
                n += 1
    for _ in feeders:
        models.put(None)
    for f in feeders:
        f.join()
    if any(j.wait() for j in jobs):
        sys.exit("hmmsearch failed")
    with open(out, "w") as o:
        for p in parts:
            o.writelines(line for line in open(p) if line[0] != "#")
            p.unlink()
    print(f"{n} models searched")


def ko_table(path):
    return {r["knum"]: r for r in csv.DictReader(open(path), delimiter="\t")}


def hits(tbl):
    """(protein, KO, full score, best domain score) of an hmmsearch --tblout."""
    for line in open(tbl):
        f = line.split(None, 18)
        yield f[0], f[2], float(f[5]), float(f[8])


def families(entries, best):
    """entries: ids of one label; best: id -> best model. Returns (share of entries with a model, {model: share of those})."""
    k = Counter(best[i] for i in entries if i in best)
    n = sum(k.values())
    return n / len(entries), {m: c / n for m, c in k.most_common()}


def significant(full, domain, row):
    """KofamScan's own rule: the score named by score_type reaches the model's threshold; a model without a threshold confirms nothing."""
    try:
        return (domain if row["score_type"] == "domain" else full) >= float(row["threshold"])
    except ValueError:
        return False


def tenth(x, f=0.1):
    """The length that 9 of 10 reach (10th percentile; f = 0.9: that 1 of 10 reaches), rounded down to one of the lengths."""
    return sorted(x)[int(f * (len(x) - 1))]


def usual_length(hit_share, kept, family_length):
    """kept: families of a label; family_length: {family: aa}, only families with enough proteins."""
    return min(family_length[k] for k in kept) if kept and hit_share >= MIN_HIT and all(k in family_length for k in kept) else None


def assign(tbl, ko_list, faa, outdir):
    ko, best, top, label = ko_table(ko_list), {}, {}, defaultdict(list)
    for prot, k, full, _ in hits(tbl):
        if (full, best.get(prot, "")) > (top.get(prot, 0), k):          # ties: the lower KO number, whatever the order of the lines
            best[prot], top[prot] = k, full
    for i in fasta_ids(faa):
        label[i.split("|")[1]].append(i)
    kos = set()
    with open(f"{outdir}/gene_ko.tsv", "w") as o:
        o.write("gene\tentries\thit_share\tko\tko_share\tdefinition\n")
        for gene in sorted(label):
            share, fam = families(label[gene], best)
            kept = [k for k, x in fam.items() if x >= SHARE]
            for k in kept or ["-"]:
                o.write(f"{gene}\t{len(label[gene])}\t{share:.2f}\t{k}\t{fam.get(k, 0):.2f}\t{ko.get(k, {}).get('definition', '-')}\n")
            kos |= set(kept)
    Path(outdir, "kos.txt").write_text("\n".join(sorted(kos)) + "\n")
    print(f"{len(label)} labels, {len(kos)} families")


def species(genome):
    return " ".join(re.split(r"[_ ]", genome)[:2]).lower()


def complete_only(fasta_text, genome):
    """NCBI fasta_cds_aa -> records '>genome|n' of whole proteins: no pseudogene, no CDS that runs off its record."""
    out, n = [], 0
    for rec in fasta_text.split(">")[1:]:
        head, _, seq = rec.partition("\n")
        n += 1
        if "[pseudo=true]" not in head and "[partial=" not in head and not re.search(r"\[location=[^\]]*[<>]", head) and seq.strip():
            out.append(f">{genome}|{n}\n{seq.strip()}\n")
    return out


def genomes(out, *coords):
    test, rows = set(), {}
    for c in coords:
        test |= {species(r["genome"]) for r in csv.DictReader(open(c), delimiter="\t")}
    for p in sorted(PANELS.glob("env_*_v1.tsv")):
        if p.stem not in ("env_candidates_v1", "env_taxa_v1"):
            rows |= {r["genome"]: r["accessions"] for r in csv.DictReader((x for x in open(p) if x[0] != "#"), delimiter="\t")}
    rows = {g: a for g, a in rows.items() if species(g) not in test and g not in NO_ANNOTATION}
    cache = Path(f"{out}.d")
    cache.mkdir(exist_ok=True)

    def fetch(todo):
        for g in todo:
            if (cache / g).exists():
                continue
            for k in range(6):
                try:
                    text = urllib.request.urlopen(EFETCH + ",".join(re.split(r"[,; ]+", rows[g])), timeout=120).read().decode()
                    if text.count(">") > 100 and text.endswith("\n"):
                        (cache / g).write_text("".join(complete_only(text, g)))
                        break
                except OSError:
                    pass
                time.sleep(3 * (k + 1))
            else:
                print("not fetched:", g)
            time.sleep(0.5)
    names = sorted(rows)
    jobs = [Thread(target=fetch, args=(names[i::3],)) for i in range(3)]          # 3 at a time stay below NCBI's 3 requests a second
    for j in jobs:
        j.start()
    for j in jobs:
        j.join()
    missing = [g for g in names if not (cache / g).exists()]
    if missing:
        sys.exit(f"{len(missing)} genomes missing: {missing}")
    with open(out, "w") as o:
        for g in names:
            o.write((cache / g).read_text())
    print(f"{len(names)} genomes")


def protein_lengths(faa):
    aa, i = {}, ""
    for line in open(faa):
        if line[0] == ">":
            i = (line[1:].split() or [""])[0]
            aa[i] = 0
        else:
            aa[i] += len(line.strip())
    return aa


def lengths(tbl, ko_list, faa, markers, id2gene, outdir):
    ko, aa, of = ko_table(ko_list), protein_lengths(faa), defaultdict(dict)
    for prot, k, full, domain in hits(tbl):
        if significant(full, domain, ko[k]):
            of[k][prot] = aa[prot]
    db, entries = protein_lengths(markers), defaultdict(dict)
    for line in open(id2gene):
        i, gene = line.rstrip("\n").split("\t")[:2]
        if i in db:
            entries[gene][i] = db[i]
    fam, rows = {}, defaultdict(list)
    for r in csv.DictReader(open(f"{outdir}/gene_ko.tsv"), delimiter="\t"):
        rows[r["gene"]].append(r)
    with open(f"{outdir}/family_lengths.tsv", "w") as o:
        o.write("ko\tproteins\tgenomes\tp10\tmedian\tp90\tmodel_positions\tdefinition\n")
        for k in open(f"{outdir}/kos.txt").read().split():
            x = sorted(of[k].values())
            if len(x) >= MIN_PROTEINS:
                fam[k] = tenth(x)
            q = [x[int(f * (len(x) - 1))] for f in (0.1, 0.5, 0.9)] if x else ["-"] * 3
            o.write(f"{k}\t{len(x)}\t{len({p.split('|')[0] for p in of[k]})}\t{q[0]}\t{q[1]}\t{q[2]}\t{ko[k]['mlen']}\t{ko[k]['definition']}\n")
    n = Counter()
    with open(f"{outdir}/all_gene_lengths.tsv", "w") as t:
        t.write("gene\taa_length\tfrom\n")
        for g in sorted(rows):
            length = usual_length(float(rows[g][0]["hit_share"]), [r["ko"] for r in rows[g] if r["ko"] != "-"], fam)
            source = "genomes" if length else "entries"
            if length and entries[g] and length > (cap := tenth(entries[g].values(), 0.9)):
                length, source = cap, "cap"
            if not length and len(entries[g]) >= MIN_PROTEINS:
                length = tenth(entries[g].values())
            if length:
                n[source] += 1
                t.write(f"{g}\t{length}\t{source}\n")
    print(f"{len(fam)} families with a length; of {len(rows)} labels {n['genomes']} have a length from genomes, {n['cap']} the cap, {n['entries']} from database entries")


if __name__ == "__main__":
    {"sample": sample, "search": search, "assign": assign, "genomes": genomes, "lengths": lengths}[sys.argv[1]](*sys.argv[2:])
