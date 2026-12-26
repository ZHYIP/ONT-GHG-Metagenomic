#!/usr/bin/env python3
"""
Usual length of every gene label of NCycDB/MCycDB, taken from the KOfam model that the label's own entries fit best. Uses no read and no score.

  build_lengths.py sample  <ghg_markers.faa> <id2gene.map> <out.faa>                 20 random entries per label (seed 1), headers <n>|<label>|<id>
  build_lengths.py search  <profiles.tar.gz> <in.faa> <out.tbl> [<list of KOs>]      hmmsearch of all (or the listed) KOfam models, 4 processes, nothing unpacked to disk
  build_lengths.py assign  <sample.tbl> <ko_list> <in.faa> <outdir>                  gene_ko.tsv, all_gene_lengths.tsv, kos.txt

A label belongs to every model that scores best for at least 10 % of its sampled entries that hit any model (E <= 1e-5). Its usual length is that of the SHORTEST of these models,
so a label that mixes a long and a short family keeps the copies of the short one. A label gets no length when fewer than half of its entries hit any model.
"""
import csv
import random
import subprocess
import sys
import tarfile
from collections import Counter, defaultdict
from pathlib import Path
from queue import Queue
from threading import Thread

N, SHARE, MIN_HIT, E = 20, 0.10, 0.5, 1e-5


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


def usual_length(hit_share, fam, mlen):
    kept = [m for m, share in fam.items() if share >= SHARE]
    return (kept, min(mlen[m] for m in kept)) if kept and hit_share >= MIN_HIT else (kept, None)


def assign(tbl, ko_list, faa, outdir):
    ko, best, top, label = ko_table(ko_list), {}, {}, defaultdict(list)
    for prot, k, full, _ in hits(tbl):
        if (full, best.get(prot, "")) > (top.get(prot, 0), k):          # ties: the lower KO number, whatever the order of the lines
            best[prot], top[prot] = k, full
    for i in fasta_ids(faa):
        label[i.split("|")[1]].append(i)
    mlen = {k: int(r["mlen"]) for k, r in ko.items() if r["mlen"].isdigit()}
    kos = set()
    with open(f"{outdir}/gene_ko.tsv", "w") as o, open(f"{outdir}/all_gene_lengths.tsv", "w") as t:
        o.write("gene\tentries\thit_share\tko\tko_share\tmlen\tdefinition\n")
        t.write("gene\taa_length\n")
        for gene in sorted(label):
            share, fam = families(label[gene], best)
            kept, length = usual_length(share, fam, mlen)
            for k in kept or ["-"]:
                o.write(f"{gene}\t{len(label[gene])}\t{share:.2f}\t{k}\t{fam.get(k, 0):.2f}\t{mlen.get(k, '-')}\t{ko.get(k, {}).get('definition', '-')}\n")
            kos |= set(kept)
            if length:
                t.write(f"{gene}\t{length}\n")
    Path(outdir, "kos.txt").write_text("\n".join(sorted(kos)) + "\n")
    print(f"{len(label)} labels, {len(kos)} models")


if __name__ == "__main__":
    {"sample": sample, "search": search, "assign": assign}[sys.argv[1]](*sys.argv[2:])
