#!/usr/bin/env python3
"""Truth gene table for a mock community's reference genomes, independent of the pipeline's DB.

Genes are called with pyrodigal on each complete reference genome; proteins are scored with
KofamScan (KEGG KOfam HMM profiles and their own adaptive thresholds), which share nothing with
NCycDB/MCycDB. A protein is a target copy of a gene when KofamScan marks its hit to that gene's
KO as significant ('*', score above the KO's threshold). When a protein is significant for more
than one target KO the higher score wins.

pmoA is K10944 and amoA is K28504 (KOfam of 2026-11-30). In older KOfam releases K10944 covers both and
K28504 does not exist: do not use those here, they would call every amoA a pmoA.

Steps (run where KofamScan and its profiles are installed):
  1. annotate_mock_refs.py proteins --genomes refs/*.fasta --out refs.faa --coords refs.coords.tsv
  2. exec_annotation -p <profiles> -k <ko_list> --cpu 8 -f detail-tsv -o refs.kofam.tsv refs.faa
  3. annotate_mock_refs.py genes --coords refs.coords.tsv --kofam refs.kofam.tsv --out genes.tsv
     another gene set: --ko-gene <TSV with header ko, gene>, and those KOs in the profiles directory of step 2

Output genes.tsv: contig, start, end, gene, genome, protein, ko, score, threshold, aa_len
(1-based inclusive), the --genes input of make_read_truth.py. Contig names are written as
<genome>__<contig>, as in the PAF of reads mapped to the concatenated references.
"""
import argparse
import os

KO_GENE = {"K00399": "mcrA", "K10944": "pmoA", "K28504": "amoA", "K00368": "nirK",
           "K15864": "nirS", "K04561": "norB", "K00376": "nosZ"}


def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def contig_name(genome, contig):
    """<genome>__<contig>; references already written that way (fetch_mock_refs.py) keep their name."""
    return contig if contig.startswith(genome + "__") else f"{genome}__{contig}"


def proteins(genomes, out_faa, out_coords):
    import pyrodigal
    with open(out_faa, "w") as fa, open(out_coords, "w") as co:
        co.write("protein\tgenome\tcontig\tstart\tend\tstrand\taa_len\n")
        for path in genomes:
            genome = os.path.basename(path).split(".")[0]
            contigs = list(read_fasta(path))
            finder = pyrodigal.GeneFinder(meta=sum(len(s) for _, s in contigs) < 500_000)
            if not finder.meta:
                finder.train(*[s.encode() for _, s in contigs])
            n = 0
            for contig, seq in contigs:
                for g in finder.find_genes(seq.encode()):
                    n += 1
                    pid = f"{genome}|{n}"
                    prot = g.translate().rstrip("*")
                    fa.write(f">{pid}\n{prot}\n")
                    co.write(f"{pid}\t{genome}\t{contig_name(genome, contig)}\t{g.begin}\t{g.end}\t"
                             f"{'+' if g.strand == 1 else '-'}\t{len(prot)}\n")


def significant_hits(kofam_tsv, kos=KO_GENE):
    """protein -> (ko, score, threshold) of its best significant target-KO hit (KofamScan detail-tsv)."""
    best = {}
    for line in open(kofam_tsv):
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        star, prot, ko, thr, score = f[0].strip(), f[1].strip(), f[2].strip(), f[3].strip(), f[4].strip()
        if star != "*" or ko not in kos:
            continue
        s = float(score)
        if prot not in best or s > best[prot][1]:
            best[prot] = (ko, s, float(thr) if thr else float("nan"))
    return best


def genes(coords_tsv, kofam_tsv, out, ko_gene=KO_GENE):
    hits = significant_hits(kofam_tsv, ko_gene)
    n = 0
    with open(out, "w") as o:
        o.write("contig\tstart\tend\tgene\tgenome\tprotein\tko\tscore\tthreshold\taa_len\n")
        for line in list(open(coords_tsv))[1:]:
            pid, genome, contig, start, end, _strand, aa = line.rstrip("\n").split("\t")
            if pid in hits:
                ko, s, thr = hits[pid]
                o.write(f"{contig}\t{start}\t{end}\t{ko_gene[ko]}\t{genome}\t{pid}\t{ko}\t{s}\t{thr}\t{aa}\n")
                n += 1
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("proteins")
    p.add_argument("--genomes", nargs="+", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--coords", required=True)
    g = sub.add_parser("genes")
    g.add_argument("--coords", required=True)
    g.add_argument("--kofam", required=True)
    g.add_argument("--out", required=True)
    g.add_argument("--ko-gene")
    a = ap.parse_args()
    if a.cmd == "proteins":
        proteins(a.genomes, a.out, a.coords)
    else:
        ko_gene = dict(line.split()[:2] for line in list(open(a.ko_gene))[1:]) if a.ko_gene else KO_GENE
        print(f"{genes(a.coords, a.kofam, a.out, ko_gene)} target gene copies written to {a.out}")


if __name__ == "__main__":
    main()
