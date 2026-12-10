#!/usr/bin/env python3
"""
Build a tiny, deterministic ONT-like dataset whose correct outputs are known exactly.

Contents (seeded, error-free reads, Q40)
  host.fa            60 kb random "host" genome
  microbes.fa        ctgA (mcrA gene, + strand), ctgB (nirK gene, - strand),
                     ctgC (decoy: mcrA homolog at ~65% aa identity, not a target),
                     ctgD (inverted pair: mcrA on +, 2 kb spacer, mcrA2 on -; mcrA2 = mcrA at ~85% aa)
  ghg.faa            reference proteins mcrA_ref, mcrA2_ref, nirK_ref, decoy_ref, nirK_frag (first 100 aa of
                     nirK, like the amplicon fragments that dominate NCycDB)
  id2gene.map        mcrA_ref, mcrA2_ref -> mcrA, nirK_ref -> nirK, nirK_frag -> nirK (decoy_ref deliberately unmapped)
  gene_lengths.tsv   canonical lengths (300 aa) for the counting unit
  S1.fastq.gz        host 'cow': microbial reads + host reads + 2 short reads
  S2.fastq.gz        host 'none': microbial reads incl. decoy reads + 1 short read
  samplesheet.csv, hosts.csv
  expected.json      exact expected read counts per stage and gene copies per sample

One S2 read is a fold-back (a region followed by its reverse complement): its mcrA copy shows on
both strands and must count once (R37). One S1 read holds an inverted pair (two real mcrA copies in
opposite orientation, 2 kb apart): it also shows mcrA on both strands but must count twice (R38).

Reads either cover a gene by >= 75% (must be counted) or <= 36% (must not be),
so the 50% coverage rule is never borderline. One S1 read holds 36% of nirK including all of
nirK_frag: it passes DIAMOND --subject-cover 50 against the fragment but must not be counted.
"""
import gzip
import json
import random
import sys
from pathlib import Path

CODONS = {
    "A": ["GCT", "GCC", "GCA", "GCG"], "R": ["CGT", "CGC", "AGA", "AGG"], "N": ["AAT", "AAC"],
    "D": ["GAT", "GAC"], "C": ["TGT", "TGC"], "Q": ["CAA", "CAG"], "E": ["GAA", "GAG"],
    "G": ["GGT", "GGC", "GGA", "GGG"], "H": ["CAT", "CAC"], "I": ["ATT", "ATC", "ATA"],
    "L": ["CTT", "CTC", "CTA", "CTG", "TTA", "TTG"], "K": ["AAA", "AAG"], "M": ["ATG"],
    "F": ["TTT", "TTC"], "P": ["CCT", "CCC", "CCA", "CCG"], "S": ["TCT", "TCC", "TCA", "TCG"],
    "T": ["ACT", "ACC", "ACA", "ACG"], "W": ["TGG"], "Y": ["TAT", "TAC"],
    "V": ["GTT", "GTC", "GTA", "GTG"],
}
AA = "ACDEFGHIKLMNPQRSTVWY"
COMP = str.maketrans("ACGT", "TGCA")
GENE_AA = 300
GENE_NT = GENE_AA * 3


def rc(s):
    return s.translate(COMP)[::-1]


def rand_dna(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def back_translate(rng, prot):
    return "".join(rng.choice(CODONS[a]) for a in prot)


def mutate(rng, prot, frac):
    p = list(prot)
    for i in rng.sample(range(1, len(p)), int(frac * len(p))):
        p[i] = rng.choice([a for a in AA if a != p[i]])
    return "".join(p)


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(7)

    mcr = "M" + "".join(rng.choice(AA) for _ in range(GENE_AA - 1))
    nir = "M" + "".join(rng.choice(AA) for _ in range(GENE_AA - 1))
    decoy = mutate(rng, mcr, 0.35)
    mcr2 = mutate(rng, mcr, 0.15)

    host = rand_dna(rng, 60_000)
    # gene start (0-based) in each 20 kb contig
    genes = {"ctgA": ("mcrA", 5000, "+"), "ctgB": ("nirK", 8000, "-"), "ctgC": ("decoy", 3000, "+")}
    prot = {"mcrA": mcr, "nirK": nir, "decoy": decoy}
    contigs = {}
    for ctg, (name, start, strand) in genes.items():
        cds = back_translate(rng, prot[name])
        seq = rand_dna(rng, 20_000)
        cds = cds if strand == "+" else rc(cds)
        contigs[ctg] = seq[:start] + cds + seq[start + GENE_NT:]
    # ctgD: inverted pair, mcrA at 5000 (+) and mcrA2 at 7900 (-), 2 kb apart
    seq = rand_dna(rng, 20_000)
    contigs["ctgD"] = (seq[:5000] + back_translate(rng, mcr) + seq[5900:7900]
                       + rc(back_translate(rng, mcr2)) + seq[8800:])
    pair = {"ctgD": [(5000, "mcrA"), (7900, "mcrA")]}

    (out / "host.fa").write_text(">host_chr1\n" + host + "\n")
    (out / "microbes.fa").write_text("".join(f">{c}\n{s}\n" for c, s in contigs.items()))
    (out / "ghg.faa").write_text(f">mcrA_ref\n{mcr}\n>mcrA2_ref\n{mcr2}\n>nirK_ref\n{nir}\n"
                                 f">decoy_ref\n{decoy}\n>nirK_frag\n{nir[:100]}\n")
    (out / "id2gene.map").write_text("mcrA_ref\tmcrA\nmcrA2_ref\tmcrA\nnirK_ref\tnirK\nnirK_frag\tnirK\n")
    (out / "gene_lengths.tsv").write_text(f"gene\taa_length\nmcrA\t{GENE_AA}\nnirK\t{GENE_AA}\n")

    def cover(ctg, rs, re_):
        name, gs, _ = genes[ctg]
        ov = max(0, min(re_, gs + GENE_NT) - max(rs, gs))
        return name, ov / GENE_NT

    # (contig, start, length, reverse? | "fb" = fold-back) -- coverage noted for readability
    plans = {
        "S1": [("ctgA", 4000, 3000, False),   # mcrA 100%
               ("ctgA", 5200, 2500, True),    # mcrA ~78%
               ("ctgA", 5700, 3000, False),   # mcrA ~22% -> not counted
               ("ctgB", 7000, 3500, False),   # nirK 100% (gene on - strand)
               ("ctgB", 12000, 3000, False),  # no gene
               ("ctgB", 8580, 3000, False),   # nirK ~36% (its N-terminal 107 aa): not counted
               ("ctgD", 4500, 5000, False),   # inverted pair: mcrA 100% (+) and mcrA2 100% (-) -> two copies
               ("ctgA", 5000, 600, False)],   # short read: removed by chopper
        "S2": [("ctgA", 3500, 4000, True),    # mcrA 100%
               ("ctgB", 7500, 2000, False),   # nirK 100%
               ("ctgB", 8200, 2500, True),    # nirK ~78%
               ("ctgC", 2500, 3000, False),   # decoy 100% -> non-target, not mcrA
               ("ctgC", 3100, 2000, True),    # decoy ~89% -> non-target
               ("ctgA", 4500, 2000, "fb"),    # fold-back: mcrA 100% on both strands -> one copy
               ("ctgB", 1000, 700, False)],   # short read: removed by chopper
    }
    host_reads = {"S1": [(h, 3000) for h in (1000, 9000, 20000, 33000, 41000, 52000)], "S2": []}

    expected, sheet = {}, ["sample,group,fastq,host"]
    for i, (sample, plan) in enumerate(plans.items()):
        recs, gene_counts = [], {"mcrA": 0, "nirK": 0}
        n_host = n_short = 0
        clean_reads = clean_bases = 0
        for k, (ctg, s, n, rev) in enumerate(plan):
            seq = contigs[ctg][s:s + n]
            seq = seq + rc(seq) if rev == "fb" else (rc(seq) if rev else seq)
            recs.append((f"{sample}_m{k}", seq))
            if len(seq) < 1000:
                n_short += 1
                continue
            clean_reads += 1
            clean_bases += len(seq)
            if ctg in pair:            # inverted pair: each copy covered >= 50% is one copy
                for gs, name in pair[ctg]:
                    if max(0, min(s + n, gs + GENE_NT) - max(s, gs)) / GENE_NT >= 0.5:
                        gene_counts[name] += 1
                continue
            name, frac = cover(ctg, s, s + n)
            if name in gene_counts and frac >= 0.5:
                gene_counts[name] += 1
        for k, (s, n) in enumerate(host_reads[sample]):
            recs.append((f"{sample}_h{k}", host[s:s + n]))
            n_host += 1
        with gzip.open(out / f"{sample}.fastq.gz", "wt") as fh:
            for rid, seq in recs:
                fh.write(f"@{rid}\n{seq}\n+\n{'I' * len(seq)}\n")
        raw_reads = len(recs)
        expected[sample] = {
            "host": "cow" if sample == "S1" else "none",
            "raw_reads": raw_reads,
            "qc_pass_reads": raw_reads - n_short,
            "host_removed_reads": clean_reads,
            "host_removed_bases": clean_bases,
            "genes": gene_counts,
        }
        sheet.append(f"{sample},{i},{out / (sample + '.fastq.gz')},"
                     f"{'cow' if sample == 'S1' else 'none'}")

    (out / "samplesheet.csv").write_text("\n".join(sheet) + "\n")
    (out / "hosts.csv").write_text(f"host,fasta\ncow,{out / 'host.fa'}\n")
    (out / "expected.json").write_text(json.dumps(expected, indent=2) + "\n")
    print(json.dumps(expected, indent=2))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "minidata")
