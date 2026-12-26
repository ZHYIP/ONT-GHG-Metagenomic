#!/usr/bin/env python3
"""
Build a tiny, deterministic ONT-like dataset whose correct outputs are known exactly.

Contents (seeded, error-free reads but for the fold-back read, Q40)
  host.fa            60 kb random "host" genome
  microbes.fa        ctgA (mcrA gene, + strand), ctgB (nirK gene, - strand),
                     ctgC (decoy: mcrA homolog at ~65% aa identity, not a target),
                     ctgD (inverted pair: mcrA on +, 2 kb spacer, mcrA2 on -; mcrA2 = mcrA at ~85% aa)
                     ctgE (a second nirK, fused behind a 500 aa domain that is not nirK)
                     ctgF (a protein that the DB calls nirS and the curation finds unresolved)
                     ctgG (two nirK genes for the same protein side by side, + strand, 600 bp apart)
                     ctgH (mcrA3 = mcrA at 55% aa, and a nosZ gene)
                     ctgI (inverted pair of one protein: nosZ on +, 2 kb spacer, the same nosZ on -)
  ghg.faa            reference proteins mcrA_ref, mcrA2_ref, nirK_ref, decoy_ref, nirK_frag (first 100 aa of
                     nirK, like the amplicon fragments that dominate NCycDB), nirK_fused (all 800 aa of ctgE's gene),
                     cd1_ref (ctgF's protein), mcrA3_ref, nosZ_ref (ctgH's proteins), pmoA_ref (in no read: an index
                     is empty when the database lacks its genes, R54)
  id2gene.map        mcrA_ref, mcrA2_ref, mcrA3_ref -> mcrA; nosZ_ref -> nosZ; pmoA_ref -> pmoA; nirK_ref, nirK_frag, nirK_fused -> nirK; cd1_ref -> nirS (decoy_ref
                     deliberately unmapped)
  relabel.tsv        DB curation: nirK_fused counts only on hits of >= 650 aa (500 aa of domain + half of nirK);
                     cd1_ref is counted as nirS_unresolved
  gene_lengths.tsv   canonical lengths (300 aa) for the counting unit
  guild_refs.tsv/faa mcrA_ref = methanogen, mcrA3_ref = anme, nosZ_ref = clade_I, a nosZ at 55% aa = clade_II (R47)
  S1.fastq.gz        host 'cow': microbial reads + host reads + 2 short reads
  S2.fastq.gz        host 'none': microbial reads incl. decoy reads + 1 short read
  samplesheet.csv, hosts.csv
  expected.json      exact expected read counts per stage and gene copies per sample

MAG level (bins are the read-source contigs, so the reads above give CoverM its coverage and no read is
added; a separate seed keeps everything above byte-identical)
  mags/*.fa.gz       M_methanogen (ctgA, mcrA), M_methanogen_dup (ctgA at ~99% ANI, less complete: galah
                     must keep M_methanogen), M_anme (ctgD, mcrA + mcrA2), M_denit (ctgB, nirK on - strand),
                     M_decoy (ctgC, mcrA homolog the KOfam threshold must reject), M_low (40% complete: dropped),
                     M_nogenes (stop codons in every frame: Prodigal calls no protein)
  checkm2.tsv, gtdbtk.bac120.summary.tsv, gtdbtk.ar53.summary.tsv
                     CheckM2 / GTDB-Tk stand-ins for those bins (GTDB-Tk writes one summary per domain)
  kofam/profiles/K00399.hmm, K00368.hmm, kofam/ko_list, ghg_kos.tsv
                     2-KO KOfam subset: single-sequence HMMs (hmmbuild) of mcrA and nirK; thresholds placed
                     between the scores of the true proteins and of the decoy (needs hmmbuild/hmmsearch)
  env_metadata.csv   S1, S2 with CH4/N2O flux and no qPCR columns
  expected_mag.json  exact expected reps, gene copies, roles, flags, CoverM zero pattern and ENV_LINK verdicts

One S2 read is a fold-back (a region followed by its reverse complement): its mcrA copy shows on
both strands and must count once (R37), and its second half leaves the per-Gb denominator (R45). That half has read errors in
6 codons, as a real one would. (In one search of both strands DIAMOND aligns an entry only on the strand of its best seed hit; between two equal halves
the thread that came first decided, R51.) One S1 read holds an inverted pair (two real mcrA copies in
opposite orientation, 2 kb apart): it also shows mcrA on both strands but must count twice (R38).

Reads either cover a gene by >= 75% (must be counted) or <= 36% (must not be),
so the 50% coverage rule is never borderline. One S1 read holds 36% of nirK including all of
nirK_frag: it passes DIAMOND --subject-cover 50 against the fragment but must not be counted.
Of two S2 reads from ctgE, one holds the whole fused gene (one nirK) and one only its 500 aa domain: that
is 62% of nirK_fused, so it passes --subject-cover 50 too, but it holds no nirK and must not be counted.
One S2 read holds ctgF's gene: one nirS_unresolved, no nirS, and no change of the N2O index.
One S2 read holds both genes of ctgG. nirK_ref is the only entry that covers half of nirK, so a search that keeps one
alignment per entry and read (DIAMOND's default) finds one copy; both must count (R50).
One S2 read holds both genes of ctgI. nosZ_ref is the only entry for them, so one search of both strands finds one copy; a search of each
strand by itself finds both, and both must count (R51). The read is no fold-back (R38).
One S1 read holds both genes of ctgH: its mcrA is anme and its nosZ clade_I. Every other mcrA copy, the mcrA2 of ctgD (85% aa to
mcrA_ref, less than half to mcrA3_ref) included, is methanogen; none is unresolved (R47).
"""
import gzip
import json
import random
import subprocess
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


def hmm_scores(hmm, prots, tmp):
    """Full-sequence bit score of each protein against one HMM (hmmsearch, no E-value cut)."""
    fa = tmp / "q.faa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in prots.items()))
    tbl = tmp / "q.tbl"
    subprocess.run(["hmmsearch", "--tblout", str(tbl), "-T", "-1000", "--domT", "-1000", str(hmm), str(fa)],
                   check=True, stdout=subprocess.DEVNULL)
    scores = {n: float("-inf") for n in prots}
    for line in tbl.read_text().splitlines():
        if not line.startswith("#"):
            f = line.split()
            scores[f[0]] = float(f[5])
    return scores


def make_mag_data(out, contigs, prot, coverage):
    rng = random.Random(11)              # separate seed: the read-level data above stays byte-identical
    ctg_a = list(contigs["ctgA"])
    for i in rng.sample(range(len(ctg_a)), len(ctg_a) // 100):   # ~99% ANI copy of ctgA
        ctg_a[i] = rng.choice([c for c in "ACGT" if c != ctg_a[i]])
    bins = {   # name: (sequence, completeness, contamination, GTDB classification, contig)
        "M_methanogen": (contigs["ctgA"], 98, 1, "d__Archaea;p__Halobacteriota;c__Methanosarcinia;"
                         "o__Methanosarcinales;f__Methanosarcinaceae;g__Methanosarcina", "ctgA"),
        "M_methanogen_dup": ("".join(ctg_a), 80, 2, "d__Archaea;p__Halobacteriota;c__Methanosarcinia;"
                             "o__Methanosarcinales;f__Methanosarcinaceae;g__Methanosarcina", None),
        "M_anme": (contigs["ctgD"], 95, 1, "d__Archaea;p__Halobacteriota;c__Methanosarcinia;"
                   "o__Methanosarcinales;f__Methanoperedenaceae;g__Methanoperedens", "ctgD"),
        "M_denit": (contigs["ctgB"], 92, 1, "d__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria;"
                    "o__Rhizobiales;f__Xanthobacteraceae;g__Bradyrhizobium", "ctgB"),
        "M_decoy": (contigs["ctgC"], 90, 2, "d__Bacteria;p__Bacillota;c__Bacilli;o__Lactobacillales;"
                    "f__Lactobacillaceae;g__Lactobacillus", "ctgC"),
        "M_low": (rand_dna(rng, 20_000), 40, 1, "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;"
                  "f__Bacillaceae;g__Bacillus", None),
        # TTAA repeats in shifting phase: a stop codon within 4 codons in all six frames, so Prodigal calls
        # no protein and KOFAMSCAN gets an empty .faa
        "M_nogenes": ("".join(rng.choice(["TTAATTAATTAA", "TAATTAATTAAT"]) for _ in range(1700)), 91, 1,
                      "d__Bacteria;p__Bacillota;c__Bacilli;o__Bacillales;f__Bacillaceae;g__Bacillus", None),
    }
    (out / "mags").mkdir(exist_ok=True)
    for name, (seq, *_rest) in bins.items():
        with gzip.open(out / "mags" / f"{name}.fa.gz", "wt") as fh:
            fh.write(f">{name}_contig1\n{seq}\n")
    (out / "checkm2.tsv").write_text(
        "Name\tCompleteness\tContamination\tCompleteness_Model_Used\n"
        + "".join(f"{n}\t{c}\t{x}\tNeural Network (Specific Model)\n" for n, (_, c, x, *_r) in bins.items()))
    for summary, domain in (("gtdbtk.bac120.summary.tsv", "d__Bacteria"), ("gtdbtk.ar53.summary.tsv", "d__Archaea")):
        (out / summary).write_text("user_genome\tclassification\n" + "".join(   # GTDB-Tk: one file per domain
            f"{n}\t{b[3]}\n" for n, b in bins.items() if b[3].startswith(domain)))

    # KOfam subset: one single-sequence HMM per KO; threshold between true and decoy scores
    prof = out / "kofam" / "profiles"
    prof.mkdir(parents=True, exist_ok=True)
    tmp = out / "kofam" / "build"
    tmp.mkdir(exist_ok=True)
    kos = {"K00399": ("mcrA", "methyl-coenzyme M reductase alpha subunit [EC:2.8.4.1]"),
           "K00368": ("nirK", "nitrite reductase (NO-forming) [EC:1.7.2.1]")}
    ko_rows = []
    for ko, (gene, definition) in kos.items():
        (tmp / f"{ko}.faa").write_text(f">{ko}_seed\n{prot[gene]}\n")
        subprocess.run(["hmmbuild", "--amino", "-n", ko, str(prof / f"{ko}.hmm"), str(tmp / f"{ko}.faa")],
                       check=True, stdout=subprocess.DEVNULL)
        if gene == "mcrA":
            s = hmm_scores(prof / f"{ko}.hmm", {g: prot[g] for g in ("mcrA", "mcrA2", "decoy")}, tmp)
            thr = round((s["mcrA2"] + s["decoy"]) / 2, 2)
            assert s["mcrA2"] - thr > 50 and thr - s["decoy"] > 50, f"no clear mcrA threshold: {s}"
        else:
            s = hmm_scores(prof / f"{ko}.hmm", {"nirK": prot["nirK"], "decoy": prot["decoy"]}, tmp)
            thr = round(s["nirK"] / 2, 2)
            assert s["nirK"] - thr > 50 and thr - s["decoy"] > 50, f"no clear nirK threshold: {s}"
        ko_rows.append(f"{ko}\t{thr}\tfull\tall\t1.0\t1\t1\t{len(prot[gene])}\t{len(prot[gene])}\t1.0\t0.6\t{definition}\n")
    (out / "kofam" / "ko_list").write_text(
        "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen\teff_nseq\tre/pos"
        "\tdefinition\n" + "".join(ko_rows))
    # K28504 is optional and absent from this ko_list, as in KOfam releases before KEGG split amoA off: skipped
    (out / "ghg_kos.tsv").write_text("KO\tgene\tdefinition\toptional\n"
                                     + "".join(f"{k}\t{g}\t{d}\tno\n" for k, (g, d) in kos.items())
                                     + "K28504\tpmoA-amoA\tammonia monooxygenase subunit A\tyes\n")
    (out / "env_metadata.csv").write_text("sample,environment,CH4_flux,N2O_flux\n"
                                          "S1,paddy_soil,1.5,0.2\nS2,paddy_soil,3.0,0.1\n")

    reps = ["M_anme", "M_decoy", "M_denit", "M_methanogen", "M_nogenes"]
    genes = {"M_anme": {"mcrA": 2, "nirK": 0}, "M_decoy": {"mcrA": 0, "nirK": 0},
             "M_denit": {"mcrA": 0, "nirK": 1}, "M_methanogen": {"mcrA": 1, "nirK": 0},
             "M_nogenes": {"mcrA": 0, "nirK": 0}}
    # a MAG has CoverM abundance in a sample only if that sample has reads from its contig
    covered = {s: sorted(n for n in reps if bins[n][4] in ctgs) for s, ctgs in coverage.items()}
    exp = {
        "reps": reps,
        "dropped": {"M_low": "completeness 40 < min_completeness", "M_methanogen_dup": "~99% ANI to M_methanogen, less complete"},
        "genes": genes,
        "domain": {n: bins[n][3].split(";")[0] for n in reps},   # both GTDB-Tk summaries were read
        "role": {"M_anme": "anaerobic_methanotroph", "M_decoy": "", "M_denit": "", "M_methanogen": "",
                 "M_nogenes": ""},
        "no_proteins": ["M_nogenes"],
        "flags": {"M_methanogen": {"mcr_carrier": 1, "methanogen": 1, "anaerobic_methanotroph": 0},
                  "M_anme": {"mcr_carrier": 1, "methanogen": 0, "anaerobic_methanotroph": 1},
                  "M_denit": {"mcr_carrier": 0, "methanogen": 0, "N2O_source_no_nosZ": 1},
                  "M_decoy": {"mcr_carrier": 0, "methanogen": 0, "N2O_source_no_nosZ": 0}},
        "covered": covered,
        "env_verdicts": {"insufficient_n": 8, "not_measured": 8},
    }
    (out / "expected_mag.json").write_text(json.dumps(exp, indent=2) + "\n")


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
    # ctgE: 500 aa of another domain at 4000, then nirK2 at 5500, one protein (own seed: the rest is unchanged)
    rng_e = random.Random(13)
    fused = "M" + "".join(rng_e.choice(AA) for _ in range(500 + GENE_AA - 1))
    seq = rand_dna(rng_e, 15_000)
    contigs["ctgE"] = seq[:4000] + back_translate(rng_e, fused) + seq[4000 + 3 * len(fused):]
    genes["ctgE"] = ("nirK", 5500, "+")
    rng_f = random.Random(17)            # ctgF, own seed again
    cd1 = "M" + "".join(rng_f.choice(AA) for _ in range(GENE_AA - 1))
    seq = rand_dna(rng_f, 15_000)
    contigs["ctgF"] = seq[:5000] + back_translate(rng_f, cd1) + seq[5000 + GENE_NT:]
    genes["ctgF"] = ("nirS_unresolved", 5000, "+")
    rng_g = random.Random(19)            # ctgG: nirK at 4000 and again at 5500, both +, own seed again
    seq = rand_dna(rng_g, 15_000)
    contigs["ctgG"] = (seq[:4000] + back_translate(rng_g, nir) + seq[4900:5500] + back_translate(rng_g, nir) + seq[6400:])
    pair["ctgG"] = [(4000, "nirK"), (5500, "nirK")]
    rng_h = random.Random(23)            # ctgH: mcrA3 at 4000 and nosZ at 6500, both +, own seed again
    mcr3, nos = mutate(rng_h, mcr, 0.45), "M" + "".join(rng_h.choice(AA) for _ in range(GENE_AA - 1))
    nos2 = mutate(rng_h, nos, 0.45)
    seq = rand_dna(rng_h, 15_000)
    contigs["ctgH"] = (seq[:4000] + back_translate(rng_h, mcr3) + seq[4900:6500] + back_translate(rng_h, nos) + seq[7400:])
    pair["ctgH"] = [(4000, "mcrA"), (6500, "nosZ")]
    rng_i = random.Random(29)            # ctgI: nosZ at 4000 (+) and again at 6900 (-), 2 kb apart, own seed again
    seq = rand_dna(rng_i, 15_000)
    contigs["ctgI"] = seq[:4000] + back_translate(rng_i, nos) + seq[4900:6900] + rc(back_translate(rng_i, nos)) + seq[7800:]
    pair["ctgI"] = [(4000, "nosZ"), (6900, "nosZ")]
    rng_p = random.Random(31)            # a pmoA that no read carries, own seed again
    pmo = "M" + "".join(rng_p.choice(AA) for _ in range(GENE_AA - 1))

    (out / "host.fa").write_text(">host_chr1\n" + host + "\n")
    (out / "microbes.fa").write_text("".join(f">{c}\n{s}\n" for c, s in contigs.items()))
    (out / "ghg.faa").write_text(f">mcrA_ref\n{mcr}\n>mcrA2_ref\n{mcr2}\n>nirK_ref\n{nir}\n"
                                 f">decoy_ref\n{decoy}\n>nirK_frag\n{nir[:100]}\n>nirK_fused\n{fused}\n"
                                 f">cd1_ref\n{cd1}\n>mcrA3_ref\n{mcr3}\n>nosZ_ref\n{nos}\n>pmoA_ref\n{pmo}\n")
    guild_refs = [("mcrA_ref", "mcrA", "methanogen", mcr), ("mcrA3_ref", "mcrA", "anme", mcr3),
                  ("nosZ_ref", "nosZ", "clade_I", nos), ("nosZ2_ref", "nosZ", "clade_II", nos2)]
    (out / "guild_refs.faa").write_text("".join(f">{r}\n{s}\n" for r, _, _, s in guild_refs))
    (out / "guild_refs.tsv").write_text("ref_id\tgene\tguild\n" + "".join(f"{r}\t{g}\t{x}\n" for r, g, x, _ in guild_refs))
    (out / "id2gene.map").write_text("mcrA_ref\tmcrA\nmcrA2_ref\tmcrA\nnirK_ref\tnirK\nnirK_frag\tnirK\n"
                                     "nirK_fused\tnirK\ncd1_ref\tnirS\nmcrA3_ref\tmcrA\nnosZ_ref\tnosZ\npmoA_ref\tpmoA\n")
    (out / "relabel.tsv").write_text(f"id\taction\treason\nnirK_fused\tmin_aa:{500 + GENE_AA // 2}\tnirK: B oversize\n"
                                     "cd1_ref\tnirS_unresolved\tnirS: U unresolved\n")
    (out / "gene_lengths.tsv").write_text(f"gene\taa_length\nmcrA\t{GENE_AA}\nnirK\t{GENE_AA}\n"
                                          f"nirS\t{GENE_AA}\nnirS_unresolved\t{GENE_AA}\nnosZ\t{GENE_AA}\n")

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
               ("ctgA", 5000, 600, False),    # short read: removed by chopper
               ("ctgH", 3000, 5500, False)],  # mcrA3 100% -> anme, nosZ 100% -> clade_I
        "S2": [("ctgA", 3500, 4000, True),    # mcrA 100%
               ("ctgB", 7500, 2000, False),   # nirK 100%
               ("ctgB", 8200, 2500, True),    # nirK ~78%
               ("ctgC", 2500, 3000, False),   # decoy 100% -> non-target, not mcrA
               ("ctgC", 3100, 2000, True),    # decoy ~89% -> non-target
               ("ctgA", 4500, 2000, "fb"),    # fold-back: mcrA 100% on both strands -> one copy
               ("ctgB", 1000, 700, False),    # short read: removed by chopper
               ("ctgE", 3000, 4000, False),   # fused nirK 100% -> nirK
               ("ctgE", 2400, 3100, True),    # only the 500 aa domain (nirK 0%): not counted
               ("ctgF", 4000, 3000, True),    # cd1 protein 100% -> nirS_unresolved, not nirS
               ("ctgG", 3000, 4500, False),   # two nirK 100%, same strand -> two copies
               ("ctgI", 3000, 6000, False)],  # two nosZ 100%, opposite strands -> two copies
    }
    def guilds(plan, n):
        on_h = sum(ctg == "ctgH" for ctg, *_ in plan)          # its reads hold both genes whole
        return {"mcrA": {"methanogen": n["mcrA"] - on_h, "anme": on_h, "unresolved": 0},
                "nosZ": {"clade_I": n["nosZ"], "clade_II": 0, "unresolved": 0}}

    host_reads = {"S1": [(h, 3000) for h in (1000, 9000, 20000, 33000, 41000, 52000)], "S2": []}

    expected, sheet = {}, ["sample,group,fastq,host"]
    for i, (sample, plan) in enumerate(plans.items()):
        recs, gene_counts = [], {"mcrA": 0, "nirK": 0, "nirS": 0, "nirS_unresolved": 0, "nosZ": 0}
        n_host = n_short = 0
        clean_reads = clean_bases = returned = 0
        for k, (ctg, s, n, rev) in enumerate(plan):
            seq = contigs[ctg][s:s + n]
            if rev == "fb":
                back = seq
                for aa in [a for a in range(GENE_AA) if mcr[a] != mcr2[a]][::7][:6]:      # read errors: mcrA -> mcrA2
                    p = genes[ctg][1] - s + 3 * aa
                    back = back[:p] + CODONS[mcr2[aa]][0] + back[p + 3:]
                seq = seq + rc(back)
            else:
                seq = rc(seq) if rev else seq
            recs.append((f"{sample}_m{k}", seq))
            if len(seq) < 1000:
                n_short += 1
                continue
            clean_reads += 1
            clean_bases += len(seq)
            returned += n if rev == "fb" else 0
            if ctg in pair:            # two genes on one contig: each covered >= 50% is one copy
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
            "returned_bases": returned,
            "genes": gene_counts,
            "guilds": guilds(plan, gene_counts),
        }
        sheet.append(f"{sample},{i},{out / (sample + '.fastq.gz')},"
                     f"{'cow' if sample == 'S1' else 'none'}")

    make_mag_data(out, contigs, {"mcrA": mcr, "mcrA2": mcr2, "nirK": nir, "decoy": decoy},
                  {s: {c for c, *_ in plan} for s, plan in plans.items()})
    (out / "samplesheet.csv").write_text("\n".join(sheet) + "\n")
    (out / "hosts.csv").write_text(f"host,fasta\ncow,{out / 'host.fa'}\n")
    (out / "expected.json").write_text(json.dumps(expected, indent=2) + "\n")
    print(json.dumps(expected, indent=2))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "minidata")
