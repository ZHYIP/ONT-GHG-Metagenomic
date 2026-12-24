#!/usr/bin/env python3
"""
Audit the target labels of the combined NCycDB + MCycDB database and write a curation table
(--relabel for bin/ghg_read_counts.py, default assets/ghg_db_relabel.tsv). Run once per DB release.

Independent evidence only: curated SwissProt protein names, active-site residues known from crystal structures,
a published nirS clade that SwissProt lacks, and the database's own neighbourhood.
Never use validation genomes, validation reads or KOfam (the benchmarks' truth) to build this table.

What proves a label ("proven" below):
  - a SwissProt protein of the same gene at >= MIN_ID % over >= 50% of the entry (nirS, nirK, nosZ, mcrA);
  - for nirS also a protein of LITERATURE at the same bar (the nirS of Campylobacterota, 25-30% identical to every
    SwissProt NirS);
  - for nirK also a complete active site at any identity: the four ligands of the type 1 copper, the three of the type 2
    copper and the two catalytic residues (ACTIVE_SITE). All 11 SwissProt NirK have all nine, none of its 148
    multicopper oxidases has. It works one way only: a missing residue proves nothing (the NirK of Thermus
    scotoductus works with Gln and Ser at two of the nine, doi:10.1107/S2052252519000241). There is no such rule for
    nirS, because NirN can carry the same three histidines.

Rules for each entry labelled with a scored gene (first rule that fires):
  A decoy_wins   best SwissProt hit is a named decoy (NirF, NirN, heme-copper oxidase subunit I,
                 multicopper oxidase) outscoring every SwissProt target            -> non_target
                 (a NirN hit counts only at >= 40%, the bar NirS itself has to meet: some divergent cd1
                 proteins are 24-31% identical to both, which proves neither)
  B oversize     longer than 1.5 x the gene's canonical length (norB: 900 aa). Length does not make a
                 label wrong: many of these are real genes fused to other domains (NirK-cytochrome c,
                 a NosZ-NosD entry). If the best SwissProt target hit is the entry's own gene over
                 >= 50% of the gene's canonical length and the label is proven (nirS, nirK, nosZ, mcrA),
                 the entry stays, but only hits that must include half of the gene count: aligned
                 aa >= (entry - gene part) + 50% of the canonical length             -> min_aa:<N>
                 otherwise -> drop. DB neighbours are no evidence here: they can match the other
                 domain, and mislabelled look-alikes (NirN as nirS) vouch for each other.
  C low_identity label not proven (oversize entries: 50% of the canonical length, as most of the
                 entry is not the gene), and fewer than 5 of its 10 nearest DB neighbours carry
                 the same label                                                     -> non_target
                 (only nirS, nirK, nosZ, mcrA: SwissProt covers their known clades)
  D cross_gene   best SwissProt target hit is another scored gene (pmoA/amoA excluded) -> non_target
  U unresolved   nirS only: label not proven, >= 5 of 10 neighbours are called nirS, and none of those is
                 proven either. The cd1 fold also has members that are no nitrite reductase (NirN,
                 NirF), so look-alikes can vouch for each other. Neither proven nor refuted: counted
                 in a row of its own                                                -> nirS_unresolved
  E neighbours   >= 70% of its 10 nearest DB neighbours carry another label, and its best
                 SwissProt target hit is not its own gene                           -> drop
                 (curated evidence outranks neighbours: norB's nearest DB entries are often
                 heme-copper oxidase decoys)
And for each unlabelled (non-target) entry of at least half a gene's canonical length:
  F unlabelled_target  best SwissProt hit is a target of nirS, nirK, nosZ, mcrA or norB and proves the
                 label as above (norB: >= 40%, against the heme-copper oxidases as decoys)
                 -> <gene>, for a fused entry (rule B) -> <gene>;min_aa:<N>
                 (NCycDB/MCycDB decoy sets contain real NirK, e.g. from methanotrophs, and MCycDB files
                 real NorB as "amoA homolog"; both outscore the labelled entries on those organisms' reads)
Labels are compared after --aliases (assets/ghg_gene_aliases.tsv), so NCycDB amoA_B and MCycDB amoA
count as the same gene, as they do in the counts.

Neighbour searches: only the entries whose outcome can depend on them (rules C and E; about 1 in 6 of
NCyc_100 + MCycDB_2021), in --chunk-size query chunks (NCyc_100 is redundant: one search with 20,000
queries needs > 15 GB of memory). Entries rule C can reach are searched with --more-sensitive so
divergent true clades keep their distant same-label neighbours, the others with --fast.

SwissProt input: either --swissprot <BLAST db prefix> (blastdbcmd on PATH) or a pre-extracted
--sprot-faa plus --sprot-labels (id, class, gene) table.
Output TSV: id, action, reason
"""
import argparse
import math
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict

SCORED = {"mcrA": "mcrA", "pmoA": "pmoA", "amoA": "amoA", "amoA_A": "amoA_A", "amoA_B": "amoA_B",
          "nirK": "nirK", "nirS": "nirS", "norB": "norB", "nosZ": "nosZ"}
CANON = {"mcrA": 550, "pmoA": 250, "amoA": 270, "amoA_A": 215, "amoA_B": 270, "nirK": 360,
         "nirS": 560, "norB": 450, "nosZ": 620}
MAX_LEN = {g: 1.5 * c for g, c in CANON.items()}
MAX_LEN["norB"] = 900                      # qNOR (~750-800 aa) is a real norB
MIN_ID = {"nirS": 40, "nirK": 35, "nosZ": 35, "mcrA": 50}
FIND_ID = {**MIN_ID, "norB": 40}           # rule F; SwissProt has two NorB, too few to judge a label by their absence
DECOY_MIN_ID = {"NirN": MIN_ID["nirS"]}
UNRESOLVED = {"nirS": "nirS_unresolved"}
LITERATURE = {     # DB entry -> gene, first residue used, source. Its cytochrome c domain is left out: small cytochromes c of
                   # any function are 40% identical to it. The heme d1 domain starts 71 residues after CxxCH, as in P24474
    "326298.Suden_1985": ("nirS", 108, "Sulfurimonas denitrificans; nirS clade of denitrifying Campylobacterota, Murdock and "
                                       "Juniper 2017, doi:10.1128/AEM.02753-16")}
# gene -> SwissProt anchor, signal peptide, residues in the numbering of the mature protein.
# NirK of Alcaligenes faecalis: type 1 Cu H95 C136 H145 M150, type 2 Cu H100 H135 H306, catalytic D98 H255
# (Boulanger et al. 2000, doi:10.1074/jbc.M001859200)
ACTIVE_SITE = {"nirK": ("sprot|P38501.1", 36, {95: "H", 136: "C", 145: "H", 150: "M", 100: "H", 135: "H", 306: "H",
                                               98: "D", 255: "H"})}
CUMMO = {"pmoA", "amoA", "amoA_A", "amoA_B"}
SPROT_ALIAS = {"amoA_bact": "amoA", "amoA_arch": "amoA"}   # label tables from other tools
SPROT_RULES = [
    ("target", "mcrA", r"^Methyl-coenzyme M reductase (I |II )?subunit alpha$", None),
    ("target", "pmoA", r"^Particulate methane monooxygenase beta subunit$", None),
    ("target", "amoA", r"^Ammonia monooxygenase alpha subunit$", None),
    ("target", "nirK", r"^Copper-containing nitrite reductase$", None),
    ("target", "nirS", r"^Nitrite reductase$", r"Cytochrome cd1"),
    ("target", "norB", r"^Nitric oxide reductase subunit B$", None),
    ("target", "nosZ", r"^Nitrous-oxide reductase$", None),
    ("decoy", "NirF", r"^Protein NirF$", None),
    ("decoy", "NirN", r"^Dihydro-heme d1 dehydrogenase$", None),      # NirS look-alike; Q9I609 is its only entry
    ("decoy", "HCO", r"^(Cytochrome c oxidase subunit 1|Cbb3-type cytochrome c oxidase subunit (CcoN|FixN)\d?|"
                     r"Cytochrome bo\(3\) ubiquinol oxidase subunit 1|Quinol oxidase subunit 1|"
                     r"Cytochrome aa3 subunit 1|Cytochrome c oxidase subunit 1-beta)$", None),
    ("decoy", "MCO", r"^(Multicopper oxidase.*|Laccase.*|Spore coat protein A|L-ascorbate oxidase.*|"
                     r"Bilirubin oxidase|Iron transport multicopper oxidase.*|Blue copper oxidase CueO|"
                     r"Copper resistance protein A|Ferroxidase.*|Ceruloplasmin)$", None),
]
FMT = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "qstart", "qend", "bitscore"]


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                parts = line[1:].split()
                name, seq = (parts[0] if parts else None), []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def sprot_from_blastdb(prefix, out_faa, out_labels):
    p = subprocess.run(["blastdbcmd", "-db", prefix, "-entry", "all", "-outfmt", "%a\t%t\t%s"],
                       capture_output=True, text=True, check=True)
    rules = [(c, g, re.compile(r), re.compile(x) if x else None) for c, g, r, x in SPROT_RULES]
    with open(out_faa, "w") as fa, open(out_labels, "w") as lab:
        for line in p.stdout.splitlines():
            acc, title, seq = line.split("\t")
            m = re.match(r"RecName: Full=([^;\[]+)", title)
            if not m or len(seq) < 100:
                continue
            for cls, gene, rx, extra in rules:
                if rx.match(m.group(1).strip()) and (extra is None or extra.search(title)):
                    fa.write(f">sprot|{acc}\n{seq}\n")
                    lab.write(f"sprot|{acc}\t{cls}\t{gene}\n")
                    break


def blastp(q, db, out, threads, k, block=2.0, mode="--more-sensitive", chunk=0):
    if os.path.exists(out) and os.path.getsize(out) > 0:     # reuse a finished search
        return
    cmd = ["diamond", "blastp", "-d", db, "--outfmt", "6", *FMT, mode, "-k", str(k), "--evalue", "1e-5",
           "--threads", str(threads), "-b", str(block), "--tmpdir", os.path.dirname(os.path.abspath(out)),
           "--quiet"]
    recs = list(read_fasta(q)) if chunk else None
    if not recs or len(recs) <= chunk:
        subprocess.run(cmd + ["-q", q, "-o", out], check=True)
        return
    part = out + ".part"
    with open(out + ".tmp", "w") as fo:
        for i in range(0, len(recs), chunk):
            with open(part + ".faa", "w") as fq:
                fq.writelines(f">{n}\n{s}\n" for n, s in recs[i:i + chunk])
            subprocess.run(cmd + ["-q", part + ".faa", "-o", part], check=True)
            with open(part) as fp:
                fo.write(fp.read())
    os.replace(out + ".tmp", out)
    for f in (part, part + ".faa"):
        os.remove(f)


def aligned(sstart, qseq, sseq):
    """Subject position -> query residue of a gapped alignment ('-' for a gap in the query)."""
    out, s = {}, sstart - 1
    for a, b in zip(qseq, sseq):
        if b != "-":
            s += 1
            out[s] = a
    return out


def complete_sites(gene, query_faa, sprot, labels, work, threads):
    """Entries of query_faa whose best alignment to a SwissProt protein of the gene shows every active-site residue."""
    anchor, offset, want = ACTIVE_SITE[gene]
    refs = {k: s for k, s in sprot.items() if labels[k] == ("target", gene)}
    if anchor not in refs or os.path.getsize(query_faa) == 0:
        return set()
    ref = f"{work}.{gene}_refs"
    with open(ref + ".faa", "w") as fo:
        fo.writelines(f">{k}\n{s}\n" for k, s in refs.items())
    subprocess.run(["diamond", "makedb", "--in", ref + ".faa", "-d", ref, "--quiet"], check=True)

    def search(faa, out):
        subprocess.run(["diamond", "blastp", "-q", faa, "-d", ref, "-o", out, "--ultra-sensitive", "-k0", "-e", "1e-3",
                        "--max-hsps", "1", "--masking", "0", "--threads", str(threads), "--quiet", "--outfmt", "6",
                        "qseqid", "sseqid", "sstart", "bitscore", "qseq_gapped", "sseq_gapped"], check=True)
        with open(out) as fh:
            return [x.rstrip("\n").split("\t") for x in fh]
    if any(refs[anchor][p + offset - 1] != aa for p, aa in want.items()):
        sys.exit(f"{anchor}: the active-site residues are not where they should be")
    # where the anchor's sites lie in each reference: align anchor (query) to references (subject) and invert
    where = {}
    for q, s, ss, _, qa, sa in search(ref + ".faa", ref + ".self.tsv"):
        if s == anchor:
            pos, m = refs[q].find(qa.replace("-", "")), {}
            sp = int(ss) - 1
            for a, b in zip(qa, sa):
                pos, sp = pos + (a != "-"), sp + (b != "-")
                if a != "-" and b != "-":
                    m[sp] = pos
            where[q] = {p: m.get(p + offset) for p in want}
    best = {}
    for q, s, ss, bs, qa, sa in search(query_faa, f"{work}.{gene}_sites.tsv"):
        if q not in best or float(bs) > best[q][0]:
            best[q] = (float(bs), s, int(ss), qa, sa)
    return {q for q, (_, s, ss, qa, sa) in best.items()
            if all(aligned(ss, qa, sa).get(where[s][p]) == aa for p, aa in want.items())}


def neighbours(path, n=10):
    neigh = defaultdict(list)
    for line in open(path):
        q, s = line.split("\t")[:2]
        if s != q and len(neigh[q]) < n:
            neigh[q].append(s)
    return neigh


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db-faa", required=True, help="combined NCycDB + MCycDB protein FASTA")
    ap.add_argument("--id2gene", required=True)
    ap.add_argument("--dmnd", required=True, help="DIAMOND db built from --db-faa")
    ap.add_argument("--swissprot", help="SwissProt BLAST db prefix")
    ap.add_argument("--sprot-faa")
    ap.add_argument("--sprot-labels")
    ap.add_argument("--work", required=True, help="work prefix for intermediate files")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--block-size", type=float, default=2.0,
                    help="DIAMOND -b; lower it when temporary disk space is short")
    ap.add_argument("--aliases", help="TSV from, to: DB labels that name the same gene (as in the counts)")
    ap.add_argument("--chunk-size", type=int, default=5000,
                    help="queries per DB neighbour search run (bounds DIAMOND memory and temp space)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.swissprot:
        a.sprot_faa, a.sprot_labels = a.work + ".sprot.faa", a.work + ".sprot.labels.tsv"
        sprot_from_blastdb(a.swissprot, a.sprot_faa, a.sprot_labels)
    elif not (a.sprot_faa and a.sprot_labels):
        sys.exit("give --swissprot or both --sprot-faa and --sprot-labels")

    id2gene = {}
    for line in open(a.id2gene):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2 and p[0]:
            id2gene[p[0]] = p[1]
    aliases = {}
    if a.aliases:
        for ln in open(a.aliases):
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 2 and not ln.startswith("#") and p[0] != "from":
                aliases[p[0]] = p[1]
    sp = {}
    for ln in open(a.sprot_labels):
        acc, cls, gene = ln.rstrip("\n").split("\t")[:3]
        sp[acc] = (cls, SPROT_ALIAS.get(gene, gene))
    sprot = dict(read_fasta(a.sprot_faa))
    length, ulen, lit = {}, {}, {}
    with open(a.work + ".targets.faa", "w") as fo, open(a.work + ".unlabelled.faa", "w") as fu:
        for k, s in read_fasta(a.db_faa):
            if k in LITERATURE:
                lit[f"literature|{k}"] = s[LITERATURE[k][1] - 1:]
                sp[f"literature|{k}"] = ("target", LITERATURE[k][0])
            if k and id2gene.get(k) in SCORED:
                fo.write(f">{k}\n{s}\n")
                length[k] = len(s)
            elif k and k not in id2gene and len(s) >= 0.5 * min(CANON[g] for g in FIND_ID):
                fu.write(f">{k}\n{s}\n")
                ulen[k] = len(s)
    if not os.path.exists(a.work + ".refs.dmnd"):
        with open(a.work + ".refs.faa", "w") as fo:
            fo.writelines(f">{k}\n{s}\n" for k, s in {**sprot, **lit}.items())
        subprocess.run(["diamond", "makedb", "--in", a.work + ".refs.faa", "-d", a.work + ".refs", "--quiet"],
                       check=True)
    blastp(a.work + ".targets.faa", a.work + ".refs", a.work + ".vs_sprot.tsv", a.threads, 25, a.block_size)
    if ulen:
        blastp(a.work + ".unlabelled.faa", a.work + ".refs", a.work + ".unlabelled.vs_sprot.tsv", a.threads, 5,
               a.block_size)

    site_ok = set()
    for g in ACTIVE_SITE:
        with open(f"{a.work}.{g}_queries.faa", "w") as fo:
            fo.writelines(f">{k}\n{s}\n" for k, s in read_fasta(a.work + ".targets.faa") if id2gene[k] == g)
            hit = {x.split("\t", 1)[0] for x in open(a.work + ".unlabelled.vs_sprot.tsv")
                   if sp[x.split("\t", 2)[1]] == ("target", g)} if ulen else set()
            fo.writelines(f">{k}\n{s}\n" for k, s in read_fasta(a.work + ".unlabelled.faa") if k in hit)
        site_ok |= complete_sites(g, f"{a.work}.{g}_queries.faa", sprot, sp, a.work, a.threads)

    best_any, best_tgt, same_ok = {}, {}, {q for q in site_ok if q in length}
    for line in open(a.work + ".vs_sprot.tsv"):
        q, s, pid, aln, ql, sl, qs, qe, bs = line.split("\t")
        cls, gene = sp[s]
        bs, pid = float(bs), float(pid)
        if q not in best_any or bs > best_any[q][0]:
            best_any[q] = (bs, cls, gene, pid)
        if cls == "target":
            qg, span = id2gene[q], int(qe) - int(qs) + 1
            if q not in best_tgt or bs > best_tgt[q][0]:
                best_tgt[q] = (bs, gene, int(qs), int(qe))
            if gene == qg or (qg in CUMMO and gene in CUMMO):
                if pid >= MIN_ID.get(qg, 0) and span >= 0.5 * (CANON[qg] if int(ql) > MAX_LEN[qg] else int(ql)):
                    same_ok.add(q)

    def unit(x):
        lab = id2gene.get(x, "non_target")
        return aliases.get(lab, lab)

    c_cand = {q for q in length if id2gene[q] in MIN_ID and q not in same_ok}
    e_cand = {q for q in length if q not in c_cand and not (q in best_tgt and best_tgt[q][1] == unit(q))}
    neigh, near = {}, {}
    for name, want, mode in (("e_cand", e_cand, "--fast"), ("c_cand", c_cand, "--more-sensitive")):
        if not want:
            continue
        with open(f"{a.work}.{name}.faa", "w") as fo:
            fo.writelines(f">{k}\n{s}\n" for k, s in read_fasta(a.work + ".targets.faa") if k in want)
        blastp(f"{a.work}.{name}.faa", a.dmnd, f"{a.work}.{name}.vs_db.tsv", a.threads, 11, a.block_size, mode,
               a.chunk_size)
        for q, v in neighbours(f"{a.work}.{name}.vs_db.tsv").items():
            neigh[q], near[q] = [unit(x) for x in v], v

    out, why = [], Counter()
    for q, n in length.items():
        g = id2gene[q]
        nb, gu = neigh.get(q, []), unit(q)
        same = sum(x == gu for x in nb)
        ba, bt = best_any.get(q), best_tgt.get(q)
        # a best hit too weak to prove its own name (DECOY_MIN_ID) proves no other: a weaker decoy hit is not used instead
        if ba and ba[1] == "decoy" and ba[3] >= DECOY_MIN_ID.get(ba[2], 0):
            act, rule = "non_target", f"A decoy_wins: best SwissProt hit is {ba[2]}"
        elif n > MAX_LEN[g]:
            part = bt[3] - bt[2] + 1 if bt and bt[1] == g else 0
            if part >= 0.5 * CANON[g] and (g not in MIN_ID or q in same_ok):
                act = f"min_aa:{math.ceil(n - part + 0.5 * CANON[g])}"
                rule = f"B oversize: {n} aa > {MAX_LEN[g]:.0f}, SwissProt places {g} at {bt[2]}-{bt[3]}"
            else:
                act, rule = "drop", f"B oversize: {n} aa > {MAX_LEN[g]:.0f}, {g} not proven by SwissProt"
        elif g in MIN_ID and q not in same_ok and same < 5:
            act, rule = "non_target", f"C low_identity: no SwissProt {g} >= {MIN_ID[g]}%, {same}/10 neighbours {g}"
        elif g in UNRESOLVED and q not in same_ok and not any(x in same_ok and unit(x) == gu for x in near.get(q, [])):
            act = UNRESOLVED[g]
            rule = f"U unresolved: no SwissProt {g} >= {MIN_ID[g]}%, {same}/10 neighbours {g}, none of them proven"
        elif bt and bt[1] != g and not (g in CUMMO and bt[1] in CUMMO):
            act, rule = "non_target", f"D cross_gene: best SwissProt target is {bt[1]}"
        elif (len(nb) >= 5 and sum(x != gu for x in nb) >= 0.7 * len(nb)
              and not (bt and bt[1] == gu)):
            act, rule = "drop", f"E neighbours: {len(nb) - same}/{len(nb)} neighbours not {g}"
        else:
            continue
        out.append((q, act, f"{g}: {rule}"))
        why[(g, rule[0])] += 1
    ubest = {}
    if ulen:
        for line in open(a.work + ".unlabelled.vs_sprot.tsv"):
            q, s, pid, aln, ql, sl, qs, qe, bs = line.split("\t")
            if float(pid) >= DECOY_MIN_ID.get(sp[s][1], 0) and (q not in ubest or float(bs) > ubest[q][0]):
                ubest[q] = (float(bs), *sp[s], float(pid), int(qs), int(qe))
    for q, (bs, cls, gene, pid, qs, qe) in ubest.items():
        if cls != "target" or gene not in FIND_ID or not (pid >= FIND_ID[gene] or q in site_ok):
            continue
        n, span, act = ulen[q], qe - qs + 1, gene
        how = f"{gene} {pid:.0f}%" + (", complete active site" if q in site_ok else "")
        if n > MAX_LEN[gene]:
            if span < 0.5 * CANON[gene]:
                continue
            act = f"{gene};min_aa:{math.ceil(n - span + 0.5 * CANON[gene])}"
            how += f", {n} aa, SwissProt places {gene} at {qs}-{qe}"
        elif n < 0.5 * CANON[gene] or span < 0.5 * n:
            continue
        out.append((q, act, f"non_target: F unlabelled_target: SwissProt {how}"))
        why[(gene, "F")] += 1
    with open(a.out, "w") as fo:
        fo.write("id\taction\treason\n")
        for row in sorted(out):
            fo.write("\t".join(row) + "\n")
    tot = Counter(id2gene[q] for q in length)
    for g in sorted(tot):
        print(g, tot[g], "audited;", {r: why[(g, r)] for r in "ABCDEFU" if why[(g, r)]}, file=sys.stderr)


if __name__ == "__main__":
    main()
