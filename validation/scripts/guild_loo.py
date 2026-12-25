#!/usr/bin/env python3
"""Leave-one-unit-out test of the guild call on its own references. No validation genome or read is used.

  fragments  every reference protein is turned into DNA (random synonymous codons), cut to 50-100 % of its length and given
             random errors (a third each substitution, insertion, deletion) at 0, 5 and 10 %, on a random strand
  (DIAMOND)  the same search as the read segments get, with every hit kept
  score      hits on references of the fragment's own hold-out unit are left out, then the call is made at each margin.
             --hold-out lineage leaves out the whole lineage (all of ANME-1, for example)

With --entries the targets are database entries instead (option a): each entry carries the guild and the hold-out unit of
its nearest reference, own-unit entries are left out, and only hits within 10 % of the best score are kept, which is what
DIAMOND --long-reads leaves in the pipeline's hit table.

Fragments of one reference are not independent, so shares are averaged per hold-out unit first, then over units.
"""
import argparse
import csv
import random
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
import ghg_read_guilds as rg   # noqa: E402

BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = defaultdict(list)
for i, aa in enumerate(AMINO):
    CODONS[aa].append(BASES[i // 16] + BASES[i // 4 % 4] + BASES[i % 4])
COMPLEMENT = str.maketrans("ACGT", "TGCA")
ERRORS = (0, 5, 10)
MIN_UNITS = 5
TARGET = 0.95


def read_fasta(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = []
            else:
                out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def with_errors(dna, percent, rng):
    out = []
    for base in dna:
        if rng.random() * 100 >= percent:
            out.append(base)
            continue
        kind = rng.randrange(3)
        if kind == 0:
            out.append(rng.choice([b for b in "ACGT" if b != base]))
        elif kind == 1:
            out.append(base + rng.choice("ACGT"))
    return "".join(out)


def fragments(proteins, n, seed):
    rng = random.Random(seed)
    for ref, prot in proteins.items():
        for i in range(n):
            size = int(len(prot) * rng.uniform(0.5, 1))
            start = rng.randint(0, len(prot) - size)
            dna = "".join(rng.choice(CODONS[aa]) for aa in prot[start:start + size])
            for percent in ERRORS:
                read = with_errors(dna, percent, rng)
                if rng.random() < 0.5:
                    read = read.translate(COMPLEMENT)[::-1]
                yield f"{ref}|{i}|{percent}", read


def collect(hits, refs, targets, level, top):
    """fragment -> guild -> best score, without the targets of the fragment's own hold-out unit."""
    rows = defaultdict(list)
    for r in hits:
        q, t = refs[r["qseqid"].split("|")[0]], targets.get(r["sseqid"])
        if t and t["gene"] == q["gene"] and t[level] != q[level]:
            rows[r["qseqid"]].append((float(r["bitscore"]), t["guild"]))
    best = {}
    for frag, found in rows.items():
        floor = max(found)[0] * (1 - top)
        best[frag] = {}
        for score, guild in found:
            if score >= floor:
                best[frag][guild] = max(score, best[frag].get(guild, 0))
    return best


def score(best, refs, n, margin, percent, level):
    """(gene, guild) -> dict of unit -> (fragments, resolved, correct)."""
    out = defaultdict(lambda: defaultdict(lambda: [0, 0, 0]))
    for ref, row in refs.items():
        for i in range(n):
            guild, _, _ = rg.decide(best.get(f"{ref}|{i}|{percent}"), margin)
            cell = out[row["gene"], row["guild"]][row[level]]
            cell[0] += 1
            cell[1] += guild != rg.UNRESOLVED
            cell[2] += guild == row["guild"]
    return out


def shares(units):
    """Mean over units of accuracy among resolved (units with none resolved left out) and of the share unresolved."""
    acc = [c / r for _, r, c in units.values() if r]
    return (sum(acc) / len(acc) if acc else float("nan")), sum(1 - r / n for n, r, _ in units.values()) / len(units)


def choose(table, margins):
    """gene -> (margin, reached): the smallest margin whose accuracy, averaged over guilds with >= MIN_UNITS units,
    is >= TARGET; when none is, the best one (the smaller on a tie)."""
    out = {}
    for gene in rg.GENES:
        mean = {}
        for m in margins:
            acc = [shares(u)[0] for (g, _), u in table[m].items() if g == gene and len(u) >= MIN_UNITS]
            mean[m] = sum(acc) / len(acc)
        good = [m for m in margins if mean[m] >= TARGET]
        out[gene] = (good[0], True) if good else (max(margins, key=lambda m: (mean[m], -m)), False)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="step", required=True)
    f = sub.add_parser("fragments")
    f.add_argument("--fasta", required=True)
    f.add_argument("--out", required=True)
    s = sub.add_parser("score")
    s.add_argument("--hits", required=True)
    s.add_argument("--entries", help="TSV entry, gene, guild, holdout_unit, lineage: targets are database entries")
    s.add_argument("--hold-out", default="holdout_unit", choices=["holdout_unit", "lineage"])
    s.add_argument("--out", required=True)
    for p in (f, s):
        p.add_argument("--refs", required=True)
        p.add_argument("-n", type=int, default=10, help="fragments per reference")
        p.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    refs = rg.read_refs(a.refs)
    if a.step == "fragments":
        with open(a.out, "w") as fh:
            for name, seq in fragments(read_fasta(a.fasta), a.n, a.seed):
                fh.write(f">{name}\n{seq}\n")
        return
    targets, top = refs, 1.0
    if a.entries:
        with open(a.entries) as fh:
            targets, top = {r["entry"]: r for r in csv.DictReader(fh, delimiter="\t")}, 0.10
    best = collect(rg.read_hits(a.hits), refs, targets, a.hold_out, top)
    margins = [i / 100 for i in range(21)]
    with open(a.out, "w") as fh:
        fh.write("gene\tguild\terror_percent\tmargin\tunits\taccuracy_resolved\tshare_unresolved\n")
        for percent in ERRORS:
            table = {m: score(best, refs, a.n, m, percent, a.hold_out) for m in margins}
            for m in margins:
                for (gene, guild), units in sorted(table[m].items()):
                    acc, unres = shares(units)
                    fh.write(f"{gene}\t{guild}\t{percent}\t{m:.2f}\t{len(units)}\t{acc:.4f}\t{unres:.4f}\n")
            print(percent, "% error:", choose(table, margins))


if __name__ == "__main__":
    main()
