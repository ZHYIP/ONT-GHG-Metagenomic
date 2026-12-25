#!/usr/bin/env python3
"""Guild of each mcrA and nosZ copy the pipeline counted on a read: which kind of carrier it came from.

mcrA: methanogen, anme, alkane_oxidiser. nosZ: clade_I, clade_II, haloarchaea. Or unresolved.
Definitions, references, the margin rule and its tests: validation/guilds/README.md.

  segments  cut the counted copies out of the reads (interval of the per-read calls table of ghg_read_counts.py)
  (DIAMOND) diamond blastx of the segments against assets/ghg_guild_refs.faa, frameshift-aware
  call      best bitscore per guild; the best guild is called when the next one scores at least --margin lower,
            as a share of the best score; otherwise the copy stays unresolved

The counts keep the totals of ghg_reads_counts.tsv: per gene, the guilds and unresolved add up to the counted copies.
"""
import argparse
import csv
import gzip
import sys
from collections import Counter, defaultdict

HIT_COLS = ["qseqid", "sseqid", "pident", "length", "bitscore"]
GENES = ("mcrA", "nosZ")
UNRESOLVED = "unresolved"


def opener(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def read_refs(path):
    """ref_id -> row; every guild belongs to one gene."""
    with open(path) as fh:
        return {r["ref_id"]: r for r in csv.DictReader(fh, delimiter="\t")}


def left_out(path):
    """ref_ids of column refs_left_out (comma-separated, '-' for none): references of the same species as a panel genome."""
    with open(path) as fh:
        return {x for r in csv.DictReader(fh, delimiter="\t") for x in r["refs_left_out"].split(",")} - {"-"}


def counted_copies(calls):
    """Segment id -> (sample, read_id, qstart, qend, gene) for every counted copy of a guild gene, in table order."""
    out = {}
    with opener(calls) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["gene"] in GENES and r["counted"] == "1":
                copy = r["sample"], r["read_id"], r["qstart"], r["qend"], r["gene"]
                out["|".join(copy)] = copy
    return out


def fastq(path):
    with opener(path) as fh:
        for head in fh:
            seq = next(fh).rstrip("\n")
            next(fh)
            next(fh)
            yield head[1:].split()[0], seq


def write_segments(calls, reads, sample, out):
    want = defaultdict(list)
    for seg, (smp, read, lo, hi, _) in counted_copies(calls).items():
        if smp == sample:
            want[read].append((seg, int(lo), int(hi)))
    n = 0
    with open(out, "w") as fh:
        for read, seq in fastq(reads):
            for seg, lo, hi in want.pop(read, ()):
                fh.write(f">{seg}\n{seq[lo - 1:hi]}\n")
                n += 1
    if want:
        sys.exit(f"{len(want)} reads of the calls table are not in {reads}, e.g. {next(iter(want))}")
    return n


def best_per_guild(hits, refs, gene_of):
    """query -> guild -> best bitscore; hits on a reference of another gene, or on one left out of refs, are ignored."""
    best = defaultdict(dict)
    for row in hits:
        q, ref, score = row["qseqid"], refs.get(row["sseqid"]), float(row["bitscore"])
        if ref and ref["gene"] == gene_of(q) and score > best[q].get(ref["guild"], 0):
            best[q][ref["guild"]] = score
    return best


def decide(scores, margin):
    """(guild or unresolved, best guild, observed margin). No hit: unresolved, with an empty best guild."""
    if not scores:
        return UNRESOLVED, "", 0.0
    order = sorted(scores.items(), key=lambda kv: (-kv[1], kv[0]))
    second = order[1][1] if len(order) > 1 else 0.0
    seen = round(1 - second / order[0][1], 9)       # 1 - 80/100 must reach a margin of 0.2
    # a tie is never resolved, not even with --margin 0
    return (order[0][0] if seen >= margin and seen > 0 else UNRESOLVED), order[0][0], seen


def read_hits(path):
    with opener(path) as fh:
        yield from csv.DictReader(fh, fieldnames=HIT_COLS, delimiter="\t")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="step", required=True)
    s = sub.add_parser("segments")
    s.add_argument("--calls", required=True, help="per-read calls table of ghg_read_counts.py (--per-read-out)")
    s.add_argument("--reads", required=True, help="FASTQ(.gz) of one sample, the reads DIAMOND saw")
    s.add_argument("--sample", required=True)
    s.add_argument("--out", required=True)
    c = sub.add_parser("call")
    c.add_argument("--calls", required=True)
    c.add_argument("--hits", nargs="+", required=True, help="DIAMOND table with columns " + " ".join(HIT_COLS))
    c.add_argument("--refs", required=True, help="assets/ghg_guild_refs.tsv")
    c.add_argument("--margin", type=float, required=True)
    c.add_argument("--named", help="comma-separated guilds that may be named; a copy whose best guild is another one stays unresolved "
                   "and keeps it in best_guild (default: every guild of --refs)")
    c.add_argument("--leave-out", help="validation only: table with column refs_left_out (validation/guilds/env_panels_v1.tsv)")
    c.add_argument("--samples", nargs="*", default=[], help="samples to list even when they have no copy")
    c.add_argument("--out-prefix", default="ghg_reads_guild")
    a = ap.parse_args()

    if a.step == "segments":
        print(write_segments(a.calls, a.reads, a.sample, a.out), "segments", file=sys.stderr)
        return
    refs = read_refs(a.refs)
    drop = left_out(a.leave_out) if a.leave_out else set()
    if drop - set(refs):
        sys.exit(f"{a.leave_out}: not a reference: {sorted(drop - set(refs))}")
    # guilds are listed from the full table, so the output has the same rows whatever is left out
    known = {r["guild"] for r in refs.values()}
    named = set(a.named.split(",")) if a.named else known
    if named - known:
        sys.exit(f"--named: no reference of guild {', '.join(sorted(named - known))}; known are {', '.join(sorted(known))}")
    guilds = {g: sorted({r["guild"] for r in refs.values() if r["gene"] == g} & named) + [UNRESOLVED] for g in GENES}
    refs = {k: r for k, r in refs.items() if k not in drop}
    copies = counted_copies(a.calls)
    best = best_per_guild((r for h in a.hits for r in read_hits(h)), refs, lambda q: q.rsplit("|", 1)[1])
    unknown = set(best) - set(copies)
    if unknown:
        sys.exit(f"{len(unknown)} segments of the hit table are not in the calls table, e.g. {min(unknown)}")
    counts = Counter()
    with opener(f"{a.out_prefix}_calls.tsv.gz", "wt") as fh:
        fh.write("sample\tread_id\tqstart\tqend\tgene\tguild\tbest_guild\tmargin\n")
        for seg, copy in copies.items():
            guild, top, seen = decide(best.get(seg), a.margin)
            guild = guild if guild in named else UNRESOLVED
            counts[copy[0], copy[4], guild] += 1
            fh.write("\t".join((*copy, guild, top, f"{seen:.4f}")) + "\n")
    with open(f"{a.out_prefix}s.tsv", "w") as fh:
        fh.write("sample\tgene\tguild\tcopies\n")
        for sample in sorted({copy[0] for copy in copies.values()} | set(a.samples)):
            for gene in GENES:
                for guild in guilds[gene]:
                    fh.write(f"{sample}\t{gene}\t{guild}\t{counts[sample, gene, guild]}\n")


if __name__ == "__main__":
    main()
