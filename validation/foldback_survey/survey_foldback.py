#!/usr/bin/env python3
"""
How common are fold-back reads in public ONT metagenomes? (R37, R38; rules in README.md)

  run      for every row of runs.tsv: stream the first reads of the file, test each read >= 1 kb, write one row per run
           and one row per read with a mirrored stretch. No read is written to disk. A finished run is skipped, so the
           command can be stopped and started again.
  summary  join the runs into survey_runs.tsv, survey_reads.tsv.gz and survey_groups.tsv, and give the verdict
  plan     reads and megabytes per run for a useful interval
  control  the same test on reads cut from known genomes with errors added: false rate without the artefact, share of
           made-up fold-backs that is found, speed

The mirror test is self_rc_segment() of bin/ghg_foldback.py, as the pipeline uses it. This script adds which mirrored
stretches count as a fold-back (classify), and what that does to a gene count (overcount).

One process uses one thread and one connection. Two processes may share an output folder, a third one stops.
"""
import argparse
import fcntl
import http.client
import math
import os
import re
import sys
import time
import urllib.error
import urllib.request
import zlib
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "bin"))
from ghg_foldback import FOR_ONLY, rc, self_rc_segment  # noqa: E402

# The definition. Reasons in README.md, section 3.
MIN_READ = 1000        # bp; shorter reads are not tested
MIN_STRETCH = 650      # bp; a returned half of 325 bp is half of the shortest gene (amoA_A, 215 aa = 645 bp)
MIN_SHARE = 0.10       # of the read
END_GAP = 200          # bp; the mirrored stretch must come this close to a read end
MIN_DISTINCT = 0.5     # distinct 8-mers in the first half of the stretch (first 4 kb); lower = tandem repeat
SETTINGS = f"read{MIN_READ}_stretch{MIN_STRETCH}_share{MIN_SHARE}_end{END_GAP}_distinct{MIN_DISTINCT}"

READS, MAX_MB = 20_000, 200                       # per run, see `plan`
ADAPTER = "TACTTCGTTCAGTTACGTATTGCT"              # Dorado's read splitter, ReadSplitter.h
Z = 1.959964
PHRED = 10 ** (-np.arange(0, 223) / 10.0)         # error probability by quality value (ASCII - 33)
GROUP_COLS = ["by", "value", "runs", "reads", "median_foldback_share", "median_returned_share", "min_returned_share",
              "max_returned_share", "runs_ge_1pc"]
# Types read from the literal words in runs.tsv. The flow cell codes and the kit suffix 114 are from Dorado's kits.cpp.
TYPES = {
    "pore": {"R9": r"\bR9\b|dna_r9|FLO-(MIN106|MINSP6|PRO001|PRO002|FLG001)",
             "R10": r"\bR10\b|dna_r10|FLO-(MIN|PRO|FLG)114|SQK[-_ ]?(LSK|NBD|RBK|RAD|ULK|RPB)[-_ ]?114"},
    "kit_type": {"ligation": "LSK|NBD", "rapid": "RBK|RAD[-_ ]?[0-9]|ULK", "rapid PCR": "RPB"},
    "caller": {x: x for x in ("albacore", "guppy", "bonito", "dorado")},
}
NOT_STATED = "not stated or several"
READ_COLS = ["run", "read_id", "read_len", "mean_q", "class", "stretch_start", "stretch_end", "returned_bp", "share",
             "turn_pos", "anchor", "turn_adapter", "same_turn"]


# ---------- definition ----------
def distinct(s, k=8, window=4000):
    s = s[:window]
    n = len(s) - k + 1
    return len({s[i:i + k] for i in range(n)}) / n if n > 0 else 0.0


def classify(seq, factory):
    """None if no stretch of the read is its own mirror, else (class, start, end, anchor), 1-based inclusive.

    foldback   passes every rule
    short      stretch < MIN_STRETCH: cannot give a second count of any gene
    repeat     tandem repeat of a unit that is its own reverse complement (junk, satellite)
    internal   unmirrored sequence on both sides: a natural inverted repeat, not a molecule read there and back
    small      < MIN_SHARE of the read
    """
    hit, a, b = self_rc_segment(seq, factory)
    if not hit:
        return None
    left, right = a - 1 <= END_GAP, len(seq) - b <= END_GAP
    anchor = "both" if left and right else "start" if left else "end" if right else "none"
    size = b - a + 1
    if size < MIN_STRETCH:
        cls = "short"
    elif distinct(seq[a - 1:a - 1 + size // 2]) < MIN_DISTINCT:
        cls = "repeat"
    elif anchor == "none":
        cls = "internal"
    elif size / len(seq) < MIN_SHARE:
        cls = "small"
    else:
        cls = "foldback"
    return cls, a, b, anchor


def anchored_per_internal(read_len, stretch):
    """Expected number of natural palindromes cut by a read end (and so passing as fold-backs) per internal one seen.

    A palindrome with arms A lies at a random place of the read. It is internal while both ends are more than
    A + END_GAP from its centre: L - 2A - 2 END_GAP places. It passes when an end is nearer than that and the mirrored
    part left is long enough. 0 where fewer than 1 in 5 places are internal (one read then says too little).
    """
    arm = stretch / 2
    internal = read_len - 2 * arm - 2 * END_GAP
    if stretch < max(MIN_STRETCH, MIN_SHARE * read_len) or internal < 0.2 * read_len:
        return 0.0
    return 2 * (arm + END_GAP - max(MIN_STRETCH, MIN_SHARE * read_len) / 2) / internal


def same_turn(turns, k=15, need=0.3, most=20):
    """For each sequence around a turn, how many other reads share >= 30% of its 15-mers: the same turn in the genome.

    A k-mer remembers its first `most` reads only, so that a run full of fold-backs does not take hours.
    """
    sets = [{min(s[i:i + k], rc(s[i:i + k])) for i in range(len(s) - k + 1)} for s in turns]
    owners = defaultdict(list)
    for i, ks in enumerate(sets):
        for x in ks:
            if len(owners[x]) < most:
                owners[x].append(i)
    out = []
    for i, ks in enumerate(sets):
        n = Counter(j for x in ks for j in owners[x] if j != i)
        out.append(sum(v >= need * min(len(ks), len(sets[j])) for j, v in n.items()))
    return out


# ---------- statistics ----------
def wilson(k, n, z=Z):
    if n == 0:
        return float("nan"), float("nan")
    p, d = k / n, 1 + z * z / n
    mid, half = (p + z * z / (2 * n)) / d, z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (0.0 if k == 0 else mid - half), (1.0 if k == n else mid + half)


def base_share(returned, lengths):
    """Share of bases in returned halves, with a 95% interval in which the read is the unit.

    The wider of two: the ratio estimator's linearised interval, and the Wilson interval of the read share scaled to
    bases (the first is too narrow for few fold-backs). No fold-back: upper limit = half the read share's limit.
    """
    r, b = np.asarray(returned, float), np.asarray(lengths, float)
    n, k, total = len(b), int((r > 0).sum()), b.sum()
    if n < 2 or total == 0:
        return float("nan"), float("nan"), float("nan")
    share, (lo, hi) = r.sum() / total, wilson(k, n)
    if k == 0:
        return 0.0, 0.0, hi / 2
    se = math.sqrt(((r - share * b) ** 2).sum() * n / (n - 1)) / total
    scale = share / (k / n)
    return share, max(0.0, min(share - Z * se, lo * scale)), max(share + Z * se, hi * scale)


def overcount(share):
    """Extra copies per true copy when both strands count: L bases are read of L - r different ones, r = returned."""
    return share / (1 - share)


# ---------- reads ----------
def blocks(source, max_bytes, chunk=1 << 18, tries=8, wait=30):
    """Compressed bytes of a local file or of the start of a URL. A broken transfer goes on from the last byte."""
    if not source.startswith("https://"):
        with open(source, "rb") as fh:
            left = max_bytes
            while left > 0 and (b := fh.read(min(chunk, left))):
                left -= len(b)
                yield b
        return
    at, failed = 0, 0
    while at < max_bytes:
        try:
            req = urllib.request.Request(source, headers={"Range": f"bytes={at}-{max_bytes - 1}"})
            with urllib.request.urlopen(req, timeout=120) as r:
                if r.status != 206:
                    raise RuntimeError(f"{source}: no range request, HTTP {r.status}")
                size = int(r.headers["Content-Range"].rsplit("/", 1)[1])
                while b := r.read(chunk):
                    at, failed = at + len(b), 0
                    yield b
            if at >= min(max_bytes, size):
                return
        except urllib.error.HTTPError as e:
            if e.code == 404:                      # 403 is retried: ENA sometimes gives it to a good request
                raise
            if e.code == 416:
                return
        except (OSError, http.client.HTTPException):
            pass
        failed += 1
        if failed >= tries:
            raise ConnectionError(f"{source}: gave up at byte {at} after {tries} tries")
        time.sleep(wait)


def fastq_records(chunks, stats):
    """(name, sequence, quality) of the complete records. The last, cut record is dropped."""
    z, buf, stats["compressed"], stats["end"] = zlib.decompressobj(31), b"", 0, "cut"
    for c in chunks:
        stats["compressed"] += len(c)
        text = b""
        while c:                                   # a gzip file can have several members
            text += z.decompress(c)
            c = z.unused_data
            stats["end"] = "complete" if z.eof else "cut"
            if z.eof:
                z = zlib.decompressobj(31)
        lines = (buf + text).split(b"\n")
        full = (len(lines) - 1) // 4 * 4            # the last line has no newline yet
        for i in range(0, full, 4):
            if lines[i][:1] != b"@" or lines[i + 2][:1] != b"+" or len(lines[i + 1]) != len(lines[i + 3]):
                raise ValueError(f"not a four-line FASTQ record: {lines[i][:60]!r}")
            yield lines[i][1:].decode("ascii", "replace"), lines[i + 1].decode("ascii").upper(), lines[i + 3]
        buf = b"\n".join(lines[full:])


def ranks(x):
    """Ranks with ties averaged."""
    _, inv, n = np.unique(x, return_inverse=True, return_counts=True)
    return (np.cumsum(n) - (n - 1) / 2)[inv]


def survey(run, source, reads=READS, max_mb=MAX_MB):
    """(run row, [read rows]) for one file."""
    import mappy

    def factory(ref):
        return mappy.Aligner(seq=ref, preset="map-ont", extra_flags=FOR_ONLY)

    stats, start = {}, time.time()
    seen, lens, quals, returned, found, turns = 0, [], [], [], [], []
    adapter = {ADAPTER[i:i + 12] for i in range(len(ADAPTER) - 11)}
    with_adapter, bg, min_len, header, full = 0, 0.0, None, "", False
    turn_adapter = adapter | {rc(x) for x in adapter}
    for name, seq, qual in fastq_records(blocks(source, int(max_mb * 1e6)), stats):
        seen += 1
        header = header or name
        min_len = len(seq) if min_len is None else min(min_len, len(seq))
        if len(seq) < MIN_READ:
            continue
        q = np.frombuffer(qual, np.uint8) - 33
        lens.append(len(seq))
        quals.append(-10 * math.log10(PHRED[q].mean()))
        with_adapter += any(x in seq[:150] for x in adapter)
        c, ret = classify(seq, factory), 0.0
        if c:
            cls, a, b, anchor = c
            size, mid = b - a + 1, (a - 1 + b) // 2
            if cls == "foldback":
                ret = size / 2
                near = seq[max(0, mid - 100):mid + 100]
                turns.append((len(found), near))
                hit = int(any(x in near for x in turn_adapter))
            elif cls == "internal":
                bg += anchored_per_internal(len(seq), size)
            found.append([run, name.split()[0], len(seq), round(quals[-1], 2), cls, a, b, int(ret),
                          round(size / len(seq), 4), round(mid / len(seq), 4), anchor,
                          hit if cls == "foldback" else "", ""])
        returned.append(ret)
        if len(lens) == reads:
            full = True
            break
    for (i, _), n in zip(turns, same_turn([t for _, t in turns])):
        found[i][-1] = n
    n, L, r, Q = len(lens), np.array(lens, float), np.array(returned), np.array(quals)
    fb, cls = [f for f in found if f[4] == "foldback"], Counter(f[4] for f in found)
    lo, hi = wilson(len(fb), n)
    share, s_lo, s_hi = base_share(r, L)
    half = n // 2
    row = {"run": run, "settings": f"{SETTINGS}_n{reads}_mb{max_mb}", "reads_seen": seen, "reads_tested": n,
           "bases_tested": int(L.sum()), "foldback_reads": len(fb), "foldback_share": len(fb) / n if n else math.nan,
           "foldback_lo": lo, "foldback_hi": hi, "returned_share": share, "returned_lo": s_lo, "returned_hi": s_hi,
           "overcount": overcount(share), "overcount_lo": overcount(s_lo), "overcount_hi": overcount(s_hi),
           "natural_expected": bg, "same_turn_reads": sum(f[-1] > 0 for f in fb),
           "turn_adapter_reads": sum(f[11] for f in fb), "turn_middle": sum(0.4 <= f[9] <= 0.6 for f in fb),
           "turn_median": float(np.median([f[9] for f in fb])) if fb else math.nan,
           **{k: cls[k] for k in ("internal", "short", "small", "repeat")},
           "share_first_half": float((r[:half] > 0).mean()) if half else math.nan,
           "share_second_half": float((r[half:] > 0).mean()) if half else math.nan,
           "median_len": float(np.median(L)) if n else math.nan, "median_q": float(np.median(Q)) if n else math.nan,
           "median_len_foldback": float(np.median(L[r > 0])) if fb else math.nan,
           "median_q_foldback": float(np.median(Q[r > 0])) if fb else math.nan,
           "min_len_seen": min_len, "min_q": float(Q.min()) if n else math.nan,
           "adapter_share": with_adapter / n if n else math.nan,
           "order_len_rho": float(np.corrcoef(ranks(L), np.arange(n))[0, 1]) if n > 2 and np.ptp(L) else math.nan,
           "stopped": "reads" if full else "megabytes" if stats["end"] == "cut" else "end of file",
           "mb_read": round(stats["compressed"] / 1e6, 1), "seconds": round(time.time() - start, 1), "header": header}
    return row, found


# ---------- commands ----------
def lock(path):
    fh = open(path, "w")
    try:
        fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return fh
    except OSError:
        fh.close()
        return None


def write(df, path):
    df.to_csv(path + ".tmp", sep="\t", index=False, float_format="%.6g",
              compression="gzip" if path.endswith("gz") else None)
    os.replace(path + ".tmp", path)


def done(path, settings):
    return os.path.exists(path) and pd.read_csv(path, sep="\t", dtype=str)["settings"].iloc[0] == settings


def cmd_run(a):
    os.makedirs(a.outdir, exist_ok=True)
    slot = lock(f"{a.outdir}/connection1.lock") or lock(f"{a.outdir}/connection2.lock")
    if slot is None:
        sys.exit("two processes already read from ENA for this folder")
    os.nice(19 - os.nice(0))
    t = pd.read_csv(a.runs, sep="\t", dtype=str, keep_default_na=False)
    settings, begin, failed, left = f"{SETTINGS}_n{a.reads}_mb{a.max_mb}", time.time(), 0, 0
    for run, url in zip(t["run"], t["url"]):
        out = f"{a.outdir}/{run}"
        if done(f"{out}.run.tsv", settings):
            continue
        if time.time() - begin > a.max_minutes * 60:
            left += 1
            continue
        mine = lock(f"{out}.lock")
        if mine is None:                           # the other process has it
            continue
        try:
            row, found = survey(run, url, a.reads, a.max_mb)
            write(pd.DataFrame(found, columns=READ_COLS), f"{out}.reads.tsv")
            write(pd.DataFrame([row]), f"{out}.run.tsv")          # written last: this file marks the run as done
            print(f"{run}\t{row['reads_tested']} reads\t{row['mb_read']} MB\t{row['seconds']} s", flush=True)
        except (OSError, ValueError, RuntimeError, zlib.error) as e:
            failed += 1
            print(f"{run}\tFAILED\t{e}", file=sys.stderr, flush=True)
        finally:
            mine.close()
            os.unlink(f"{out}.lock")
    print(f"{failed} runs failed, {left} left for the next call")
    sys.exit(1 if failed or left else 0)


def stated_type(kind, text):
    got = [name for name, pat in TYPES[kind].items() if re.search(pat, text, re.I)]
    return got[0] if len(got) == 1 else NOT_STATED


def groups(d):
    """One row per group of runs: main and amplified, then the main runs by what their records state."""
    text = d["chemistry"] + " " + d["kit"] + " " + d["basecaller"] + " " + d["model"]
    d = d.assign(**{kind: [stated_type(kind, x) for x in text] for kind in TYPES})
    main, rows = d[d["group"] == "main"], []
    parts = [("all", g, x) for g, x in d.groupby("group")]
    for by in ("env_class", "period", "library_selection", "instrument_model", "pore", "kit_type", "caller"):
        parts += [(by, v, x) for v, x in main.groupby(by)]
    for by, value, x in parts:
        r = x["returned_share"]
        rows.append({"by": by, "value": value, "runs": len(x), "reads": int(x["reads_tested"].sum()),
                     "median_foldback_share": x["foldback_share"].median(), "median_returned_share": r.median(),
                     "min_returned_share": r.min(), "max_returned_share": r.max(),
                     "runs_ge_1pc": int((r >= 0.01).sum())})
    return pd.DataFrame(rows, columns=GROUP_COLS)


def verdict(g):
    """README.md, section 6. Uses the main group only."""
    m = g[(g["by"] == "all") & (g["value"] == "main")]
    if m.empty or m["runs"].iloc[0] < 30:
        return "no verdict: fewer than 30 main runs"
    n, med, high = m["runs"].iloc[0], m["median_returned_share"].iloc[0], m["runs_ge_1pc"].iloc[0]
    known = g[g["by"].isin(TYPES) & (g["value"] != NOT_STATED) & (g["runs"] >= 5)]
    if high >= 0.10 * n or (known["median_returned_share"] >= 0.01).any():
        return "common in some data: a finding"
    if med <= 0.002 and high <= 0.05 * n:
        return "rare: a footnote"
    return "between: report the distribution, claim neither"


def cmd_summary(a):
    t = pd.read_csv(a.runs, sep="\t", dtype=str, keep_default_na=False)
    have = [r for r in t["run"] if os.path.exists(f"{a.outdir}/{r}.run.tsv")]
    d = pd.concat([pd.read_csv(f"{a.outdir}/{r}.run.tsv", sep="\t") for r in have])
    if d["settings"].nunique() > 1:
        sys.exit("runs were made with different settings: " + ", ".join(sorted(d["settings"].unique())))
    d = t.drop(columns=["header_form"], errors="ignore").merge(d, on="run")
    write(d, f"{a.outdir}/survey_runs.tsv")
    reads = [pd.read_csv(f"{a.outdir}/{r}.reads.tsv", sep="\t") for r in have]
    write(pd.concat(reads), f"{a.outdir}/survey_reads.tsv.gz")
    g = groups(d[d["reads_tested"] >= 1000])       # fewer reads say too little about one run
    write(g, f"{a.outdir}/survey_groups.tsv")
    few = (d["reads_tested"] < 1000).sum()
    print(f"{len(have)} of {len(t)} runs, {few} of them with < 1000 tested reads (left out of the groups)")
    print(verdict(g))


def cmd_plan(a):
    print("true_share\treads\texpected\tlow\thigh")
    for p in (0.001, 0.01):
        for n in (5000, 10_000, 20_000, 50_000, 100_000):
            lo, hi = wilson(round(p * n), n)
            print(f"{p:.1%}\t{n}\t{p * n:.0f}\t{lo:.3%}\t{hi:.3%}")
    t = pd.read_csv(a.runs, sep="\t")
    # at least this many MB: as if every read were >= 1 kb. Shorter reads add to it, up to the cap.
    mb = np.minimum(a.max_mb, a.reads * t["base_count"] / t["read_count"] * t["fastq_bytes"] / t["base_count"] / 1e6)
    mb = np.minimum(mb, t["fastq_bytes"] / 1e6)
    most = np.minimum(a.max_mb, t["fastq_bytes"] / 1e6)
    print(f"{len(t)} runs: {mb.sum() / 1e3:.1f} GB at least, {most.sum() / 1e3:.1f} GB at most")


def noisy(rng, seq, err):
    """Substitutions, insertions and deletions, a third of the errors each."""
    b, x = np.frombuffer(seq.encode(), np.uint8), rng.random(len(seq))
    other = np.frombuffer(b"ACGT", np.uint8)[rng.integers(0, 4, len(b))]
    out = np.where(x < err / 3, other, b)
    keep = np.where((x >= err / 3) & (x < 2 * err / 3), 0, 1) + ((x >= 2 * err / 3) & (x < err))
    return np.repeat(out, keep).tobytes().decode()


def cmd_control(a):
    import mappy

    def factory(ref):
        return mappy.Aligner(seq=ref, preset="map-ont", extra_flags=FOR_ONLY)

    rng = np.random.default_rng(1)
    print("genome\terror\treads\tmegabases\tMb_per_s\tfalse_foldback\tother_mirrored\tarm_bp\tfound")
    for path in a.genomes:
        name, *lines = open(path).read().split("\n")
        g = "".join(lines).upper()
        for err in (0.01, 0.05, 0.10):
            def cut(n):
                p = rng.integers(0, len(g) - n)
                return g[p:p + n] if rng.random() < 0.5 else rc(g[p:p + n])
            sizes = np.clip(rng.lognormal(8.1, 0.6, a.control_reads), 1000, 50_000).astype(int)      # mean 3.9 kb
            reads = [noisy(rng, cut(n), err) for n in sizes]
            t = time.process_time()
            got = Counter(c[0] for c in (classify(r, factory) for r in reads) if c)
            mb = sum(map(len, reads)) / 1e6
            head = [name.split()[0][1:], err, len(reads), f"{mb:.1f}", f"{mb / (time.process_time() - t):.1f}",
                    got["foldback"], sum(got.values()) - got["foldback"]]
            for arm in (350, 500, 1000, 3000):
                made = (cut(3000) for _ in range(200))
                hits = [classify(noisy(rng, m + rc(m[-arm:]), err), factory) for m in made]
                found = np.mean([bool(h) and h[0] == "foldback" for h in hits])
                print(*head, arm, f"{found:.3f}", sep="\t", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["run", "summary", "plan", "control"])
    ap.add_argument("--runs", default=os.path.join(HERE, "runs.tsv"))
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--reads", type=int, default=READS, help="reads >= 1 kb to test per run")
    ap.add_argument("--max-mb", type=int, default=MAX_MB, help="most megabytes to download per run")
    ap.add_argument("--max-minutes", type=float, default=100, help="start no new run after this time")
    ap.add_argument("--genomes", nargs="+", default=[], help="control: FASTA files with one sequence each")
    ap.add_argument("--control-reads", type=int, default=5000, help="control: reads per genome and error rate")
    a = ap.parse_args()
    {"run": cmd_run, "summary": cmd_summary, "plan": cmd_plan, "control": cmd_control}[a.command](a)


if __name__ == "__main__":
    main()
