#!/usr/bin/env python3
"""What SwissProt says about each KOfam truth gene: its best hit, that protein's family, and whether the copy is "disputed".

  truth_vs_swissprot.py --genes genes.tsv --proteins refs.faa --swissprot <BLAST db prefix> --work dir/ --out table.tsv

A copy is disputed when its best SwissProt hit by bit score belongs to a decoy family and none of its best four hits
belongs to the copy's own gene. Families are the name patterns of audit_ghg_db.py (SPROT_RULES); any other name is "other".
The truth stays KOfam's and no verdict depends on this table: SwissProt was also used to curate the pipeline's database
(assets/ghg_db_relabel.tsv), so it is not independent of the pipeline. It only allows the same numbers to be shown
without the disputed copies. Needs blastdbcmd and diamond on PATH; NCBI's swissprot BLAST database.
"""
import argparse
import csv
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit_ghg_db import SPROT_RULES, blastp, read_fasta      # noqa: E402

TOP = 4
COLS = ["genome", "protein", "gene", "aa_len", "best_hit", "best_name", "best_family", "identity", "aligned_aa", "bitscore", "best_four_families",
        "disputed"]


def family(title):
    """'target:nirK', 'decoy:MCO' or 'other' from a SwissProt title, by the rules of the database audit."""
    m = re.match(r"RecName: Full=([^;\[]+)", title)
    name = m.group(1).strip() if m else title
    for cls, gene, rx, extra in SPROT_RULES:
        if re.match(rx, name) and (extra is None or re.search(extra, title)):
            return f"{cls}:{gene}", name
    return "other", name


def disputed(gene, families):
    """families: of the best hits, best first."""
    return bool(families) and families[0].startswith("decoy:") and f"target:{gene}" not in families[:TOP]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for x in ("genes", "proteins", "swissprot", "work", "out"):
        ap.add_argument(f"--{x}", required=True)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    w = Path(a.work)
    w.mkdir(parents=True, exist_ok=True)
    if not (w / "sprot.dmnd").exists():
        p = subprocess.run(["blastdbcmd", "-db", a.swissprot, "-entry", "all", "-outfmt", "%a\t%t\t%s"], capture_output=True, text=True, check=True)
        with open(w / "sprot.faa", "w") as fa, open(w / "sprot.names.tsv", "w") as na:
            for line in p.stdout.splitlines():
                acc, title, seq = line.split("\t")
                fa.write(f">{acc}\n{seq}\n")
                na.write(f"{acc}\t{title}\n")
        subprocess.run(["diamond", "makedb", "--in", str(w / "sprot.faa"), "--db", str(w / "sprot"), "--threads", str(a.threads), "--quiet"], check=True)
    title = dict(x.rstrip("\n").split("\t", 1) for x in open(w / "sprot.names.tsv"))
    with open(a.genes) as fh:
        genes = list(csv.DictReader(fh, delimiter="\t"))
    want = {g["protein"] for g in genes}
    query, hits = w / (Path(a.out).name + ".faa"), w / (Path(a.out).name + ".hits")
    query.write_text("".join(f">{n}\n{s}\n" for n, s in read_fasta(a.proteins) if n in want))
    hits.unlink(missing_ok=True)
    blastp(str(query), str(w / "sprot"), str(hits), a.threads, 25, block=0.5)
    best = {}
    for line in open(hits):
        f = line.rstrip("\n").split("\t")
        best.setdefault(f[0], []).append((-float(f[8]), f[1], f[2], f[3]))
    n = 0
    with open(a.out, "w") as o:
        o.write("\t".join(COLS) + "\n")
        for g in genes:
            h = sorted(best.get(g["protein"], []))[:TOP]
            fams = [family(title[x[1]]) for x in h]
            d = disputed(g["gene"], [x[0] for x in fams])
            n += d
            top = [h[0][1], fams[0][1], fams[0][0], h[0][2], h[0][3], f"{-h[0][0]:g}"] if h else ["-", "-", "none", "-", "-", "-"]
            o.write("\t".join([g["genome"], g["protein"], g["gene"], g["aa_len"], *top, ",".join(x[0] for x in fams) or "-", "yes" if d else "no"]) + "\n")
    print(f"{a.out}: {len(genes)} true copies, {n} disputed")


if __name__ == "__main__":
    main()
