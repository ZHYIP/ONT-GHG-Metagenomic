#!/usr/bin/env python3
"""List the nirK-labelled DB entries with no SwissProt support (docs/validation_status.md, open item 2).

usage: list_unsupported_nirk.py --targets-faa <work>.targets.faa --vs-sprot <work>.vs_sprot.tsv \
           --id2gene id2gene.map --relabel assets/ghg_db_relabel.tsv [--min-aa 150] --out nirk_unsupported.txt

Inputs are the work files of validation/scripts/audit_ghg_db.py (every target entry searched against
SwissProt with DIAMOND blastp --more-sensitive, e <= 1e-5). An entry is listed when its label after
the curation table is nirK, it is >= --min-aa long, and it has no SwissProt hit at all.
"""
import argparse


def read_fasta_lengths(path):
    lengths, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            lengths[name] = 0
        elif name:
            lengths[name] += len(line.strip())
    return lengths


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--targets-faa", required=True)
    ap.add_argument("--vs-sprot", required=True)
    ap.add_argument("--id2gene", required=True)
    ap.add_argument("--relabel", required=True)
    ap.add_argument("--min-aa", type=int, default=150)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    label = dict(l.rstrip("\n").split("\t")[:2] for l in open(a.id2gene) if "\t" in l and not l.startswith("#"))
    for l in open(a.relabel):
        if l.startswith("#") or "\t" not in l:
            continue
        i, action = l.rstrip("\n").split("\t")[:2]
        if action in ("drop", "non_target"):
            label.pop(i, None)
        elif not action.startswith("min_aa:"):          # a fused entry keeps its own label
            label[i] = action.split(";")[0]               # nirK;min_aa:<N>: a fused entry with a new label
    hit = {l.split("\t", 1)[0] for l in open(a.vs_sprot) if l.strip()}
    lengths = read_fasta_lengths(a.targets_faa)
    keep = sorted(i for i, n in lengths.items()
                  if label.get(i) == "nirK" and n >= a.min_aa and i not in hit)
    with open(a.out, "w") as o:
        o.write("".join(f"{i}\n" for i in keep))
    print(f"{len(keep)} nirK-labelled entries >= {a.min_aa} aa without a SwissProt hit -> {a.out}")


if __name__ == "__main__":
    main()
