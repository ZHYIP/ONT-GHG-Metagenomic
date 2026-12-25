#!/usr/bin/env python3
"""
Validate the input samplesheet against the schema below and write a resolved copy.
All problems are reported together; any problem exits non-zero before work starts.

Schema (CSV, header required)
  sample  required  unique; [A-Za-z0-9][A-Za-z0-9_.-]*  (used in file names)
  group   required  integer >= 0 (co-binning group)
  fastq   required  existing file ending .fastq.gz/.fq.gz/.fastq/.fq; unique across rows
  host    optional  key in hosts.csv, or 'none'; empty -> --default-host

Relative paths: fastq paths resolve against --base-dir (the launch directory), or, if the file is not there,
against --sheet-dir (the folder holding the samplesheet);
host genome paths resolve against --hosts-dir (the folder holding hosts.csv).

Outputs: --out        sample,group,fastq,host (host resolved, paths absolute)
         --hosts-out  host,fasta for the hosts actually used (paths absolute)
"""
import argparse
import csv
import os
import re
import sys

SAMPLE_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
FASTQ_EXT = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
REQUIRED = ("sample", "group", "fastq")


def resolve(path, base):
    return path if os.path.isabs(path) else os.path.normpath(os.path.join(base, path))


def load_hosts(path, hosts_dir):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if rows and not {"host", "fasta"} <= set(rows[0]):
        sys.exit(f"{path}: needs columns host,fasta")
    return {r["host"].strip(): resolve(r["fasta"].strip(), hosts_dir) for r in rows}


def validate(sheet, hosts, default_host, base_dir=".", check_files=True, found=(), sheet_dir=None):
    def exists(path):
        return os.path.isfile(path) or os.path.normpath(path) in found

    errors, out = [], []
    with open(sheet, newline="") as fh:
        reader = csv.DictReader(fh)
        cols = [c.strip() for c in (reader.fieldnames or [])]
        missing = [c for c in REQUIRED if c not in cols]
        if missing:
            return [f"missing required column(s): {', '.join(missing)}"], []
        seen_s, seen_f = {}, {}
        for n, row in enumerate(reader, start=2):
            row = {k.strip(): (v or "").strip() for k, v in row.items() if k}
            s, g, fq = row["sample"], row["group"], row["fastq"]
            h = row.get("host", "") or default_host or "none"
            where = f"line {n} ({s or 'no sample'})"
            if not SAMPLE_RE.match(s):
                errors.append(f"{where}: invalid sample id '{s}'")
            elif s in seen_s:
                errors.append(f"{where}: duplicate sample id (first on line {seen_s[s]})")
            seen_s.setdefault(s, n)
            if not g.isdigit():
                errors.append(f"{where}: group must be an integer >= 0, got '{g}'")
            if not fq.endswith(FASTQ_EXT):
                errors.append(f"{where}: fastq must end with {'/'.join(FASTQ_EXT)}")
            fq_abs = resolve(fq, base_dir)
            if sheet_dir and not exists(fq_abs) and exists(resolve(fq, sheet_dir)):
                fq_abs = resolve(fq, sheet_dir)
            if check_files and not exists(fq_abs):
                errors.append(f"{where}: fastq not found: {fq}")
            if fq_abs in seen_f:
                errors.append(f"{where}: fastq already used on line {seen_f[fq_abs]}")
            seen_f.setdefault(fq_abs, n)
            if h != "none":
                if h not in hosts:
                    errors.append(f"{where}: host '{h}' not in hosts table "
                                  f"(known: {', '.join(sorted(hosts)) or 'none'})")
                elif check_files and not exists(hosts[h]):
                    errors.append(f"{where}: genome for host '{h}' not found: {hosts[h]}")
            out.append({"sample": s, "group": g, "fastq": fq_abs, "host": h})
    if not out and not errors:
        errors.append("samplesheet has no rows")
    return errors, out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True)
    ap.add_argument("--hosts", required=True)
    ap.add_argument("--hosts-dir", default=None, help="folder of hosts.csv (for relative paths)")
    ap.add_argument("--base-dir", default=".", help="launch directory (for relative fastq paths)")
    ap.add_argument("--sheet-dir", default=None, help="folder of the samplesheet (second place for relative paths)")
    ap.add_argument("--files-found", default=None,
                    help="list of paths known to exist, for a container that does not see them")
    ap.add_argument("--default-host", default="none")
    ap.add_argument("--out", required=True)
    ap.add_argument("--hosts-out", required=True)
    a = ap.parse_args()

    hosts = load_hosts(a.hosts, a.hosts_dir or os.path.dirname(os.path.abspath(a.hosts)))
    found = set(open(a.files_found).read().splitlines()) if a.files_found else ()
    errors, rows = validate(a.input, hosts, a.default_host, a.base_dir, found=found, sheet_dir=a.sheet_dir)
    if errors:
        print(f"Samplesheet {a.input} failed validation ({len(errors)} problem(s)):",
              file=sys.stderr)
        for e in errors:
            print(f"  - {e}", file=sys.stderr)
        sys.exit(1)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["sample", "group", "fastq", "host"])
        w.writeheader()
        w.writerows(rows)
    hosts_used = sorted({r["host"] for r in rows})
    with open(a.hosts_out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["host", "fasta"])
        w.writerows([h, hosts[h]] for h in hosts_used if h != "none")
    groups = sorted({r["group"] for r in rows}, key=int)
    print(f"OK: {len(rows)} samples, groups {groups}, hosts {hosts_used}", file=sys.stderr)


if __name__ == "__main__":
    main()
