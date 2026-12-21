#!/usr/bin/env bash
# MAG-level validation with the real databases (KofamScan profiles, GTDB-Tk, CheckM2), on your machine.
#
# Part 1, D6331 mock: run the pipeline (preprocess, mag, ghg) on the ZymoBIOMICS D6331 reads first, e.g.
#   ./run_pipeline.sh all     (one sample, preset with host 'none')
# then this script maps the dereplicated MAGs to the D6331 references and checks that each expected carrier
# (validation/expected/d6331_carriers.tsv) is a MAG passing the mag_level bar (>= 90% complete, <= 5%
# contaminated) that carries its gene in ghg/mag_ghg_genes.tsv.
#
# Part 2, role panel (optional): genomes of known lineage, one FASTA per genome named <genome>.fasta as in
# validation/expected/role_panel_expected.tsv (download them from NCBI RefSeq). The script runs Prodigal,
# KofamScan, GTDB-Tk and mag_ghg_table.py on them and compares roles with the expected table.
#
# usage: run_mag_validation.sh RESULTS_DIR D6331_REFS.fasta OUT_DIR [ROLE_GENOMES_DIR KOFAM_PROFILES KO_LIST GTDBTK_DATA]
#   D6331_REFS.fasta: all D6331 references, contigs named <genome>__<contig>
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
RES=$1; REFS=$2; OUT=$3; THREADS=${THREADS:-8}
mkdir -p "$OUT"

# ---- Part 1: D6331 MAGs vs references
MAGS=("$RES"/ghg/mags/reps/*.fa*)     # DEREPLICATE_MAGS publishes its reps/ output folder here
[ -e "${MAGS[0]}" ] || { echo "no dereplicated MAGs in $RES/ghg/mags/reps" >&2; exit 1; }
python3 - "$REFS" > "$OUT/ref_sizes.tsv" <<'PY'
import sys, collections
size = collections.Counter(); name = None
for line in open(sys.argv[1]):
    if line.startswith(">"):
        name = line[1:].split()[0].split("__")[0]
    else:
        size[name] += len(line.strip())
for g, n in size.items():
    print(f"{g}\t{n}")
PY
gzip -cdf "${MAGS[@]}" > "$OUT/all_mags.fasta"     # bins may be plain or gzipped
minimap2 -x asm5 -t "$THREADS" --secondary=no "$REFS" "$OUT/all_mags.fasta" > "$OUT/mags_vs_refs.paf"
python3 "$ROOT/validation/scripts/score_mags.py" --paf "$OUT/mags_vs_refs.paf" --bins "${MAGS[@]}" \
    --ref-sizes "$OUT/ref_sizes.tsv" --expected "$ROOT/validation/expected/d6331_carriers.tsv" \
    --mag-genes "$RES/ghg/mag_ghg_genes.tsv" --out "$OUT/d6331"

# ---- Part 2: role panel on genomes of known lineage
[ $# -ge 7 ] || { echo "role panel skipped (give ROLE_GENOMES_DIR KOFAM_PROFILES KO_LIST GTDBTK_DATA)"; exit 0; }
GEN=$4; PROFILES=$5; KOLIST=$6; export GTDBTK_DATA_PATH=$7
W="$OUT/role_panel"; mkdir -p "$W/faa" "$W/kofam"
for f in "$GEN"/*.fasta; do
    g=$(basename "$f" .fasta)
    prodigal -i "$f" -a "$W/faa/$g.faa" -p single -q > /dev/null
    exec_annotation -p "$PROFILES" -k "$KOLIST" --cpu "$THREADS" -f mapper --tmp-dir "$W/tmp_$g" \
        -o "$W/kofam/$g.kofam.tsv" "$W/faa/$g.faa"
    rm -rf "$W/tmp_$g"
done
gtdbtk classify_wf --genome_dir "$GEN" -x fasta --out_dir "$W/gtdbtk" --cpus "$THREADS" --skip_ani_screen
cat "$W"/gtdbtk/gtdbtk.*.summary.tsv | awk 'NR==1 || $1!="user_genome"' > "$W/gtdbtk_summary.tsv"
python3 - "$GEN" > "$W/coverm.tsv" <<'PY'
import os, sys
names = sorted(f[:-6] for f in os.listdir(sys.argv[1]) if f.endswith(".fasta"))
print("Genome\tpanel Relative Abundance (%)")
for n in names:
    print(f"{n}\t{100 / len(names):.4f}")
PY
python3 "$ROOT/bin/mag_ghg_table.py" --kofam "$W"/kofam/*.kofam.tsv --kos "$ROOT/assets/ghg_kos.tsv" \
    --coverm "$W/coverm.tsv" --gtdbtk "$W/gtdbtk_summary.tsv" --roles "$ROOT/assets/lineage_roles.tsv" \
    --out-prefix "$W/mag"
python3 "$ROOT/validation/scripts/check_roles.py" --mag-genes "$W/mag_ghg_genes.tsv" \
    --expected "$ROOT/validation/expected/role_panel_expected.tsv" --out "$OUT/role_panel_result.tsv"
