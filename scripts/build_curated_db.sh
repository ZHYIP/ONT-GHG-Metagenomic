#!/usr/bin/env bash
# Build the read-level database on your own machine: download NCyc_100 and MCycDB_2021 from their authors' repositories,
# check every file, join them, and apply our label corrections (assets/ghg_db_relabel.tsv). Why it is done this way:
# docs/database_release.md
#
# usage: build_curated_db.sh <out dir> [folder with files you already downloaded]
# needs: curl, md5sum and python3 (no packages). Download 178 MB; disk 730 MB, of which 178 MB are the downloads in
#        <out dir>/sources, which you can delete afterwards. Run it again to go on after a broken download.
#
# writes: NCyc_MCyc_combined.faa        both FASTAs, unchanged: give it to --ghg_fasta
#         NCyc_MCyc_id2gene.map         both maps, unchanged: give it to --ghg_id2gene (the pipeline corrects the labels itself)
#         NCyc_MCyc_id2gene.curated.map the corrected labels, for use outside this pipeline: id, gene, rule. rule 'drop':
#                                       ignore hits to this entry; 'min_aa:<N>': count hits of at least N aligned aa only
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="$(mkdir -p "${1:?usage: build_curated_db.sh <out dir> [downloads folder]}" && cd "$1" && pwd)"
RELABEL="${RELABEL:-$ROOT/assets/ghg_db_relabel.tsv}"
# commits of 2020-12-30 and 2026-01-12
NCYC=https://raw.githubusercontent.com/qichao1984/NCyc/4ee9aad986264d79e0763933b4d05b05c31125fe/data
MCYC=https://raw.githubusercontent.com/qichao1984/MCycDB/ceba218716fa07f016ab91c7575dae68a0e08c6e
SUMS="${SUMS:-$ROOT/assets/ghg_db_sources.md5}"
sum_of() { awk -v f="$1" '$2 == f { print $1 }' "$SUMS"; }
check() {   # <file> <name in the checksum list>
    local want got; want="$(sum_of "$2")"; got="$(md5sum < "$1" | cut -d' ' -f1)"
    [[ -n "$want" && "$got" == "$want" ]] || { echo "$1: md5 $got, expected ${want:-(not listed)}. Delete it and run again" >&2; exit 1; }
}
for t in curl md5sum awk gzip python3; do command -v "$t" > /dev/null || { echo "$t is needed" >&2; exit 1; }; done
if [[ -n "${2:-}" ]]; then
    SRC="$(cd "$2" && pwd)"
else
    SRC="$OUT/sources"; mkdir -p "$SRC"
    get() { [[ -s "$SRC/$1" ]] || { curl -fSL --retry 3 -C - -o "$SRC/$1.part" "$2" && mv "$SRC/$1.part" "$SRC/$1"; }; }
    get NCyc_100.faa.gz "$NCYC/NCyc_100.faa.gz"
    get NCyc_id2gene.map "$NCYC/id2gene.map"
    get MCycDB_id2gene.map "$MCYC/id2gene.map"
    for p in z01 z02 z03 z04 zip; do get "MCycDB_2021.$p" "$MCYC/MCycDB_2021.$p"; done
fi
for f in $(awk '$2 !~ /combined|MCyc_id2gene/ { print $2 }' "$SUMS"); do
    [[ -s "$SRC/$f" ]] || { echo "Missing: $SRC/$f" >&2; exit 1; }
    check "$SRC/$f" "$f"
done

FAA="$OUT/NCyc_MCyc_combined.faa"; MAP="$OUT/NCyc_MCyc_id2gene.map"
gzip -dc "$SRC/NCyc_100.faa.gz" > "$FAA"
# MCycDB is one FASTA in a zip archive cut into 5 parts. "zip -s 0" (Zip 3.0) lost three of them without an error, so the
# compressed stream is read across the parts here; the checksum below proves the result.
cat "$SRC"/MCycDB_2021.z[0-9][0-9] "$SRC/MCycDB_2021.zip" | python3 -c '
import struct, sys, zlib
src, out = sys.stdin.buffer, sys.stdout.buffer
head = src.read(34)                                    # 4 bytes of split marker, then the header of the only member
if head[:8] != b"PK\7\10PK\3\4" or head[12:14] != b"\10\0":
    sys.exit("MCycDB_2021: not the split zip archive expected")
src.read(sum(struct.unpack("<HH", head[30:34])))       # its name and extra field
z = zlib.decompressobj(-15)
while not z.eof:
    block = src.read(1 << 20)
    if not block:
        sys.exit("MCycDB_2021: archive ends too early")
    out.write(z.decompress(block))
while src.read(1 << 20):                               # let cat finish
    pass
' >> "$FAA"
check "$FAA" NCyc_MCyc_combined.faa
cat "$SRC/NCyc_id2gene.map" "$SRC/MCycDB_id2gene.map" > "$MAP"
check "$MAP" NCyc_MCyc_id2gene.map

# same rules as curate() in bin/ghg_read_counts.py; an id that is in both maps keeps its last label, as there
awk -F'\t' -v OFS='\t' '
    /^#/ { next }
    NR == FNR { if ($1 != "id") { action[$1] = $2; ids[++k] = $1 }; next }
    NF >= 2 && $1 != "" { if (!($1 in gene)) order[++n] = $1; gene[$1] = $2 }
    END {
        for (i = 1; i <= k; i++) {
            id = ids[i]; a = action[id]
            if (a == "non_target") delete gene[id]
            else if (a == "drop" || a ~ /^min_aa:/) { if (id in gene) rule[id] = a }
            else {                                     # a label, or label;min_aa:<N> for a fused entry
                split(a, part, ";"); if (!(id in gene)) order[++n] = id; gene[id] = part[1]
                if (part[2] != "") rule[id] = part[2]
            }
        }
        for (i = 1; i <= n; i++) if (order[i] in gene) print order[i], gene[order[i]], rule[order[i]]
    }' "$RELABEL" "$MAP" > "$OUT/NCyc_MCyc_id2gene.curated.map"
echo "Done: $OUT/NCyc_MCyc_combined.faa (--ghg_fasta) and $OUT/NCyc_MCyc_id2gene.map (--ghg_id2gene)" >&2
