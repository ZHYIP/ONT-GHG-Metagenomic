#!/usr/bin/env bash
# Outside tools on the reads and truth of an existing read-level benchmark: three approaches that share neither the
# pipeline's databases (NCycDB, MCycDB) nor its counting, and that do not use KOfam, the source of the truth.
#
# usage: run_comparators.sh <workdir> <database dir> [cpus]
#   <workdir>       a finished work folder of run_benchmark_panel.sh or run_benchmark_d6331.sh
#   <database dir>  where the references are kept; one folder serves both benchmarks (47 MB download, 0.4 GB)
# Needs on PATH: curl, unzip, seqkit, diamond 2.1.10, hmmsearch and hmmconvert (HMMER 3.4), minimap2, pyrodigal 3.7,
# python3 with pandas, numpy, pyyaml, and an environment with the three outside programs:
#   micromamba create -p <env> -c conda-forge -c bioconda flye=2.9.7 metamdbg=1.4 bath=2.0.0rc7     (99 MB)
# Steps write into <workdir>/outside and are skipped when their output exists; start again to resume. Time and peak
# memory of each heavy step go to outside/steps.tsv. Scores go to <workdir>/benchmark_outside.
#
# RULES, written on 2026-12-24 before any outside tool saw a read of either benchmark. The scores of the pipeline and
# of the NCycDB/MCycDB profilers on both read sets were known at that time.
#
# Same for every method
#  - Input: the benchmark's clean reads, all of them. Truth, scored-reads list, criteria and scorer are unchanged.
#  - Output of each tool: a table (sample, read_id, gene), one row per called copy (comparator_calls.py). A copy is a
#    read region that holds at least half of the gene, which is how the truth counts. A tool that gives one call per
#    read is scored as it is, so the second gene of a read is a miss. None of the three below does that.
#  - No call is repaired with the pipeline's own rules: no database curation, no fold-back rule.
#  - Settings are the authors' own, given below with their source. Where a looser and a stricter setting both make
#    sense, both are fixed here and both are reported. Nothing is changed after a score is seen; a bug in a converter
#    is fixed only with a test that shows it, and the fix is reported.
#
# A. dmnd_markers_50, dmnd_markers_80: translated search of the reads against another group's marker proteins
#  - Search: diamond blastx --long-reads, which is --range-culling --top 10 -F 15: the frameshift penalty and the range
#    culling that DIAMOND's manual recommends for MinION reads that span several genes. --sensitive, because the
#    manual gives the default mode for hits above 60 % identity and this one for hits above 40 %, and the thresholds
#    below start at 50 %. E-value 0.001 (default).
#  - Reference: the Greening lab metabolic marker database (10.26180/c.5230745, github.com/GreeningLab/
#    greeninglab-database, GPL-3): 51 marker sets of 2020, with McrA, rMcrA, PmoA and AmoA in their 2024 version. It is
#    searched whole: the other markers (CoxA, CcoN, NxrA, PxmA, HmoA, AcrA ...) compete for reads. rMcrA counts as mcrA;
#    PxmA and HmoA are not counted as pmoA.
#  - Copies: MEGAN-LR's rule for the functions of a long read (Huson et al. 2018, 10.1186/s13062-018-0208-7, "Functional
#    binning"), as MEGAN 6.25.10 does it: a hit is one gene unless a better hit, kept itself, lies on the same strand
#    over more than half of it.
#  - Thresholds: the database authors' own (Lappan et al. 2023, 10.1038/s41564-023-01322-0, Methods): identity 60 % for
#    AmoA, 50 % for the other six; 80 % of the reference covered (_80, their rule for whole proteins). _50 asks for half
#    of the reference, the counting unit of the truth, since a read may end inside a gene.
#  - Left out: MEGAN-LR on NCBI nr and SqueezeMeta's sqm_longreads.pl (same DIAMOND options, nr plus COG and KEGG), the
#    closest published tools: nr does not fit on this disk, MEGAN's mapping files and AnnoTree's proteins are on a host
#    that refused us, and a KEGG mapping would bring the KO labels of the truth. Swiss-Prot fits, but the pipeline's
#    database curation was made with its names, so it would not be independent.
#  - Lost by the choice: genes far from the markers (below 50 % identity), and genes outside the 51 sets as competitors.
#    Independent means compiled by another group: all collections draw on public proteins and can share entries.
#
# B. metaflye_*, metamdbg_*: assemble, call genes, search HMMs, map the reads back
#  - Assembly: flye --nano-hq --meta (Flye manual: --nano-hq for R10 data; --meta, "sensitive to ... underrepresented
#    organisms at low read coverage (as low as 3x)") and metaMDBG asm --in-ont (its manual, for Nanopore R10.4+). Both
#    are always run and reported, so that nobody has to choose the better one afterwards.
#  - Genes: Prodigal in meta mode (pyrodigal), as METABOLIC does (Zhou et al. 2022, 10.1186/s40168-021-01213-8).
#  - HMMs: METABOLIC v4's own models and cutoffs for mcrA, nirK, nirS, norB and nosZ (TIGRFAM and Banfield lab models).
#    Two changes, both to the benefit of this approach or of independence, fixed on reference proteins only:
#    METABOLIC's pmoA/amoA model is KOfam's K10944 under another name, so NCBIfam TIGR03080 and Pfam PF12942 (archaeal)
#    take its place, and METABOLIC's own two check models still decide between pmoA and amoA. METABOLIC's nosZ model
#    (TIGR04246) finds 235 of the 403 NosZ of the marker database; NCBIfam TIGR04244 finds the other 168 and is added.
#    Known gap that stays: of the 338 NirK markers, TIGR02376 finds 314 at the loose and 267 at the strict cutoff, and
#    InterPro lists no second NCBIfam model for copper NirK. Of the 178 PmoA, TIGR03080 finds 178 and 144.
#    _loose: METABOLIC's cutoffs, which are the noise cutoffs of its models, and the noise cutoffs of the three added
#    ones. _strict: the gathering cutoffs (norB and nirS have one cutoff only).
#  - Copies: reads are mapped to the contigs (minimap2 -x map-ont, primary alignments, any MAPQ). A read is a call of a
#    gene when it covers at least half of the called gene, once per read and contig gene (make_read_truth.py, the code
#    of the truth). "Copy number" is the number of such reads, so the called to true ratio per gene in
#    benchmark_copies.tsv is the abundance comparison: what coverage counting gives, with unassembled copies missing.
#  - What an assembler cannot do at 5x: it cannot count genes of genomes it does not assemble (coverage varies around 5x,
#    and the mock's rare species lie far below), it merges strains and repeats, and indels left in low-coverage contigs
#    split genes. These misses are the price of the approach for shallow samples; they say nothing about deep ones.
#
# C. bath_*: the HMMs of B directly on the reads
#  - bathsearch --fs (Krause et al. 2024, 10.1093/bioadv/vbae088), a translated HMM search that tolerates frameshifts, so
#    gene calling and annotation are one step. Codon table 11. Same models and cutoffs as B, hits reduced to one per
#    region by the rule of A, at least half of the gene aligned.
#  - The cutoffs were set for whole proteins. A gene cut by the read end can fall below them; that counts as a miss.
#  - Half of the gene is taken from the protein lengths in assets/ghg_gene_lengths.tsv (norB 450 aa), as a model says
#    nothing about the length of the gene it hit. In a longer gene (norB of the quinol type) less than half can pass.
#
# Limits: 4 CPUs, 15 GB of memory, 6 h per assembly and try. An assembler that fails twice, or runs out of memory, is
# reported as "did not run on this machine" with its last log lines. No other tool takes its place.
#
# Changed on 2026-12-24 after the first tries, before any score of an outside tool was opened. Both changes only help the
# outside tools to run:
#  - metaMDBG 1.4 stops with a memory error on any letter other than A, C, G and T. Four of the 74,117 panel reads have one
#    (Y, R), copied from a reference genome; the real D6331 reads have none. metaMDBG gets the same reads with each such letter
#    replaced by the first base it stands for. All other tools read the original file.
#  - metaFlye's sorting step asks for 4 x 4 GB at once and Linux refused, although the step uses far less. On a machine with
#    less than about 20 GB run "sysctl -w vm.overcommit_memory=1" first.
#
# When we say that the pipeline is not better. Per read set, on genes with at least 20 true copies (all seven on the
# panel, only norB in D6331), comparing ont_ghg_meta with each outside row as a whole (never the best setting per gene):
#  - An outside row has the same or a higher F1 for at least half of these genes: we write "not better than <tool>".
#  - Its median |log2(called / true)| over these genes is the same or smaller: "not better for gene ratios".
#  - A single gene with a higher outside F1 is named with both numbers, also when neither line above applies. So is an
#    outside row with fewer false calls on the genes without a true copy (nirK, nirS, nosZ, pmoA, amoA in D6331).
#  - "Better" is written per gene only, when F1 is higher and the 95 % intervals of precision or of recall do not
#    overlap. Anything else is "no difference shown".
# What this cannot show: the truth is KOfam's. A false call can be a real gene that KOfam misses, for every row alike, and
# HMM-based tools (B, C) are closer in kind to that truth than a protein search (A, the pipeline).
set -euo pipefail
export LC_ALL=C
W="$(cd "${1:?workdir}" && pwd)"; DB="$(mkdir -p "${2:?database dir}" && cd "$2" && pwd)"; CPUS="${3:-4}"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; S="$ROOT/validation/scripts"; B="${DIAMOND_BLOCK:-0.5}"
CALLS=(python3 "$S/comparator_calls.py")
for t in curl unzip seqkit diamond hmmsearch hmmconvert minimap2 pyrodigal flye metaMDBG bathconvert bathsearch; do
  command -v "$t" > /dev/null || { echo "not on PATH: $t" >&2; exit 1; }
done
done_() { [[ -s "$1" ]]; }
MEASURE='import resource, subprocess, sys, time
t = time.time(); rc = subprocess.call(sys.argv[2:])
gb = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1048576
open("outside/steps.tsv", "a").write(f"{sys.argv[1]}\t{time.time() - t:.0f}\t{gb:.1f}\t{rc}\n"); sys.exit(rc)'
step() { python3 -c "$MEASURE" "$@"; }      # name, command: seconds, peak GB of the largest process, exit code

# 1. references: fixed commits, checked files
cd "$DB"; mkdir -p dl/markers
GL=https://raw.githubusercontent.com/GreeningLab/greeninglab-database/95b0f505b1a6c97d8fa36a4f1e253ad8f42410ca
MB=https://raw.githubusercontent.com/AnantharamanLab/METABOLIC/97236332519180f1d76a242dedb0aaa8191fdbb3
IP=https://www.ebi.ac.uk/interpro/api/entry
get() { # md5, file, url; the InterPro models come gzipped and answer 429 when asked too fast
  done_ "$2" && return 0
  for _ in 1 2 3 4; do curl -fsSL --max-time 900 -o "$2.tmp" "$3" && break; sleep 35; done
  if gzip -t "$2.tmp" 2> /dev/null && [[ "$2" == *.hmm ]]; then gzip -dc "$2.tmp" > "$2.tmp2"; mv "$2.tmp2" "$2.tmp"; fi
  echo "$1  $2.tmp" | md5sum -c --quiet - && mv "$2.tmp" "$2"
}
if ! done_ markers.dmnd; then
  get 986f248875b26ca378b59e58517665e6 dl/greening2020.zip "$GL/Original%20database%20(2020)/Greeninglab_database2020.zip"
  unzip -q -o -j dl/greening2020.zip '*.fasta' -d dl/markers
  rm -f "dl/markers/Methyl CoM reductase McrA.fasta" "dl/markers/Ammonia monooxygenase amoA.fasta" \
        "dl/markers/Particulate methane monooxygenase PmoA.fasta"      # replaced by the 2024 files
  while read -r md5 f; do get "$md5" "dl/markers/$f" "$GL/Extended%20database%20(2024)/$f"; done <<'LIST'
84e621882854369adab7926fe594124b Alkyl_CoM_reductase_AcrA_Feb2024.faa
6406975198b3b1ea85535f1b8d374d2a Ammonia_monooxygenase_AmoA_Feb2024.faa
448876f19d63e037a7c379bb9099cf66 Methyl_CoM_reductase_McrA_Feb2024.faa
6c7f7c4c0d91ab7c7bd112b2bb84f2f3 Particulate_hydrocarbon_monooxygenase_HmoA_Feb2024.faa
5cc775cf097344cb73f19a92b8f10e85 Particulate_methane_monooxygenase_PmoA_Feb2024.faa
eb42c0257e9bb5d2600559bd9116cb41 Reverse_methyl_CoM_reductase_rMcrA_Feb2024.faa
faca9b52cfce31e4e556e38d2edc8f76 Soluble_diiron_monooxygenase_Feb2024.faa
8fce2ba240f626280b3675d2ece73ee1 pMMO-like_CUMMO_PxmA_Feb2024.faa
LIST
  "${CALLS[@]}" refs dl/markers/*.f*a* --out markers.faa
  echo "4a22a41617efc9164facd4e04fc8913c  markers.faa" | md5sum -c --quiet -
  diamond makedb --in markers.faa --db markers --threads "$CPUS" --quiet
fi
if ! done_ models.bhmm; then
  get 73595ca08b39ea0a52ebda72d55ec867 dl/METABOLIC_hmm_db.tgz "$MB/METABOLIC_hmm_db.tgz"
  get 3e7871978426926e4ed7163b45ad4960 dl/TIGR03080.hmm "$IP/ncbifam/TIGR03080?annotation=hmm"
  get b2b3aa788008f1f682d6e8a4f968b508 dl/TIGR04244.hmm "$IP/ncbifam/TIGR04244?annotation=hmm"
  get 8a4f30c6ef562c409f8e57ca02d14877 dl/PF12942.hmm "$IP/pfam/PF12942?annotation=hmm"
  M=(); for m in TIGR03256 TIGR02376 nitrite_reductase_nirS nitric_oxide_reductase_norB TIGR04246 pmoA.check amoA.check; do
    M+=("METABOLIC_hmm_db/$m.hmm"); done
  tar -xzf dl/METABOLIC_hmm_db.tgz -C dl "${M[@]}"
  # one by one: HMMER and BATH stop reading at the first model of another format version
  for f in "${M[@]}" TIGR03080.hmm TIGR04244.hmm PF12942.hmm; do hmmconvert "dl/$f"; done > models.tmp
  [[ $(grep -c '^NAME' models.tmp) == 10 ]] && mv models.tmp models.hmm
  bathconvert --fs --ct 11 models.tmp models.hmm > /dev/null
  [[ $(grep -c '^NAME' models.tmp) == 10 ]] && mv models.tmp models.bhmm
fi

# 2. the reads, in four parts so that a stopped search can go on
cd "$W"; mkdir -p outside/calls outside/parts
READS=clean.fastq.gz; if done_ reads/clean.fastq.gz; then READS=reads/clean.fastq.gz; fi
NAME="$(awk -F'\t' 'NR==2{print $1}' truth/truth.tsv)"
done_ outside/steps.tsv || printf 'step\tseconds\tpeak_gb\texit_code\n' > outside/steps.tsv
if [[ ! -e outside/parts/bath.4.tbl || ! -e outside/parts/dmnd.4.tsv ]]; then
  if [[ ! -e outside/parts/split.done ]]; then
    seqkit split2 -p 4 -j "$CPUS" -O outside/parts --by-part-prefix r -e .gz -f "$READS"; touch outside/parts/split.done
  fi
fi

# 3. A: translated search
F=(6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen)
for i in 1 2 3 4; do
  o="outside/parts/dmnd.$i.tsv"; [[ -e "$o" ]] && continue
  step "dmnd_markers.$i" diamond blastx -q "$(ls outside/parts/r*"$i".fastq.gz)" -d "$DB/markers.dmnd" -o "$o.tmp" \
    --long-reads --sensitive -b "$B" -c 4 --outfmt "${F[@]}" --threads "$CPUS" --quiet
  mv "$o.tmp" "$o"
done
for c in 50 80; do
  "${CALLS[@]}" diamond <(cat outside/parts/dmnd.?.tsv) --min-subject-cover "$c" --sample "$NAME" \
    --out "outside/calls/dmnd_markers_$c.tsv"
done

# 4. C: frameshift-aware HMM search
for i in 1 2 3 4; do
  o="outside/parts/bath.$i.tbl"; [[ -e "$o" ]] && continue
  seqkit fq2fa "$(ls outside/parts/r*"$i".fastq.gz)" > outside/parts/r.fa
  step "bath.$i" bathsearch --fs --ct 11 --cpu "$CPUS" -T 20 --noali -o /dev/null --tblout "$o.tmp" \
    "$DB/models.bhmm" outside/parts/r.fa
  mv "$o.tmp" "$o"
done
rm -f outside/parts/r*.fastq.gz outside/parts/r.fa outside/parts/split.done
for c in loose strict; do
  "${CALLS[@]}" bath outside/parts/bath.?.tbl --cutoffs "$c" --gene-lengths "$ROOT/assets/ghg_gene_lengths.tsv" \
    --sample "$NAME" --out "outside/calls/bath_$c.tsv"
done

acgt_only() { awk 'NR % 4 == 2 { gsub(/[RWMDHVN]/, "A"); gsub(/[YSB]/, "C"); gsub(/K/, "G") } 1'; }      # FASTQ in, FASTQ out

# 5. B: assemblies. A failed one is left out of the scores and named at the end.
assemble() { # tool, output folder
  if [[ "$1" == metaflye ]]; then
    local again=(); if done_ "$2/params.json"; then again=(--resume); fi
    step metaflye timeout 6h flye --nano-hq "$READS" --meta --out-dir "$2" --threads "$CPUS" "${again[@]}" &&
      cp "$2/assembly.fasta" "$2.tmp"
  else
    gzip -dc "$READS" | acgt_only | gzip -1 > "$2.reads.fastq.gz" &&
      step metamdbg timeout 6h metaMDBG asm --in-ont "$2.reads.fastq.gz" --out-dir "$2" --threads "$CPUS" &&
      gzip -dc "$2/contigs.fasta.gz" > "$2.tmp"
  fi
}
FAILED=()
for a in metaflye metamdbg; do
  P="outside/$a"
  if ! done_ "$P.contigs.fa"; then
    if ! assemble "$a" "$P" > "$P.log" 2>&1; then FAILED+=("$a"); continue; fi
    mv "$P.tmp" "$P.contigs.fa"; rm -rf "$P" "$P.reads.fastq.gz"
  fi
  if ! done_ "$P.faa"; then
    step "$a.genes" pyrodigal -i "$P.contigs.fa" -p meta -j "$CPUS" -o /dev/null -a "$P.tmp"; mv "$P.tmp" "$P.faa"
  fi
  if ! done_ "$P.hmm.tbl"; then
    step "$a.hmm" hmmsearch --cpu "$CPUS" -T 20 --noali -o /dev/null --tblout "$P.tmp" "$DB/models.hmm" "$P.faa"
    mv "$P.tmp" "$P.hmm.tbl"
  fi
  if ! done_ "$P.paf"; then
    step "$a.map" minimap2 -c -x map-ont --secondary=no -t "$CPUS" -o "$P.tmp" "$P.contigs.fa" "$READS"
    mv "$P.tmp" "$P.paf"
  fi
  for c in loose strict; do
    "${CALLS[@]}" hmmgenes "$P.hmm.tbl" --cutoffs "$c" --out "$P.genes_$c.tsv"
    python3 "$S/make_read_truth.py" --mode paf --input "$P.paf" --genes "$P.genes_$c.tsv" --sample "$NAME" --min-mapq 0 \
      --min-gene-cov 0.5 --out "outside/calls/${a}_$c.tsv"
  done
done

# 6. score, with the options of the two benchmark scripts
OUTSIDE=(); for f in outside/calls/*.tsv; do n="$(basename "$f" .tsv)"; OUTSIDE+=("$n=$f"); done
SCORED=(); if done_ truth/scored_reads.txt; then SCORED=(--scored-reads truth/scored_reads.txt); fi
python3 "$S/benchmark_read_level.py" --hits "hits/$NAME.ghg_hits.tsv" \
  --profiler-hits "hits/$NAME.ncyc_k1.tsv" "hits/$NAME.mcyc_k1.tsv" \
  --outside-calls "${OUTSIDE[@]}" --id2gene db/id2gene.map --gene-lengths "$ROOT/assets/ghg_gene_lengths.tsv" \
  --aliases "$ROOT/assets/ghg_gene_aliases.tsv" --relabel "$ROOT/assets/ghg_db_relabel.tsv" \
  --foldback "hits/$NAME.foldback.tsv" \
  --truth truth/truth.tsv "${SCORED[@]}" --criteria "$ROOT/validation/acceptance_criteria.yaml" --out-dir benchmark_outside
seqkit stats -T outside/*.contigs.fa > benchmark_outside/contigs.tsv || true
cp outside/steps.tsv benchmark_outside/steps.tsv
for a in "${FAILED[@]}"; do echo "FAILED: $a (see outside/$a.log; start again to resume, two tries at most)" >&2; done
[[ ${#FAILED[@]} == 0 ]]
