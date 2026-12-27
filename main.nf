#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
========================================================================================
  ont-ghg-meta : add-on workflow around nf-core/mag and nf-core/taxprofiler
  ONT long-read shotgun metagenomics for CH4/N2O cycling in environmental samples
  (soil, paddy, sediment, water, wastewater, digesters, compost, manure)

  --stage preprocess  ONT QC (chopper) + per-sample host-read removal (minimap2; host 'none' skips)
                      -> clean reads, read stats, samplesheets for mag + taxprofiler
  --stage ghg         CH4 / N2O marker genes from reads (DIAMOND, frameshift-aware)
                      and from MAGs (KofamScan), MAG dereplication (galah)
                      and MAG abundance per sample (CoverM)
  --stage all         both, in one run
========================================================================================
*/

def stripExt(String name) {
    return name.replaceAll(/\.gz$/, '').replaceAll(/\.(fa|fasta|fna)$/, '')
}

// False for assets/NO_FILE, which stands for an optional input that was not given. In a task, name holds the folder too (gtdb/NO_FILE).
def isGiven(f) {
    return f.name.tokenize('/').last() != 'NO_FILE'
}

// Every cell of a CSV table that is a file on this machine (relative paths: from base).
def filesFound(table, base) {
    return table.splitCsv().flatten()
        .findAll { cell -> cell }
        .collect { cell -> base.resolve(cell.trim()).normalize() }
        .findAll { f -> f.isFile() }
        .collect { f -> f.toString() }
        .unique()
}

/* ------------------------------------------------------------------------------------
   STAGE 1: PREPROCESS
------------------------------------------------------------------------------------ */

// minimap2 preset for the reads, also part of the index name: an index fits only the preset it was built with
def readPreset() {
    params.ont_platform == 'PACBIO_HIFI' ? 'map-hifi' : 'map-ont'
}

process BUILD_HOST_INDEX {
    tag "${host}"
    label 'high'
    storeDir "${params.outdir}/reference/hosts"
    conda 'bioconda::minimap2=2.28'
    container 'quay.io/biocontainers/minimap2:2.28--h577a1d6_4'

    input:
    tuple val(host), path(host_fasta)

    output:
    tuple val(host), path("${host}.${readPreset()}.mmi")

    script:
    """
    minimap2 -x ${readPreset()} -t ${task.cpus} -d ${host}.${readPreset()}.mmi ${host_fasta}
    """

    stub:
    """
    touch ${host}.${readPreset()}.mmi
    """
}

process QC_FILTER {
    tag "${sample}"
    label 'medium'
    conda 'bioconda::chopper=0.9.0 bioconda::seqkit=2.8.2 conda-forge::pigz=2.8'
    container 'ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0'

    input:
    tuple val(sample), val(group), val(host), path(reads, stageAs: 'raw/*')

    output:
    tuple val(sample), val(group), val(host), path("${sample}.filt.fastq.gz"), emit: reads
    path "${sample}.raw_stats.tsv", emit: stats
    path "${sample}.filt_stats.tsv", emit: filt_stats

    script:
    """
    seqkit stats -T -a -j ${task.cpus} ${reads} \\
        | awk -v s=${sample} 'BEGIN{OFS="\\t"} NR==1{print "sample",\$0; next}{print s,\$0}' \\
        > ${sample}.raw_stats.tsv

    gzip -cdf ${reads} \\
        | chopper -q ${params.min_q} -l ${params.min_len} --headcrop ${params.headcrop} -t ${task.cpus} \\
        | pigz -p ${task.cpus} > ${sample}.filt.fastq.gz

    seqkit stats -T -a -j ${task.cpus} ${sample}.filt.fastq.gz \\
        | awk -v s=${sample} 'BEGIN{OFS="\\t"} NR==1{print "sample",\$0; next}{print s,\$0}' \\
        > ${sample}.filt_stats.tsv
    """

    stub:
    """
    echo "" | gzip > ${sample}.filt.fastq.gz
    printf "sample\\tfile\\tnum_seqs\\tsum_len\\n${sample}\\tx\\t10\\t100000\\n" > ${sample}.raw_stats.tsv
    printf "sample\\tfile\\tnum_seqs\\tsum_len\\n${sample}\\tx\\t9\\t95000\\n" > ${sample}.filt_stats.tsv
    """
}

process HOST_REMOVAL {
    tag "${sample}:${host}"
    label 'high'
    publishDir "${params.outdir}/preprocess/clean_reads", mode: 'copy', pattern: '*.clean.fastq.gz'
    conda 'bioconda::minimap2=2.28 bioconda::samtools=1.21 bioconda::seqkit=2.8.2 conda-forge::pigz=2.8'
    container 'ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0'

    input:
    tuple val(sample), val(group), val(host), path(reads), path(host_index)

    output:
    tuple val(sample), val(group), path("${sample}.clean.fastq.gz"), emit: reads
    path "${sample}.clean_stats.tsv", emit: stats

    script:
    // host 'none' (soil, sediment, water...): reads pass through unchanged
    def remove = host == 'none'
        ? "cat ${reads} > ${sample}.clean.fastq.gz"
        : "minimap2 -ax ${readPreset()} --secondary=no -t ${task.cpus} ${host_index} ${reads} | samtools fastq -@ ${task.cpus} -f 4 - | pigz -p ${task.cpus} > ${sample}.clean.fastq.gz"
    """
    ${remove}

    seqkit stats -T -a -j ${task.cpus} ${sample}.clean.fastq.gz \\
        | awk -v s=${sample} -v h=${host} 'BEGIN{OFS="\\t"} NR==1{print "sample","host",\$0; next}{print s,h,\$0}' \\
        > ${sample}.clean_stats.tsv
    """

    stub:
    """
    echo "" | gzip > ${sample}.clean.fastq.gz
    printf "sample\\thost\\tfile\\tnum_seqs\\tsum_len\\n${sample}\\t${host}\\tx\\t8\\t90000\\n" > ${sample}.clean_stats.tsv
    """
}

process VALIDATE_INPUT {
    publishDir "${params.outdir}/pipeline_info", mode: 'copy'
    conda 'conda-forge::python=3.11'
    container 'quay.io/biocontainers/python:3.11'

    input:
    path samplesheet
    path hosts
    val base_dir
    val sheet_dir
    path files_found   // a container does not see the user's folders, so the check for missing files uses this list

    output:
    path 'samplesheet.validated.csv', emit: csv
    path 'hosts.used.csv', emit: hosts

    script:
    def hosts_dir = file(params.hosts).toAbsolutePath().parent
    """
    validate_samplesheet.py \\
        --input ${samplesheet} \\
        --hosts ${hosts} \\
        --hosts-dir ${hosts_dir} \\
        --base-dir ${base_dir} \\
        --sheet-dir ${sheet_dir} \\
        --files-found ${files_found} \\
        --default-host ${params.default_host} \\
        --out samplesheet.validated.csv \\
        --hosts-out hosts.used.csv
    """
}

process READ_RETENTION {
    publishDir "${params.outdir}/preprocess", mode: 'copy'
    conda 'conda-forge::python=3.11 conda-forge::pandas=2.2'
    container 'ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0'

    input:
    path raw
    path qc_pass
    path host_removed

    output:
    path 'read_retention.tsv'

    script:
    """
    read_retention.py --raw ${raw} --qc-pass ${qc_pass} --host-removed ${host_removed} \\
        --out read_retention.tsv
    """
}

/* ------------------------------------------------------------------------------------
   STAGE 4: GHG MODULE
------------------------------------------------------------------------------------ */

process MAKE_GHG_DB {
    label 'medium'
    storeDir "${params.outdir}/reference"
    conda 'bioconda::diamond=2.1.10'
    container 'quay.io/biocontainers/diamond:2.1.10--h5ca1c30_3'

    input:
    path fasta

    output:
    path 'ghg_markers.dmnd'

    script:
    """
    diamond makedb --in ${fasta} -d ghg_markers -p ${task.cpus}
    """

    stub:
    """
    touch ghg_markers.dmnd
    """
}

process DIAMOND_READS {
    tag "${sample}"
    label 'high'
    publishDir "${params.outdir}/ghg/diamond_hits", mode: 'copy'
    conda 'bioconda::diamond=2.1.10'
    container 'quay.io/biocontainers/diamond:2.1.10--h5ca1c30_3'

    input:
    tuple val(sample), path(reads)
    path db

    output:
    tuple val(sample), path("${sample}.ghg_hits.tsv")

    script:
    // --long-reads = frameshift-aware alignment (-F 15) + range culling along each read
    // --max-hsps 0 = every alignment of a DB entry: with the default of 1, one of two similar copies on a read can be lost (validation/max_hsps)
    // one search per strand: a search of both aligns a DB entry only on the strand of its best seed hit, so one of two copies in
    // opposite orientation can be lost, and thread timing decides between equal strands (validation/strands)
    """
    for strand in plus minus; do
        diamond blastx \\
            -q ${reads} -d ${db} -o strand.tsv --strand \$strand \\
            --long-reads --max-hsps 0 \\
            --evalue ${params.ghg_evalue} \\
            --id ${params.ghg_min_id} \\
            --subject-cover ${params.ghg_min_scov} \\
            -b ${params.ghg_diamond_block} -c ${params.ghg_diamond_chunks} \\
            --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore slen \\
            --threads ${task.cpus}
        cat strand.tsv >> ${sample}.ghg_hits.tsv
    done
    rm strand.tsv
    """

    stub:
    """
    touch ${sample}.ghg_hits.tsv
    """
}

// R38: which reads are fold-backs (a stretch followed by its own reverse complement), from the
// read sequence; only reads with DIAMOND hits on both strands are checked
process FOLDBACK_READS {
    tag "${sample}"
    publishDir "${params.outdir}/ghg/foldback", mode: 'copy'
    conda 'conda-forge::python=3.11 conda-forge::pandas=2.2 bioconda::mappy=2.28 bioconda::seqkit=2.8.2'
    container 'ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0'

    input:
    tuple val(sample), path(reads), path(hits)

    output:
    path "${sample}.foldback.tsv", emit: reads
    path "${sample}.returned_share.tsv", emit: share

    script:
    """
    ghg_foldback.py --hits ${hits} --reads ${reads} --sample ${sample} \\
        --out ${sample}.foldback.tsv --threads ${task.cpus} \\
        --share-out ${sample}.returned_share.tsv --share-reads ${params.ghg_foldback_sample}
    """

    stub:
    """
    printf 'sample\\tread_id\\tread_len\\tfoldback\\tpal_start\\tpal_end\\n' > ${sample}.foldback.tsv
    printf 'sample\\treads_tested\\tbases_tested\\tfoldback_reads\\treturned_bases\\treturned_share\\n${sample}\\t0\\t0\\t0\\t0\\t0.0\\n' > ${sample}.returned_share.tsv
    """
}

process GHG_READ_TABLE {
    publishDir "${params.outdir}/ghg", mode: 'copy'
    conda 'conda-forge::python=3.11 conda-forge::pandas=2.2'
    container 'ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0'

    input:
    path hits
    path foldback
    path returned_share
    path id2gene
    path read_stats
    path gene_lengths
    path aliases
    path relabel

    output:
    path 'ghg_reads_*'

    script:
    """
    ghg_read_counts.py \\
        --hits ${hits} \\
        --id2gene ${id2gene} \\
        --read-stats ${read_stats} \\
        --max-overlap ${params.ghg_max_overlap} \\
        --gene-lengths ${gene_lengths} \\
        --min-gene-frac ${params.ghg_min_gene_frac} \\
        --aliases ${aliases} \\
        --relabel ${relabel} \\
        --foldback ${foldback} \\
        --returned-share ${returned_share} \\
        --per-read-out ghg_reads_calls.tsv.gz \\
        --out-prefix ghg_reads
    """
}

// R47: which kind of organism each counted mcrA and nosZ copy comes from (methanogen, ANME, alkane oxidiser; nosZ clade).
// The copies stay those of GHG_READ_TABLE; the search against the guild references only names them
process GUILD_SEGMENTS {
    tag "${sample}"
    conda 'conda-forge::python=3.11'
    container 'quay.io/biocontainers/python:3.11'

    input:
    tuple val(sample), path(reads)
    path calls

    output:
    path "${sample}.guild_segments.fna"

    script:
    """
    ghg_read_guilds.py segments --calls ${calls} --reads ${reads} --sample ${sample} --out ${sample}.guild_segments.fna
    """

    stub:
    """
    touch ${sample}.guild_segments.fna
    """
}

process DIAMOND_GUILDS {
    label 'medium'
    conda 'bioconda::diamond=2.1.10'
    container 'quay.io/biocontainers/diamond:2.1.10--h5ca1c30_3'

    input:
    path segments
    path guild_fasta

    output:
    path 'guild_hits.tsv'

    script:
    // the settings the margin was fixed with (validation/guilds/README.md); no copy in any sample = no query to search
    """
    cat ${segments} > all_segments.fna
    if [ -s all_segments.fna ]; then
        diamond makedb --in ${guild_fasta} --db guild_refs -p ${task.cpus}
        diamond blastx \\
            -q all_segments.fna -d guild_refs -o guild_hits.tsv \\
            -F 15 --very-sensitive -k0 --max-hsps 1 --evalue 1e-5 \\
            -b ${params.ghg_diamond_block} -c ${params.ghg_diamond_chunks} \\
            --outfmt 6 qseqid sseqid pident length bitscore \\
            --threads ${task.cpus}
    else
        touch guild_hits.tsv
    fi
    """

    stub:
    """
    touch guild_hits.tsv
    """
}

process GHG_READ_GUILDS {
    publishDir "${params.outdir}/ghg", mode: 'copy'
    conda 'conda-forge::python=3.11'
    container 'quay.io/biocontainers/python:3.11'

    input:
    path calls
    path hits
    path guild_refs
    val samples

    output:
    path 'ghg_reads_guilds.tsv'
    path 'ghg_reads_guild_calls.tsv.gz'

    script:
    """
    ghg_read_guilds.py call --calls ${calls} --hits ${hits} --refs ${guild_refs} \\
        --named ${params.ghg_guilds} --margin ${params.ghg_guild_margin} --samples ${samples.join(' ')} --out-prefix ghg_reads_guild
    """
}

process ENV_LINK {
    publishDir "${params.outdir}/ghg", mode: 'copy'
    conda 'conda-forge::python=3.11 conda-forge::pandas=2.2 conda-forge::numpy=2.4.6 conda-forge::pyyaml=6.0.5'
    container 'ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0'

    input:
    path per_gb
    path metadata
    path hypotheses
    path criteria

    output:
    path 'env_associations.tsv'

    script:
    """
    ghg_env_link.py \\
        --genes ${per_gb} \\
        --metadata ${metadata} \\
        --hypotheses ${hypotheses} \\
        --criteria ${criteria} \\
        --out env_associations.tsv
    """

    stub:
    """
    touch env_associations.tsv
    """
}

process DEREPLICATE_MAGS {
    label 'high'
    publishDir "${params.outdir}/ghg/mags", mode: 'copy'
    conda 'bioconda::galah=0.4.2 bioconda::skani=0.4.0 conda-forge::python=3.11 conda-forge::pandas=2.2'
    container 'ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0'

    input:
    path bins, stageAs: 'bins/*'
    path checkm2

    output:
    path 'reps/*', emit: reps
    path 'galah_clusters.tsv', emit: clusters
    path 'genome_info.csv', emit: info

    script:
    """
    select_mags.py \\
        --bins bins/* \\
        --checkm2 ${checkm2} \\
        --min-comp ${params.min_completeness} \\
        --max-cont ${params.max_contamination} \\
        --out-list pass_bins.txt \\
        --out-info genome_info.csv

    galah cluster \\
        --genome-fasta-list pass_bins.txt \\
        --genome-info genome_info.csv \\
        --min-completeness ${params.min_completeness} \\
        --max-contamination ${params.max_contamination} \\
        --ani ${params.derep_ani} \\
        --precluster-method skani \\
        --cluster-method skani \\
        --output-cluster-definition galah_clusters.tsv \\
        --output-representative-fasta-directory reps \\
        --threads ${task.cpus}
    """

    stub:
    """
    mkdir reps; cp bins/* reps/; touch galah_clusters.tsv genome_info.csv
    """
}

process PRODIGAL {
    tag "${id}"
    conda 'bioconda::prodigal=2.6.3'
    container 'ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0'

    input:
    tuple val(id), path(mag)

    output:
    tuple val(id), path("${id}.faa")

    script:
    """
    gzip -cdf ${mag} > genome.fna
    prodigal -i genome.fna -a ${id}.faa -p single -q -o /dev/null
    """

    stub:
    """
    touch ${id}.faa
    """
}

process PREP_KOFAM_SUBSET {
    conda 'conda-forge::gawk=5.3.1'
    container 'quay.io/biocontainers/gawk:5.3.1'

    input:
    path ghg_kos
    path ko_list
    path profiles, stageAs: 'kofam_profiles'

    output:
    path 'ghg_profiles'

    script:
    """
    kofam_subset.sh ${ghg_kos} ${ko_list} ${profiles} ghg_profiles
    """

    stub:
    """
    mkdir ghg_profiles; touch ghg_profiles/ghg.hal
    """
}

process KOFAMSCAN {
    tag "${id}"
    label 'medium'
    conda 'bioconda::kofamscan=1.3.0'
    container 'quay.io/biocontainers/kofamscan:1.3.0--hdfd78af_2'

    input:
    tuple val(id), path(faa)
    path profiles
    path ko_list

    output:
    path "${id}.kofam.tsv"

    script:
    // Prodigal can call no protein in a bin; hmmsearch (inside exec_annotation) fails on an empty file
    """
    if [ -s ${faa} ]; then
        exec_annotation \\
            -p ${profiles}/ghg.hal \\
            -k ${ko_list} \\
            --cpu ${task.cpus} \\
            -f mapper \\
            --tmp-dir tmp \\
            -o ${id}.kofam.tsv \\
            ${faa}
    else
        touch ${id}.kofam.tsv
    fi
    """

    stub:
    """
    touch ${id}.kofam.tsv
    """
}

process COVERM {
    label 'high'
    publishDir "${params.outdir}/ghg/mags", mode: 'copy'
    conda 'bioconda::coverm=0.7.0'
    container 'ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0'

    input:
    path mags, stageAs: 'mags_in/*'
    path reads

    output:
    path 'mag_relative_abundance.tsv'

    script:
    """
    mkdir mags
    for f in mags_in/*; do
        b=\$(basename "\$f"); b=\${b%.gz}
        gzip -cdf "\$f" > "mags/\${b%.*}.fna"
    done

    coverm genome \\
        -p minimap2-ont \\
        --single ${reads} \\
        --genome-fasta-directory mags -x fna \\
        -m relative_abundance \\
        -t ${task.cpus} \\
        > mag_relative_abundance.tsv
    """

    stub:
    """
    touch mag_relative_abundance.tsv
    """
}

process MAG_GHG_TABLE {
    publishDir "${params.outdir}/ghg", mode: 'copy'
    conda 'conda-forge::python=3.11 conda-forge::pandas=2.2'
    container 'ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0'

    input:
    path kofam
    path ghg_kos
    path coverm
    path gtdb, stageAs: 'gtdb/*'
    path roles

    output:
    path 'mag_*.tsv'

    script:
    def gtdbs = (gtdb instanceof List ? gtdb : [gtdb]).findAll { g -> isGiven(g) }
    def gtdb_arg = gtdbs ? "--gtdbtk ${gtdbs.join(' ')}" : ''
    """
    mag_ghg_table.py \\
        --kofam ${kofam} \\
        --kos ${ghg_kos} \\
        --coverm ${coverm} \\
        --roles ${roles} \\
        ${gtdb_arg} \\
        --out-prefix mag
    """

    stub:
    """
    touch mag_ghg_genes.tsv mag_abundance.tsv mag_ghg_sample_potential.tsv mag_mapping_summary.tsv
    """
}

process GHG_REPORT {
    publishDir "${params.outdir}/ghg", mode: 'copy'
    conda 'conda-forge::python=3.11 conda-forge::pandas=2.2'
    container 'ghcr.io/zhyip/ont-ghg-meta-tools:1.0.0'

    input:
    path read_stats
    path read_tables, stageAs: 'read_tables/*'
    path foldback, stageAs: 'foldback/*'
    path mag_tables, stageAs: 'mag_tables/*'
    path env_assoc, stageAs: 'env/*'

    output:
    path 'report.html'

    script:
    def fb_list = (foldback instanceof List ? foldback : [foldback]).findAll { f -> isGiven(f) }
    def mag_list = (mag_tables instanceof List ? mag_tables : [mag_tables]).findAll { f -> isGiven(f) }
    def env_list = (env_assoc instanceof List ? env_assoc : [env_assoc]).findAll { f -> isGiven(f) }
    def fb_arg = fb_list ? "--foldback ${fb_list.join(' ')}" : ''
    def mag_arg = mag_list ? '--mag-dir mag_tables' : ''
    def env_arg = env_list ? "--env-assoc ${env_list[0]}" : ''
    """
    ghg_report.py \\
        --read-retention ${read_stats} \\
        --read-dir read_tables \\
        ${fb_arg} \\
        ${mag_arg} \\
        ${env_arg} \\
        --version ${workflow.manifest.version} \\
        --out report.html
    """

    stub:
    """
    printf '<!DOCTYPE html><html><head><title>ont-ghg-meta</title></head><body><h1>ont-ghg-meta</h1><h2>Read retention</h2><h2>Read-level GHG genes</h2></body></html>\\n' > report.html
    """
}

/* ------------------------------------------------------------------------------------
   MAIN
------------------------------------------------------------------------------------ */

workflow {

    if (params.help) {
        log.info """
        ont-ghg-meta: ONT metagenomics for CH4/N2O cycling in environmental samples

        Usage:
          nextflow run main.nf --stage validate   --input samplesheet.csv [--hosts config/hosts.csv] [--default_host none]
          nextflow run main.nf --stage preprocess --input samplesheet.csv --outdir results
          nextflow run main.nf --stage all        --input samplesheet.csv --outdir results \\
                                                  --ghg_fasta NCyc_MCyc.faa --ghg_id2gene id2gene.map [MAG options]
          nextflow run main.nf --stage ghg        --input results/samplesheets/mag_samplesheet.csv \\
                                                  --read_stats results/preprocess/read_retention.tsv \\
                                                  --ghg_fasta NCyc_MCyc.faa --ghg_id2gene id2gene.map [MAG options]

        Stages:
          validate     check samplesheet + hosts only, write pipeline_info/samplesheet.validated.csv
          preprocess   chopper QC, per-sample host removal, read_retention.tsv, samplesheets
          ghg          read-level CH4/N2O genes (DIAMOND); MAG-level genes and roles if --bins is set;
                       gene abundance vs environment metadata if --env_metadata is set
          all          preprocess, then ghg on its clean reads

        Main parameters (defaults in nextflow.config):
          --hosts ${params.hosts}
          --default_host ${params.default_host}   --min_q ${params.min_q}   --min_len ${params.min_len}
          --ghg_evalue ${params.ghg_evalue}   --ghg_min_id ${params.ghg_min_id}   --ghg_min_scov ${params.ghg_min_scov}
          --ghg_diamond_block ${params.ghg_diamond_block}   --ghg_diamond_chunks ${params.ghg_diamond_chunks}   (DIAMOND memory)
          --ghg_gene_lengths ${params.ghg_gene_lengths}   --ghg_min_gene_frac ${params.ghg_min_gene_frac}   --ghg_aliases ${params.ghg_aliases}
          --ghg_relabel ${params.ghg_relabel}   --ghg_guild_margin ${params.ghg_guild_margin}
          --bins --checkm2_report --gtdbtk_summary (comma-separated: bac120,ar53) --kofam_profiles --kofam_ko_list
          --env_metadata --env_hypotheses ${params.env_hypotheses}
          --min_completeness ${params.min_completeness}   --max_contamination ${params.max_contamination}   --derep_ani ${params.derep_ani}
        Docs: docs/usage.md
        """.stripIndent()
    }

    else if (!params.input) { error "Please provide --input (see --help)" }

    else if (!(params.stage in ['validate', 'preprocess', 'ghg', 'all'])) {
        error "Unknown --stage '${params.stage}'. Use 'validate', 'preprocess', 'ghg' or 'all' (see --help)."
    }

    // what was run, for the methods section and for bug reports
    if (!params.help && params.input) {
        // read here: inside the hook, projectDir, params and workflow are empty
        def run = workflow
        def tools = file("${projectDir}/main.nf").text.findAll(/::[a-z0-9-]+=[0-9.]+/).unique().sort()
        def stage = params.stage
        def info_file = file("${params.outdir}/pipeline_info/run_info_${stage}.txt")
        workflow.onComplete {
            def info = ["pipeline: ${run.manifest.name} ${run.manifest.version}",
                        "commit: ${run.commitId ?: 'local copy, see git rev-parse HEAD'}",
                        "nextflow: ${run.nextflow.version}",
                        "profile: ${run.profile}",
                        "stage: ${stage}",
                        "success: ${run.success}",
                        "duration: ${run.duration}",
                        "command: ${run.commandLine}",
                        "tools (versions pinned in main.nf; references: docs/usage.md): ${tools.collect { v -> v.substring(2) }.join(', ')}"]
            info_file.parent.mkdirs()
            info_file.text = info.join('\n') + '\n'
        }
    }

    // stop before any work if the ghg stage lacks a file
    if (!params.help && params.stage in ['ghg', 'all']) {
        (params.stage == 'ghg' ? ['ghg_id2gene', 'read_stats'] : ['ghg_id2gene']).each { p ->
            if (!params[p]) { error "Missing --${p}" }
        }
        if (!params.ghg_dmnd && !params.ghg_fasta) {
            error "Provide --ghg_fasta (combined NCycDB + MCycDB protein FASTA) or a prebuilt --ghg_dmnd"
        }
        if (params.bins) {
            ['checkm2_report', 'kofam_profiles', 'kofam_ko_list'].each { p ->
                if (!params[p]) { error "Missing --${p} (required when --bins is set)" }
            }
        }
    }

    def ch_clean = null      // [sample, clean reads] and the read counts, for the ghg stage
    def ch_read_stats = null

    if (!params.help && params.stage in ['validate', 'preprocess', 'all']) {

        def sheet = file(params.input, checkIfExists: true)
        def hosts = file(params.hosts, checkIfExists: true)
        def sheet_dir = sheet.toAbsolutePath().parent
        def found = filesFound(sheet, workflow.launchDir) + filesFound(sheet, sheet_dir) + filesFound(hosts, hosts.toAbsolutePath().parent)
        VALIDATE_INPUT(sheet, hosts, workflow.launchDir.toString(), sheet_dir.toString(),
            channel.of(found.join('\n')).collectFile(name: 'files_found.txt', newLine: true))
        VALIDATE_INPUT.out.csv
            .splitCsv(header: true)
            .count()
            .view { n -> "Samplesheet valid: ${n} samples (pipeline_info/samplesheet.validated.csv)" }

        if (params.stage != 'validate') {

            ch_reads = VALIDATE_INPUT.out.csv
                .splitCsv(header: true)
                .map { r -> tuple(r.sample, r.group, r.host, file(r.fastq)) }

            ch_hosts = VALIDATE_INPUT.out.hosts
                .splitCsv(header: true)
                .map { r -> tuple(r.host, file(r.fasta)) }
                .branch { _h, f ->
                    prebuilt: f.name.endsWith('.mmi')
                    fasta: true
                }
            BUILD_HOST_INDEX(ch_hosts.fasta)
            ch_index = ch_hosts.prebuilt
                .mix(BUILD_HOST_INDEX.out)
                .mix(channel.of(tuple('none', file("${projectDir}/assets/NO_FILE"))))

            QC_FILTER(ch_reads)

            ch_to_clean = QC_FILTER.out.reads
                .map { sample, group, host, reads -> tuple(host, sample, group, reads) }
                .combine(ch_index, by: 0)
                .map { host, sample, group, reads, index -> tuple(sample, group, host, reads, index) }
            HOST_REMOVAL(ch_to_clean)

            READ_RETENTION(
                QC_FILTER.out.stats.collectFile(name: 'stats_raw.tsv', keepHeader: true, skip: 1),
                QC_FILTER.out.filt_stats.collectFile(name: 'stats_qc_pass.tsv', keepHeader: true, skip: 1),
                HOST_REMOVAL.out.stats.collectFile(name: 'stats_host_removed.tsv', keepHeader: true, skip: 1)
            )

            def clean_dir = file("${params.outdir}/preprocess/clean_reads").toAbsolutePath()

            // nf-core/mag long-read-only samplesheet
            HOST_REMOVAL.out.reads
                .map { sample, group, _reads ->
                    "${sample},${group},${clean_dir}/${sample}.clean.fastq.gz,${params.ont_platform}\n" }
                .collectFile(name: 'mag_samplesheet.csv',
                             seed: 'sample,group,long_reads,long_reads_platform\n',
                             storeDir: "${params.outdir}/samplesheets")

            // nf-core/taxprofiler samplesheet
            def instrument = params.ont_platform == 'PACBIO_HIFI' ? 'PACBIO_SMRT' : 'OXFORD_NANOPORE'
            HOST_REMOVAL.out.reads
                .map { sample, _group, _reads ->
                    "${sample},run1,${instrument},${clean_dir}/${sample}.clean.fastq.gz,,\n" }
                .collectFile(name: 'taxprofiler_samplesheet.csv',
                             seed: 'sample,run_accession,instrument_platform,fastq_1,fastq_2,fasta\n',
                             storeDir: "${params.outdir}/samplesheets")

            ch_clean = HOST_REMOVAL.out.reads.map { sample, _group, reads -> tuple(sample, reads) }
            ch_read_stats = READ_RETENTION.out.first()
        }
    }

    if (!params.help && params.stage in ['ghg', 'all']) {

        if (params.stage == 'ghg') {
            // input = mag_samplesheet.csv written by the preprocess stage
            ch_clean = channel.fromPath(params.input, checkIfExists: true)
                .splitCsv(header: true, strip: true)
                .map { row -> tuple(row.sample, file(row.long_reads, checkIfExists: true)) }
            ch_read_stats = channel.value(file(params.read_stats, checkIfExists: true))
        }

        // ---- read-based CH4 / N2O marker genes ----
        if (params.ghg_dmnd) {
            ch_db = channel.value(file(params.ghg_dmnd, checkIfExists: true))
        } else {
            ch_db = MAKE_GHG_DB(file(params.ghg_fasta, checkIfExists: true))
        }

        DIAMOND_READS(ch_clean, ch_db)
        FOLDBACK_READS(ch_clean.join(DIAMOND_READS.out))
        GHG_READ_TABLE(
            DIAMOND_READS.out.map { _sample, hits -> hits }.collect(),
            FOLDBACK_READS.out.reads.collect(),
            FOLDBACK_READS.out.share.collect(),
            file(params.ghg_id2gene, checkIfExists: true),
            ch_read_stats,
            file(params.ghg_gene_lengths, checkIfExists: true),
            file(params.ghg_aliases, checkIfExists: true),
            file(params.ghg_relabel, checkIfExists: true)
        )

        // ---- which guild each counted mcrA and nosZ copy belongs to ----
        ch_calls = GHG_READ_TABLE.out.flatten().filter { f -> f.name == 'ghg_reads_calls.tsv.gz' }.first()
        GUILD_SEGMENTS(ch_clean, ch_calls)
        DIAMOND_GUILDS(GUILD_SEGMENTS.out.collect(), file(params.ghg_guild_fasta, checkIfExists: true))
        GHG_READ_GUILDS(ch_calls, DIAMOND_GUILDS.out, file(params.ghg_guild_refs, checkIfExists: true),
            ch_clean.map { sample, _reads -> sample }.collect(sort: true))

        // ---- gene abundance vs environment metadata (pre-registered expectations) ----
        if (params.env_metadata) {
            ENV_LINK(
                GHG_READ_TABLE.out.flatten().filter { f -> f.name == 'ghg_reads_per_Gb.tsv' },
                file(params.env_metadata, checkIfExists: true),
                file(params.env_hypotheses, checkIfExists: true),
                file(params.env_criteria, checkIfExists: true)
            )
            ch_env = ENV_LINK.out
        } else {
            ch_env = channel.value(file("${projectDir}/assets/NO_FILE"))
        }

        // ---- MAG-based genes, taxonomy and abundance ----
        if (params.bins) {
            ch_bins = channel.fromPath(params.bins, checkIfExists: true).collect()
            DEREPLICATE_MAGS(ch_bins, file(params.checkm2_report, checkIfExists: true))

            ch_reps = DEREPLICATE_MAGS.out.reps
                .flatten()
                .map { f -> tuple(stripExt(f.name), f) }

            PRODIGAL(ch_reps)
            PREP_KOFAM_SUBSET(file(params.ghg_kos, checkIfExists: true), file(params.kofam_ko_list, checkIfExists: true), file(params.kofam_profiles, checkIfExists: true))
            KOFAMSCAN(PRODIGAL.out, PREP_KOFAM_SUBSET.out, file(params.kofam_ko_list, checkIfExists: true))

            COVERM(DEREPLICATE_MAGS.out.reps.collect(), ch_clean.map { _sample, reads -> reads }.collect())

            MAG_GHG_TABLE(
                KOFAMSCAN.out.collect(),
                file(params.ghg_kos),
                COVERM.out,
                params.gtdbtk_summary   // one file, or several comma-separated (GTDB-Tk bac120 + ar53)
                    ? params.gtdbtk_summary.toString().tokenize(',').collect { f -> file(f.trim(), checkIfExists: true) }
                    : file("${projectDir}/assets/NO_FILE"),
                file(params.lineage_roles, checkIfExists: true)
            )
            ch_mag = MAG_GHG_TABLE.out
        } else {
            ch_mag = channel.value(file("${projectDir}/assets/NO_FILE"))
        }

        GHG_REPORT(
            ch_read_stats,
            GHG_READ_TABLE.out,
            FOLDBACK_READS.out.reads.collect(),
            ch_mag,
            ch_env
        )
    }
}
