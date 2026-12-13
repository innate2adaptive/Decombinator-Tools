#!/usr/bin/env nextflow
/*
 * Decombinator batch workflow for the UCL CS HPC cluster.
 *
 * Replaces the jobs/cshpc scripts:
 *   submit.sh / dcr_job_*.qsub.sh  -> MERGE_PAIRS + DECOMBINATOR (per sample, per chain)
 *   resubmit.sh                    -> errorStrategy 'retry' + `-resume`
 *   summarise.sh                   -> LOG_SUMMARY
 *   qc.sh                          -> QC
 *   repack.sh                      -> publishDir into raw/<pool_id> and processed/<pool_id>
 *
 * Usage:
 *   nextflow run jobs/nextflow/main.nf -profile cshpc \
 *       --reads 'raw/**/*_{1,2}.fq.gz' --samples POOL.csv --pool_id POOL -resume
 */

nextflow.enable.dsl = 2

// ---------------------------------------------------------------------------
// Processes
// ---------------------------------------------------------------------------

process PUBLISH_RAW {
    tag "${meta.id}"
    executor 'local'
    publishDir "${params.outdir}/raw/${params.pool_id}/DualIndexDemultiplexed", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    path "*", includeInputs: true

    script:
    """
    true
    """
}

process MERGE_PAIRS {
    tag "${meta.id}"
    publishDir "${params.outdir}/processed/${params.pool_id}/logs", mode: 'copy', pattern: '*.log'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_merge.fq.gz"), emit: reads
    path "${meta.id}_merge.log", emit: log

    script:
    """
    vsearch --version
    vsearch --fastq_mergepairs ${reads[0]} \\
        --reverse ${reads[1]} \\
        --fastqout ${meta.id}_merge.fq \\
        --fastq_allowmergestagger \\
        --log ${meta.id}_merge.log
    gzip ${meta.id}_merge.fq
    """

    stub:
    """
    touch ${meta.id}_merge.fq.gz ${meta.id}_merge.log
    """
}

process DECOMBINATOR {
    tag "${meta.id}:${chain}"
    publishDir "${params.outdir}/processed/${params.pool_id}/decombined", mode: 'copy', pattern: '*.n12*'
    publishDir "${params.outdir}/processed/${params.pool_id}/collapsed",  mode: 'copy', pattern: '*.freq*'
    publishDir "${params.outdir}/processed/${params.pool_id}/translated", mode: 'copy', pattern: '*.tsv*'
    publishDir "${params.outdir}/processed/${params.pool_id}/logs",       mode: 'copy', pattern: 'Logs/*', saveAs: { fn -> fn.tokenize('/').last() }

    input:
    tuple val(meta), path(fq), val(chain)

    output:
    path "*.n12*",  emit: n12
    path "*.freq*", emit: freq
    path "*.tsv*",  emit: tsv
    path "Logs/*.csv", emit: logs

    script:
    def st = meta.sample_type ? "-st ${meta.sample_type}" : ''
    def sp = meta.species ? "-sp ${meta.species}" : ''
    """
    hostname
    echo "Decombinator version \$(decombinator --version)"
    decombinator pipeline -in ${fq} -br ${meta.br} -bl ${meta.bl} -c ${chain} \\
        -ol ${meta.ol} -tfdir ${params.tags} ${st} ${sp}
    """

    stub:
    def chain_name = chain == 'a' ? 'alpha' : 'beta'
    """
    mkdir -p Logs
    touch dcr_${meta.id}_1_${chain_name}.n12.gz dcr_${meta.id}_1_${chain_name}.freq.gz dcr_${meta.id}_1_${chain_name}.tsv.gz
    for s in Decombinator Collapsing CDR3_Translation; do
        touch Logs/stub_dcr_${meta.id}_1_${chain_name}_\${s}_Summary.csv
    done
    """
}

process LOG_SUMMARY {
    publishDir "${params.outdir}/processed/${params.pool_id}", mode: 'copy', pattern: 'Summary_*.csv'
    publishDir  "${params.outdir}/raw/${params.pool_id}",  mode: 'copy', pattern: 'samples.csv', saveAs: { "${params.pool_id}.csv" }

    input:
    path logs, stageAs: 'logs/*'
    path samples, stageAs: 'samples.csv'

    output:
    path "Summary_${params.pool_id}.csv"
    path "samples.csv", includeInputs: true

    script:
    """
    # sample order for the summary sheet: first column of the settings file, no header
    tail -n +2 samples.csv | cut -d, -f1 > order.csv
    python3 ${params.tools_dir}/analysis/LogSummary.py -l logs/ \\
        -o Summary_${params.pool_id}.csv -s order.csv
    """

    stub:
    """
    touch Summary_${params.pool_id}.csv
    """
}

process QC {
    publishDir "${params.outdir}/processed/${params.pool_id}", mode: 'copy'

    input:
    path tsvs, stageAs: 'tsv/*'

    output:
    path "qc_plots"

    script:
    """
    python3 ${params.tools_dir}/analysis/qc.py 'tsv/*.tsv.gz' -o qc_plots
    """

    stub:
    """
    mkdir -p qc_plots && touch qc_plots/stub.png
    """
}

// ---------------------------------------------------------------------------
// Settings parsing and validation
// ---------------------------------------------------------------------------

def buildMeta(Map row) {
    def id = row.sample?.trim()
    def protocol = row.protocol?.trim()?.toLowerCase()
    def proto = params.protocols[protocol]
    if (!proto) {
        error "Sample '${id}': unknown protocol '${row.protocol}'. Expected one of: ${params.protocols.keySet().join(', ')}"
    }
    def chains = (row.chains?.trim() ?: proto.chains).toLowerCase().toList().unique()
    def bad_chains = chains - ['a', 'b']
    if (bad_chains) {
        error "Sample '${id}': unknown chain(s) ${bad_chains}. Use 'a', 'b' or 'ab'."
    }
    def sample_type = row.sample_type?.trim() ?: null
    if (sample_type && !(sample_type in ['Blood', 'Tissue'])) {
        error "Sample '${id}': unknown sample_type '${sample_type}'. Use Blood, Tissue or leave blank."
    }
    return [
        id         : id,
        protocol   : protocol,
        chains     : chains,
        sample_type: sample_type,
        species    : row.species?.trim() ?: null,
        merge      : proto.merge,
        br         : proto.br,
        bl         : proto.bl,
        ol         : proto.ol,
    ]
}

// ---------------------------------------------------------------------------
// Workflow
// ---------------------------------------------------------------------------

workflow {
    if (!params.reads || !params.samples || !params.pool_id) {
        error "Please supply --reads, --samples and --pool_id. See the Decombinator-Tools README."
    }

    samples_file = file(params.samples, checkIfExists: true)

    settings_ch = Channel
        .fromPath(samples_file)
        .splitCsv(header: true)
        .filter { row -> row.sample?.trim() }
        .map { row -> def m = buildMeta(row); [m.id, m] }

    reads_ch = Channel.fromFilePairs(params.reads, checkIfExists: true)

    // join reads to settings and fail listing every mismatch at once
    samples_ch = reads_ch
        .join(settings_ch, remainder: true)
        .toList()
        .flatMap { items ->
            def no_settings = items.findAll { it[2] == null }.collect { it[0] }
            def no_reads    = items.findAll { it[1] == null }.collect { it[0] }
            def msgs = []
            if (no_settings) msgs << "Reads found but no row in ${params.samples}: ${no_settings.join(', ')}"
            if (no_reads)    msgs << "Row in ${params.samples} but no reads matching ${params.reads}: ${no_reads.join(', ')}"
            if (msgs) error msgs.join('\n')
            if (!items) error "No samples found."
            items.collect { id, reads, meta -> [meta, reads] }
        }

    PUBLISH_RAW(samples_ch)

    branched = samples_ch.branch { meta, reads ->
        merge: meta.merge
        direct: true
    }

    MERGE_PAIRS(branched.merge)

    // decombinator only ever reads R1 (or the merged reads for FUME)
    dcr_input = MERGE_PAIRS.out.reads
        .mix(branched.direct.map { meta, reads -> [meta, reads[0]] })
        .flatMap { meta, fq -> meta.chains.collect { chain -> [meta, fq, chain] } }

    DECOMBINATOR(dcr_input)

    LOG_SUMMARY(DECOMBINATOR.out.logs.flatten().collect(), samples_file)
    QC(DECOMBINATOR.out.tsv.flatten().collect())
}

workflow.onComplete {
    log.info(workflow.success
        ? "Done. Outputs in ${params.outdir}/raw/${params.pool_id} and ${params.outdir}/processed/${params.pool_id}"
        : "Failed. Fix the error above and rerun with -resume.")
}
