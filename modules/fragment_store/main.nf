process FRAGMENT_STORE {
    tag   "${meta.id}"
    label 'process_high'

    input:
    tuple val(meta), path(bam), path(index), path(chrom_sizes)

    output:
    tuple val(meta), path("${meta.library}.fragments.parquet"), path("${meta.library}.cells.parquet"), emit: store
    tuple val(meta), path("${meta.stem}.fragment_store.yaml"),                                       emit: stats

    script:
    // Every fragment of the library once, with the epitope of both ends, from
    // the tagged BAM rather than the split ones: it holds each fragment once,
    // so there are no per-epitope copies to merge back. The filters are the
    // split's, the chromosome set included, so the rows are exactly what the
    // fragment files count.
    def trans   = Flags.on(params.count_trans_pairs) ? '' : '--exclude-trans-pairs'
    def one_dpm = Flags.on(params.allow_one_dpm) ? '--allow-one-dpm' : ''
    """
    epidex-fragment-store \\
        --bam-in ${bam} \\
        --chrom-sizes ${chrom_sizes} \\
        --out-prefix ${meta.library} \\
        --experiment ${meta.experiment} \\
        --genome ${meta.genome} \\
        --pipeline-version ${workflow.manifest.version} \\
        --min-mapping-quality ${params.mapq_threshold} \\
        ${trans} ${one_dpm} \\
        --threads ${task.cpus} \\
        --statistics ${meta.stem}.fragment_store.yaml
    """
}
