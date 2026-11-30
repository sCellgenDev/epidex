process FRAGMENTS {
    tag   "${meta.name}"
    label 'process_medium'

    input:
    tuple val(meta), path(bams), path(indexes)

    output:
    tuple val(meta), path("*.fragments.tsv.gz"), path("*.fragments.tsv.gz.tbi"), emit: fragments
    tuple val(meta), path("*.fragments.yaml"),                                   emit: stats

    script:
    // The cell barcode comes from SP and CB, joined the same way every matrix
    // and whitelist joins them (epidex.core.cell_identity), so the
    // fragment files share their cell axis with the h5ad and the loom.
    //
    // The input is already coordinate sorted and mates are paired, so no
    // name-sorted pass over the BAM is needed.
    //
    // One file per split BAM with split_outputs, named after it; otherwise
    // one per genome, epitope and ligation mode, <experiment>__<epitope>__<mode>,
    // every sample's BAM of that epitope combined -- the barcode carries the
    // sample, so combining loses nothing.
    def name = meta.name
    """
    epidex-fragments \\
        --bam-in ${bams} \\
        --out ${name}.fragments.tsv.gz \\
        --min-mapping-quality ${params.mapq_threshold} \\
        --threads ${task.cpus} \\
        --sort-memory ${Math.max(1, (task.memory.toGiga() / 2) as int)}G \\
        --statistics ${name}.fragments.yaml
    """
}
