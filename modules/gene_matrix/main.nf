process GENE_MATRIX {
    tag   "${meta.name}"
    label 'process_medium'

    input:
    tuple val(meta), path(bams), path(indexes), path(cells)
    path  gtf

    output:
    tuple val(meta), path("${meta.name}.h5ad"),       emit: h5ad
    tuple val(meta), path("${meta.name}.genes.yaml"), emit: stats
    tuple val(meta), path("mtx/*"),                   emit: mtx, optional: true
    tuple val(meta), path("${meta.experiment}__*__RNA__all.h5ad"), emit: split_h5ad, optional: true

    script:
    // One matrix per genome, <experiment>__RNA__all: every sample's
    // transcriptome BAM stacked, each row keeping its sample. Counts are
    // already UMI-deduplicated: the tagger marks duplicates on
    // (gene, UMI, cell) and the shared QC predicate drops them.
    def mtx = Flags.on(params.make_mtx) ? "--mtx-dir mtx/${meta.name}" : ''
    // split_outputs: the same matrix once per sample.
    def split = meta.split_h5ad ? "--split-out '${meta.experiment}__{sample}__RNA__all.h5ad'" : ''
    """
    epidex-genes \\
        --bam-in ${bams} \\
        --gtf ${gtf} \\
        --out ${meta.name}.h5ad \\
        --min-mapping-quality ${params.mapq_threshold} \\
        --cells ${cells} \\
        ${mtx} ${split} \\
        --statistics ${meta.name}.genes.yaml
    """
}
