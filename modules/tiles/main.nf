process TILES {
    tag   "${meta.name}"

    // No 'process_medium' label, for the same reason BAM_COVERAGE carries
    // none: a withLabel selector outranks a process-body directive and would
    // override the derived memory. Memory follows the fragments counted, so it
    // is derived from the split BAMs (lib/Sizing.groovy, tilesMemory).
    cpus   1   // single-threaded Python
    memory { Sizing.tilesMemory(bams) * task.attempt }

    input:
    tuple val(meta), path(bams), path(indexes), path(chrom_sizes), path(cells), path(blacklist), path(mappability)

    output:
    tuple val(meta), path("${meta.name}.h5ad"),       emit: h5ad
    tuple val(meta), path("${meta.name}.tiles.yaml"), emit: stats
    // split_outputs: the same matrix once per sample. The stacked one is still
    // written, because the loom and the MuData are assembled from it.
    tuple val(meta), path("${meta.experiment}__*__${meta.epitope}__${meta.ligation}.h5ad"), emit: split_h5ad, optional: true

    script:
    // One matrix per genome, epitope and ligation mode, named
    // <experiment>__<epitope>__<mode>: every sample's split BAM of that
    // epitope and mode, counted at each fragment's cut site and stacked, each
    // row keeping its sample in obs['sample'].
    def blacklist_arg = blacklist.name != 'NO_BLACKLIST' ? "--blacklist ${blacklist}" : ''
    def mappability_arg = mappability.name != 'NO_MAPPABILITY' ? "--mappability ${mappability}" : ''
    def split = meta.split_h5ad ? "--split-out '${meta.experiment}__{sample}__${meta.epitope}__${meta.ligation}.h5ad'" : ''
    """
    epidex-tiles \\
        --bam-in ${bams} \\
        --chrom-sizes ${chrom_sizes} \\
        --out ${meta.name}.h5ad \\
        --bin-size ${params.bin_size} \\
        --min-mapping-quality ${params.mapq_threshold} \\
        --cells ${cells} \\
        ${blacklist_arg} ${mappability_arg} \\
        --epitope '${meta.epitope}' \\
        --ligation '${meta.ligation}' \\
        ${split} \\
        --statistics ${meta.name}.tiles.yaml
    """
}
