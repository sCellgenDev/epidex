process CELL_WHITELIST {
    tag   "${meta.stem} ${meta.assay}"
    label 'process_medium'

    input:
    tuple val(meta), path(counts)
    // Barnyard species calls (BARNYARD_CALL), or [] for a run without any.
    path  species, stageAs: 'species/*'

    output:
    tuple val(meta), path("${meta.stem}.${meta.assay}.cells.txt"), emit: cells
    tuple val(meta), path("${meta.stem}.${meta.assay}.cells.yaml"),      emit: stats

    script:
    // Computed once per genome and modality, then handed to every matrix
    // builder, so the looms, the h5ad files and the h5mu contain exactly the
    // same cells instead of each applying its own threshold.
    //
    // From the per-cell tables JOIN_EPITOPE_BAMS wrote, not from the BAMs:
    // summing a few hundred thousand rows takes seconds, reading the BAMs back
    // took five minutes on hg38. Only counts a matrix will hold are compared
    // with the threshold -- see epidex.cells.
    def tables = species instanceof List ? species : [species]
    def calls  = species ? "--species ${tables.join(' ')} --genome '${meta.genome}'" : ''
    def threshold = meta.assay == 'rna' ? params.min_umis_per_cell : params.min_gdna_counts_per_cell
    """
    epidex-cells \\
        --counts ${counts} \\
        --out ${meta.stem}.${meta.assay}.cells.txt \\
        --modality ${meta.assay} \\
        --min-count ${threshold} \\
        ${calls} \\
        --statistics ${meta.stem}.${meta.assay}.cells.yaml
    """
}
