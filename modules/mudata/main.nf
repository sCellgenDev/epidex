process MUDATA {
    tag   "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(h5ads)
    // Barnyard species calls, added to obs; [] when the run has none.
    path  species, stageAs: 'species/*'

    output:
    tuple val(meta), path("${meta.stem}.h5mu"), emit: h5mu

    script:
    // One modality per epitope, concatenated across samples -- the same shape
    // the manual analysis produced, without the intermediate dataframe.
    //
    // Sorted by name: the matrices arrive in whatever order their tasks
    // finished, and concatenation keeps that order, so the same run could
    // otherwise write its cells in a different order each time.
    def inputs = (h5ads instanceof List ? h5ads : [h5ads]).collect { h5ad -> h5ad.name }.sort()
    def tables = species instanceof List ? species : [species]
    def calls  = species ? "--species ${tables.join(' ')} --genome '${meta.genome}'" : ''
    """
    epidex-mudata --h5ad ${inputs.join(' ')} --out ${meta.stem}.h5mu ${calls}
    """
}
