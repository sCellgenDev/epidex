process BARNYARD_CALL {
    tag   "${meta.stem}"
    label 'process_low'

    input:
    tuple val(meta), path(counts, stageAs: 'counts/*')

    output:
    tuple val(meta), path("${meta.stem}.species.tsv.gz"),          emit: cells
    tuple val(meta), path("${meta.stem}.species_epitopes.tsv.gz"), emit: epitopes
    tuple val(meta), path("${meta.stem}.barnyard.yaml"),           emit: stats

    script:
    // One call per barcode of the library's barnyard wells, from every chunk's
    // confidently aligned fragments: the genome holding at least
    // barnyard_min_fraction of them, otherwise mixed (or uncertain, below
    // barnyard_min_fragments). The whitelists and the h5mu read the result.
    """
    epidex-barnyard \\
        --counts counts/* \\
        --members '${meta.hybrid}' \\
        --library '${meta.library}' \\
        --min-fraction ${params.barnyard_min_fraction} \\
        --min-fragments ${params.barnyard_min_fragments} \\
        --cells ${meta.stem}.species.tsv.gz \\
        --epitopes ${meta.stem}.species_epitopes.tsv.gz \\
        --statistics ${meta.stem}.barnyard.yaml
    """
}
