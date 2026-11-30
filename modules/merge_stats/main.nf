process MERGE_STATS {
    tag   "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), val(suffix), path(parts)

    output:
    tuple val(meta), path("${meta.stem}.${suffix}.yaml"), emit: stats

    script:
    // One file per library instead of one per chunk. The per-chunk files are
    // pure counters, so the total is their sum and nothing is lost; a reader
    // who wants the per-chunk detail can still get it from the work directory
    // with --keep_intermediates.
    """
    epidex-mergestats ${parts} --out ${meta.stem}.${suffix}.yaml
    """
}
