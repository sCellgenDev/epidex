process COLLECT_STATS {
    tag   "${meta.stem} ${suffix}"
    label 'process_single'

    input:
    tuple val(meta), val(suffix), val(counters), path(parts)

    output:
    tuple val(meta), path("${meta.stem}.${suffix}.csv"), emit: csv

    script:
    // One table per library instead of one file per output. The per-output
    // files are a handful of counters each and carry no reference field -- the
    // genome is in the process metadata, not in the filename -- so a run with
    // several samples and epitopes published dozens of tiny YAMLs that a reader
    // had to glob, bind on the union of their keys, and then assign to a
    // reference by working out which samples had outputs under which genome.
    //
    // Nothing is summed here: the rows are the same numbers, reshaped, with the
    // reference named. Counters to sum across chunks of one library go through
    // epidex-mergestats instead.
    def declared = counters ? "--counters ${counters}" : ''
    """
    epidex-collectstats ${parts} \\
        --out ${meta.stem}.${suffix}.csv \\
        --suffix ${suffix} \\
        ${declared} \\
        --experiment '${meta.experiment}' \\
        --modality '${meta.modality}' \\
        --genome '${meta.genome}'
    """
}
