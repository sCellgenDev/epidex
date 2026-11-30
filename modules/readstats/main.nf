process READSTATS {
    tag   "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(bam), path(index), path(adapter_config)

    output:
    tuple val(meta), path("${meta.stem}.readstats.csv"), emit: csv
    tuple val(meta), path("${meta.stem}.read_fate.csv"),  emit: fate

    script:
    // Merged tagged BAMs only. The epitope-split BAMs duplicate homotone reads
    // by design, so counting them here would double those rows.
    """
    epidex-readstats \\
        --bam-in ${bam} \\
        --config ${adapter_config} \\
        --out ${meta.stem}.readstats.csv \\
        --fate-out ${meta.stem}.read_fate.csv \\
        --min-mapping-quality ${params.mapq_threshold} \\
        --threads ${task.cpus}
    """
}
