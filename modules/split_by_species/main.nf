process SPLIT_BY_SPECIES {
    tag   "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(bam), path(adapter_config)

    output:
    tuple val(meta), path("species/*.bam"),                       emit: bams
    tuple val(meta), path("${meta.id}.species_counts.tsv.gz"),    emit: counts
    tuple val(meta), path("${meta.id}.species_split.yaml"),       emit: stats

    script:
    // A barnyard chunk, aligned to the hybrid of its well's genomes, divided
    // into one BAM per member genome with that genome's own contig names. From
    // here each part is an ordinary chunk of its genome: tagged with its cut
    // sites, merged with the genome's other chunks. The counts are what the
    // species call per cell is made from (BARNYARD_CALL).
    """
    mkdir -p species
    epidex-split-species \\
        --bam-in ${bam} \\
        --members '${meta.genome}' \\
        --config ${adapter_config} \\
        --out-prefix species/${meta.id} \\
        --counts ${meta.id}.species_counts.tsv.gz \\
        --min-mapping-quality ${params.mapq_threshold} \\
        --statistics ${meta.id}.species_split.yaml \\
        --threads ${task.cpus}
    """
}
