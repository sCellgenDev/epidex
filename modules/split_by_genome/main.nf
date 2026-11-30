process SPLIT_BY_GENOME {
    tag   "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(r1), path(r2), path(adapter_config)

    output:
    tuple val(meta), path("split/*.R1.fastq.gz"), path("split/*.R2.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.stem}.genome_split.yaml"),                     emit: stats
    tuple val(meta), eval("python -c 'import epidex; print(\"epidex\", epidex.__version__)'"), topic: versions

    script:
    // The genome is carried by the barcode (the "Well to genome" sheet), so
    // reads can be routed to their own reference before alignment rather than
    // all being forced through one and filtered afterwards.
    """
    epidex-splitgenome \\
        --r1-in ${r1} \\
        --r2-in ${r2} \\
        --config ${adapter_config} \\
        --out-dir split \\
        --prefix ${meta.id} \\
        --stats ${meta.stem}.genome_split.yaml
    """
}
