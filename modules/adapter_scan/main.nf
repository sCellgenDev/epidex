process ADAPTER_SCAN {
    tag   "${meta.stem}"
    label 'process_low'

    input:
    tuple val(meta), path(fastq), path(adapter_config)

    output:
    tuple val(meta), path("${meta.stem}.adapters.yaml"), emit: yaml

    script:
    // Reports what is in the reads; never trims. Run on the raw R1 so a
    // library from an unfamiliar kit or platform can be characterised from
    // evidence rather than guessed at from the sequencer model.
    """
    epidex-adapters \\
        --fastq ${fastq} \\
        --config ${adapter_config} \\
        --out ${meta.stem}.adapters.yaml \\
        --max-reads ${params.adapter_scan_reads}
    """
}
