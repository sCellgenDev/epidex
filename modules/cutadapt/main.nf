process CUTADAPT {
    tag   "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(r1), path(r2), path(adapter_config)

    output:
    tuple val(meta), path("${meta.id}.trim_R1.fastq.gz"), path("${meta.id}.trim_R2.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.id}.cutadapt.log"),                                          emit: log
    tuple val(meta), eval('echo cutadapt $(cutadapt --version)'), topic: versions

    script:
    // What each sequence is, and why it is or is not removed.
    //
    // gDNA, removed:
    //   AAACACCCAAGACT   constant 3' adapter on genomic R1
    //   AGATCGGAAGAGC    Illumina read-through; the first 13 bases of the
    //                    TruSeq adapter, met when the insert is shorter than
    //                    the read. A property of the prep kit, not the
    //                    sequencer: AVITI needs no change, MGI does
    //
    // gDNA, deliberately kept:
    //   DPM at R1 5'     must survive as a soft clip; the tagger subtracts its
    //                    known length to recover the restriction cut site;
    //                    trimming it would break oD
    //   revcomp(DPM2)    3' read-through into the far-end construct. Measured
    //                    at 470 -> 465 mapped reads, i.e. nothing; the aligner
    //                    soft-clips it. Reported by ADAPTER_SCAN instead
    //
    // cDNA, removed (nothing here recovers a cut site, and STAR rejects a read
    // as "too short" once adapter takes it below outFilterMatchNminOverLread):
    //   TSO at R1 5'     template-switch oligo plus the three riboguanosines
    //                    the switch adds; present in 7.2% of reads
    //   A{20}            mRNA polyA tail. An adapter rather than --poly-a, so
    //                    everything downstream of the tail goes with it: 198
    //                    uniquely mapped reads against 162
    //   AGATCGGAAGAGC    Illumina read-through, 32.9% of cDNA R1
    //   revcomp(RPM)     the R2 construct read back into R1 on a short insert,
    //                    derived from the library's own AFTER_UMI_SEQUENCE
    def cdna = meta.modality == 'cDNA'
    def five_prime = cdna && params.cdna_tso ? "-g '${params.cdna_tso}'" : ''
    def three_prime = cdna
        ? "-a 'A{20}' -a '${params.sequencing_adapter}'"
        : "-a '${params.gdna_adapter}' -a '${params.sequencing_adapter}'"
    def min_length = cdna ? params.cdna_min_length : 12
    def derive = cdna
        ? "READTHROUGH=\$(epidex-adapterinfo --config ${adapter_config} --field readthrough)"
        : "READTHROUGH="
    """
    ${derive}

    cutadapt \\
        --cores ${task.cpus} \\
        ${five_prime} ${three_prime} \\
        \${READTHROUGH:+-a "\$READTHROUGH"} \\
        -n 4 -m ${min_length} \\
        -o ${meta.id}.trim_R1.fastq.gz \\
        -p ${meta.id}.trim_R2.fastq.gz \\
        ${r1} ${r2} > ${meta.id}.cutadapt.log
    """
}
