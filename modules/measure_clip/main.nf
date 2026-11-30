process MEASURE_CLIP {
    tag   "${meta.library}__${meta.modality}__${meta.genome}"
    label 'process_low'

    input:
    tuple val(meta), path(bam), path(adapter_config), path(cut_sites)

    output:
    tuple val(meta), path("${meta.library}__${meta.modality}__${meta.genome}.adapter_clip.yaml"), emit: yaml

    script:
    // One aligned chunk -- the library's first -- read by the tagger itself
    // with the layout's own adapter lengths and a widened window. The most
    // common distance to a cut site is the part of the adapter the layout
    // does not describe; see epidex.tagger.measure_clip_offsets. The
    // chunk still has its barcodes in the QNAME, which the measurement
    // decodes for the records it reads rather than retagging the whole file.
    def motifs = params.restriction_motifs.collect { motif -> "--motif ${motif}" }.join(' ')
    """
    epidex-tag \\
        --stage     measure \\
        --bam-in    ${bam} \\
        --clip-out  ${meta.library}__${meta.modality}__${meta.genome}.adapter_clip.yaml \\
        --config    ${adapter_config} \\
        --cut-sites ${cut_sites} \\
        ${motifs} \\
        --modality ${meta.modality} \\
        --sample-default ${meta.sample} \\
        --min-mapping-quality ${params.mapq_threshold} \\
        --read-mode ${params.gdna_read_mode}
    """
}
