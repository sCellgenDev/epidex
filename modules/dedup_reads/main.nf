process DEDUP_READS {
    tag   "${meta.id}"
    label 'process_high'

    input:
    tuple val(meta), path(bam), path(bai), path(adapter_config), path(cut_sites), path(fragment_length_parts)

    output:
    tuple val(meta), path("${meta.library}.${meta.modality}.tagged.bam"), path("${meta.library}.${meta.modality}.tagged.bam.{csi,bai}"), emit: bam
    tuple val(meta), path("${meta.stem}.tagstats.yaml"),         emit: stats
    tuple val(meta), path("${meta.stem}.fragment_lengths.yaml"), emit: fragment_lengths
    tuple val(meta), eval("epidex-tag --help >/dev/null && python -c 'import epidex; print(\"epidex\", epidex.__version__)'"), topic: versions

    script:
    // The half of tagging that needs the whole library in one sorted stream:
    // two reads are the same molecule only if nothing between them said
    // otherwise, and "between" spans chunks. Everything else was decided per
    // chunk by TAG_CHUNK, so this recomputes nothing -- it reads the cut
    // position, barcode and gene off the record.
    //
    // No sort follows. A read's rank is its arrival order in a sorted stream,
    // so ranking holds nothing back, and the per-contig parts are concatenated
    // in header order: the output is sorted by construction.
    def index_op = params.bam_index == 'bai' ? '-b' : '-c'
    def out      = "${meta.library}.${meta.modality}.tagged.bam"
    // A measured fragment length is a property of a pair, so in single-end mode
    // the histogram is empty -- but the file is still written, because it also
    // carries what a complete digest of this reference would have given, and
    // that is worth having in either mode. `statistics: null` says plainly
    // that nothing was measured rather than leaving a reader to guess.
    def mode = meta.modality == 'cDNA' ? params.cdna_read_mode : params.gdna_read_mode
    def parts = mode == 'pe'
        ? fragment_length_parts.collect { part -> "--fragment-lengths-in ${part}" }.join(' \\\n            ')
        : ''
    def lengths = "--fragment-lengths ${meta.stem}.fragment_lengths.yaml \\\n            --cut-sites ${cut_sites} ${parts}"
    """
    epidex-tag \\
        --stage    dedup \\
        --bam-in   ${bam} \\
        --bam-out  ${out} \\
        --modality ${meta.modality} \\
        --config   ${adapter_config} \\
        --statistics ${meta.stem}.tagstats.yaml \\
        ${lengths} \\
        --processes ${task.cpus} \\
        --threads ${task.cpus}

    # Index after the data file exists so the index is never older than the BAM.
    samtools index -@ ${task.cpus} ${index_op} ${out}
    """
}
