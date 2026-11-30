process LIBRARY_PROFILE {
    tag   "${meta.stem}"
    label 'process_medium'

    input:
    tuple val(meta), path(bam), path(index)

    output:
    tuple val(meta), path("${meta.stem}.od_histogram.csv"),    emit: od
    tuple val(meta), path("${meta.stem}.motif_counts.csv"),    emit: motifs

    script:
    // Two tables, one scan. Each is a per-read property, so splitting them
    // into separate processes would buy nothing and cost another pass over a
    // merged library that runs to a hundred gigabytes.
    //
    // There was a third, the read-start base composition. It cost 25 of this
    // stage's 39 minutes at full depth to produce a file nothing read: the
    // reports draw their logo from a FASTQ subsample, because the whole
    // library includes reads that failed demultiplexing and those never reach
    // a BAM, and because a logo wants the whole read rather than 30 bases.
    //
    // It runs on the deduplicated BAM so the qc column reflects every verdict
    // the pipeline makes, duplicate ranking included.
    """
    epidex-profile \\
        --bam-in ${bam} \\
        --od-histogram     ${meta.stem}.od_histogram.csv \\
        --rz-counts        ${meta.stem}.motif_counts.csv \\
        --processes ${task.cpus}
    """
}
