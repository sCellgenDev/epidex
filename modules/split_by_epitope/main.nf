process SPLIT_BY_EPITOPE {
    tag   "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(bam), path(index), path(chrom_sizes), path(blacklist)

    output:
    // Written into the task directory rather than a subdirectory, because the
    // publish step preserves the relative path and would nest every output
    // under an extra "split/" level. The mode suffix is a closed set, so the
    // glob cannot pick up the input BAM by accident.
    //
    // Optional: a library where nothing survives QC produces no split BAMs,
    // which is a result worth reporting rather than a pipeline failure.
    tuple val(meta),
          path("*__{homotone,heterotone,all}.bam"),
          path("*__{homotone,heterotone,all}.bam.{csi,bai}"), emit: bams, optional: true
    tuple val(meta), path("${meta.stem}.split_by_epitope.csv"),       emit: stats
    // Per-cell counts of the 'all' outputs, tallied while writing them: what
    // the cell whitelist is decided from, so it never reads these BAMs back.
    tuple val(meta), path("${meta.stem}.cell_counts.tsv.gz"),         emit: cell_counts

    script:
    // One streaming pass: the input is coordinate sorted, so every output is
    // too, and no per-contig temporaries need merging back together.
    // cDNA carries no DPM, so it has one ligation, not two: it is written once
    // to <experiment>__<sample>__RNA__all.bam rather than counted twice.
    def single  = meta.modality == 'cDNA' ? '--single-ligation' : ''
    def modes   = Flags.list(params.ligation_modes).collect { mode -> "--mode ${mode}" }.join(' ')
    // Trans pairs are two religated fragments whose second ligation would be
    // counted at the wrong locus; out of the matrices and tracks unless asked.
    def trans   = Flags.on(params.count_trans_pairs) ? '' : '--exclude-trans-pairs'
    // The chromosome set, blacklist and bin size of the tile matrices, so each
    // tallied count is marked with whether a matrix will hold it. The chromosome
    // set also restricts the BAMs themselves (--only-chromosome-set): a record
    // on any other contig is written nowhere, so the split BAMs, tracks,
    // fragments and matrices all describe the same contigs. The blacklist does
    // not filter the BAMs -- it zeroes matrix bins and is handed to bamCoverage.
    def bl      = blacklist.name != 'NO_BLACKLIST' ? "--blacklist ${blacklist}" : ''
    """
    epidex-split-epitope \\
        --bam-in ${bam} \\
        --outdir . \\
        --prefix ${meta.experiment} \\
        ${modes} ${single} ${trans} \\
        --min-mapping-quality ${params.mapq_threshold} \\
        --index ${params.bam_index} \\
        --threads ${task.cpus} \\
        --statistics ${meta.stem}.split_by_epitope.csv \\
        --cell-counts ${meta.stem}.cell_counts.tsv.gz \\
        --chrom-sizes ${chrom_sizes} ${bl} \\
        --only-chromosome-set \\
        --bin-size ${params.bin_size}
    """
}
