// Everything between tagging and the per-epitope outputs, one range of the
// library per task (bin/epidex/range_task.py).
//
// TAG_CHUNK leaves each library as coordinate-sorted, indexed chunks. RANGE_PLAN
// cuts the library into ranges of about params.range_records records from the
// chunks' indexes alone: small contigs grouped into runs, large ones cut at
// positions read off an index, the reads with no position in blocks of
// chunks. However many contigs the reference has, there are at most 256
// ranges, so a 27k-contig assembly is not 27k tasks.
//
// Each RANGE_TASK merges its range out of every chunk (`samtools merge -L`,
// with 50 kb before and 30 kb after a range cut inside a contig, to rebuild
// the duplicate-ranking state a single pass would have arrived with), ranks
// the duplicates, and runs the epitope split, read statistics, library
// profile and fragment-store collection over the result side by side. The
// joins then put the ranges back together: the split BAMs by `samtools cat`
// in range order, every statistic by summing. The output is the same read for
// read as merging the library, ranking it and splitting it.
//
// No merged library BAM is written on the way. The deduplicated library BAM
// is opt-in (params.make_tagged_bam): JOIN_TAGGED_BAM concatenates the
// ranges' own, and nothing waits for it.
//
// No labels: cpus and memory come from conf/modules.config and the profiles.

process RANGE_PLAN {
    tag   "${meta.id}"

    input:
    tuple val(meta), path(chunks), path(indexes)

    output:
    // The count comes out with the file, so the workflow knows how many range
    // tasks to start and how many parts to wait for without reading it.
    tuple val(meta), path("ranges.jsonl"), eval("wc -l < ranges.jsonl | tr -d ' '"), emit: ranges

    script:
    """
    epidex-range plan \\
        --chunks ${chunks} \\
        --ranges ranges.jsonl \\
        --range-records ${params.range_records as long}
    """
}

process RANGE_TASK {
    tag   "${meta.id} ${k}"

    input:
    tuple val(meta), path(chunks), path(indexes), path(adapter_config), path(ranges), val(k), path(chrom_sizes), path(blacklist)

    output:
    tuple val(meta), path("range_*", type: 'dir'), emit: part

    script:
    // cDNA carries no DPM, so it has one ligation, not two: it is written once
    // to <experiment>__<sample>__RNA__all.bam rather than counted twice.
    def single  = meta.modality == 'cDNA' ? '--single-ligation' : ''
    def modes   = Flags.list(params.ligation_modes).collect { mode -> "--mode ${mode}" }.join(' ')
    // Trans pairs are two religated fragments whose second ligation would be
    // counted at the wrong locus; out of the matrices and tracks unless asked.
    def trans   = Flags.on(params.count_trans_pairs) ? '' : '--exclude-trans-pairs'
    // The chromosome set restricts the split BAMs (and the fragment store): a
    // record on any other contig is written nowhere, so the split BAMs,
    // tracks, fragments and matrices all describe the same contigs. The
    // blacklist does not filter the BAMs -- it zeroes matrix bins, and the
    // per-cell tally marks which counts a matrix will hold.
    def bl      = blacklist.name != 'NO_BLACKLIST' ? "--blacklist ${blacklist}" : ''
    def passes  = [
        Flags.on(params.make_readstats)       ? '--readstats' : '',
        Flags.on(params.make_library_profile) ? '--profile'   : '',
        Flags.on(params.make_fragment_store) && meta.single_cell && meta.modality == 'gDNA'
            ? '--fragment-store' : '',
        Flags.on(params.make_tagged_bam)      ? '--keep-tagged-bam' : '',
    ].findAll { flag -> flag }.join(' ')
    """
    epidex-range run \\
        --chunks ${chunks} \\
        --ranges ${ranges} \\
        --range  ${k} \\
        --config ${adapter_config} \\
        --modality ${meta.modality} \\
        --prefix ${meta.experiment} \\
        ${modes} ${single} ${trans} ${passes} \\
        --min-mapping-quality ${params.mapq_threshold} \\
        --chrom-sizes ${chrom_sizes} ${bl} \\
        --only-chromosome-set \\
        --bin-size ${params.bin_size} \\
        --threads ${task.cpus}
    """
}

process JOIN_EPITOPE_BAMS {
    tag   "${meta.id}"

    input:
    tuple val(meta), path(parts, stageAs: 'parts/*'), val(ranges)

    output:
    // Written into the task directory rather than a subdirectory, because the
    // publish step preserves the relative path and would nest every output
    // under an extra level. The mode suffix is a closed set, so the glob
    // cannot pick up anything else.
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
    tuple val(meta), eval("python -c 'import epidex; print(\"epidex\", epidex.__version__)'"), topic: versions
    // Here because this always runs: the tagged BAM's join is opt-in.
    tuple val(meta), eval('samtools --version | head -1'), topic: versions

    script:
    // Each output is its shards concatenated in range order, then indexed --
    // the index written after the data, so it is never the older file.
    """
    epidex-range join-split \\
        --range-dirs parts/range_* \\
        --expect-ranges ${ranges} \\
        --outdir . \\
        --index ${params.bam_index} \\
        --statistics ${meta.stem}.split_by_epitope.csv \\
        --cell-counts ${meta.stem}.cell_counts.tsv.gz \\
        --threads ${task.cpus}
    """
}

process JOIN_STATS {
    tag   "${meta.id}"

    input:
    tuple val(meta), path(parts, stageAs: 'parts/*'), val(ranges), path(cut_sites), path(fragment_length_parts, stageAs: 'lengths/*')

    output:
    tuple val(meta), path("${meta.stem}.tagstats.yaml"),         emit: tagstats
    tuple val(meta), path("${meta.stem}.fragment_lengths.yaml"), emit: fragment_lengths
    tuple val(meta), path("${meta.stem}.readstats.csv"),         emit: readstats,  optional: true
    tuple val(meta), path("${meta.stem}.read_fate.csv"),         emit: read_fate,  optional: true
    tuple val(meta), path("${meta.stem}.od_histogram.csv"),      emit: od,         optional: true
    tuple val(meta), path("${meta.stem}.motif_counts.csv"),      emit: motifs,     optional: true

    script:
    // A measured fragment length is a property of a pair, so in single-end mode
    // the histogram is empty -- but the file is still written, because it also
    // carries what a complete digest of this reference would have given, and
    // that is worth having in either mode.
    def mode = meta.modality == 'cDNA' ? params.cdna_read_mode : params.gdna_read_mode
    def lengths = mode == 'pe'
        ? fragment_length_parts.collect { part -> "--fragment-lengths-in ${part}" }.join(' ')
        : ''
    def readstats = Flags.on(params.make_readstats)
        ? "--readstats ${meta.stem}.readstats.csv --read-fate ${meta.stem}.read_fate.csv" : ''
    def profile = Flags.on(params.make_library_profile)
        ? "--od-histogram ${meta.stem}.od_histogram.csv --motif-counts ${meta.stem}.motif_counts.csv" : ''
    """
    epidex-range join-stats \\
        --range-dirs parts/range_* \\
        --expect-ranges ${ranges} \\
        --tagstats ${meta.stem}.tagstats.yaml \\
        --fragment-lengths ${meta.stem}.fragment_lengths.yaml \\
        --cut-sites ${cut_sites} ${lengths} ${readstats} ${profile}
    """
}

process JOIN_FRAGMENT_STORE {
    tag   "${meta.id}"

    input:
    tuple val(meta), path(parts, stageAs: 'parts/*'), val(ranges), path(adapter_config), path(chrom_sizes)

    output:
    tuple val(meta), path("${meta.library}.fragments.parquet"), path("${meta.library}.cells.parquet"), emit: store
    tuple val(meta), path("${meta.stem}.fragment_store.yaml"),                                       emit: stats

    script:
    // Every fragment of the library once, with the epitope of both ends,
    // collected by the range tasks under the split's own filters (the
    // chromosome set included), so the rows are exactly what the fragment
    // files count. Renumbered to one cell and epitope coding and sorted here.
    def trans   = Flags.on(params.count_trans_pairs) ? '' : '--exclude-trans-pairs'
    def one_dpm = Flags.on(params.allow_one_dpm) ? '--allow-one-dpm' : ''
    """
    epidex-range join-fragments \\
        --range-dirs parts/range_* \\
        --expect-ranges ${ranges} \\
        --chrom-sizes ${chrom_sizes} \\
        --out-prefix ${meta.library} \\
        --experiment ${meta.experiment} \\
        --genome ${meta.genome} \\
        --config ${adapter_config} \\
        --pipeline-version ${workflow.manifest.version} \\
        --min-mapping-quality ${params.mapq_threshold} \\
        ${trans} ${one_dpm} \\
        --statistics ${meta.stem}.fragment_store.yaml
    """
}

process JOIN_TAGGED_BAM {
    tag   "${meta.id}"

    input:
    tuple val(meta), path(parts, stageAs: 'parts/*'), val(ranges)

    output:
    tuple val(meta), path("${meta.library}.${meta.modality}.tagged.bam"), path("${meta.library}.${meta.modality}.tagged.bam.{csi,bai}"), emit: bam

    script:
    // The ranges in file order: `samtools cat` copies their compressed blocks
    // without decoding them, and they share one header. The count check stops
    // a missing range from becoming a silently incomplete BAM. CSI by default:
    // BAI cannot address contigs over 512 Mbp, which the axolotl assembly
    // exceeds. Indexed after the data file exists, so the index is never older.
    def out = "${meta.library}.${meta.modality}.tagged.bam"
    """
    ls -1d parts/range_* | sort | sed 's|\$|/tagged.bam|' > range_list.txt
    test "\$(wc -l < range_list.txt)" -eq ${ranges}
    samtools cat --no-PG -b range_list.txt -o ${out}
    samtools index -@ ${task.cpus} ${params.bam_index == 'bai' ? '-b' : '-c'} ${out}
    """
}
