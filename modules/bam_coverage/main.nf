process BAM_COVERAGE {
    tag   "${bam.name - '.bam'}"

    // No 'process_medium' label, for the same reason MINIMAP2_ALIGN carries
    // none: a withLabel selector outranks a process-body directive, so the
    // label would silently override the derived memory below. cpus comes from
    // conf/modules.config, which profiles can override.
    //
    // deepTools holds per-chromosome state for every contig in the header, so
    // what this costs is set by `include_chromosomes`, not by the reads: the same
    // BAM measured 0.23 GB filtered to AmexG's 28 chromosome arms and 3.99 GB
    // unfiltered at 27,157 contigs. A fixed figure is right for one of those
    // and wrong for the other, so it is derived from the contig list instead.
    memory { Sizing.coverageMemory(contig_count) * task.attempt }

    input:
    tuple val(meta), path(bam), path(index), path(chromosomes), val(effective_size), val(contig_count), path(blacklist)

    output:
    tuple val(meta), path("*.bw"), emit: bigwig
    eval('bamCoverage --version'), topic: versions

    script:
    // Assemblies like axolotl carry ~27k contigs, which bamCoverage cannot
    // handle sensibly. The split BAMs arrive already restricted to the
    // chromosome set -- reads and @SQ lines both -- so there is nothing left to
    // filter here.
    def name = bam.name - '.bam'
    // The transcriptome is normalised on its own setting: RPGC scales by
    // genomic content, which does not describe reads that pile onto exons.
    def normalization = meta.normalization ?: params.bigwig_normalization
    def ignore  = Flags.list(params.ignore_for_normalization).join(' ')
    def genome_size = normalization == 'RPGC' ? "--effectiveGenomeSize ${effective_size}" : ''
    // The blacklist is normalised rather than used as-is. Three things are
    // wrong with a stock ENCODE file here, and each fails quietly or loudly:
    //   * it is gzipped (or zipped), and deepTools 4's Rust backend does not
    //     decompress; open_bed reads plain, gzip and zip alike, as the
    //     matrices' blacklist reader does
    //   * it has four columns (chrom, start, end, reason); that backend
    //     accepts 3, 6 or 12 and panics on anything else
    //   * it is UCSC-named (chr1) while an Ensembl reference is not (1), so
    //     every interval would silently match no contig at all
    // chromosomes.txt is the reference's own contig list, so it settles the
    // naming without guessing at a convention.
    def has_blacklist = blacklist.name != 'NO_BLACKLIST'
    def prepare_blacklist = has_blacklist ? """
    python -c 'import sys; from epidex.core import open_bed; sys.stdout.writelines(open_bed(sys.argv[1]))' \\
        ${blacklist} | awk -v OFS='\\t' '
        BEGIN { while ((getline contig < "${chromosomes}") > 0) keep[contig] = 1 }
        /^(#|track|browser)/ { next }
        NF >= 3 {
            name = \$1
            if (!(name in keep)) {
                bare = name; sub(/^chr/, "", bare)
                prefixed = "chr" name
                if (bare in keep)          name = bare
                else if (prefixed in keep) name = prefixed
            }
            if (name in keep) print name, \$2, \$3
        }' > blacklist.bed
    BLACKLIST_ARG=""
    if [ -s blacklist.bed ]; then
        BLACKLIST_ARG="--blackListFileName blacklist.bed"
        echo "blacklist: \$(wc -l < blacklist.bed) intervals kept" >&2
    else
        echo "blacklist: no interval matched a selected contig; continuing without" >&2
    fi
    """ : 'BLACKLIST_ARG=""'

    // --minMappingQuality repeats a filter the input has already passed:
    // the epitope split writes these BAMs through alignment_passes(), so a read
    // below the threshold never reaches here. It is stated anyway so the track
    // carries the guarantee itself rather than inheriting it -- point this
    // process at a merged tagged BAM and the bigwigs would otherwise disagree
    // with every matrix about which reads count.
    """
    ${prepare_blacklist}
    bamCoverage \\
        --bam ${bam} \\
        --outFileName ${name}.bw \\
        --binSize ${params.bin_size} \\
        --minMappingQuality ${params.mapq_threshold} \\
        --normalizeUsing ${normalization} \\
        ${genome_size} \\
        --ignoreForNormalization ${ignore} \\
        \$BLACKLIST_ARG \\
        --numberOfProcessors ${task.cpus}
    """
}
