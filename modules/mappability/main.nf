process MAPPABILITY {
    tag   "${genome}"

    // A property of the reference, the read length and the aligner -- nothing
    // about the sample -- so it is built once and cached beside the indexes.
    // The read length and bin size are in the path because a track built for
    // one of them answers a different question than the other.
    storeDir {
        References.mappingCache(
            params, genome,
            "mappability/rl${params.mappability_read_length}/${params.bin_size}"
        )
    }

    cpus   8
    // Derived from the .mmi, not a constant: this loads the index exactly as
    // MINIMAP2_ALIGN does, so it needs the same memory. Too little shows only
    // as an empty SAM stream: minimap2 is killed and its stdout closes.
    //
    // The three-argument form, like MINIMAP2_ALIGN: a split index is resident
    // one part at a time, so sizing by the file asks for 107 GB on AmexG where
    // 68 GB is what alignment itself requests.
    memory { Sizing.alignMemory(index, task.cpus, fasta) * task.attempt }

    input:
    tuple val(genome), path(fasta), path(fai), path(gzi), path(index), path(chrom_sizes)

    output:
    // Only the measurement is cached. The track and its statistics are
    // rendered downstream, because a storeDir output lives beside the
    // reference rather than in a task directory and the publisher leaves it
    // there -- the files exist but never reach outs/.
    tuple val(genome), path("mappability.npz"), emit: counts

    script:
    // The same MAPQ the rest of the run filters on: the question is not
    // "is this region unique in principle" but "would a read from here have
    // survived this pipeline's own threshold".
    """
    epidex-mappability \\
        --fasta ${fasta} \\
        --index ${index} \\
        ${Sizing.splitPrefix(fasta, 'mm2_mappability')} \\
        --bin-size ${params.bin_size} \\
        --read-length ${params.mappability_read_length} \\
        --stride ${params.mappability_stride} \\
        --min-mapping-quality ${params.mapq_threshold} \\
        --threads ${task.cpus} \\
        --out mappability.npz
    """
}

process MAPPABILITY_TRACK {
    tag   "${genome}"

    // No storeDir: this is the publishable half. It is seconds of work from the
    // cached .npz, and rendering it per run is also more correct -- the track
    // follows the run's selected chromosome set, which the genome-wide
    // measurement cannot know.
    cpus   1
    memory { 8.GB * task.attempt }

    input:
    tuple val(genome), path(counts), path(chrom_sizes)

    output:
    tuple val(genome), path("*.mappability.bw"),   emit: bigwig
    tuple val(genome), path("*.mappability.yaml"), emit: stats

    script:
    """
    epidex-mappability \\
        --from-npz ${counts} \\
        --bin-size ${params.bin_size} \\
        --bigwig ${genome}.rl${params.mappability_read_length}.${params.bin_size}.mappability.bw \\
        --chrom-sizes ${chrom_sizes} \\
        --statistics ${genome}.mappability.yaml
    """
}
