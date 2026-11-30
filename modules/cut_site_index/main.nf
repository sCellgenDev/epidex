process CUT_SITE_INDEX {
    tag   "${genome}"

    // A property of the reference and the enzymes, nothing about the sample,
    // so it is built once and cached beside the aligner indexes: scanning the
    // FASTA inside every read-chunk task would be the dominant cost. The motifs are in the path because a
    // cache built for one enzyme pair answers nothing about another.
    storeDir {
        References.indexCache(params, genome, "cut_sites")
    }

    cpus   1
    // One int32 (or int64 past 2^31) per site, and a site every ~256 bp per
    // motif: 107 MB for two motifs on GRCh38, held twice while the per-motif
    // scans are concatenated.
    memory { Sizing.cutSiteMemory(fasta, params.restriction_motifs) * task.attempt }

    input:
    tuple val(genome), path(fasta), path(fai), path(gzi)

    output:
    tuple val(genome), path("${References.motifSignature(params.restriction_motifs)}"), emit: index

    script:
    // Deliberately the only output. The digest histogram is derivable from
    // this cache and is emitted by DIGEST_HISTOGRAM instead: adding it here
    // would change the storeDir's expected contents and invalidate every
    // cached index, forcing a rescan of each reference -- 28 Gbp of it for
    // AmexG -- to produce a file the cache already contains the answer to.
    def motifs = params.restriction_motifs.collect { motif -> "--motif ${motif}" }.join(' ')
    """
    epidex-cutsites \\
        --fasta ${fasta} \\
        ${motifs} \\
        --out ${References.motifSignature(params.restriction_motifs)}
    """
}
