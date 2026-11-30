process DIGEST_HISTOGRAM {
    tag   "${genome}"
    label 'process_single'

    input:
    tuple val(genome), path(cut_sites)

    output:
    tuple val(genome), path("${genome}.${cut_sites}.digest.csv"), emit: csv

    script:
    // Reads the cut-site cache rather than the FASTA: the site positions are
    // already there, and a complete digest is just the distance between
    // neighbouring ones. Seconds, against a rescan of the reference -- and it
    // leaves CUT_SITE_INDEX's storeDir contents untouched, so no cached index
    // is invalidated by asking for this.
    """
    epidex-digest \\
        --cache ${cut_sites} \\
        --out ${genome}.${cut_sites}.digest.csv
    """
}
