process RESCUE_CIS {
    tag   "${meta.id}"

    // No resource label: a withLabel selector outranks a process-body
    // directive, so it would silently override the derived memory. This loads
    // the same index MINIMAP2_ALIGN does and is sized the same way -- the
    // index is the floor, and on a split index it is one part, not the file.
    //
    // cpus therefore has to come from conf/modules.config, and it MUST be set
    // there: with no label and no withName entry Nextflow defaults to 1, and
    // this process runs minimap2. See the RESCUE_CIS block in that file.
    memory { Sizing.alignMemory(index, task.cpus, fasta) * task.attempt }

    input:
    tuple val(meta), path(bam)
    path  index          // the SAME .mmi the chunk was aligned against
    path  fasta          // only to size the index part; never read here

    output:
    tuple val(meta), path("${meta.id}.rescued.bam"),     emit: bam
    tuple val(meta), path("${meta.id}.cis_rescue.yaml"), emit: stats

    script:
    // A multi-part index does not emit @SQ lines and repeats every read once
    // per part; --split-prefix makes minimap2 merge the parts itself. Only
    // asked for when the index actually has parts, because it writes temp
    // files.
    def split = Sizing.splitPrefix(fasta, 'mm2_rescue')
    // The same extra flags as MINIMAP2_ALIGN, so a candidate is re-scored the
    // way it was first aligned.
    def extra = params.minimap2_args ? "--minimap2-args '${params.minimap2_args}'" : ''
    // Two placements of a mate closer together than a fragment are the same
    // locus, not rival readings, so the assay's own fragment length is the
    // right window -- a religation is the scale this is asking about.
    """
    epidex-cisrescue \\
        --bam-in  ${bam} \\
        --bam-out ${meta.id}.rescued.bam \\
        --index   ${index} \\
        --threads ${task.cpus} \\
        --max-alternatives ${params.rescue_max_alternatives} \\
        --min-margin       ${params.rescue_min_margin} \\
        --min-score        ${params.rescue_min_pair_score} \\
        --locus-window     ${params.max_fragment_length} \\
        --max-dinucleotide-fraction ${params.rescue_max_dinucleotide} \\
        ${split} ${extra} \\
        --statistics ${meta.id}.cis_rescue.yaml
    """
}
