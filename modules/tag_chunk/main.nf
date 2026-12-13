process TAG_CHUNK {
    tag   "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(bam), path(adapter_config), path(cut_sites), path(clip_offsets)
    path  gtf

    output:
    // The index is built by the sort as it writes, at almost no cost, and is
    // what lets each range task merge only its own range out of every chunk
    // (RANGE_TASK), and the range plan count the reads (RANGE_PLAN).
    // Always CSI: BAI cannot address contigs over 512 Mbp.
    tuple val(meta), path("${meta.id}.tags.bam"), path("${meta.id}.tags.bam.csi"), emit: bam
    tuple val(meta), path("${meta.id}.fragment_lengths.yaml"),   emit: fragment_lengths
    tuple val(meta), eval("python -c 'import pysam; print(\"pysam\", pysam.__version__)'"), topic: versions

    script:
    // Everything a read can be told from itself and the reference happens
    // here, one chunk at a time, because none of it needs the rest of the
    // library: the cut site, the epitope pair, the sample, the well, and every
    // QC verdict. Only duplicate ranking needs the reads of the other chunks,
    // and that is modules/ranges (RANGE_TASK), one range of the library at a
    // time.
    //
    // It runs inside the pipe rather than as a task of its own so the chunk is
    // read and written once: bamtags decodes the QNAME, fixmate fills in the
    // mate coordinates the fragment length needs, this adds the biology, and
    // the sort at the end is the one the merge requires anyway.
    //
    // Sorting HERE rather than once globally after a `samtools cat`: these
    // sorts look like duplicated work, but they are spread over every chunk
    // task and overlap with alignment, while one global sort puts 7-8 minutes
    // on the critical path (documentation: performance, "Options considered
    // and not taken").
    def mode = meta.modality == 'cDNA' ? params.cdna_read_mode : params.gdna_read_mode
    // fixmate needs name-grouped input, which is what both aligners emit and
    // what retagging preserves -- so it runs before the coordinate sort rather
    // than needing a sort -n of its own. It adds the MC (mate CIGAR) tag,
    // without which a fragment length falls back to the sentinel.
    def fixmate = mode == 'pe'
        ? "samtools fixmate -m -u -@ ${task.cpus} ${meta.id}.tags.unsorted.bam -"
        : "cat ${meta.id}.tags.unsorted.bam"
    // Only reads that RESCUE_CIS placed by the pair constraint carry mR, so
    // without that stage this flag is inert -- which is why it is not gated on
    // rescue_cis_ties here as well.
    def rescued  = Flags.on(params.rescue_passes_mapq) ? '--rescue-passes-mapq' : ''
    // Both mates on a restriction site, not only the counted one. The tagger
    // ignores it outside pe mode, and this is the stage where mates are still
    // adjacent, which is what makes the pair check cheap.
    def matecut  = Flags.on(params.require_mate_cut_site) ? '--require-mate-cut-site' : ''
    def motifs   = params.restriction_motifs.collect { motif -> "--motif ${motif}" }.join(' ')
    // Quoted: the map form is 'R1=10,R2=93', which a shell would otherwise
    // be free to split on the comma.
    def clip     = params.adapter_clip_length != null ? "--adapter-clip-length '${params.adapter_clip_length}'" : ''
    // The adapter each mate carries beyond its layout, measured once for the
    // library (MEASURE_CLIP). Absent for cDNA and with an explicit clip.
    def offsets  = clip_offsets.name != 'NO_CLIP_OFFSETS' ? "--clip-offsets ${clip_offsets}" : ''
    """
    epidex-bamtags \\
        --bam-in  ${bam} \\
        --bam-out ${meta.id}.tags.unsorted.bam \\
        --threads ${task.cpus}

    ${fixmate} \\
      | epidex-tag \\
            --stage    chunk \\
            --bam-in   - \\
            --bam-out  - \\
            --config   ${adapter_config} \\
            --cut-sites ${cut_sites} \\
            ${motifs} ${clip} ${offsets} ${rescued} ${matecut} \\
            --modality ${meta.modality} \\
            --sample-default ${meta.sample} \\
            --genome '${meta.genome}' \\
            --library ${meta.experiment} \\
            ${gtf ? "--gtf ${gtf}" : ''} \\
            --min-mapping-quality ${params.mapq_threshold} \\
            --max-motif-distance-upstream ${params.motif_upstream} \\
            --max-motif-distance-downstream ${params.motif_downstream} \\
            --max-fragment-length ${params.max_fragment_length} \\
            --read-mode ${mode} \\
            --fragment-lengths ${meta.id}.fragment_lengths.yaml \\
      | samtools sort -@ ${task.cpus} --write-index -o ${meta.id}.tags.bam##idx##${meta.id}.tags.bam.csi -

    rm -f ${meta.id}.tags.unsorted.bam
    """
}
