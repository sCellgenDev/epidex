process SAMTOOLS_MERGE {
    tag   "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(bams)

    output:
    tuple val(meta), path("${meta.id}.merged.bam"), path("${meta.id}.merged.bam.{csi,bai}"), emit: bam
    tuple val(meta), eval('samtools --version | head -1'), topic: versions

    script:
    // A k-way merge of the already-sorted chunks, not a concatenate-then-sort:
    // the per-chunk sorts run inside the chunk tasks, off the critical path,
    // while one global sort here makes this stage slower and larger
    // (documentation: performance, "Options considered and not taken").
    //
    // CSI by default: BAI cannot address contigs over 512 Mbp, which the
    // axolotl assembly exceeds.
    """
    ls -1 *.bam | grep -v '${meta.id}.merged.bam' > bam_list.txt
    samtools merge -@ ${task.cpus} -b bam_list.txt -o ${meta.id}.merged.bam
    samtools index -@ ${task.cpus} ${params.bam_index == 'bai' ? '-b' : '-c'} ${meta.id}.merged.bam
    """
}
