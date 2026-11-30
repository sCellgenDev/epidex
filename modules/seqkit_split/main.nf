process SEQKIT_SPLIT {
    tag   "${meta.id} ${chunk_size} reads/chunk"
    label 'process_medium'

    input:
    tuple val(meta), path(reads), val(chunk_size)

    output:
    tuple val(meta), path("chunks/*.part_*.fastq.gz"), emit: reads
    tuple val(meta), eval('seqkit version | head -1'), topic: versions

    script:
    def (r1, r2) = [reads[0], reads[1]]
    """
    mkdir -p chunks
    seqkit split2 --by-size ${chunk_size} --threads ${task.cpus} \\
        --read1 ${r1} --read2 ${r2} \\
        --out-dir chunks --extension .gz
    """
}
