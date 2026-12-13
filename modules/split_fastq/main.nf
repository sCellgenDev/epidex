process SEQKIT_SPLIT {
    tag   "${meta.id} ${chunk_size} reads/chunk"
    label 'process_medium'

    input:
    tuple val(meta), path(r1, stageAs: 'r1/?/*'), path(r2, stageAs: 'r2/?/*'), val(chunk_size)

    output:
    tuple val(meta), path("chunks/*.part_*.fastq.gz"), emit: reads
    tuple val(meta), eval('seqkit version | head -1'), topic: versions

    script:
    // r1 and r2 hold one file per lane, in the same lane order (a single
    // file when the library has one pair). Staged one per numbered directory
    // because two lanes can carry the same file name.
    def r1_lanes = r1 instanceof List ? r1 : [r1]
    def r2_lanes = r2 instanceof List ? r2 : [r2]
    if (r1_lanes.size() != r2_lanes.size()) {
        error "SEQKIT_SPLIT ${meta.id}: ${r1_lanes.size()} R1 files but ${r2_lanes.size()} R2 files"
    }
    if (r1_lanes.size() == 1) {
        """
        mkdir -p chunks
        seqkit split2 --by-size ${chunk_size} --threads ${task.cpus} \\
            --read1 ${r1_lanes[0]} --read2 ${r2_lanes[0]} \\
            --out-dir chunks --extension .gz
        """
    }
    else {
        // Several lanes are one library: split as one stream, lane after lane,
        // so the chunks are numbered as one library's and a chunk may span two
        // lanes. Named pipes feed seqkit the concatenation without writing it
        // to disk (gzip files concatenated are one valid gzip stream). The
        // chunks are named <id>_R1/_R2.part_NNN, R1 sorting before R2.
        """
        mkdir -p chunks lanes
        mkfifo lanes/${meta.id}_R1.fastq.gz lanes/${meta.id}_R2.fastq.gz
        cat ${r1_lanes.join(' ')} > lanes/${meta.id}_R1.fastq.gz &
        r1_pid=\$!
        cat ${r2_lanes.join(' ')} > lanes/${meta.id}_R2.fastq.gz &
        r2_pid=\$!
        seqkit split2 --by-size ${chunk_size} --threads ${task.cpus} \\
            --read1 lanes/${meta.id}_R1.fastq.gz --read2 lanes/${meta.id}_R2.fastq.gz \\
            --out-dir chunks --extension .gz
        # A lane that could not be read must fail the task, not shorten the library.
        wait \$r1_pid
        wait \$r2_pid
        """
    }
}
