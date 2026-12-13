process SPLIT_FASTQ {
    tag   "${meta.id} ${chunk_size} reads/chunk"
    label 'process_medium'

    input:
    tuple val(meta), path(r1, stageAs: 'r1/?/*'), path(r2, stageAs: 'r2/?/*'), val(chunk_size)

    output:
    tuple val(meta), path("chunks/*.part_*.fastq.gz"), emit: reads
    tuple val(meta), eval("python -c 'import isal; print(\"python-isal\", isal.__version__)'"), topic: versions
    tuple val(meta), eval('bgzip --version | head -1'), topic: versions

    script:
    // r1 and r2 hold one file per lane, in the same lane order (a single
    // file when the library has one pair). Staged one per numbered directory
    // because two lanes can carry the same file name. Several lanes are one
    // library: they are split as one stream, lane after lane, so the chunks
    // are numbered as one library's and a chunk may span two lanes (gzip files
    // concatenated are one valid gzip stream).
    def r1_lanes = r1 instanceof List ? r1 : [r1]
    def r2_lanes = r2 instanceof List ? r2 : [r2]
    if (r1_lanes.size() != r2_lanes.size()) {
        error "SPLIT_FASTQ ${meta.id}: ${r1_lanes.size()} R1 files but ${r2_lanes.size()} R2 files"
    }
    // R1 and R2 are split as two independent streams, at the same time. Each
    // is decompressed by python-isal on one core, cut every 4 x chunk_size
    // lines by GNU split, and each chunk compressed by bgzip at level 1.
    // Measured on a 129 GB lane (196 chunks): 13.3 min, against 25.5 min for
    // seqkit split2, whose single-threaded gzip reader was the limit -- more
    // seqkit threads bought nothing. Level 1 writes 11% more than seqkit's
    // default; level 6 would save that and take 4x as long. The chunks are
    // BGZF, which every gzip reader reads.
    //
    // Cutting on line count keeps the mates in lockstep: chunk k of R1 and
    // chunk k of R2 hold the same reads, because both files hold four lines
    // per read in the same order. That only holds if the two files hold the
    // same number of reads, which is checked below rather than assumed.
    //
    // The names match what the workflow pairs on: <id>_R1.part_NNN and
    // <id>_R2.part_NNN, R1 sorting before R2. Three digits allow 999 chunks;
    // past that split stops with "output file suffixes exhausted".
    def lines   = 4L * (chunk_size as long)
    def threads = Math.max(1, (task.cpus as int).intdiv(2))
    """
    mkdir -p chunks
    split_mate() {
        mate=\$1
        shift
        cat "\$@" \\
            | python -m isal.igzip -dc \\
            | split -l ${lines} --numeric-suffixes=1 -a 3 \\
                --filter='bgzip -@ ${threads} -l 1 > \$FILE.fastq.gz' \\
                - chunks/${meta.id}_\${mate}.part_
    }
    split_mate R1 ${r1_lanes.join(' ')} &
    r1_pid=\$!
    split_mate R2 ${r2_lanes.join(' ')} &
    r2_pid=\$!
    # A lane that cannot be read must fail the task, not shorten the library.
    wait \$r1_pid
    wait \$r2_pid

    # Every chunk but the last holds exactly ${lines} lines, so the two files
    # hold the same reads when they have as many chunks and equal last chunks.
    n_r1=\$(ls chunks/${meta.id}_R1.part_*.fastq.gz 2>/dev/null | wc -l)
    n_r2=\$(ls chunks/${meta.id}_R2.part_*.fastq.gz 2>/dev/null | wc -l)
    if [ "\$n_r1" -eq 0 ]; then
        echo "SPLIT_FASTQ ${meta.id}: R1 holds no reads" >&2
        exit 1
    fi
    last_r1=\$(python -m isal.igzip -dc "\$(ls chunks/${meta.id}_R1.part_*.fastq.gz | tail -1)" | wc -l)
    last_r2=\$(python -m isal.igzip -dc "\$(ls chunks/${meta.id}_R2.part_*.fastq.gz | tail -1)" | wc -l)
    if [ "\$n_r1" -ne "\$n_r2" ] || [ "\$last_r1" -ne "\$last_r2" ] || [ \$((last_r1 % 4)) -ne 0 ]; then
        echo "SPLIT_FASTQ ${meta.id}: R1 and R2 do not hold the same reads" \\
             "(R1: \$n_r1 chunks, \$last_r1 lines in the last; R2: \$n_r2 chunks, \$last_r2 lines)." \\
             "Is one of the files truncated?" >&2
        exit 1
    fi
    """
}
