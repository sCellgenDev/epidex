process MINIMAP2_ALIGN {
    tag   "${meta.id}"

    // No 'process_high' label: a withLabel selector outranks a process-body
    // directive, so the label would silently override the derived memory below.
    // cpus comes from conf/modules.config, which profiles can override.
    // The .mmi is read in whole, so its size is the floor; the rest is the
    // query batch (-K, derived below from what this leaves) and per-thread
    // alignment buffers.
    // Sized by the resident *part*, not by the file: a split index is loaded
    // one part at a time, and on a 32 Gbp reference that is 32 GB rather than
    // 126 GB -- the difference between a task that can be scheduled and one
    // that cannot.
    // alignTaskMemory adds what the -K batch really uses (see Sizing).
    memory { Sizing.alignTaskMemory(index, task.cpus, fasta) * task.attempt }

    input:
    tuple val(meta), path(r1), path(r2)
    path  index          // .mmi, prebuilt in PREPARE_GENOME
    val   read_mode      // pe | r1 | r2
    path  fasta          // only to size the index part; never read here

    output:
    tuple val(meta), path("${meta.id}.bam"), emit: bam
    tuple val(meta), eval('echo minimap2 $(minimap2 --version)'), topic: versions

    script:
    // read_mode lets a run fall back to a single mate when the other is
    // unusable (bad basecalling), at the cost of that mate's information.
    def query = read_mode == 'r1' ? "${r1}"
              : read_mode == 'r2' ? "${r2}"
              : "${r1} ${r2}"
    // -K is the number of query bases held per batch, and the one setting that
    // decides whether minimap2 fits in the memory it was given. minimap2's own
    // default of 500M assumes the index is comfortably resident; scale it with
    // what is left after the index instead, and never exceed that default.
    // An explicit -K in minimap2_args wins.
    // Derived from alignMemory, not task.memory: the request carries extra
    // room for the batch, and a retry doubles it, but the batch -- part of
    // the command, hence of the cache key -- must not change with either.
    def batch = params.minimap2_args?.contains('-K') ? '' : "-K ${Sizing.batchSize(index, Sizing.alignMemory(index, task.cpus, fasta))}"
    // A multi-part index does not emit @SQ lines and repeats every read once
    // per part, so the stream is not valid SAM and samtools rejects it --
    // measured on a forced two-part index: 20,280 records for 10,000 reads and
    // no @SQ at all. --split-prefix makes minimap2 merge the parts itself and
    // reproduces the single-part result. It writes temp files, so it is only
    // asked for when the index actually has parts to merge.
    def split = Sizing.splitPrefix(fasta, 'mm2_split')
    // The aligner's own exit status, not the reader's. `set -o pipefail`
    // reports the *rightmost* failure, so an aligner killed for memory --
    // which says nothing on the way out -- surfaced as samtools' "fail to
    // read the header from -", exit 1. That names the wrong program and hides
    // the 137 that would have said what actually happened.
    """
    set -o pipefail
    minimap2 -ax sr \\
        -t ${task.cpus} \\
        ${batch} ${split} \\
        ${params.minimap2_args ?: ''} \\
        ${index} ${query} \\
    | samtools view -@ ${task.cpus} -bh -o ${meta.id}.bam -
    status=(\${PIPESTATUS[@]})
    if [ "\${status[0]}" -ne 0 ]; then
        echo "minimap2 exited \${status[0]}" >&2
        if [ "\${status[0]}" -eq 137 ]; then
            echo "  killed -- it needs more memory than this task reserved" >&2
        fi
        exit "\${status[0]}"
    fi
    """
}
