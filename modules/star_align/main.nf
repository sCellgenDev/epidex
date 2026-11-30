process STAR_ALIGN {
    tag   "${meta.id}"

    // No 'process_high' label: a withLabel selector outranks a process-body
    // directive, so the label would silently override the derived memory below.
    // cpus comes from conf/modules.config, which profiles can override.
    // Sized from the FASTA, not from the index STAR actually loads: a memory
    // directive runs before staging and gets a TaskPath, on which every way of
    // enumerating a directory throws ProviderMismatchException, so summing the
    // index would silently return the floor.
    memory { Sizing.starAlignMemory(fasta) * task.attempt }

    input:
    tuple val(meta), path(r1), path(r2)
    path  index
    val   read_mode
    path  fasta          // only to size the index; never read here

    output:
    tuple val(meta), path("${meta.id}.bam"), emit: bam
    tuple val(meta), path("${meta.id}.Log.final.out"), emit: log
    tuple val(meta), eval('echo STAR $(STAR --version)'), topic: versions

    script:
    // Driven by cdna_read_mode, not the genomic read_mode. With the current
    // chemistry only 'r1' produces alignments: cDNA R2 is barcode construct end
    // to end, so pairing makes a well-formed read unalignable. 'pe' and 'r2'
    // are wired up for longer reads, where R2 runs past the construct into
    // transcript.
    def reads = read_mode == 'r2' ? "${r2}"
              : read_mode == 'pe' ? "${r1} ${r2}"
              : "${r1}"
    def args = task.ext.args ?: ''
    """
    STAR --genomeDir ${index} \\
        --readFilesIn ${reads} \\
        --readFilesCommand gzip -cd \\
        --runThreadN ${task.cpus} \\
        --outFileNamePrefix ${meta.id}. \\
        --outSAMtype BAM Unsorted \\
        --outSAMunmapped Within \\
        --outSAMattributes NH HI AS nM NM \\
        ${args}

    mv ${meta.id}.Aligned.out.bam ${meta.id}.bam
    """
}
