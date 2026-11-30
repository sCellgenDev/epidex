process LIBRARY_DEPTH {
    tag   "${meta.id}"

    // No resource label: memory is the read count, not a constant, so a
    // bigger library needs proportionally more rather than whatever a label
    // happened to hand out.
    cpus   1   // a single sort and a few numpy passes
    memory { Sizing.depthKeysMemory(keys) * task.attempt }

    input:
    tuple val(meta), path(keys)

    output:
    tuple val(meta), path("${meta.stem}.library_depth.yaml"), emit: yaml

    script:
    // Built from the DEMULTIPLEXED reads, so a molecule is (R1 start, cell).
    // On the raw R1 the cell is unknown and two cells cut at the same
    // restriction site collapse into one molecule -- 51.7% of the apparent
    // duplicates on a two-genome single-cell library, which pushed the reported rate to 77.7%
    // against the tagger's own 54.6%.
    """
    epidex-depth \\
        --keys ${keys} \\
        --out ${meta.stem}.library_depth.yaml \\
        --key-length ${params.depth_key_length}
    """
}
