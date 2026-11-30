process LOOM_EPITOPES {
    tag   "${meta.stem}"
    label 'process_medium'

    input:
    tuple val(meta), path(h5ads)

    output:
    tuple val(meta), path("${meta.stem}.epi.loom"),           emit: loom
    tuple val(meta), path("${meta.stem}.epi.loomstats.yaml"), emit: stats, optional: true

    script:
    // Assembled from the TILES matrices rather than counted again from the
    // BAMs: they are the same counts, already blacklisted, so the loom and the
    // h5ad cannot disagree. The h5ad keeps every barcode and marks is_cell; the
    // loom takes the cells only, because a dense layer pays for every column.
    // Each matrix names its own epitope (uns['epitope']); several samples
    // sharing one become extra cells in that layer, not extra layers.
    // --threads: the dense write is the whole cost, and its chunks compress in
    // parallel into a byte-identical file.
    """
    epidex-loom-merge \\
        --threads ${task.cpus} \\
        --h5ad ${h5ads} \\
        --out ${meta.stem}.epi.loom \\
        --statistics ${meta.stem}.epi.loomstats.yaml
    """
}

process LOOM_RNA {
    tag   "${meta.stem}"
    label 'process_medium'

    input:
    tuple val(meta), path(h5ads)

    output:
    tuple val(meta), path("${meta.stem}.rna.loom"),           emit: loom
    tuple val(meta), path("${meta.stem}.rna.loomstats.yaml"), emit: stats, optional: true

    script:
    // Genes x cells, so it cannot be a layer of the epitope loom: a Loom has
    // one row axis and that one is bins. Assembled from the GENE_MATRIX
    // matrices, for the same reason the epitope loom uses TILES.
    """
    epidex-loom-rna \\
        --threads ${task.cpus} \\
        --h5ad ${h5ads} \\
        --out ${meta.stem}.rna.loom \\
        --statistics ${meta.stem}.rna.loomstats.yaml
    """
}

// split_outputs: one loom per sample and epitope, from the same h5ad group as
// the experiment's loom -- the same assembly restricted to one sample's matrix
// of one epitope, so the two agree on every cell they share. One per ligation
// mode, as the experiment's looms are, and cells only with the blacklist
// applied, as the h5ad already is.
process LOOM_EPITOPES_PER_SAMPLE {
    tag   "${meta.stem}"
    label 'process_medium'

    input:
    tuple val(meta), path(h5ads)

    output:
    tuple val(meta), path("${meta.experiment}__*__*__${meta.ligation}.epi.loom"), emit: loom, optional: true
    tuple val(meta), path("${meta.stem}.per_sample.epi.loomstats.yaml"),       emit: stats

    script:
    // <experiment>__<sample>__<epitope>__<mode>, the names of the split BAMs.
    """
    epidex-loom-merge \\
        --threads ${task.cpus} \\
        --per-sample --per-epitope \\
        --h5ad ${h5ads} \\
        --out '${meta.experiment}__{sample}__{epitope}__${meta.ligation}' \\
        --statistics ${meta.stem}.per_sample.epi.loomstats.yaml
    """
}

process LOOM_RNA_PER_SAMPLE {
    tag   "${meta.stem}"
    label 'process_medium'

    input:
    tuple val(meta), path(h5ads)

    output:
    tuple val(meta), path("${meta.experiment}__*__RNA__all.rna.loom"),   emit: loom, optional: true
    tuple val(meta), path("${meta.stem}.per_sample.rna.loomstats.yaml"), emit: stats

    script:
    """
    epidex-loom-rna \\
        --threads ${task.cpus} \\
        --per-sample \\
        --h5ad ${h5ads} \\
        --out '${meta.experiment}__{sample}__RNA__all' \\
        --statistics ${meta.stem}.per_sample.rna.loomstats.yaml
    """
}
