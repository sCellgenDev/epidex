process DEMUX {
    // LY is the experiment/library, taken from the workbook's Experiment field,
    // so it is the same for every sample and lane of one library. The SAMPLE
    // attribute comes from the barcode ("Well to sample") on a single-cell
    // plate; bulk has no plate, so it falls back to the workbook's Sample
    // field rather than to the library name.

    tag   "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(r1), path(r2), path(adapter_config)

    output:
    tuple val(meta), path("${meta.id}.demux_R1.fastq.gz"), path("${meta.id}.demux_R2.fastq.gz"), emit: reads
    tuple val(meta), path("${meta.stem}.demux.stats.yaml"),                                        emit: stats
    // Saturation keys, collected in the pass that is already reading every
    // read. Optional so a run with make_library_depth off costs nothing.
    tuple val(meta), path("${meta.id}.depthkeys.npz"), optional: true,                             emit: depth_keys
    tuple val(meta), eval("python -c 'import epidex; print(\"epidex\", epidex.__version__)'"), topic: versions

    script:
    def depth_keys = Flags.on(params.make_library_depth) ? "--depth-keys ${meta.id}.depthkeys.npz" : ''
    // A run setting, not a property of the kit, so it comes from params and
    // overrides whatever the adapter config says.
    def one_dpm = Flags.on(params.allow_one_dpm) ? '--allow-one-dpm' : ''
    // Single-cell reads with an unresolved barcode are dropped here unless
    // asked for: nothing downstream counts them, and they cost nearly all the
    // alignment time. They are still counted in the demux statistics.
    def keep_incomplete = Flags.on(params.align_incomplete_barcodes) ? '--keep-incomplete' : ''
    """
    epidex-demux \\
        ${depth_keys} ${one_dpm} ${keep_incomplete} \\
        --r1-in  ${r1} \\
        --r2-in  ${r2} \\
        --r1-out ${meta.id}.demux_R1.fastq.gz \\
        --r2-out ${meta.id}.demux_R2.fastq.gz \\
        --config ${adapter_config} \\
        --library ${meta.experiment} \\
        --sample-default ${meta.sample} \\
        --stats ${meta.stem}.demux.stats.yaml
    """
}
