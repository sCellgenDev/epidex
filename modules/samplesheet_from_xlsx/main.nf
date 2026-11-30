process SAMPLESHEET_FROM_XLSX {
    tag   'xlsx'
    label 'process_low'

    input:
    path library_dirs, stageAs: 'libraries/*'
    val  workbook_names
    path tag_library, stageAs: 'tag_library/*'
    path data_dir, stageAs: 'data/*'

    output:
    path "samplesheet.csv",       emit: csv
    path "adapter_configs/*.txt", emit: configs
    path "kit.yml",               emit: kit
    tuple val([:]), eval("python -c 'import epidex; print(\"epidex\", epidex.__version__)'"), topic: versions

    script:
    // The staged directory can hold more than one workbook, so the selected
    // names are passed in rather than re-globbed: --config decides which
    // workbooks a run uses, and this must not widen that.
    def workbooks = workbook_names.collect { name -> "libraries/*/${name}" }.join(' ')
    // --input: the directory holding the gDNA/ and cDNA/ FASTQ directories.
    // Without it they are found beside the workbook, as they always were.
    def data = data_dir.name != 'NO_INPUT' ? "--data-dir ${data_dir}" : ''
    // The workbook's directory is staged (not just the workbook) because,
    // without --input, the converter finds each modality's FASTQs beside it. Configs
    // go to adapter_configs/ so a run never writes into the user's data dir.
    //
    // tag_library holds the read layouts, tag sequences and plate map. A
    // workbook that carries those sheets itself overrides it.
    """
    mkdir -p adapter_configs
    epidex-samplesheet ${workbooks} \\
        --out samplesheet.csv \\
        --tag-library tag_library \\
        --config-dir adapter_configs \\
        --kit-record kit.yml \\
        ${data}
    """
}
