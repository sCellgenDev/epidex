process SAMPLESHEET_FROM_XLSX {
    tag   'xlsx'
    label 'process_low'

    input:
    tuple path(items, stageAs: 'in/?/*'), val(layout)
    val  workbook_names
    path tag_library, stageAs: 'tag_library/*'
    val  has_input

    output:
    path "samplesheet.csv",       emit: csv
    path "adapter_configs/*.txt", emit: configs
    path "kit.yml",               emit: kit
    tuple val([:]), eval("python -c 'import epidex; print(\"epidex\", epidex.__version__)'"), topic: versions

    script:
    // The workbooks and their FASTQ directories arrive one per in/<n>/
    // (see main.nf for why the folders holding them are not staged). They
    // are linked back into the layout the converter reads: each workbook
    // beside its gDNA/ and cDNA/ in libraries/<k>/, or, with --input, those
    // directories under data/. Configs go to adapter_configs/ so a run never
    // writes into the user's data dir.
    def links = layout.collect { where, n -> "mkdir -p ${where} && ln -s \"\$PWD\"/in/${n}/* ${where}/" }.join('\n    ')
    def workbooks = workbook_names.collect { name -> "libraries/*/${name}" }.join(' ')
    def data = has_input ? '--data-dir data' : ''
    //
    // tag_library holds the read layouts, tag sequences and plate map. A
    // workbook that carries those sheets itself overrides it.
    """
    ${links}
    mkdir -p adapter_configs
    epidex-samplesheet ${workbooks} \\
        --out samplesheet.csv \\
        --tag-library tag_library \\
        --config-dir adapter_configs \\
        --kit-record kit.yml \\
        ${data}
    """
}
