#!/usr/bin/env nextflow

include { EPIDEX          } from './workflows/epidex'
include { SAMPLESHEET_FROM_XLSX  } from './modules/samplesheet_from_xlsx'
include { RUN_MANIFEST           } from './modules/run_manifest'
include { REPORT_PREP            } from './modules/report_prep'

workflow {

    main:

    // A parameter the pipeline does not declare would otherwise be ignored
    // without a word -- a typo, or a setting that no longer exists -- and the
    // run would quietly do something other than what was asked. Declared means
    // present in nextflow.config, conf/overrides.config, a profile or the site
    // config; the command line and -params-file may only set those.
    def undeclared = (workflow.session.cliParams.keySet() - workflow.session.configParams.keySet()).sort()
    if (undeclared) {
        error "Unknown parameter${undeclared.size() > 1 ? 's' : ''}: " +
              "${undeclared.collect { name -> '--' + name }.join(', ')}. " +
              "Every parameter is listed in the parameter reference of the documentation."
    }

    // --config is the run's description: the .xlsx configuration workbook
    // (or a ready .csv samplesheet). --input is the data: the directory that
    // holds the library's gDNA/ and cDNA/ FASTQ directories. Without --input
    // the FASTQs are looked for beside the workbook.
    //
    // The test profiles name a dataset rather than a path, because a config
    // file interpolates its strings when it is parsed -- at which point
    // test_data_dir, coming from -c or the command line, is still null.
    def input_path = params.config
        ?: (params.test_dataset && params.test_data_dir
                ? "${params.test_data_dir}/${params.test_dataset}/*_config.xlsx"
                : null)

    if (!input_path) {
        error params.test_dataset
            ? "A test profile needs --test_data_dir (looking for ${params.test_dataset})"
            : "You must supply --config (the .xlsx configuration workbook, or a .csv samplesheet)"
    }
    if (params.input && !file(params.input).isDirectory()) {
        error "--input must be the directory holding the gDNA/ and cDNA/ FASTQ " +
              "directories (got ${params.input}). The workbook goes to --config."
    }
    if (!params.outdir) { error "You must supply --outdir" }

    // The image is pinned to this pipeline version. A missing one would
    // otherwise surface as the first task failing to start, with the runtime's
    // error rather than this one.
    def image = params.container_image?.toString()
    // The pipeline's own image, when missing, is downloaded from the epidex
    // release here, in the head job and before any task is submitted (once,
    // checksum checked). `epidex run` normally did this already; this covers
    // a plain `nextflow run`. A configured image is never downloaded over.
    def own_image = "${projectDir}/epidex-${workflow.manifest.version}.sif".toString()
    if (workflow.containerEngine in ['apptainer', 'singularity'] && image == own_image
            && !System.getenv('EPIDEX_IMAGE') && !file(image).exists()) {
        def problem = Image.download(workflow.manifest.version.toString(), file(image),
                                     { message -> log.info(message.toString()) })
        if (problem) {
            error "The pipeline image ${image} is missing and could not be downloaded: ${problem}. " +
                  "Download it where there is internet access (containers/download_image.sh), " +
                  "or build it (containers/build_image.sh)."
        }
    }
    if (workflow.containerEngine && image && !(image ==~ /^[a-z]+:\/\/.*/) && !file(image).exists()) {
        error "The pipeline image ${image} does not exist. This is epidex ${workflow.manifest.version}, " +
              "which runs epidex-${workflow.manifest.version}.sif from the pipeline directory: download it with " +
              "containers/download_image.sh, build it with containers/build_image.sh, or point --container_image (or " +
              "EPIDEX_IMAGE) at it."
    }

    // A bare genome NAME needs somewhere to look it up. Caught here, with the
    // template named, because otherwise the failure arrives much later as a
    // missing FASTA and reads as a broken reference rather than an unset path
    // -- and whoever hits it is usually running a shared copy of the pipeline
    // for the first time on a machine it was never configured for.
    def named_genomes = params.genomes && !(params.genomes instanceof Map) &&
        params.genomes.toString().split(',').any { entry ->
            def g = entry.trim()
            g && !g.contains('/') && !(g ==~ /(?i).*\.(fa|fasta)(\.gz)?$/)
        }
    // index_dir is no substitute: References.resolveGenomes still needs
    // reference_dir to find the FASTA of a named genome.
    if (named_genomes && !params.reference_dir) {
        error "--genomes names a reference ('${params.genomes}') but --reference_dir is not " +
              "set, so there is nowhere to look it up.\n\n" +
              "  Either point at the directory holding one subdirectory per genome:\n" +
              "      --reference_dir /path/to/references\n" +
              "  or give the FASTA path directly:\n" +
              "      --genomes /path/to/genome.fa\n\n" +
              "  To avoid repeating it, copy conf/site.config.template somewhere of your own,\n" +
              "  fill it in, and pass it with --site_config. It holds machine-specific settings only, so\n" +
              "  it belongs outside the pipeline directory."
    }

    if (!(params.gdna_read_mode in ['pe', 'r1', 'r2'])) {
        error "--gdna_read_mode must be one of: pe, r1, r2 (got '${params.gdna_read_mode}')"
    }
    if (!(params.cdna_read_mode in ['pe', 'r1', 'r2'])) {
        error "--cdna_read_mode must be one of: pe, r1, r2 (got '${params.cdna_read_mode}')"
    }
    // A single-end run has no mates to span, so its fragment files hold each
    // read's aligned insert instead. The tile matrices are unaffected either
    // way -- they count cut sites straight from the BAM.
    if (Flags.on(params.make_fragments) && params.gdna_read_mode != 'pe') {
        log.info "gdna_read_mode='${params.gdna_read_mode}': fragment files hold each read's " +
                 "aligned insert, not a whole molecule."
    }
    if (params.cdna_read_mode != 'r1') {
        log.warn "cdna_read_mode='${params.cdna_read_mode}': with 150 bp reads the cDNA R2 " +
                 "is barcode construct end to end and carries no transcript, so this will " +
                 "map very few reads. 'r1' is the working setting for the current chemistry."
    }
    // Per-task cleanup deletes a work file as soon as the task consuming it has
    // finished, which is exactly what -resume needs in order to restart.
    if (!Flags.on(params.keep_intermediates) && workflow.resume) {
        log.warn "-resume with keep_intermediates=false: work files are deleted as soon as " +
                 "they are consumed, so cached tasks whose inputs are gone will re-run. " +
                 "Use --keep_intermediates true for a run you intend to resume."
    }

    if (!(params.bam_index in ['csi', 'bai'])) {
        error "--bam_index must be one of: csi, bai (got '${params.bam_index}')"
    }
    if (!(params.fragment_index in ['csi', 'tbi'])) {
        error "--fragment_index must be one of: csi, tbi (got '${params.fragment_index}')"
    }
    def normalizations = ['RPGC', 'CPM', 'BPM', 'RPKM', 'None']
    if (!(params.bigwig_normalization in normalizations)) {
        error "--bigwig_normalization must be one of: ${normalizations.join(', ')} (got '${params.bigwig_normalization}')"
    }

    ['split_outputs', 'map_only_included_chromosomes'].each { name ->
        def value = params[name]
        if (value instanceof Collection || !(value.toString().trim().toLowerCase() in
                ['true', 'false', 'yes', 'no', 'on', 'off', '1', '0'])) {
            error "--${name} must be true or false (got ${value})"
        }
    }
    if (Flags.on(params.map_only_included_chromosomes) &&
        !Flags.list(params.include_chromosomes) && !Flags.list(params.exclude_chromosomes)) {
        log.warn "map_only_included_chromosomes: include_chromosomes and exclude_chromosomes " +
                 "are both empty, so every contig is included and the whole reference is used."
    }

    if (!(params.range_records.toString().isLong() && (params.range_records as long) >= 1)) {
        error "--range_records must be a whole number of 1 or more (got ${params.range_records})"
    }

    if (!(params.adapter_scan_reads.toString().isLong() && (params.adapter_scan_reads as long) >= 0)) {
        error "--adapter_scan_reads must be a number of reads, 0 to skip the scan (got ${params.adapter_scan_reads})"
    }

    // Every output is made per ligation mode, so an empty or misspelt list
    // would produce a run with no tracks, matrices or looms at all -- and
    // report success. Saying so beats an empty results directory.
    def known_modes = ['all', 'homotone', 'heterotone']
    def modes = Flags.list(params.ligation_modes)
    if (!modes || (modes - known_modes)) {
        error "--ligation_modes must be a list drawn from ${known_modes.join(', ')} (got ${params.ligation_modes})"
    }

    // --config takes either a ready samplesheet .csv or the .xlsx configuration
    // workbook(s) themselves; the xlsx path is converted and validated first,
    // which also generates the per-modality adapter configs.
    ch_input = channel.fromPath(input_path, checkIfExists: true)

    if (input_path.toString().toLowerCase().endsWith('.csv')) {
        // A samplesheet names its FASTQs itself, row by row.
        if (params.input) {
            log.warn "--input is ignored with a .csv --config: the samplesheet names its FASTQs"
        }
        ch_csv = ch_input
        ch_adapter_configs = channel.empty()
        ch_kit_record = channel.empty()
    }
    else {
        // Only what the converter reads is staged: each workbook, and the
        // FASTQ directories (gDNA/, cDNA/, gDNA_negative_control/) beside it
        // or under --input. Never the folder that holds them: Nextflow keys a
        // staged folder on its own modification time, which changes whenever
        // anything in it is created, removed or renamed -- .nextflow.log
        // rotating at every launch from the project folder, results/, a
        // clean-up -- and -resume would then re-run this task and, through its
        // new output files, every task after it. A workbook is keyed on the
        // file itself, so an edit to it is noticed; a FASTQ directory changes
        // only when FASTQs are added, removed or renamed.
        def modality_dirs = ['gDNA', 'cDNA', 'gDNA_negative_control']
        def data_root = params.input ? file(params.input, checkIfExists: true) : null
        if (data_root && !modality_dirs.any { name -> data_root.resolve(name).isDirectory() }) {
            error "--input ${data_root} has no ${modality_dirs.collect { name -> name + '/' }.join(' or ')} " +
                  "directory; --input is the directory that holds them"
        }
        // [items, layout]: every item is staged as in/<n>/<name>; layout says
        // which directory of the converter's view (libraries/<k>/ beside
        // workbook k, or data/ for --input) item n is linked into.
        ch_staged = ch_input.collect().map { workbooks ->
            // [item, where] pairs, in staging order
            def pairs = []
            workbooks.eachWithIndex { workbook, k ->
                def where = "libraries/${k + 1}".toString()
                pairs << [workbook, where]
                if (!data_root) {
                    pairs += modality_dirs.collect { name -> workbook.parent.resolve(name) }
                        .findAll { dir -> dir.isDirectory() }
                        .collect { dir -> [dir, where] }
                }
            }
            if (data_root) {
                pairs += modality_dirs.collect { name -> data_root.resolve(name) }
                    .findAll { dir -> dir.isDirectory() }
                    .collect { dir -> [dir, 'data'] }
            }
            [pairs.collect { pair -> pair[0] },
             pairs.withIndex().collect { pair, i -> [pair[1], i + 1] }]
        }
        // Not a parameter: the tag library is part of the pipeline, edited in
        // place at assets/tags/ rather than pointed at from a run command.
        SAMPLESHEET_FROM_XLSX(
            ch_staged,
            ch_input.map { workbook -> workbook.name }.collect(),
            channel.fromPath("${projectDir}/assets/tags/*_tags.csv", checkIfExists: true).collect(),
            data_root != null,
        )
        ch_csv = SAMPLESHEET_FROM_XLSX.out.csv
        // Published: they hold every DPM, TAG1, TAG2, TAG3 and LIGTAG sequence
        // the run used.
        ch_adapter_configs = SAMPLESHEET_FROM_XLSX.out.configs
        // Kit, kit version and tag library (with its checksum) of every library.
        ch_kit_record = SAMPLESHEET_FROM_XLSX.out.kit
    }

    // One entry per reference, each carrying its own GTF and blacklist:
    // genomes differ in what annotation they have, so those cannot be single
    // run-wide values. Resolution (names under reference_dir, explicit paths,
    // discovery inside a directory) lives in References.resolveGenomes so the
    // rules are unit-testable and stated once.
    def references = References.resolveGenomes(params)
    if (!references) {
        error "Supply --genomes (a name, a list, or a map) or --fasta"
    }
    def genome_names = references.collect { reference -> reference.name as String }

    ch_samplesheet = ch_csv
        // quote: the writer quotes any field with a comma (descriptions often have one)
        .splitCsv(header: true, quote: '"')
        .map { row ->
            // A workbook with samples side by side gives each its reference
            // (the "Genome(s)" row); its reads go straight there.
            def library_genome = row.genome?.trim() ?: null
            // The routes SPLIT_BY_GENOME will write for this library: genomes,
            // and 'hg38+mm10' hybrids for barnyard wells. Every genome a route
            // names must be a reference of the run. With one reference nothing
            // is routed: every read goes to it, whatever the workbook says.
            def routes = references.size() > 1 && row.routes?.trim() ? row.routes.trim().tokenize(' ') : []
            def named  = (routes + (library_genome ? [library_genome] : []))
                .collectMany { route -> route.tokenize('+') }.unique()
            def missing = named.findAll { genome -> !(genome in genome_names) }
            if (missing) {
                error "Sample '${row.sample}' names genome(s) ${missing.join(', ')}, which are not " +
                      "among --genomes (${genome_names.join(', ')}). Add them to --genomes."
            }
            def meta = [
                id            : "${row.sample}_${row.modality}",
                sample        : row.sample,
                experiment    : row.experiment,
                modality      : row.modality,
                single_cell   : row.isSingleCell?.toLowerCase() == 'true',
                library_genome: library_genome,
                routes        : routes,
            ]
            [ meta,
              file(row.adapterConfig, checkIfExists: true),
              [ file(row.R1, checkIfExists: true), file(row.R2, checkIfExists: true) ] ]
        }
        // Every library carries how many libraries its experiment has, per
        // genome and modality. The gathers that combine an experiment's
        // outputs -- cell whitelist, merged loom, MuData, collected statistics
        // -- need that count to release a genome as soon as it is complete,
        // rather than waiting for every genome of every library to finish. A
        // library with its own genome counts only there; one routed by barcode
        // reaches every genome. The workflow picks the genome's entry once the
        // reads have one.
        .toList()
        .flatMap { entries ->
            // One entry per library. A library sequenced on several lanes (or
            // sequenced again) comes as one row per FASTQ pair with the same
            // experiment, sample and modality: those are the same molecules --
            // in single cell the same cells -- so they become one library,
            // read as if its FASTQs were concatenated. reads is then
            // [[R1 of each lane], [R2 of each lane]], in the samplesheet's order.
            def rows = entries
                .groupBy { entry -> [entry[0].experiment, entry[0].sample, entry[0].modality] }
                .collect { key, lanes ->
                    def configs = lanes.collect { lane -> lane[1].toString() }.unique()
                    if (configs.size() > 1) {
                        error "Library ${key.join(' / ')} has ${lanes.size()} FASTQ pairs with " +
                              "different adapter configs (${configs.join(', ')}); its lanes must " +
                              "share one."
                    }
                    [ lanes[0][0] + [ lanes: lanes.size() ], lanes[0][1],
                      [ lanes.collect { lane -> lane[2][0] }, lanes.collect { lane -> lane[2][1] } ] ]
                }
            def metas = rows.collect { entry -> entry[0] }
            def libraries = metas
                .groupBy { meta -> meta.experiment }
                .collectEntries { experiment, group ->
                    [ experiment, genome_names.collectEntries { genome ->
                        [ genome, group.findAll { meta -> !meta.library_genome || genome in meta.library_genome.tokenize('+') }
                                       .countBy { meta -> meta.modality } ] } ] }
            // A library's own files are named <experiment>, as they always
            // have been -- or <experiment>__<sample> once an experiment has
            // several libraries of one modality, which would otherwise all
            // write the same names.
            def per_modality = metas.countBy { meta -> [meta.experiment, meta.modality] }
            rows.collect { entry ->
                def meta = entry[0]
                def shared = per_modality[[meta.experiment, meta.modality]] > 1
                [ meta + [ libraries_by_genome: libraries[meta.experiment],
                           library: shared ? "${meta.experiment}__${meta.sample}".toString()
                                           : meta.experiment ] ] + entry.tail() }
        }


    references.each { reference ->
        // The index cache is named here rather than left implicit: it is the
        // one directory the pipeline writes to outside outdir and workDir, and
        // because it is keyed by genome name, a stale index there is otherwise
        // silent. Deleting the directory is how you force a rebuild.
        def cache = References.indexCache(params, reference.name as String)
        log.info "genome '${reference.name}': ${reference.fasta}" +
                 (reference.gtf ? "\n         gtf: ${reference.gtf}" : "\n         gtf: none") +
                 (reference.blacklist ? "\n         blacklist: ${reference.blacklist}"
                                      : "\n         blacklist: none") +
                 (cache ? "\n         index cache: ${cache}\n"
                        : "\n         index cache: off -- indexes rebuild into the work directory\n")
    }

    // More than one reference means reads are routed to their own genome
    // before alignment. Derived rather than configured: a flag that disagreed
    // with the reference count would map reads against the wrong genome.
    def split_by_genome = references.size() > 1

    // cDNA needs annotation. Computed here, where the references are a plain
    // list, because a channel cannot answer "does any genome have a GTF" in
    // time to decide whether the STAR branch exists at all.
    def any_gtf = references.any { reference -> reference.gtf }
    if (!any_gtf && params.gtf) {
        log.warn "--gtf was given but no reference resolved one; the cDNA branch stays off."
    }

    ch_genomes = channel.fromList(
        references.collect { reference ->
            [ reference.name as String,
              file(reference.fasta, checkIfExists: true),
              reference.gtf       ? file(reference.gtf, checkIfExists: true)       : [],
              reference.blacklist ? file(reference.blacklist, checkIfExists: true)
                                  : file("${projectDir}/assets/NO_BLACKLIST") ]
        }
    )

    EPIDEX(
        ch_genomes,
        ch_samplesheet,
        split_by_genome,
        any_gtf,
    )

    //
    // A record of what was run, written as a process so it is published like
    // everything else and regenerated on a resume. params.json holds the
    // RESOLVED settings -- every default the run actually used, not only what
    // was typed on the command line -- together with the FASTQs they were
    // applied to.
    //
    // The FASTQ paths are NOT a parameter -- they are discovered in the
    // --input directory (or beside the workbook), one pair per modality -- so
    // they have to be collected from the samplesheet channel rather than read
    // out of params.
    ch_manifest_rows = ch_samplesheet
        .flatMap { meta, _config, reads ->
            // reads: [[R1 of each lane], [R2 of each lane]]
            reads.withIndex().collectMany { files, mate ->
                files.collect { fastq ->
                    [ sample  : "${meta.sample}",
                      modality: "${meta.modality}",
                      mate    : "R${mate + 1}",
                      path    : "${fastq}" ]
                }
            }
        }
        .collect()
        .ifEmpty([])
        .map { rows -> rows.sort { row -> "${row.sample}${row.modality}${row.mate}${row.path}" } }

    ch_manifest_json = ch_manifest_rows.map { rows ->
        groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson([
            pipeline: [
                name    : workflow.manifest.name,
                version : workflow.manifest.version,
                revision: "${workflow.revision}",
                commitId: "${workflow.commitId}",
            ],
            run: [
                runName    : workflow.runName,
                sessionId  : "${workflow.sessionId}",
                start      : "${workflow.start}",
                profile    : workflow.profile,
                commandLine: workflow.commandLine,
                launchDir  : "${workflow.launchDir}",
                workDir    : "${workflow.workDir}",
                nextflow   : "${nextflow.version}",
                container  : "${workflow.containerEngine}",
            ],
            // The reads this run actually consumed, in the manifest itself so
            // it stands alone as a record.
            inputs: rows,
            params: params.findAll { key, _value -> !key.contains('-') }
                          .collectEntries { key, value -> [key, "${value}"] },
        ]))
    }

    RUN_MANIFEST(ch_manifest_json)

    //
    // The report's heavy pieces (modules/report_prep): one task per genome
    // and kind, once every output of that kind exists, so the onComplete
    // render mostly assembles. Only what the render will read: split BAMs
    // are published only with split_outputs (the presets' data rides along
    // with them, for their contigs).
    //
    if (Flags.on(params.make_report)) {
        def split = Flags.on(params.split_outputs)
        def as_list = { item -> (item instanceof List) ? item : [item] }
        ch_split = split ? EPIDEX.out.epitope_bams : channel.empty()
        // Grouped per source before mixing: groupTuple emits when its input
        // closes, so grouping the mixed channel would hold the split BAMs'
        // task back until the last bigWig.
        def task_of = { key, single_cell, files -> [ key[0], key[1], single_cell.any { sc -> sc }, files.flatten() ] }
        ch_prep = ch_split
            .map { meta, bam, index -> [ [meta.genome, 'split_bam'], meta.single_cell, [bam, index] ] }
            .groupTuple()
            .map(task_of)
            .mix(
                EPIDEX.out.fragments
                    .map { meta, table, index -> [ [meta.genome, 'fragments'], true, [table, index] ] }
                    .groupTuple()
                    .map(task_of),
                EPIDEX.out.bigwig
                    .map { meta, bigwigs -> [ [meta.genome, 'bigwig'], meta.single_cell, as_list.call(bigwigs) ] }
                    .groupTuple()
                    .map(task_of))
        ch_report_cache = REPORT_PREP(ch_prep, params.report_settings ?: '').cache
    }
    else {
        ch_report_cache = channel.empty()
    }

    // Runs once publishing has finished, which is the only point at which the
    // results directory is complete. Registered from here rather than at script
    // level because the strict Nextflow 26 parser allows no statements
    // alongside script declarations, and the metadata has to be captured into a
    // local first: inside the handler's own scope `workflow` resolves to null.
    def run = workflow
    // params, like workflow, resolves to null inside the handler's own scope.
    def notify_ok   = params.email
    def notify_fail = params.email_on_fail ?: params.email
    // Read here: params is not visible inside the onComplete handler.
    def prune_work = !Flags.on(params.keep_intermediates)
    // The QC report, rendered from the finished results directory in the run's
    // own image: a Slurm job of its own on a cluster, in place otherwise.
    def report_opts = Flags.on(params.make_report) ? [
        outdir   : params.outdir,
        notebooks: params.notebooks_dir,
        settings : params.report_settings,
        cpus     : params.report_cpus,
        memory   : params.report_memory,
        time     : params.report_time,
        // The report cache goes once the render has succeeded, unless the
        // run keeps its intermediates (then `epidex report` re-renders fast).
        keep_cache: Flags.on(params.keep_intermediates),
        engine   : workflow.containerEngine,
        image    : params.container_image,
        binds    : Flags.list(params.container_binds) + [params.reference_dir, params.input],
        queue    : params.slurm_queue,
        executor : (workflow.profile ?: '').tokenize(',').contains('slurm') ? 'slurm' : 'local',
    ] : null
    workflow.onComplete {
        def reclaimed = Cleanup.summary()
        if (reclaimed) {
            log.info reclaimed
        }
        // Nextflow's own closing line ("[FAILED] completed=616 failed=6") counts
        // every failed task *attempt*, including those whose retry succeeded,
        // and it is printed after this handler, so it cannot be changed from
        // here. State the run's real outcome, and say why the line below may
        // disagree.
        def failed = run.stats.failedCount ?: 0
        if (run.success) {
            // The leading newline: Nextflow's plain console runs consecutive
            // messages together, and this one should stand on its own line.
            log.info "\nRun SUCCEEDED: ${run.stats.succeedCount} task(s) completed" +
                (failed ? "; ${failed} attempt(s) failed and were retried successfully. " +
                          "Nextflow's closing line counts those attempts and may read [FAILED]: " +
                          "the run did not fail." : ".")
        }
        else {
            log.info "\nRun FAILED: ${run.errorMessage ?: 'see the first ERROR above'}"
        }
        if (run.success) {
            def restamped = Outputs.restampIndexes(run.outputDir)
            if (restamped) {
                log.info "Re-stamped ${restamped} published index file(s) to postdate the data they index."
            }
            // Nextflow's cleanup removes each task directory but not its
            // work/ab/ parent; this removes the empty ones this run used.
            if (prune_work) {
                Cleanup.pruneEmptyAtExit(run.start)
            }
            if (report_opts) {
                log.info Report.launch(report_opts)
            }
        }

        // The one thing the pipeline deliberately does over the network, and
        // only when asked. A mail server that is down or misconfigured must not
        // turn a finished run into a failed one, hence the catch.
        def recipient = run.success ? notify_ok : notify_fail
        if (recipient) {
            try {
                sendMail(
                    to: recipient,
                    subject: "[${run.manifest.name}] ${run.runName} ${run.success ? 'completed' : 'FAILED'}",
                    body: Notify.report(run),
                )
            }
            catch (Exception problem) {
                log.warn "Could not send the completion mail to ${recipient}: ${problem.message}"
            }
        }
    }

    publish:
    tagged           = EPIDEX.out.tagged_bam
    bigwig           = EPIDEX.out.bigwig
    mappability      = EPIDEX.out.mappability
    mappability_stats = EPIDEX.out.mappability_stats
    fragments        = EPIDEX.out.fragments
    fragment_store   = EPIDEX.out.fragment_store
    h5ad             = EPIDEX.out.h5ad
    h5mu             = EPIDEX.out.h5mu
    loom             = EPIDEX.out.loom
    mtx              = EPIDEX.out.mtx

    // Per-sample/per-epitope derivatives: opt-in, because they multiply with
    // samples x epitopes x ligation modes and every one of them is a view of
    // reads already present in the tagged BAM. The fragment files and h5ad
    // follow split_outputs inside the workflow.
    split_bams       = Flags.on(params.split_outputs) ? EPIDEX.out.epitope_bams : channel.empty()
    split_looms      = EPIDEX.out.split_looms

    tag_stats        = EPIDEX.out.tag_stats
    rescue_stats     = EPIDEX.out.rescue_stats
    cells            = EPIDEX.out.cells
    cell_counts      = EPIDEX.out.cell_counts
    digest           = EPIDEX.out.digest
    profile_od       = EPIDEX.out.profile_od
    profile_motifs   = EPIDEX.out.profile_motifs
    barnyard_cells   = EPIDEX.out.barnyard_cells
    barnyard_stats   = EPIDEX.out.barnyard_stats
    manifest_json    = RUN_MANIFEST.out.json
    fragment_lengths = EPIDEX.out.fragment_lengths
    demux_stats      = EPIDEX.out.demux_stats
    genome_stats     = EPIDEX.out.genome_stats
    epitope_stats    = EPIDEX.out.epitope_stats
    cell_stats       = EPIDEX.out.cell_stats
    fragment_stats   = EPIDEX.out.fragment_stats
    fragment_store_stats = EPIDEX.out.fragment_store_stats
    tile_stats       = EPIDEX.out.tile_stats
    gene_stats       = EPIDEX.out.gene_stats
    loom_stats       = EPIDEX.out.loom_stats
    readstats        = EPIDEX.out.readstats
    read_fate        = EPIDEX.out.read_fate
    library_depth    = EPIDEX.out.library_depth
    adapter_scan     = EPIDEX.out.adapter_scan
    clip_offsets     = EPIDEX.out.clip_offsets
    versions         = EPIDEX.out.versions
    adapter_configs  = ch_adapter_configs
    report_cache     = ch_report_cache
    kit_record       = ch_kit_record

    // Trimming logs are diagnostics, not results. Publishing them is opt-in;
    // when it is off the channel is empty and nothing reaches the results dir.
    trim_logs        = Flags.on(params.publish_trimming_logs) ? EPIDEX.out.trim_log : channel.empty()
}

//
// Results layout: outs/<genome>/<output type>. Genome and modality are carried
// by the path or by a dotted qualifier on the merged BAMs, never repeated as
// "__"-separated filename fields, so a name is
// <experiment>__<sample>__<epitope>__<ligation>.
//
output {
    // -- outs: the actual results -----------------------------------------
    tagged      { path { meta, _bam, _index -> "outs/${meta.genome}/bam" } }
    split_bams  { path { meta, _bam, _index -> "outs/${meta.genome}/bam/split" } }
    bigwig      { path { meta, _f     -> "outs/${meta.genome}/bigwig" } }
    // Keyed by genome name, not by a meta map: mappability is a property of
    // the reference and the read length, not of any sample mapped to it.
    mappability { path { genome, _f -> "outs/${genome}/bigwig" } }
    mappability_stats { path { _genome, _f -> "statistics" } }
    fragments   { path { meta, _t, _i -> "outs/${meta.genome}/fragments" } }
    // The fragment stores (one parquet pair per library and genome) sit beside
    // the other formats, apart from the per-sample fragment files: they are the
    // input for re-analysis, not a per-epitope view.
    fragment_store { path { meta, _f, _c -> "outs/${meta.genome}/stores" } }
    h5ad        { path { meta, _f     -> "outs/${meta.genome}/h5ad" } }
    h5mu        { path { meta, _f     -> "outs/${meta.genome}/h5mu" } }
    loom        { path { meta, _f     -> "outs/${meta.genome}/loom" } }
    split_looms { path { meta, _f     -> "outs/${meta.genome}/loom/split" } }
    mtx         { path { meta, _f     -> "outs/${meta.genome}/mtx" } }

    // -- statistics --------------------------------------------------------
    tag_stats        { path { _meta, _f -> 'statistics' } }
    readstats        { path { _meta, _f -> 'statistics' } }
    read_fate        { path { _meta, _f -> 'statistics/read_fate' } }
    fragment_lengths { path { _meta, _f -> 'statistics/fragment_lengths' } }
    demux_stats      { path { _meta, _f -> 'statistics/demultiplexing' } }
    genome_stats     { path { _meta, _f -> 'statistics/genome_split' } }
    // One per chunk: how many pairs looked trans, how many had a free cis
    // reading, and how many of those survived rescue_min_margin. Without this
    // the only record of what the rescue did lives in a work directory that
    // a successful run deletes.
    rescue_stats     { path { _meta, _f -> 'statistics/cis_rescue' } }
    // The barcodes every matrix in the run was built from. Computed already
    // and handed to each matrix builder; published so the same set can be
    // applied downstream instead of re-derived with a different threshold.
    cells            { path { meta, _f -> "outs/${meta.genome}/cells" } }
    // Every barcode's counts by sample, epitope and whether a matrix holds
    // them: the input for cell calling beyond the fixed threshold.
    cell_counts      { path { meta, _f -> "statistics/cells/${meta.genome}" } }
    // A property of the reference and the enzymes, not of the library, so it
    // sits beside the reference-level outputs rather than under statistics/.
    digest           { path { _meta, _f -> 'reference' } }
    profile_od       { path { _meta, _f -> 'statistics/chemistry' } }
    profile_motifs   { path { _meta, _f -> 'statistics/chemistry' } }
    // Barnyard wells: the species call of every barcode (and per epitope),
    // with the per-library summary and the alignment split it came from.
    barnyard_cells   { path { _meta, _f -> 'statistics/barnyard' } }
    barnyard_stats   { path { _meta, _f -> 'statistics/barnyard' } }
    manifest_json    { path { _f -> 'pipeline_info' } }
    epitope_stats    { path { _meta, _f -> 'statistics/split_by_epitope' } }
    // Per genome, like the loom statistics: the whitelist is named for the
    // experiment and the modality only, so two references would otherwise
    // write the same filename into one directory.
    cell_stats       { path { meta, _f  -> "statistics/cells/${meta.genome}" } }
    fragment_stats   { path { _meta, _f -> 'statistics/fragments' } }
    fragment_store_stats { path { _meta, _f -> 'statistics/fragments' } }
    tile_stats       { path { _meta, _f -> 'statistics/matrices' } }
    gene_stats       { path { _meta, _f -> 'statistics/matrices' } }
    loom_stats       { path { meta, _f  -> "statistics/loom/${meta.genome}" } }
    library_depth    { path { _meta, _f -> 'statistics/library_depth' } }
    adapter_scan     { path { _meta, _f -> 'statistics/adapters' } }
    // The adapter each mate carries beyond its layout, measured per library
    // and genome, with the oD histogram it was read from.
    clip_offsets     { path { _meta, _f -> 'statistics/adapter_clip' } }

    // -- diagnostics -------------------------------------------------------
    versions         { path { _f        -> 'pipeline_info' } }
    // The staged files already sit in an adapter_configs/ directory, whose
    // relative path the publisher preserves; naming it again nests it twice.
    adapter_configs  { path { _f        -> 'pipeline_info' } }
    // The report's precomputed pieces (REPORT_PREP), already under a
    // report_cache/ path the publisher preserves. Removed after a successful
    // render unless keep_intermediates.
    report_cache     { path { _f        -> '.' } }
    kit_record       { path { _f        -> 'pipeline_info' } }
    trim_logs        { path { _meta, _f -> 'adapter_trimming' } }
}
