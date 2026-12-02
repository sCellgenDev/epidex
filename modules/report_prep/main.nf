/**
 * The report's heavy pieces, computed while the run is still going
 * (notebooks/prep.R): one task per genome and kind of output, started once
 * every output of that kind for the genome exists.
 *
 *   split_bam  every split BAM's tornado track and matrices; bulk: read-based
 *              FRiPs. Also the presets' own data (reference bigWigs' matrices
 *              and correlation bins, reference BAMs' FRiPs), once per genome
 *   fragments  per-cell FRiP counts
 *   bigwig     correlation bins
 *
 * One task per kind rather than per file: a handful of jobs per genome
 * instead of one per output, which on the 1M test were 254 jobs spending most
 * of their 13 s starting R. Inside the task the files are worked on in
 * parallel, within the task's CPUs and memory.
 *
 * Everything goes to <outdir>/report_cache/, in the layout the render reads,
 * keyed by file content: what is computed here from staged copies is found
 * for the published files. The render computes whatever is missing, so a
 * failed or skipped task only costs time. Settings come from the Report
 * sheet (report_settings.yml), which the launcher writes before the run.
 */
process REPORT_PREP {
    tag "${genome} ${kind}"
    // Out of memory or time: retried with more, like every task. Anything
    // else is ignored rather than failing the run: the render computes
    // whatever is missing from the cache itself.
    // A first attempt that ran out of temp space is retried too, as in
    // conf/base.config: the retry puts its temporary files in the work directory.
    errorStrategy { (task.exitStatus in ((130..145) + 104 + Integer.MAX_VALUE) || (task.attempt == 1 && new File("${task.workDir}/.command.err").with { err -> err.exists() && err.text =~ /(?i)no space left on device|disk quota exceeded|errno 28\b|errno 122\b/ })) && task.attempt <= 2 ? 'retry' : 'ignore' }

    input:
    tuple val(genome), val(kind), val(single_cell), path(inputs, stageAs: 'inputs/*')
    val settings

    output:
    path('report_cache/**'), emit: cache, optional: true

    script:
    // Only the data files are computed on: the indexes are staged beside them.
    def primary = (inputs instanceof List ? inputs : [inputs]).findAll { input ->
        !(input.name ==~ /.*\.(csi|bai|tbi)$/) }
    def bin_size = groovy.json.JsonOutput.toJson(params.bin_size)
    """
    export LANG=C.UTF-8 LC_ALL=C.UTF-8
    Rscript ${params.notebooks_dir}/prep.R \\
        --kind ${kind} \\
        --genome ${genome} \\
        --settings '${settings ?: ''}' \\
        --cache-dir report_cache \\
        --threads ${task.cpus} \\
        --memory-gb ${task.memory ? task.memory.toGiga() : 4} \\
        --single-cell ${single_cell} \\
        --bin-size '${bin_size}' \\
        ${primary.collect { input -> "${input}" }.join(' ')}
    """
}
