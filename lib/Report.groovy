/**
 * The run's report, rendered once the results directory is complete.
 *
 * Started from workflow.onComplete rather than as a process: the report reads
 * the published results (statistics, tracks, split BAMs, matrices), and the
 * completion handler is the one point at which publishing has finished. A
 * process would have to stage every one of those files, or race the publisher.
 *
 * It runs in the pipeline's own image, which carries R and the notebook's
 * packages. On Slurm it is one job of its own, so the head job does not have
 * to hold the report's memory; locally it runs before Nextflow exits.
 */
class Report {

    // Defaults for the report job; params report_cpus/report_memory/report_time
    // override them. report_memory 'auto' (the default) sizes the job from the
    // run's reads, see autoMemory.
    static final int CPUS = 4
    static final String TIME = '4:00:00'

    // report_memory 'auto': BASE_GB plus GB_PER_MILLION per million reads of
    // the largest report, within FLOOR_GB and CAP_GB. See autoMemory.
    static final double BASE_GB = 16
    static final double GB_PER_MILLION = 0.1
    static final long FLOOR_GB = 16
    static final long CAP_GB = 256

    /**
     * Start the render. Returns a line for the log; failures are reported, not
     * thrown, so a report that cannot start never turns a finished run into a
     * failed one.
     */
    static String launch(Map opts) {
        def outdir = new File(opts.outdir as String).canonicalPath
        def notebooks = new File(opts.notebooks as String)
        def script = new File(notebooks, 'render.R')
        if (!script.exists()) {
            return "Report: ${script} not found, so no report was rendered (set --notebooks_dir)."
        }
        def reportDir = new File(outdir, 'report')
        reportDir.mkdirs()
        def log = new File(reportDir, 'render.log')

        // UTF-8 explicitly: the report writes micro signs, dashes and box characters,
        // and a host locale passed into the container may be Latin-1.
        def render = ['env', 'LANG=C.UTF-8', 'LC_ALL=C.UTF-8', 'Rscript', script.canonicalPath, '--run-dir', outdir]
        if (opts.settings) {
            render += ['--settings', new File(opts.settings as String).canonicalPath]
        }
        def command = wrap(render, opts, [outdir, script.canonicalPath, opts.settings])
        // The cache the REPORT_PREP tasks filled. Once every report has
        // rendered only its tornado data goes (bigWigs and matrices, tens of
        // GB); the section and figure caches stay (well under a GB), so
        // `epidex report` after a Report-sheet change stays fast. Nothing is
        // removed after a failure, when the cache is what makes the next
        // attempt fast.
        def cache = new File(new File(outdir, 'report_cache'), 'tornado')
        def keepCache = opts.keep_cache as boolean

        try {
            if (opts.executor == 'slurm') {
                def memory = (!opts.memory || opts.memory.toString() == 'auto') ? autoMemory(outdir) : opts.memory.toString()
                def sbatch = ['sbatch', '--parsable', '--job-name', 'epidex-report',
                              '--cpus-per-task', "${opts.cpus ?: CPUS}", '--mem', memory,
                              '--time', (opts.time ?: TIME) as String,
                              '--output', log.path]
                if (opts.queue) {
                    sbatch += ['--partition', opts.queue as String]
                }
                def job = command.collect { word -> quote(word) }.join(' ')
                if (!keepCache) {
                    job += " && rm -rf ${quote(cache.path)}"
                }
                sbatch += ['--wrap', job]
                def proc = sbatch.collect { word -> word.toString() }.execute()
                def out = new StringBuilder(), err = new StringBuilder()
                proc.waitForProcessOutput(out, err)
                return proc.exitValue() == 0
                    ? "Report: rendering in Slurm job ${out.toString().trim()} (${memory}) -> ${reportDir}/ (log: ${log})"
                    : "Report: sbatch failed (${err.toString().trim()}); render it by hand with:\n  ${command.join(' ')}"
            }
            def builder = new ProcessBuilder(command as List<String>)
            builder.redirectErrorStream(true)
            builder.redirectOutput(log)
            def code = builder.start().waitFor()
            if (code == 0 && !keepCache) {
                cache.deleteDir()
            }
            return code == 0
                ? "Report: written to ${reportDir}/"
                : "Report: rendering failed (exit ${code}); see ${log}"
        }
        catch (Exception problem) {
            return "Report: could not start (${problem.message}); render it by hand with:\n  ${command.join(' ')}"
        }
    }

    /**
     * The report job's memory for report_memory 'auto'.
     *
     * Reports are rendered one per reference, one after another, so the
     * largest sets the peak; its size follows its reads (the cell tables,
     * read-fate and per-cell statistics the report holds grow with them). The
     * tornado plots do not add to it: they work within half of whatever
     * memory the job has (tornado_memory_gb), taking longer in less.
     *
     * Measured (whole job, 8 CPUs): 1M-read test 3.9 GB; a two-genome library: hg38
     * (212M reads) 13 GB; mm10 (237M, every region of nine sets in its
     * tornado plots, matrices from scratch) completed in a 32 GB job but used
     * all of it, so 16 + 0.1 x 237 = 40 GB.
     */
    static String autoMemory(String outdir) {
        long reads = largestReport(outdir)
        double gb = BASE_GB + GB_PER_MILLION * reads / 1e6
        long rounded = (long) (Math.ceil(gb / 4) * 4)
        return "${Math.max(FLOOR_GB, Math.min(CAP_GB, rounded))}G"
    }

    /**
     * Reads of the reference with the most, from the libraries' tag
     * statistics (statistics/<library>__<modality>__<genome>.tagstats.yaml,
     * each library's `reads:` line). 0 when there are none.
     */
    static long largestReport(String outdir) {
        Map<String, Long> perGenome = [:]
        def files = new File(outdir, 'statistics').listFiles()?.findAll { it.name.endsWith('.tagstats.yaml') } ?: []
        files.each { file ->
            def genome = file.name.replaceFirst(/\.tagstats\.yaml$/, '').split('__').last()
            long total = 0
            file.eachLine { line ->
                def m = line =~ /^    reads: (\d+)\s*$/
                if (m.find()) {
                    total += m.group(1) as long
                }
            }
            perGenome[genome] = (perGenome[genome] ?: 0L) + total
        }
        return perGenome ? perGenome.values().max() : 0L
    }

    /** The render command inside the run's container, with its paths bound. */
    static List<String> wrap(List<String> render, Map opts, List paths) {
        def engine = opts.engine as String
        def image = opts.image as String
        if (!engine || !image) {
            return render.collect { word -> word.toString() }
        }
        def roots = (paths + (opts.binds as List ?: []))
            .findAll { it }
            .collect { new File(it as String).canonicalPath }
            .collect { '/' + it.split('/').findAll { part -> part }.first() }
            .unique()
        if (engine == 'docker') {
            def uid = ['id', '-u'].execute().text.trim()
            def gid = ['id', '-g'].execute().text.trim()
            return (['docker', 'run', '--rm', '-u', "${uid}:${gid}"] +
                roots.collectMany { root -> ['-v', "${root}:${root}"] } + [image] + render)
                .collect { word -> word.toString() }
        }
        return ([engine, 'exec'] + roots.collectMany { root -> ['-B', root] } + [image] + render)
            .collect { word -> word.toString() }
    }

    static String quote(String word) {
        return word ==~ /[A-Za-z0-9_.\/:=+,-]+/ ? word : "'" + word.replace("'", "'\\''") + "'"
    }
}
