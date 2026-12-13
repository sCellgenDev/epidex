/*
 * Reference resolution helpers.
 *
 * Kept out of the workflow body so the logic is unit-testable and the same
 * rules apply wherever a genome is resolved.
 */
class References {

    /**
     * Epitope label the tagger writes for transcriptome fragments, which carry
     * no antibody barcode. It is what marks a split BAM as RNA rather than an
     * epitope, and it names the 'rna' loom layer and h5mu modality.
     */
    static final String RNA_LABEL = 'RNA'

    /**
     * Key for the merged, per-genome containers (h5mu, epi/rna looms).
     *
     * Modality is deliberately absent: one object holds both the epitope
     * modalities and the RNA one, so keying on it would split them apart.
     */
    static Map mergedKey(Map meta) {
        return [
            id        : "${meta.experiment}__${meta.genome}".toString(),
            stem      : meta.experiment.toString(),
            experiment: meta.experiment,
            genome    : meta.genome,
        ]
    }

    /**
     * Resolve the blacklist for one genome.
     *
     * `blacklist` may be:
     *   null            - no blacklist anywhere
     *   a path (String) - the same blacklist for every genome
     *   a Map           - keyed by genome name, and allowed to be shorter than
     *                     the genomes map. A genome with no entry gets none,
     *                     which is not an error: downstream steps simply omit
     *                     --blackListFileName for it.
     *
     * Returns null when no blacklist applies.
     */
    static Object resolveBlacklist(Object blacklist, String genomeName) {
        if (blacklist == null) {
            return null
        }
        if (blacklist instanceof Map) {
            def entry = blacklist.get(genomeName)
            return (entry == null || entry.toString().trim().isEmpty()) ? null : entry
        }
        def text = blacklist.toString().trim()
        return text.isEmpty() ? null : text
    }

    /**
     * Genomes that are configured but have no blacklist, so the run log can say
     * so explicitly rather than silently skipping the filter.
     */
    static List<String> genomesWithoutBlacklist(Object blacklist, Map genomes) {
        if (!genomes) {
            return []
        }
        return genomes.keySet().findAll { resolveBlacklist(blacklist, it as String) == null } as List
    }

    // -- genome resolution -------------------------------------------------

    /** Extensions searched inside a reference directory, in preference order. */
    static final List<String> FASTA_GLOBS     = ['*.fa.gz', '*.fasta.gz', '*.fa', '*.fasta']
    // A GTF is preferred; a GFF3 is converted to one on first use (GFF_TO_GTF).
    static final List<String> GTF_GLOBS       = ['*.gtf.gz', '*.gtf', '*.gff3.gz', '*.gff3', '*.gff.gz', '*.gff']
    // A zip archive holding one BED is read as is (epidex.core.open_bed).
    static final List<String> BLACKLIST_GLOBS = ['*blacklist*.bed.gz', '*blacklist*.bed', '*blacklist*.zip']

    /** Whether an annotation is GFF (converted to GTF before use) rather than GTF. */
    static boolean isGff(Object annotation) {
        return annotation && (annotation.toString() ==~ /(?i).*\.gff3?(\.gz)?$/)
    }

    /**
     * Resolve `params.genomes` into one entry per reference.
     *
     * Accepted forms, all of which say how many references a run uses -- which
     * is also what decides whether reads are split by genome, so there is no
     * separate flag to keep in step with it:
     *
     *   'mm10'                      one name, looked up under reference_dir
     *   'hg38,mm10'                 two names
     *   ['hg38', 'mm10']            the same as a list
     *   [hg38: '/refs/hg38']        explicit directory per name
     *   [hg38: '/refs/hg38.fa.gz']  explicit fasta per name
     *   '/refs/GRCm39.fa.gz'        a bare path: one unnamed reference
     *   null, with params.fasta     the degenerate single-reference case
     *
     * A name is resolved to `<reference_dir>/<name>/`, and the fasta, GTF and
     * blacklist are discovered inside it. That is the whole convention: adding
     * a genome means adding a directory, not editing a config.
     *
     * Returns a list of maps with keys name, fasta, gtf, blacklist (the last
     * two possibly null).
     */
    /**
     * Where a genome's built aligner indexes live, or null when caching is off.
     *
     * Indexes depend only on the reference, never on the reads, so they belong
     * beside the reference rather than inside a work directory that gets
     * deleted between runs. A mouse STAR index is 27 minutes and 35 GB; paying
     * that once per genome instead of once per run is the difference between
     * an annoyance and a reason not to use a large reference at all.
     *
     * It doubles as the place to drop a hand-built index: Nextflow's storeDir
     * skips the build entirely when the outputs are already there, which is
     * the only workable route for a genome too big to index inside a job.
     *
     * Keyed by genome name alone. That is a deliberate trade: a content hash
     * would be safe against a swapped FASTA but would make the path
     * unguessable, and an unguessable path cannot be populated by hand.
     */
    static String indexCache(Map params, String genome) {
        def configured = params.index_dir
        if (configured == false || configured == 'false') {
            return null
        }
        def root = configured ?: params.reference_dir
        if (!root) {
            return null
        }
        return "${root}/${genome}/index"
    }

    /** A named subdirectory of a genome's index cache, or null when off. */
    static String indexCache(Map params, String genome, String subpath) {
        def root = indexCache(params, genome)
        return root ? "${root}/${subpath}" : null
    }

    /**
     * Whether alignment uses a reference cut down to the chromosome selection.
     *
     * Only when asked for, and only when there is something to leave out: with
     * no include or exclude list the selection is every contig, and a copy of
     * the whole reference would be built for nothing.
     */
    static boolean restrictsMapping(Map params) {
        return Flags.on(params.map_only_included_chromosomes) &&
            (Flags.list(params.include_chromosomes) || Flags.list(params.exclude_chromosomes))
    }

    /**
     * Where the artifacts alignment depends on are cached: the index cache
     * itself, or a subdirectory of it for a restricted reference.
     *
     * A minimap2 index or STAR index built from a subset of the contigs is a
     * different artifact from the full one, and storeDir decides to skip a
     * build by the output path alone -- so each selection gets its own
     * directory, named by a digest of the include and exclude lists (the
     * lists themselves are written beside it, in contigs.txt's directory).
     */
    static String mappingCache(Map params, String genome, String subpath = null) {
        def root = indexCache(params, genome)
        if (!root) {
            return null
        }
        def base = restrictsMapping(params) ? "${root}/${selectionSignature(params)}" : root
        return subpath ? "${base}/${subpath}" : base
    }

    /** restricted_<8 hex>: the include and exclude lists, order ignored. */
    static String selectionSignature(Map params) {
        def text = "include=${Flags.list(params.include_chromosomes).sort().join(',')};" +
                   "exclude=${Flags.list(params.exclude_chromosomes).sort().join(',')}"
        def digest = java.security.MessageDigest.getInstance('MD5').digest(text.getBytes('UTF-8'))
        return "restricted_${digest.encodeHex().toString().take(8)}"
    }

    /**
     * Directory name for a cut-site cache, naming the motifs it was built for.
     *
     * The cache is only valid for one motif set, and storeDir decides to skip a
     * build by looking for the output path alone. Putting the motifs in the
     * path is what makes changing --restriction_motifs rebuild rather than
     * silently reuse an index of the wrong enzymes.
     */
    static String motifSignature(Object motifs) {
        def list = (motifs instanceof Collection)
            ? ((Collection) motifs).collect { it.toString().trim().toUpperCase() }
            : motifs.toString().split(',').collect { it.trim().toUpperCase() }
        return list.findAll { it }.sort().join('-')
    }

    static List<Map> resolveGenomes(Map params) {
        def entries = genomeEntries(params.genomes)
        if (!entries) {
            if (!params.fasta) {
                return []
            }
            entries = [[name: params.default_genome_name as String, source: params.fasta]]
        }
        return entries.collect { entry -> resolveOne(entry, params) }
    }

    /** Normalise the many shapes of params.genomes into [name, source] pairs. */
    private static List<Map> genomeEntries(Object genomes) {
        if (genomes == null) {
            return []
        }
        if (genomes instanceof Map) {
            return ((Map) genomes).collect { name, source -> [name: name as String, source: source] }
        }
        def items = (genomes instanceof Collection)
            ? ((Collection) genomes).collect { it.toString().trim() }
            : genomes.toString().split(',').collect { it.trim() }
        items = items.findAll { it }
        return items.collect { item -> [name: looksLikePath(item) ? null : item, source: item] }
    }

    /** A reference given as a path is used as-is; a bare word is a name. */
    private static boolean looksLikePath(String value) {
        return value.contains('/') || value ==~ /(?i).*\.(fa|fasta)(\.gz)?$/
    }

    private static Map resolveOne(Map entry, Map params) {
        String name = entry.name
        Object source = entry.source

        // A map value may itself spell out the files.
        if (source instanceof Map) {
            def given = (Map) source
            return [ name     : name,
                     fasta    : required(given.fasta, name, 'fasta'),
                     gtf      : given.gtf,
                     blacklist: given.blacklist ?: resolveBlacklist(params.blacklist, name) ]
        }

        String path = source == null ? null : source.toString()
        if (path == null || !looksLikePath(path)) {
            // A bare name: it lives under reference_dir, by convention.
            String root = params.reference_dir
            if (!root) {
                throw new IllegalArgumentException(
                    "genome '${name}' is a name, not a path, so --reference_dir must be set " +
                    "(it is where <reference_dir>/${name}/ is looked for)")
            }
            path = "${root}/${name ?: path}"
        }

        File target = new File(path)
        if (target.isDirectory()) {
            return fromDirectory(name ?: target.name, target, params)
        }
        return [ name     : name ?: (params.default_genome_name as String),
                 fasta    : path,
                 gtf      : params.gtf,
                 blacklist: resolveBlacklist(params.blacklist, name) ]
    }

    /**
     * Discover a reference inside its own directory.
     *
     * Deliberately strict: exactly one FASTA and at most one GTF or blacklist.
     * Guessing between candidates would be the kind of failure that only shows
     * up as wrong coordinates much later, so ambiguity is an error that names
     * what it found.
     */
    private static Map fromDirectory(String name, File directory, Map params) {
        def fasta = onlyMatch(directory, FASTA_GLOBS, name, 'FASTA')
        if (!fasta) {
            throw new IllegalArgumentException(
                "genome '${name}': no FASTA in ${directory} (looked for ${FASTA_GLOBS.join(', ')})")
        }
        def gtf = params.gtf ?: onlyMatch(directory, GTF_GLOBS, name, 'GTF or GFF3')
        def blacklist = resolveBlacklist(params.blacklist, name)
            ?: onlyMatch(directory, BLACKLIST_GLOBS, name, 'blacklist')
        return [name: name, fasta: fasta, gtf: gtf, blacklist: blacklist]
    }

    /** The single file matching any of `globs`, or null; several is an error. */
    private static String onlyMatch(File directory, List<String> globs, String name, String what) {
        for (String glob : globs) {
            def matcher = java.nio.file.FileSystems.default.getPathMatcher("glob:${glob}")
            def hits = (directory.listFiles() ?: [] as File[])
                .findAll { it.isFile() && matcher.matches(java.nio.file.Paths.get(it.name)) }
                .sort { it.name }
            if (hits.size() == 1) {
                return hits[0].absolutePath
            }
            if (hits.size() > 1) {
                throw new IllegalArgumentException(
                    "genome '${name}': ${hits.size()} ${what} files match '${glob}' in ${directory} " +
                    "(${hits.collect { it.name }.join(', ')}). Leave one, or name it explicitly.")
            }
        }
        return null
    }

    private static String required(Object value, String name, String what) {
        if (!value) {
            throw new IllegalArgumentException("genome '${name}': no ${what} given")
        }
        return value.toString()
    }
}
