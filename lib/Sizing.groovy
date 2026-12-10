/*
 * Resource estimates derived from the data, rather than constants that happen
 * to suit one reference.
 *
 * The previous pipeline hardcoded full-mouse-genome sizing everywhere, which
 * over-allocated by an order of magnitude on a chromosome subset and
 * under-allocated on anything larger. Every constant below is annotated with
 * the measurement it came from.
 */
class Sizing {


    /**
     * Compressed FASTQ bytes per read. Measured over the four bundled
     * libraries (150 bp, gzip): 64.9, 66.6, 69.7 and 75.1 bytes/read.
     * 70 sits in the middle; production files with longer instrument headers
     * run slightly higher, which makes the read estimate conservative (fewer
     * reads estimated => smaller chunks => more parallelism, never fewer
     * chunks than intended).
     */
    static final double FASTQ_BYTES_PER_READ = 70.0d

    /**
     * Bases per byte of bgzipped FASTA. Measured on the prepared references:
     * GRCm39 chr1 3.12, chr18+19 3.20, GRCh38 chr21+22 3.95 (higher because
     * those contigs carry more N, which compresses away). 4.0 is the upper end,
     * so memory estimates derived from it round up rather than down.
     */
    static final double FASTA_BASES_PER_BYTE = 4.0d

    /** How many chunks to aim for, so the tail of the run is not one long task. */
    static final int TARGET_CHUNKS = 32

    static final long MIN_CHUNK_READS = 1_000_000L
    static final long MAX_CHUNK_READS = 10_000_000L

    /**
     * Reads per seqkit chunk, from the size of R1.
     *
     * Chunking trades two costs against each other: more chunks means more
     * parallelism during alignment, but the per-chunk BAMs all have to be
     * merged again afterwards and merge cost scales with their number. Aiming
     * for a fixed chunk count rather than a fixed chunk size keeps both bounded
     * as libraries grow.
     */
    static long chunkSize(long fastqBytes) {
        long reads = Math.max(1L, (long) (fastqBytes / FASTQ_BYTES_PER_READ))
        long perChunk = (long) Math.ceil(reads / (double) TARGET_CHUNKS)
        return Math.min(MAX_CHUNK_READS, Math.max(MIN_CHUNK_READS, perChunk))
    }

    /** Reference length in bases, estimated from a bgzipped FASTA. */
    static long genomeBases(Object fasta) {
        return (long) (fileSize(fasta) * FASTA_BASES_PER_BYTE)
    }

    /**
     * Peak RSS for `minimap2 -d`, which holds the sequence and the minimiser
     * table it is building. Roughly 5 bytes/base plus a fixed working set;
     * the resulting .mmi is ~3 bytes/base (measured: 2.97, 2.94 and 2.50 on the
     * three prepared references), and the build peak sits above it.
     */
    static nextflow.util.MemoryUnit indexMemory(Object fasta) {
        // A split build holds one part at a time -- that is what -I is for --
        // so a 28 Gbp reference peaks at a part, not at the genome. Sizing by
        // the whole thing would ask for 200 GB and never schedule.
        //
        // The two cases have different constants because the cost per base is
        // not linear: a bigger part has proportionally more *distinct*
        // minimizers, and those are the hash table rather than the sorted
        // list. Measured, both with /usr/bin/time -v:
        //
        //   GRCh38, one part, 3.1 Gbp    11.4 GB   (3.7 bytes/base)
        //   AmexG, largest part 8.89 Gbp 70.2 GB   (7.9 bytes/base)
        //
        // The 1.25 is because a part overshoots -I: minimap2 will not split in
        // the middle of a contig, so an 8G request produced parts of 8.38,
        // 8.89, 8.00 and 2.93 Gbp. Sizing on the nominal 8 would have left 4%
        // of margin over a measured 70.2 GB.
        if (splitIndex(fasta)) {
            // 70.2 GB measured at -I 8G on AmexG; the 1.25 covers a part
            // overshooting -I, which it does because minimap2 will not split
            // inside a contig (the parts came out 8.38, 8.89, 8.00, 2.93 Gbp).
            return gigabytes(
                2.0d + MINIMAP2_SPLIT_BASES * 1.25d * 9.0d / 1.0e9d, 4, 512)
        }
        return gigabytes(2.0d + genomeBases(fasta) * 5.0d / 1.0e9d, 4, 512)
    }

    /**
     * How much memory `minimap2 -ax sr` holds per gigabyte of .mmi.
     *
     * The index is read in whole, and minimap2 keeps working structures beside
     * it. Measured on the full references at 6 threads: GRCh38, 8.1 GB index,
     * 14.8 GB peak => 1.41; GRCm39, 7.0 GB index, 12.7 GB peak => 1.33.
     * An interactive node does not enforce the figure, SLURM kills the task,
     * so 1.5 leaves a real margin over both.
     */
    static final double MINIMAP2_INDEX_RESIDENT = 1.5d

    /**
     * Peak RSS for `minimap2 -ax sr`. The .mmi is read into memory whole, so
     * its own size is the floor; the rest is the query batch (see batchSize)
     * and per-thread alignment buffers.
     */
    static nextflow.util.MemoryUnit alignMemory(Object index, int cpus) {
        double indexGb = fileSize(index) / 1.0e9d
        return gigabytes(1.0d + indexGb * MINIMAP2_INDEX_RESIDENT + cpus * 0.4d, 4, 256)
    }

    /**
     * Expected spacing between occurrences of one restriction motif, in bases.
     *
     * A 4-base motif lands once every 4^4 = 256 bases in a random sequence,
     * and the two MAbID enzymes both are. Real genomes are not random -- AGCT
     * and TGCA both come out ~7% sparser than that on GRCh38 -- so the model
     * over-counts, which is the safe direction for a memory request.
     */
    static double motifSpacing(Object motifs) {
        def list = (motifs instanceof Collection) ? (Collection) motifs
                                                  : [motifs.toString()]
        double shortest = list.collect { it.toString().trim().length() }
                              .findAll { it > 0 }
                              .min() ?: 4
        return Math.pow(4.0d, shortest)
    }

    /**
     * Memory to build or hold a cut-site cache.
     *
     * One position per motif occurrence, 4 bytes each where the assembly fits
     * in int32 and 8 where it does not (axolotl chromosomes are 2.3 Gbp).
     * Building holds the per-motif scans and the concatenation at once, hence
     * the doubling; a reader holds one copy.
     *
     * The largest contig does not appear here, because the scan reads a window
     * at a time rather than a contig. Measured over axolotl's chr6q, 1.63 Gbp
     * and the largest contig in any reference here: 0.26 GB peak. Before the
     * windowing it fetched the whole contig and this model needed a term for
     * it; the term is gone because the cost is.
     */
    static nextflow.util.MemoryUnit cutSiteMemory(Object fasta, Object motifs) {
        return gigabytes(1.0d + 3.0d * cutSiteBytes(fasta, motifs) / 1.0e9d, 2, 256)
    }

    /**
     * bamCoverage memory, set by the CONTIG COUNT rather than by the reads.
     *
     * deepTools holds per-chromosome state for every contig in the header, so
     * the same BAM costs wildly different amounts depending only on how many
     * contigs survived `include_chromosomes`. Measured on one axolotl bulk epitope
     * BAM, identical reads either way:
     *
     *   28 contigs (AmexG chromosome arms)  0.23 GB, 45 s
     *   194 contigs (GRCh38, full run)      0.19 GB
     *   27,157 contigs (AmexG, unfiltered)  3.99 GB, 69 s
     *
     * That is ~0.14 MB a contig on a ~0.2 GB floor. The figure below carries
     * 0.15 and a 2 GB floor, which leaves GRCh38 and a `standard` selection at
     * the 2 GB they measured and gives an unfiltered axolotl run 6 GB against
     * the 4 it used. Without this, `include_chromosomes = 'all'` on a
     * scaffold-rich assembly fails twice before the retry ladder reaches a
     * size that works.
     *
     * Takes the COUNT, not the file. A directive closure is handed a
     * nextflow.processor.TaskPath, whose toString() is the staged name and
     * which java.nio.file.Files rejects with ProviderMismatchException, so
     * reading the contig list here would return 0 and silently give every
     * task the floor. CHROMOSOME_SET already counts the contigs it selected, so it emits the
     * number and this takes it. Nothing is read at directive time.
     */
    static nextflow.util.MemoryUnit coverageMemory(Object contigs) {
        long count = 0
        try {
            count = contigs == null ? 0L : (contigs.toString().trim() as long)
        }
        catch (Exception ignored) {
            count = 0L
        }
        return gigabytes(1.8d + 0.15d * count / 1024.0d, 2, 128)
    }

    /**
     * Bytes one loaded cut-site cache occupies.
     *
     * The stored width depends on the longest *contig*, which a FASTA's size
     * does not reveal, so this reads across from the assembly instead: a
     * reference past 2 Gbp is assumed to have a contig past 2^31. That
     * over-counts a mammalian genome twofold -- GRCh38's longest chromosome is
     * 248 Mbp and it stores as int32 -- which is the safe direction for a
     * reservation.
     */
    static double cutSiteBytes(Object fasta, Object motifs) {
        long bases = genomeBases(fasta)
        int count = (motifs instanceof Collection) ? ((Collection) motifs).size() : 1
        double width = bases < 2.0e9d ? 4.0d : 8.0d
        return bases * count * width / motifSpacing(motifs)
    }

    /**
     * Largest genome minimap2 keeps in one index part, in bases.
     *
     * Beyond this the index is split and every alignment task walks the query
     * once per part, which is slower but bounds what a task has to hold. At
     * ~3 bytes/base and 1.32x resident (measured: 8.1 GB index, 10.66 GB peak)
     * 12 Gbp is a 36 GB index and a ~48 GB task -- about as much as is
     * reasonable to reserve per chunk. Every mammalian reference is far below
     * it and so stays in one part, which is also the only way minimap2 reports
     * a mapping quality computed against the whole genome.
     */
    static final double MINIMAP2_SINGLE_PART_LIMIT = 12.0e9d

    /**
     * Bases per index part, for references too big to index in one piece.
     *
     * Fewer parts is better on BOTH speed and accuracy, which is not obvious
     * and was measured the hard way. The same 1M read pairs of an axolotl bulk library
     * against all 28.21 Gbp of AmexG_v6.0-DD, 8 threads:
     *
     *   parts  -I     wall     peak RSS   mapped
     *   4      8G     3312 s   45.3 GB    94.75%
     *   2      16G     436 s   52.6 GB    92.59%
     *   1      32G     243 s   98.8 GB    92.12%   <- no --split-prefix at all
     *
     * More parts map MORE reads, and that is the trap: the single-part run
     * does a complete search with no cross-part merge, so it is ground truth,
     * and everything above it is manufactured. Each part is scored against a
     * smaller reference, so a mediocre alignment meets weaker competition
     * inside it, clears threshold and survives the merge. Cutting the genome
     * into more pieces invents alignments.
     *
     * They are junk, too: of the 53,542 reads 4 parts finds and 1 part does
     * not, 99.3% are MAPQ 0-9. And it is not only extras -- against ground
     * truth the 4-part index puts 2,049 CONFIDENT reads (MAPQ>=10 in both) in
     * a different place, half of them on another contig. The 2-part index
     * disagrees with the 4-part in only 164, so divergence from truth grows
     * with part count.
     *
     * 16G: 7.6x faster than 8G for 7 GB more, and measurably closer to an
     * unsplit search. 32G is better again and nearly twice as fast, but one
     * resident part of 28 Gbp is 98.8 GB, and 36 concurrent chunks of that is
     * 3.6 TB -- a fifth of this cluster's memory. Raise it if the reference
     * fits somewhere large; the numbers above say what it buys.
     */
    static final double MINIMAP2_SPLIT_BASES = 16.0e9d

    /**
     * minimap2 -I: how many reference bases go into one index part.
     *
     * Set explicitly rather than left to minimap2's default, so the number of
     * parts is a decision this pipeline makes. It has to be: a multi-part
     * index changes the *output format* -- minimap2 emits no @SQ lines and
     * repeats every read once per part -- so alignment against one needs
     * --split-prefix, and without it samtools rejects the stream outright.
     * See splitIndex.
     */
    static String minimapIndexBatch(Object fasta) {
        long bases = genomeBases(fasta)
        double perPart = bases <= MINIMAP2_SINGLE_PART_LIMIT
            ? Math.max(bases * 1.1d, 1.0e9d)      // one part, with headroom
            : MINIMAP2_SPLIT_BASES
        return String.format('%.0fK', Math.ceil(perPart / 1000.0d))
    }

    /**
     * Filename for a genome's .mmi, carrying whatever about it is a choice.
     *
     * storeDir keys on the filename, so this IS the cache key. A single-part
     * index keeps the plain name: -I only has to exceed the genome for the
     * index to come out in one piece, so every value that does produces the
     * identical artifact and there is nothing to distinguish. A split index
     * names its batch size, because the part count follows from it and decides
     * both what alignment costs and which alignments it reports.
     *
     * The practical effect is that changing MINIMAP2_SPLIT_BASES rebuilds the
     * references it actually changes -- the huge ones -- and leaves every
     * mammalian index in place.
     */
    static String indexName(Object fasta) {
        if (!splitIndex(fasta)) {
            return 'genome.mmi'
        }
        return String.format('genome.I%.0fG.mmi', MINIMAP2_SPLIT_BASES / 1.0e9d)
    }

    /** How many parts `minimapIndexBatch` leaves the index in. */
    static int indexParts(Object fasta) {
        long bases = genomeBases(fasta)
        if (bases <= MINIMAP2_SINGLE_PART_LIMIT) {
            return 1
        }
        return (int) Math.ceil(bases / MINIMAP2_SPLIT_BASES)
    }

    /**
     * Whether that batch size leaves the index in more than one part.
     *
     * Derived from the part count rather than from the single-part limit
     * alone: the two constants are independent, and with 16 Gbp parts a
     * reference of 12-16 Gbp is over the limit yet still indexes in one piece.
     * Testing the limit by itself would hand it --split-prefix for a split
     * that never happened, and size it by a part larger than the whole file.
     */
    static boolean splitIndex(Object fasta) {
        return indexParts(fasta) > 1
    }

    /**
     * minimap2 --split-prefix, or an empty string when the index has one part.
     *
     * Exists so every minimap2 call site asks the same question of the same
     * function. A multi-part index emits no @SQ lines and repeats every read
     * once per part, so omitting this produces invalid SAM silently rather than
     * failing -- measured on a forced two-part index, 20,280 records for 10,000
     * reads. MAPPABILITY shipped without it and would have written a quietly
     * wrong track on AmexG; centralising the decision is what stops that
     * recurring.
     *
     * `name` keeps the temporary files apart when two stages share a task
     * directory.
     */
    static String splitPrefix(Object fasta, String name) {
        return splitIndex(fasta) ? "--split-prefix ${name}" : ''
    }

    /**
     * Peak RSS for `minimap2 -ax sr` against a possibly split index.
     *
     * Only one part is resident at a time, so a split index is sized by its
     * part rather than by the file: a 32 Gbp reference is a 96 GB .mmi but a
     * 24 GB part, and the difference decides whether a chunk can be scheduled
     * at all.
     */
    static nextflow.util.MemoryUnit alignMemory(Object index, int cpus, Object fasta) {
        if (fasta == null || !splitIndex(fasta)) {
            return alignMemory(index, cpus)
        }
        // Fitted to the two split measurements on AmexG at 8 threads, rather
        // than modelled from the index layout:
        //
        //    8 Gbp parts -> 45.3 GB      16 Gbp parts -> 52.6 GB
        //
        // which is 38.0 + 0.91 per part-Gbp. A model built from the index
        // layout over-asked more than twofold, and on a CR_CORE_MEMORY cluster
        // a request is reserved whether or not it is touched.
        //
        // The intercept dominates and is not explained by the layout, so this
        // is an interpolation and not a law. It is evaluated at 16 Gbp, which
        // is one of the two points it was fitted to; a much larger
        // MINIMAP2_SPLIT_BASES would be extrapolation and wants its own
        // measurement. 1.25 is headroom over the fit.
        double partGb = Math.min(MINIMAP2_SPLIT_BASES, genomeBases(fasta)) / 1.0e9d
        return gigabytes(1.25d * (38.0d + 0.91d * partGb) + cpus * 0.4d, 4, 2000)
    }

    /**
     * Working memory per query base in a -K batch, on top of what batchSize
     * budgets for it.
     *
     * batchSize allows ~10 bytes per base, but paired-end `-ax sr` measured
     * about twice that: on mm10 at -K 454M and 8 threads the 16 GB request
     * peaked at 16.7-20.7 GB, and about half of each library's chunks were
     * killed for memory before a retry with double the request got through
     * (two full-depth libraries). 15 more bytes per base
     * covers the worst of those with ~3 GB to spare.
     */
    static final double MINIMAP2_BATCH_EXTRA_BYTES = 15.0d

    /**
     * Memory request for MINIMAP2_ALIGN: alignMemory plus the batch's real
     * cost. The batch size itself stays what batchSize derives from
     * alignMemory, so the command -- and with it every cached alignment --
     * is unchanged; only the request grows. A split index is sized by its
     * fitted measurement, which already includes the batch.
     */
    static nextflow.util.MemoryUnit alignTaskMemory(Object index, int cpus, Object fasta) {
        def base = alignMemory(index, cpus, fasta)
        if (fasta != null && splitIndex(fasta)) {
            return base
        }
        double batchBases = (batchSize(index, base) - 'M').toDouble() * 1.0e6d
        double totalGb = memoryBytes(base) / 1.0e9d + batchBases * MINIMAP2_BATCH_EXTRA_BYTES / 1.0e9d
        return gigabytes(totalGb, 4, 2000)
    }

    /**
     * minimap2 -K, the number of query bases loaded per batch.
     *
     * The 500M ceiling below is minimap2's GLOBAL default, not the one that
     * applies here: `-x sr` sets `-2K50m`, so the preset's own batch is 50M and
     * this derivation runs 5x that on hg38/mm10 and 10x on AmexG. The trade is
     * deliberate -- fewer, larger batches against more query buffer -- and it
     * is not "staying under the default": the preset's default is the 50M.
     * Whether 50M is any slower has not been tested; the payoff
     * would be modest, roughly 2 GB of a 15.5 GB request on hg38, and nothing
     * on AmexG where the resident index part dominates.
     *
     * Scaling it with the memory left after the index is still the right shape:
     * on a laptop an oversized batch is the difference between finishing and
     * swapping.
     */
    static String batchSize(Object index, Object taskMemory) {
        double totalGb = memoryBytes(taskMemory) / 1.0e9d
        double indexGb = fileSize(index) / 1.0e9d
        // The same resident-index model alignMemory allocates against: if the
        // two disagreed, -K would hand out memory the task was never given.
        double spareGb = Math.max(0.5d, totalGb - indexGb * MINIMAP2_INDEX_RESIDENT - 1.0d)
        // ~10 bytes of working memory per query base held in a batch.
        // Groovy's / on two longs yields a BigDecimal, which Math.max cannot
        // disambiguate against a long -- keep the arithmetic in doubles and
        // cast once.
        long megabases = (long) (spareGb * 1.0e9d / 10.0d / 1.0e6d)
        return "${Math.min(500L, Math.max(50L, megabases))}M"
    }

    /**
     * Peak RSS for the library-depth estimator.
     *
     * It holds one packed key per read to count distinct molecules, so memory
     * scales with the read count and nothing else. Measured: 18.0 GB on
     * a 263.6M-pair two-genome single-cell library, i.e. ~68 bytes per read of live dictionary.
     * A fixed figure would fail on a library twice the size.
     * params.depth_max_reads caps the input and therefore this too.
     */
    static nextflow.util.MemoryUnit depthMemory(Object r1, Object maxReads) {
        long reads = Math.max(1L, (long) (fileSize(r1) / FASTQ_BYTES_PER_READ))
        if (maxReads) {
            reads = Math.min(reads, maxReads as long)
        }
        return gigabytes(2.0d + reads * 75.0d / 1.0e9d, 4, 256)
    }

    /**
     * Peak RSS for the saturation curve, from the per-chunk key files.
     *
     * The curve holds 13 bytes per read (packed R1 start, cell hash, bucket)
     * and then lexsorts them, which costs an int64 index plus sorted copies --
     * call it 3x the loaded arrays. The .npz files are compressed, so their
     * size on disk is the measure available here; KEY_BYTES_PER_STORED_BYTE is
     * how much they expand.
     */
    static final double KEY_BYTES_PER_STORED_BYTE = 6.0d

    static nextflow.util.MemoryUnit depthKeysMemory(Object keyFiles) {
        double storedGb = totalSize(keyFiles) / 1.0e9d
        return gigabytes(4.0d + storedGb * KEY_BYTES_PER_STORED_BYTE, 4, 256)
    }

    /**
     * Peak RSS for TILES, from the split BAMs it counts.
     *
     * Each counted read is 8 bytes in two int32 arrays until the matrix is
     * built, so memory follows the fragments read, and the BAMs' size is the
     * measure of those that exists before the task starts. A fixed figure
     * fails whenever a library is deeper than the last one measured.
     *
     * Measured peaks:
     *    0.02 GB BAM   0.26 GB   PBMC, H3K27ac homotone
     *    0.77 GB BAM   0.58 GB   PBMC, H3K4me3 all
     *    2.65 GB BAM   1.12 GB   tissue, H3K27ac all
     *    3.0  GB BAM   1.45 GB   FFPE, H3K27me3 all
     *   14.1  GB BAM   7.53 GB   PBMC, Free-Adapter all
     * About 0.5 GB per GB of BAM. 2 GB plus 1 per GB of BAM gives each of
     * them 2 to 3.5 times its peak.
     */
    static nextflow.util.MemoryUnit tilesMemory(Object bams) {
        double bamGb = totalSize(bams) / 1.0e9d
        return gigabytes(2.0d + bamGb, 2, 256)
    }

    /** Bytes across one path or a collection of them. */
    private static long totalSize(Object paths) {
        if (paths instanceof Collection) {
            return ((Collection) paths).sum { fileSize(it) } as long ?: 0L
        }
        return fileSize(paths)
    }

    /**
     * Peak RSS for STAR --runMode genomeGenerate.
     *
     * Two terms, because only one of them shrinks. The packed genome and the
     * sequence inserted around annotated junctions cost ~3 bytes/base whatever
     * happens; the suffix array costs ~9 more and is divided by genomeSAsparseD,
     * which the module raises for references too large to index densely. The
     * split matters at axolotl scale, where treating the whole figure as
     * linear asks for 400 GB instead of 200.
     *
     * The sparseD thresholds here mirror the ones in
     * modules/star_genomegenerate; they have to agree or the allocation
     * describes a build that is not the one being run.
     *
     * Measured: 34.8 GB peak on the full GRCm39 with Ensembl 116 annotation,
     * against the 37 GB this allocates.
     */
    static nextflow.util.MemoryUnit starIndexMemory(Object fasta) {
        long bases = genomeBases(fasta)
        double sparse = bases < 4.0e9d ? 1.0d : (bases < 12.0e9d ? 2.0d : 3.0d)
        return gigabytes(4.0d + bases * (3.0d + 9.0d / sparse) / 1.0e9d, 8, 1024)
    }

    /**
     * Peak RSS for a STAR alignment task: the index STAR loads, plus buffers.
     *
     * Derived from the FASTA and NOT by measuring the staged index directory,
     * although the directory is the thing STAR actually loads. A memory
     * directive runs before staging and is handed a
     * nextflow.processor.TaskPath, on which every way of enumerating a
     * directory raises ProviderMismatchException -- Files.isDirectory,
     * Files.walk, listFiles, eachFileRecurse, newDirectoryStream, all of them.
     * Groovy's size() does answer, with 16: the size of the directory ENTRY.
     * So a staged directory's contents cannot be measured here at all, and
     * summing it would silently return 0 and the 4 GB floor.
     *
     * The model mirrors starIndexMemory's, one term lighter: a built index is
     * about (3 + 5/sparseD) bytes per base where the build peak is
     * (3 + 9/sparseD), because building also holds the suffix-array
     * construction. Measured: mm10's index is 27.5 GB against the 27.7 this
     * predicts, and the allocation is 36 GB.
     */
    static nextflow.util.MemoryUnit starAlignMemory(Object fasta) {
        long bases = genomeBases(fasta)
        double sparse = bases < 4.0e9d ? 1.0d : (bases < 12.0e9d ? 2.0d : 3.0d)
        double indexGb = bases * (3.0d + 5.0d / sparse) / 1.0e9d
        return gigabytes(2.0d + indexGb * 1.2d, 8, 256)
    }

    // -- merge time limits ------------------------------------------------

    /**
     * The longest any one attempt is given: the 12-hour partition the Slurm
     * profile is sized for (conf/slurm.config).
     */
    static final double MAX_TASK_HOURS = 12.0d

    /**
     * Bytes per second assumed for one merge group, reading its share of the
     * chunks and writing its piece. 2 MB/s is about what the slower cluster
     * gave a single whole-library merge (2.4 MB/s over 98 chunks); the faster
     * one measured ~20 MB/s per group with 16 running at once.
     */
    static final double MERGE_GROUP_BYTES_PER_SECOND = 2.0e6d

    /**
     * Bytes per second assumed for joining the groups and indexing the
     * result, one sequential pass each. 255 MB/s measured for both passes
     * together over 127 GB; 20 MB/s leaves room for slower storage.
     */
    static final double MERGE_CONCAT_BYTES_PER_SECOND = 2.0e7d

    /**
     * Time limit for one merge group. Its share is taken as twice the even
     * split, because contigs are indivisible: on GRCh38 with 16 groups the
     * largest held 8.6% of the reads against an even 6.25%.
     */
    static nextflow.util.Duration mergeGroupTime(Object bams, int groups, int attempt) {
        double total = totalSize(bams)
        double share = Math.min(total, total * 2.0d / Math.max(1, groups))
        return hours(share / MERGE_GROUP_BYTES_PER_SECOND / 3600.0d, 1.0d, attempt)
    }

    /** Time limit for joining the groups and indexing: two passes over them. */
    static nextflow.util.Duration mergeConcatTime(Object pieces, int attempt) {
        double passes = 2.0d * totalSize(pieces)
        return hours(passes / MERGE_CONCAT_BYTES_PER_SECOND / 3600.0d, 1.0d, attempt)
    }

    /** At least `floor` hours, scaled by the attempt, at most MAX_TASK_HOURS. */
    private static nextflow.util.Duration hours(double estimate, double floor, int attempt) {
        double value = Math.min(MAX_TASK_HOURS, Math.max(floor, estimate) * Math.max(1, attempt))
        return new nextflow.util.Duration((long) Math.ceil(value * 3600.0d) * 1000L)
    }

    // -- plumbing ---------------------------------------------------------

    private static long fileSize(Object path) {
        if (path == null) {
            return 0L
        }
        if (path instanceof Collection) {
            return ((Collection) path).sum { fileSize(it) } as long
        }
        try {
            return (path as java.nio.file.Path).size()
        }
        catch (Exception ignored) {
            return 0L
        }
    }

    private static long memoryBytes(Object memory) {
        if (memory == null) {
            return 4_000_000_000L
        }
        try {
            return memory.toBytes() as long
        }
        catch (Exception ignored) {
            return 4_000_000_000L
        }
    }

    /**
     * Round up to whole GB and clamp. A MemoryUnit rather than a string so the
     * config can scale it on retry: `memory = { Sizing.indexMemory(fasta) * task.attempt }`.
     */
    private static nextflow.util.MemoryUnit gigabytes(double value, int floor, int ceiling) {
        int rounded = (int) Math.ceil(value)
        return new nextflow.util.MemoryUnit("${Math.max(floor, Math.min(ceiling, rounded))} GB")
    }
}
