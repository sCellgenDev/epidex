include { SPLIT_FASTQ           } from '../modules/split_fastq'
include { DEMUX                 } from '../modules/demux'
include { CUTADAPT              } from '../modules/cutadapt'
include { MINIMAP2_ALIGN        } from '../modules/minimap2_align'
include { RESCUE_CIS            } from '../modules/rescue_cis'
include { DIGEST_HISTOGRAM      } from '../modules/digest_histogram'
include { RUN_MANIFEST          } from '../modules/run_manifest'
include { TAG_CHUNK             } from '../modules/tag_chunk'
include { RANGE_PLAN            } from '../modules/ranges'
include { RANGE_TASK            } from '../modules/ranges'
include { JOIN_EPITOPE_BAMS     } from '../modules/ranges'
include { JOIN_STATS            } from '../modules/ranges'
include { JOIN_FRAGMENT_STORE   } from '../modules/ranges'
include { JOIN_TAGGED_BAM       } from '../modules/ranges'
include { COLLECT_VERSIONS      } from '../modules/collect_versions'
include { BGZIP_FASTA           } from '../modules/prepare_genome'
include { GFF_TO_GTF            } from '../modules/prepare_genome'
include { MINIMAP2_INDEX        } from '../modules/prepare_genome'
include { RESTRICT_FASTA        } from '../modules/prepare_genome'
include { MEASURE_CLIP          } from '../modules/measure_clip'
include { CUT_SITE_INDEX        } from '../modules/cut_site_index'
include { MERGE_STATS           } from '../modules/merge_stats'
include { MERGE_STATS as MERGE_GENOME_STATS } from '../modules/merge_stats'
include { COLLECT_STATS as COLLECT_FRAGMENT_STATS } from '../modules/collect_stats'
include { COLLECT_STATS as COLLECT_TILE_STATS     } from '../modules/collect_stats'
include { COLLECT_STATS as COLLECT_GENE_STATS     } from '../modules/collect_stats'
include { MAPPABILITY           } from '../modules/mappability'
include { MAPPABILITY_TRACK     } from '../modules/mappability'
include { STAR_GENOMEGENERATE   } from '../modules/star_genomegenerate'
include { STAR_ALIGN            } from '../modules/star_align'
include { SPLIT_BY_GENOME       } from '../modules/split_by_genome'
include { HYBRID_REFERENCE      } from '../modules/prepare_genome'
include { MINIMAP2_INDEX as MINIMAP2_INDEX_HYBRID } from '../modules/prepare_genome'
include { SPLIT_BY_SPECIES      } from '../modules/split_by_species'
include { BARNYARD_CALL         } from '../modules/barnyard'
include { MERGE_STATS as MERGE_SPECIES_STATS } from '../modules/merge_stats'
include { CHROMOSOME_SET        } from '../modules/prepare_genome'
include { BAM_COVERAGE          } from '../modules/bam_coverage'
include { FRAGMENTS             } from '../modules/fragments'
include { TILES                 } from '../modules/tiles'
include { MUDATA                } from '../modules/mudata'
include { GENE_MATRIX           } from '../modules/gene_matrix'
include { CELL_WHITELIST        } from '../modules/cell_whitelist'
include { CELL_WHITELIST as CELL_WHITELIST_RNA } from '../modules/cell_whitelist'
include { LOOM_EPITOPES         } from '../modules/merged_loom'
include { LOOM_RNA              } from '../modules/merged_loom'
include { LOOM_EPITOPES_PER_SAMPLE } from '../modules/merged_loom'
include { LOOM_RNA_PER_SAMPLE      } from '../modules/merged_loom'
include { LIBRARY_DEPTH         } from '../modules/library_depth'
include { ADAPTER_SCAN          } from '../modules/adapter_scan'

//
// Delete a producer's files once the task that consumed them has emitted.
//
// The two channels are joined on meta.id, so a file is only ever removed after
// the task reading it has finished -- never while it is still an input, and
// never on a failed run, because a task that does not emit produces no join.
// Cleanup.discard additionally refuses to touch anything outside the work
// directory, which is what keeps staged reference and FASTQ inputs safe.
//
//
// The library a per-chunk statistics file belongs to.
//
// meta.origin is the sample id that every chunk of a library carries, and the
// stem drops the part number so the merged file sits beside the other
// per-library statistics rather than in a directory of its own.
//
//
// The experiment, genome and ligation mode an epitope matrix belongs to: the
// grain of the looms and the MuData. It also carries what the MuData needs to
// find the experiment's transcriptome, which has no mode.
//
def modeKey(Map meta) {
    def merged = References.mergedKey(meta)
    return merged + [
        ligation     : meta.ligation,
        id           : "${merged.id}__${meta.ligation}".toString(),
        stem         : "${meta.experiment}__${meta.ligation}".toString(),
        rna_key      : merged.id,
        rna_libraries: meta.libraries.cDNA ?: 0,
        single_cell  : meta.single_cell,
    ]
}

//
// The (experiment, modality, genome) a collected statistics table is named by:
// <experiment>__<modality>__<genome>, the stem every other per-library table
// already uses.
//
def statsKey(Map meta, String modality) {
    def stem = "${meta.experiment}__${modality}__${meta.genome}".toString()
    return [ id: stem, stem: stem, experiment: meta.experiment, modality: modality, genome: meta.genome ]
}

//
// Barnyard routing. A route is what SPLIT_BY_GENOME sends a chunk's reads to:
// a genome, or for a well holding several species the hybrid of them
// ('hg38+mm10'), which SPLIT_BY_SPECIES divides again after alignment.
//
def routeMembers(String route) {
    return route.tokenize('+')
}

// How many BAMs one chunk of a library delivers to `genome`: one from its own
// route and one from every barnyard route that includes it. The per-genome
// gathers over a library's chunks wait for chunks x this. cDNA is not aligned
// to hybrids, so only its single-genome routes count.
def feedsOf(Map meta, String genome) {
    def routes = (meta.routes ?: []).findAll { route -> meta.modality != 'cDNA' || !route.contains('+') }
    return Math.max(routes.count { route -> routeMembers(route).contains(genome) } as int, 1)
}

// The route whose first chunk measures a genome's adapter clip, so a genome
// fed by two routes is measured once: its own route if the library has one.
def clipRoute(Map meta) {
    def routes = meta.routes ?: []
    if (routes.contains(meta.genome)) {
        return meta.genome
    }
    return routes.find { route -> routeMembers(route).contains(meta.genome) } ?: meta.genome
}

def libraryKey(Map meta) {
    return [ id  : meta.origin,
             stem: "${meta.library}__${meta.modality}".toString() ]
}

//
// Group one statistics file per output into one table per library.
//
// The key is (experiment, modality, genome), which is the stem every other
// per-library statistic is already named by, so the collected table sits
// alongside them instead of in a directory of per-output files. The rest of the
// meta map is deliberately dropped: grouping on it would split a library
// whenever two of its splits disagreed about a field the table does not use.
//
def ch_stats_by_library(stats, String suffix, String counters, String kind) {
    return gatherExperiment(
            stats,
            { meta -> [ id        : meta.stem,
                        stem      : meta.stem,
                        experiment: meta.experiment,
                        modality  : meta.modality,
                        genome    : meta.genome ] },
            { meta -> meta.library_outputs[kind] },
            { meta -> meta.libraries[meta.modality] })
        .map { meta, files -> [ meta, suffix, counters, files ] }
}

//
// groupTuple that releases each group the moment it is complete.
//
// Without a size, groupTuple holds EVERY group until its source channel closes
// -- that is, until the step feeding it has finished for every library and
// every genome. In a multigenome run that parked the finished mouse genome
// behind the human one at every gather: 9 min before its merge, 31 min before
// its cell whitelist, and it finished at 91 min instead of about 51.
//
// `sizeOf` says how many entries the group will hold. A group that falls short
// -- a genome that received no reads from some library, say -- is still
// released when the channel closes, exactly as before, rather than dropped.
//
def gatherWhenComplete(ch, Closure keyOf, Closure sizeOf) {
    return ch
        .map { entry -> [ groupKey(keyOf.call(entry[0]), sizeOf.call(entry[0]) as int) ] + entry.tail() }
        .groupTuple(by: 0, remainder: true)
        .map { entry -> [ entry[0].getGroupTarget() ] + entry.tail() }
}

//
// Gather per-file outputs across an experiment's libraries, releasing each
// group as soon as it is complete.
//
// Two steps because no single count is known up front. How many files one
// library produced for one genome is known from its own epitope split
// (meta.library_outputs); how many libraries the experiment has is known from
// the samplesheet (meta.libraries). Their product is not, since libraries
// differ in samples and epitopes -- so the files are gathered per library
// first, then the libraries per experiment.
//
// `librariesOf` must count only the libraries that feed this gather: the gDNA
// ones for an epitope matrix, the cDNA ones for a transcriptome.
//
def gatherExperiment(ch, Closure keyOf, Closure filesOf, Closure librariesOf) {
    return ch
        .map { entry ->
            def meta = entry[0]
            [ groupKey([ library: meta.id, key: keyOf.call(meta) ], filesOf.call(meta) as int), meta ] + entry.tail() }
        .groupTuple(by: 0, remainder: true)
        .map { entry ->
            [ groupKey(entry[0].getGroupTarget().key, librariesOf.call(entry[1][0]) as int) ] + entry.drop(2) }
        .groupTuple(by: 0, remainder: true)
        .map { entry ->
            [ entry[0].getGroupTarget() ] + entry.tail().collect { perLibrary -> perLibrary.collectMany { files -> files } } }
}

//
// Delete a gathered group of files once every consumer has emitted for it.
//
// `stale` is [meta, files] and each consumer emits [meta, ...] under the same
// meta.id, so the files go only when the last of them has written -- a
// consumer that has not emitted, or failed, holds them back. The same
// work-directory guard as sweep() applies.
//
def discardWhenDone(stale, List consumers) {
    if (Flags.on(params.keep_intermediates)) {
        return
    }
    def pending = stale.map { entry -> [ entry[0].id, entry[1] ] }
    consumers.each { done ->
        pending = pending
            .join(done.map { entry -> [ entry[0].id, true ] })
            .map { entry -> [ entry[0], entry[1] ] }
    }
    pending.subscribe { entry -> Cleanup.discard(entry[1], workflow.workDir) }
}

def sweep(stale, done) {
    if (Flags.on(params.keep_intermediates)) {
        return
    }
    stale.map { entry -> [ entry[0].id, entry.tail() ] }
        .join( done.map { entry -> [ entry[0].id, true ] } )
        .subscribe { entry -> Cleanup.discard(entry[1], workflow.workDir) }
}


workflow EPIDEX {

    take:
    ch_genomes        // [ genome_name, fasta, gtf|[], blacklist ]
    ch_samplesheet    // [ meta, adapter_config, [[r1 per lane], [r2 per lane]] ]
    split_by_genome   // more than one reference: route reads before aligning
    any_gtf           // whether any reference has annotation, so cDNA can run

    main:

    // Each reference carries its own annotation. Splitting the tuple here
    // rather than passing three parallel channels keeps them impossible to
    // mis-pair: a genome's GTF and blacklist arrive with its FASTA.
    ch_genome_fastas       = ch_genomes.map { genome, fasta, _gtf, _bl -> [genome, fasta] }
    // A GFF3 annotation is converted to GTF once; everything downstream reads
    // GTF. A genome without annotation keeps its empty entry.
    ch_annotation_by_genome = ch_genomes
        .map { genome, _fasta, gtf, _bl -> [genome, gtf] }
        .branch { _genome, annotation ->
            gff: References.isGff(annotation)
            gtf: true
        }
    ch_gtf_by_genome       = ch_annotation_by_genome.gtf
        .mix(GFF_TO_GTF(ch_annotation_by_genome.gff).gtf)
    ch_blacklist_by_genome = ch_genomes.map { genome, _fasta, _gtf, bl -> [genome, bl] }

    //
    // One reference per genome. A single-genome run is just the degenerate
    // case with one entry, so there is no separate code path for it.
    // Indexes are built once here rather than implicitly per alignment task,
    // which is where the previous pipeline burned CPU across every chunk.

    BGZIP_FASTA(ch_genome_fastas)

    ch_reference_by_genome = BGZIP_FASTA.out.fasta
        .join(BGZIP_FASTA.out.fai)
        .join(BGZIP_FASTA.out.gzi)          // [ genome, fasta, fai, gzi ]

    // Which contigs the results describe (include_chromosomes minus
    // exclude_chromosomes), plus the effective genome size RPGC needs. Naming
    // agnostic, so it works on both Ensembl- and UCSC-named references.
    CHROMOSOME_SET(BGZIP_FASTA.out.chrom_sizes)

    // What alignment maps against: the whole reference, or with
    // map_only_included_chromosomes only the selected contigs. Mapping to all
    // of them is the default because a read that belongs on a left-out
    // scaffold is otherwise placed on whichever chromosome scores next best.
    // Cut sites are looked up on the whole reference either way: a contig's
    // sites do not depend on which others are present.
    if (References.restrictsMapping(params)) {
        ch_mapping_reference = RESTRICT_FASTA(
            ch_reference_by_genome.join(CHROMOSOME_SET.out.chromosomes)
        ).reference
    }
    else {
        ch_mapping_reference = ch_reference_by_genome
    }
    ch_mapping_fasta = ch_mapping_reference.map { genome, fasta, _fai, _gzi -> [genome, fasta] }

    MINIMAP2_INDEX(ch_mapping_fasta)
    ch_index_by_genome = MINIMAP2_INDEX.out.index

    // Where every restriction motif occurs, scanned once per reference. Every
    // read chunk needs the whole genome's sites -- a chunk's reads are spread
    // across it -- so this is the one thing per-chunk tagging cannot derive on
    // its own, and rescanning 3.1 Gbp of FASTA in each of 68 tasks is not a
    // cost worth paying 68 times.
    ch_cut_sites_by_genome = CUT_SITE_INDEX(ch_reference_by_genome).index

    // What a complete digest of this reference with these enzymes would give:
    // the ceiling the observed fragment lengths are read against. Derived from
    // the cache above rather than from the FASTA, so asking for it costs
    // seconds and invalidates no cached index.
    DIGEST_HISTOGRAM(ch_cut_sites_by_genome)

    // Per-bin mappability, measured with this run's own aligner and MAPQ
    // threshold. Off by default; when on it is one alignment pass over the
    // reference, cached beside the indexes, and annotated onto every matrix.
    if (Flags.on(params.mappability)) {
        ch_mappability = MAPPABILITY(
            ch_mapping_reference
                .join(ch_index_by_genome)
                .join(CHROMOSOME_SET.out.chrom_sizes)
        ).counts
        MAPPABILITY_TRACK(ch_mappability.join(CHROMOSOME_SET.out.chrom_sizes))
        ch_mappability_track = MAPPABILITY_TRACK.out.bigwig
        ch_mappability_stats = MAPPABILITY_TRACK.out.stats
    }
    else {
        ch_mappability = ch_genome_fastas.map { genome, _f ->
            [genome, file("${projectDir}/assets/NO_MAPPABILITY")]
        }
        ch_mappability_track = channel.empty()
        ch_mappability_stats = channel.empty()
    }

    //
    // Split into chunks. SPLIT_FASTQ keeps mates in lockstep and names them
    // with a shared .part_NNN suffix, so pairing is recovered from that index
    // rather than by sorting a flat file list and cutting it in half.
    //
    // Chunk size is derived per library from the size of R1 unless it is set
    // explicitly: a fixed read count either starves the cluster on a large
    // library or floods the final merge with thousands of tiny BAMs on a small
    // one. See Sizing.chunkSize for the estimator.
    // A library sequenced on several lanes is split as one stream, lane after
    // lane, so its chunks are numbered as one library's (see SPLIT_FASTQ).
    ch_reads = ch_samplesheet.map { meta, _config, reads ->
        [ meta, reads[0], reads[1],
          params.chunk_size ?: Sizing.chunkSize(reads[0].collect { fastq -> fastq.size() }.sum()) ]
    }
    SPLIT_FASTQ(ch_reads)

    // The chunk count rides on every chunk, so each later gather over a
    // library's chunks knows when it has all of them (gatherWhenComplete).
    ch_chunks = SPLIT_FASTQ.out.reads
        .map { meta, files -> [ meta + [ chunks: files.size().intdiv(2) ], files ] }
        .transpose()
        .map { meta, chunk ->
            def part = (chunk.name =~ /part_(\d+)/)[0][1]
            [ groupKey("${meta.id}|${part}", 2), meta, chunk ]
        }
        .groupTuple(by: 0)
        .map { key, metas, chunks ->
            def meta  = metas[0]
            def sorted = chunks.sort { chunk -> chunk.name }
            def part   = key.toString().tokenize('|')[-1]
            // `id` names the work-dir intermediates, `stem` the published
            // statistics, which follow the "__"-separated filename convention.
            [ meta + [ id    : "${meta.id}.part_${part}",
                       stem  : "${meta.library}__${meta.modality}__part_${part}",
                       part  : part.toInteger(),
                       origin: meta.id ], sorted[0], sorted[1] ]
        }

    //
    // One pass replaces the SPRITE jar and the separate recoder: barcodes are
    // resolved and written straight into the QNAME.
    //
    ch_demux_in = ch_chunks
        .combine(ch_samplesheet.map { meta, config, _reads -> [meta.id, config] })
        .filter { chunkMeta, _r1, _r2, sampleId, _config -> chunkMeta.origin == sampleId }
        .map { chunkMeta, r1, r2, _sampleId, config -> [chunkMeta, r1, r2, config] }

    DEMUX(ch_demux_in)

    // The split FASTQs have served their purpose the moment DEMUX emits.
    sweep(ch_chunks, DEMUX.out.reads)

    //
    // Multi-species libraries encode the reference in the barcode ("Well to
    // genome"). Splitting here means each genome's reads are aligned only
    // against their own reference. Reads with no genome assignment go to
    // 'undetermined', which is distinct from a demultiplexing failure.
    //
    // A library whose workbook names its own genome (samples side by side,
    // each with a "Genome(s)" entry) goes straight there instead.
    //
    ch_demuxed = DEMUX.out.reads.branch { meta, _r1, _r2 ->
        fixed:  meta.library_genome != null
        routed: true
    }

    if (split_by_genome) {
        ch_split_in = ch_demuxed.routed
            .combine(ch_samplesheet.map { meta, config, _reads -> [meta.id, config] })
            .filter { chunkMeta, _r1, _r2, sampleId, _config -> chunkMeta.origin == sampleId }
            .map { chunkMeta, r1, r2, _sampleId, config -> [chunkMeta, r1, r2, config] }

        SPLIT_BY_GENOME(ch_split_in)
        ch_genome_split_stats = SPLIT_BY_GENOME.out.stats
        sweep(ch_demuxed.routed, SPLIT_BY_GENOME.out.reads)

        // Pair the per-genome R1/R2 files back up by the genome embedded in
        // their filename, rather than relying on list ordering.
        ch_routed_reads = SPLIT_BY_GENOME.out.reads
            .flatMap { meta, r1_files, r2_files ->
                def r1s = (r1_files instanceof List) ? r1_files : [r1_files]
                def r2s = (r2_files instanceof List) ? r2_files : [r2_files]
                def mates = r2s.collectEntries { mate ->
                    [ (mate.name =~ /\.([^.]+)\.R2\.fastq\.gz$/)[0][1], mate ]
                }
                r1s.collect { read ->
                    def genome = (read.name =~ /\.([^.]+)\.R1\.fastq\.gz$/)[0][1]
                    [ meta + [ genome: genome, id: "${meta.id}.${genome}" ], read, mates[genome] ]
                }
                .findAll { entry -> entry[2] != null }
            }
    }
    else {
        // The name of the one reference, not a placeholder: every downstream
        // join is keyed on meta.genome, so a name that does not match the
        // reference channel silently drops every read -- with the run still
        // reporting success, because an empty channel is not an error.
        ch_routed_reads = ch_demuxed.routed
            .combine(ch_genomes.map { genome, _fasta, _gtf, _bl -> genome }.first())
            .map { meta, r1, r2, genome -> [ meta + [ genome: genome ], r1, r2 ] }
        ch_genome_split_stats = channel.empty()
    }

    // From here every chunk has its genome, so it takes that genome's count of
    // the experiment's libraries: what the per-genome gathers wait for.
    //
    // A chunk routed to a hybrid keeps the hybrid as its genome until
    // SPLIT_BY_SPECIES; `route` remembers where it came from after that, and
    // `feeds` how many routes deliver to its genome (see feedsOf).
    ch_genome_reads = ch_routed_reads
        .mix(ch_demuxed.fixed.map { meta, r1, r2 -> [ meta + [ genome: meta.library_genome ], r1, r2 ] })
        .filter { meta, _r1, _r2 ->
            def hybridRna = meta.modality == 'cDNA' && meta.genome.contains('+')
            if (hybridRna && meta.part == 1) {
                log.warn "${meta.library}: cDNA of barnyard wells (${meta.genome}) is not aligned; " +
                         "barnyard wells are supported for gDNA only."
            }
            !hybridRna
        }
        .map { meta, r1, r2 -> [ meta + [ libraries: meta.libraries_by_genome[meta.genome] ?: [:],
                                          route    : meta.genome,
                                          feeds    : feedsOf(meta, meta.genome) ], r1, r2 ] }

    //
    // Barnyard references: each hybrid a run's wells route to, built from its
    // members' mapping references once they exist and indexed like any genome.
    // Only what alignment needs -- cut sites, chromosome sets and annotation
    // stay per member genome, because the reads are divided before tagging.
    //
    ch_hybrid_in = ch_genome_reads
        .map { meta, _r1, _r2 -> meta.genome }
        .filter { genome -> genome.contains('+') }
        .unique()
        .flatMap { hybrid -> routeMembers(hybrid).collect { genome -> [genome, hybrid] } }
        .combine(ch_mapping_fasta, by: 0)
        .map { genome, hybrid, fasta -> [ groupKey(hybrid, routeMembers(hybrid).size()), genome, fasta ] }
        .groupTuple()
        .map { key, genomes, fastas -> [ key.getGroupTarget(), genomes, fastas ] }
    HYBRID_REFERENCE(ch_hybrid_in)
    MINIMAP2_INDEX_HYBRID(HYBRID_REFERENCE.out.fasta)
    ch_align_index = ch_index_by_genome.mix(MINIMAP2_INDEX_HYBRID.out.index)
    ch_align_fasta = ch_mapping_fasta.mix(HYBRID_REFERENCE.out.fasta)

    //
    // Per-chunk counters, added up per library. Thirty-seven files that have
    // to be summed before they mean anything is a chore pushed onto the
    // reader, and these are pure counts with nothing to reconcile.
    //
    // The key is the library, not the chunk -- see libraryKey above.
    ch_demux_stats_merged = MERGE_STATS(
        gatherWhenComplete(DEMUX.out.stats, { meta -> libraryKey(meta) }, { meta -> meta.chunks })
            .map { key, reports -> [ key, 'demux.stats', reports ] }
    ).stats

    // A single-reference run leaves ch_genome_split_stats empty, and an empty
    // channel simply produces no task -- no branch needed here.
    ch_genome_split_merged = MERGE_GENOME_STATS(
        gatherWhenComplete(ch_genome_split_stats, { meta -> libraryKey(meta) }, { meta -> meta.chunks })
            .map { key, reports -> [ key, 'genome_split', reports ] }
    ).stats

    //
    // 3' read-through only. The 5' DPM stays on the read so the aligner
    // soft-clips it and oD remains recoverable.
    //
    // The adapter config travels with the reads so the trimmer can derive the
    // library's own read-through from it rather than being told separately.
    ch_cutadapt_in = ch_genome_reads
        .map { meta, r1, r2 -> [meta.origin, meta, r1, r2] }
        .combine(ch_samplesheet.map { meta, config, _reads -> [meta.id, config] }, by: 0)
        .map { _id, meta, r1, r2, config -> [meta, r1, r2, config] }

    CUTADAPT(ch_cutadapt_in)

    // Covers both branches above: without split_by_genome these are the
    // demultiplexed FASTQs themselves, with it they are the per-genome ones.
    sweep(ch_genome_reads, CUTADAPT.out.reads)

    // cutadapt reports have no consumer; when they are not published they only
    // occupy the work directory.
    if (!Flags.on(params.keep_intermediates) && !Flags.on(params.publish_trimming_logs)) {
        CUTADAPT.out.log.subscribe { entry -> Cleanup.discard(entry.tail(), workflow.workDir) }
    }

    // .first() converts the queue channel to a value channel, so every
    // alignment task reuses the one index instead of the first task
    // consuming it and starving the rest.
    //
    // cDNA is spliced, so it goes through STAR when a GTF is available;
    // minimap2 -ax sr has no splice awareness and systematically loses reads
    // that cross exon junctions. gDNA always uses minimap2.
    //
    ch_by_mapper = CUTADAPT.out.reads.branch { meta, _r1, _r2 ->
        spliced: meta.modality == 'cDNA' && any_gtf
        genomic: true
    }

    // A STAR index costs tens of minutes and tens of GB, so it is built only
    // for genomes that actually receive cDNA reads -- driving it from the
    // reference channel instead would build one for every gDNA-only run that
    // happens to have annotation next to its FASTA.
    //
    // Each genome is indexed against its own GTF, joined by name: a run with
    // two references has two annotations, and pairing them by order would be
    // silently wrong rather than an error.
    ch_star_in = ch_by_mapper.spliced
        .map { meta, _r1, _r2 -> meta.genome }
        .unique()
        .combine(ch_mapping_fasta, by: 0)
        .combine(ch_gtf_by_genome, by: 0)
        .multiMap { genome, fasta, gtf ->
            fasta: [genome, fasta]
            gtf:   gtf
        }
    ch_star_index_by_genome = STAR_GENOMEGENERATE(ch_star_in.fasta, ch_star_in.gtf).index

    // Join each read chunk to the index for its own genome.
    // The FASTA travels with the index only so the aligner can tell whether
    // that index is split, and size itself by one part rather than by the
    // whole file. Nothing reads it.
    ch_genomic_with_index = ch_by_mapper.genomic
        .map { meta, r1, r2 -> [meta.genome, meta, r1, r2] }
        .combine(ch_align_index, by: 0)
        .combine(ch_align_fasta, by: 0)
        .multiMap { _genome, meta, r1, r2, index, fasta ->
            reads: [meta, r1, r2]
            index: index
            fasta: fasta
        }

    MINIMAP2_ALIGN(
        ch_genomic_with_index.reads,
        ch_genomic_with_index.index,
        params.gdna_read_mode,
        ch_genomic_with_index.fasta,
    )
    // Each cDNA chunk against the index for its own genome, the same join the
    // genomic branch uses.
    // The FASTA travels with the index here for the same reason it does on the
    // genomic branch: to size the task. STAR loads the whole index, but a
    // memory directive cannot measure a staged DIRECTORY at all -- every way
    // of enumerating one throws ProviderMismatchException on the TaskPath it
    // is handed -- so the figure comes from the reference it was built from.
    ch_spliced_with_index = ch_by_mapper.spliced
        .map { meta, r1, r2 -> [meta.genome, meta, r1, r2] }
        .combine(ch_star_index_by_genome, by: 0)
        .combine(ch_mapping_fasta, by: 0)
        .multiMap { _genome, meta, r1, r2, index, fasta ->
            reads: [meta, r1, r2]
            index: index
            fasta: fasta
        }

    STAR_ALIGN(
        ch_spliced_with_index.reads,
        ch_spliced_with_index.index,
        params.cdna_read_mode,
        ch_spliced_with_index.fasta,
    )

    // A trans call says where the aligner PUT two mates, not where they could
    // go. RESCUE_CIS re-aligns only the trans-looking pairs with their
    // near-misses kept and moves the ones that can sit together, so the reads
    // reaching the tagger are already placed as the pair constraint says. That
    // is why it sits here and not after the merge: everything downstream --
    // cut sites, duplicate ranking, coverage, matrices -- then needs no
    // knowledge of it at all.
    //
    // It re-joins the index by genome rather than reusing the channel that fed
    // MINIMAP2_ALIGN: alignment tasks finish out of order, so pairing its
    // output against a separately-ordered index channel would hand a chunk the
    // wrong reference.
    ch_genomic_bam    = MINIMAP2_ALIGN.out.bam
    ch_rescue_stats   = channel.empty()
    if (Flags.on(params.rescue_cis_ties) && params.gdna_read_mode == 'pe') {
        ch_rescue_in = MINIMAP2_ALIGN.out.bam
            .map { meta, bam -> [meta.genome, meta, bam] }
            .combine(ch_align_index, by: 0)
            .combine(ch_align_fasta, by: 0)
            .multiMap { _genome, meta, bam, index, fasta ->
                reads: [meta, bam]
                index: index
                fasta: fasta
            }
        RESCUE_CIS(ch_rescue_in.reads, ch_rescue_in.index, ch_rescue_in.fasta)
        ch_genomic_bam  = RESCUE_CIS.out.bam
        ch_rescue_stats = RESCUE_CIS.out.stats
        sweep(MINIMAP2_ALIGN.out.bam, RESCUE_CIS.out.bam)
    }

    //
    // Barnyard chunks, aligned to their hybrid, divided by the genome each
    // fragment aligned to. Every part continues as an ordinary chunk of its
    // genome; the counts become one species call per barcode and library.
    //
    ch_genomic_routes = ch_genomic_bam.branch { meta, _bam ->
        hybrid: meta.genome.contains('+')
        single: true
    }
    SPLIT_BY_SPECIES(
        ch_genomic_routes.hybrid
            .map { meta, bam -> [meta.origin, meta, bam] }
            .combine(ch_samplesheet.map { meta, config, _reads -> [meta.id, config] }, by: 0)
            .map { _id, meta, bam, config -> [meta, bam, config] }
    )
    sweep(ch_genomic_routes.hybrid, SPLIT_BY_SPECIES.out.bams)
    ch_species_bams = SPLIT_BY_SPECIES.out.bams
        .flatMap { meta, bams ->
            (bams instanceof List ? bams : [bams]).collect { bam ->
                def genome = bam.name.substring("${meta.id}.".length()).replaceAll(/\.bam$/, '')
                [ meta + [ genome   : genome,
                           id       : "${meta.id}.${genome}".toString(),
                           libraries: meta.libraries_by_genome[genome] ?: [:],
                           feeds    : feedsOf(meta, genome) ], bam ]
            }
        }
    ch_genomic_bam = ch_genomic_routes.single.mix(ch_species_bams)

    ch_species_key = { meta ->
        [ id     : "${meta.origin}.${meta.genome}".toString(),
          stem   : "${meta.library}__${meta.modality}__${meta.genome}".toString(),
          library: meta.library, experiment: meta.experiment, hybrid: meta.genome ] }
    BARNYARD_CALL(gatherWhenComplete(SPLIT_BY_SPECIES.out.counts, ch_species_key, { meta -> meta.chunks }))
    ch_species_split_stats = MERGE_SPECIES_STATS(
        gatherWhenComplete(SPLIT_BY_SPECIES.out.stats, ch_species_key, { meta -> meta.chunks })
            .map { key, reports -> [ key, 'species_split', reports ] }
    ).stats
    // Every whitelist and MuData reads all of them, each picking its own
    // genome's cells; [] when the run has no barnyard wells.
    ch_species_tables = BARNYARD_CALL.out.cells.map { _meta, table -> table }.collect().ifEmpty([])

    ch_aligned = ch_genomic_bam.mix(STAR_ALIGN.out.bam)

    //
    // How far each mate's 5' adapter block runs past what the layout
    // describes, measured once per library and genome from its first aligned
    // chunk: the most common distance from the layout-derived read start to
    // the nearest cut site. Every chunk of that library is then tagged with it.
    // cDNA has no cut sites to measure against, and an explicit
    // adapter_clip_length replaces the derivation altogether.
    //
    def measure_clip = params.adapter_clip_length == null
    def clipKey = { meta -> "${meta.origin}|${meta.genome}".toString() }
    if (measure_clip) {
        MEASURE_CLIP(
            ch_genomic_bam
                .filter { meta, _bam -> meta.modality != 'cDNA' && meta.part == 1 && meta.route == clipRoute(meta) }
                .map { meta, bam -> [meta.origin, meta, bam] }
                .combine(ch_samplesheet.map { meta, config, _reads -> [meta.id, config] }, by: 0)
                .map { _id, meta, bam, config -> [meta.genome, meta, bam, config] }
                .combine(ch_cut_sites_by_genome, by: 0)
                .map { _genome, meta, bam, config, cut_sites -> [meta, bam, config, cut_sites] }
        )
        ch_clip_offsets = MEASURE_CLIP.out.yaml
    }
    else {
        ch_clip_offsets = channel.empty()
    }
    ch_aligned_by_clip = ch_aligned.branch { meta, _bam ->
        measured: measure_clip && meta.modality != 'cDNA'
        derived:  true
    }
    ch_aligned_with_clip = ch_aligned_by_clip.measured
        .map { meta, bam -> [clipKey.call(meta), meta, bam] }
        .combine(ch_clip_offsets.map { meta, yaml -> [clipKey.call(meta), yaml] }, by: 0)
        .map { _key, meta, bam, clip -> [meta, bam, clip] }
        .mix(ch_aligned_by_clip.derived.map { meta, bam ->
            [meta, bam, file("${projectDir}/assets/NO_CLIP_OFFSETS")] })

    // Everything a read can be told from itself and the reference, decided one
    // chunk at a time: cut site, epitope pair, sample, well and every QC
    // verdict. Only duplicate ranking waits for the merged library.
    ch_tag_chunk_in = ch_aligned_with_clip
        .map { meta, bam, clip -> [meta.origin, meta, bam, clip] }
        .combine(ch_samplesheet.map { meta, config, _reads -> [meta.id, config] }, by: 0)
        .map { _id, meta, bam, clip, config -> [meta.genome, meta, bam, clip, config] }
        .combine(ch_cut_sites_by_genome, by: 0)
        .combine(ch_gtf_by_genome, by: 0)
        .multiMap { _genome, meta, bam, clip, config, cut_sites, gtf ->
            reads: [meta, bam, config, cut_sites, clip]
            gtf:   gtf
        }

    TAG_CHUNK(ch_tag_chunk_in.reads, ch_tag_chunk_in.gtf)

    // An empty channel is not an error in Nextflow: a join that matches nothing
    // yields a run that reports success and writes almost nothing. Alignment
    // receiving no chunk at all is always a wiring fault, so say so loudly.
    ch_aligned.count().subscribe { total ->
        if (total == 0) {
            log.error "No read chunk reached the aligner. meta.genome must match a " +
                      "configured reference name -- check the 'genome ...' lines above " +
                      "against the workbook's genome column.\n" +
                      "         If a task failed or the run was cancelled, ignore this: " +
                      "an aborted run closes the channel empty, so this is a consequence " +
                      "rather than the cause. Look for the first ERROR above instead."
        }
    }

    // Keyed on the aligner's own output: a barnyard chunk's id changes when
    // SPLIT_BY_SPECIES divides it, so ch_aligned would never match it.
    sweep(CUTADAPT.out.reads, MINIMAP2_ALIGN.out.bam.mix(STAR_ALIGN.out.bam))
    sweep(ch_aligned, TAG_CHUNK.out.bam)

    // Every chunk yields a BAM for every route -- SPLIT_BY_GENOME writes each
    // route's file even when it is empty, SPLIT_BY_SPECIES each member's -- so
    // a genome's library is complete at chunks x routes feeding it, whatever
    // the other genomes are still doing.
    ch_library_chunks = gatherWhenComplete(
        TAG_CHUNK.out.bam,
        { meta ->
            meta.subMap('sample', 'library', 'modality', 'experiment', 'genome', 'single_cell', 'libraries') +
                [ id  : "${meta.origin}.${meta.genome}".toString(),
                  stem: "${meta.library}__${meta.modality}__${meta.genome}".toString() ] },
        { meta -> meta.chunks * (meta.feeds ?: 1) })

    // The per-chunk fragment-length histograms, summed by JOIN_STATS: a pair
    // is measured where its mates were still side by side.
    ch_fragment_length_parts = gatherWhenComplete(
        TAG_CHUNK.out.fragment_lengths,
        { meta -> "${meta.origin}.${meta.genome}".toString() },
        { meta -> meta.chunks * (meta.feeds ?: 1) })

    //
    // From the chunks to every per-read output, one range of the library per
    // task (modules/ranges): RANGE_PLAN cuts the library into ranges, each
    // RANGE_TASK merges its range out of the chunks, ranks the duplicates --
    // the one step that needs the library in a single sorted stream -- and
    // runs the epitope split and the per-read statistics over the result;
    // the joins put the ranges back together. There is no merged library BAM
    // on the way.
    //
    // The adapter configuration decides whether the library is deduplicated
    // at all: the same source tagging used.
    ch_range_in = ch_library_chunks
        .map { meta, bams, indexes -> ["${meta.sample}_${meta.modality}", meta, bams, indexes] }
        .combine(ch_samplesheet.map { meta, config, _reads -> ["${meta.id}", config] }, by: 0)
        .map { _key, meta, bams, indexes, config -> [meta.genome, meta, bams, indexes, config] }
        .combine(CHROMOSOME_SET.out.chrom_sizes, by: 0)
        .combine(ch_blacklist_by_genome, by: 0)
        .map { _genome, meta, bams, indexes, config, sizes, blacklist ->
            [meta.id, meta, bams, indexes, config, sizes, blacklist] }

    RANGE_PLAN(ch_library_chunks)
    ch_ranges = RANGE_PLAN.out.ranges
        .map { meta, ranges, count -> [meta.id, ranges, count.trim() as int] }
    RANGE_TASK(
        ch_ranges
            .flatMap { id, ranges, count -> (0..<count).collect { k -> [id, ranges, k] } }
            .combine(ch_range_in, by: 0)
            .map { _id, ranges, k, meta, bams, indexes, config, sizes, blacklist ->
                [meta, bams, indexes, config, ranges, k, sizes, blacklist] }
    )
    // Each library's ranges are released the moment the last of them is in,
    // however far the other libraries have got.
    ch_range_parts = gatherWhenComplete(
        RANGE_TASK.out.part.map { meta, part -> [meta.id, part] }
            .combine(ch_ranges.map { id, _ranges, count -> [id, count] }, by: 0)
            .map { id, part, count -> [[id: id, ranges: count], part] },
        { key -> key },
        { key -> key.ranges })
    ch_library_parts = ch_range_in
        .map { id, meta, _bams, _indexes, config, sizes, _blacklist -> [id, meta, config, sizes] }
        .join(ch_range_parts.map { key, parts -> [key.id, parts, key.ranges] })
        .map { _id, meta, config, sizes, parts, count -> [meta, parts, count, config, sizes] }

    // The chunks have been read by every range once the ranges are all in.
    sweep(ch_library_chunks, ch_library_parts)

    //
    // Split into one BAM per sample and epitope. cDNA has no antibody target,
    // so it is split by sample alone and labelled with the modality in the
    // epitope field: <experiment>__<sample>__RNA__all.bam.
    //
    JOIN_EPITOPE_BAMS(ch_library_parts.map { meta, parts, count, _config, _sizes -> [meta, parts, count] })

    // The library's statistics, each the sum of its ranges': the ranking
    // statistics, the fragment lengths (from the chunks), and the per-barcode
    // read statistics and library profile when they are made.
    JOIN_STATS(
        ch_library_parts
            .map { meta, parts, count, _config, _sizes -> [meta.genome, meta, parts, count] }
            .combine(ch_cut_sites_by_genome, by: 0)
            .map { _genome, meta, parts, count, cut_sites -> [meta.id, meta, parts, count, cut_sites] }
            .join(ch_fragment_length_parts)
            .map { _id, meta, parts, count, cut_sites, lengths -> [meta, parts, count, cut_sites, lengths] }
    )

    // The deduplicated library BAM, opt-in: a leaf nothing downstream waits
    // for, concatenated from the ranges' own.
    if (Flags.on(params.make_tagged_bam)) {
        JOIN_TAGGED_BAM(ch_library_parts.map { meta, parts, count, _config, _sizes -> [meta, parts, count] })
        ch_tagged_bam = JOIN_TAGGED_BAM.out.bam
    }
    else {
        ch_tagged_bam = channel.empty()
    }

    //
    // The fragment store: every fragment of a library once, with both ends'
    // epitopes, as one Parquet file per library and genome. Single-cell gDNA,
    // like the fragment files.
    //
    def storeApplies = { meta -> Flags.on(params.make_fragment_store) && meta.single_cell && meta.modality == 'gDNA' }
    if (Flags.on(params.make_fragment_store)) {
        JOIN_FRAGMENT_STORE(ch_library_parts.filter { meta, _parts, _count, _config, _sizes -> storeApplies.call(meta) })
        ch_fragment_store = JOIN_FRAGMENT_STORE.out.store
        ch_fragment_store_stats = JOIN_FRAGMENT_STORE.out.stats
    }
    else {
        ch_fragment_store = channel.empty()
        ch_fragment_store_stats = channel.empty()
    }

    // The range directories go once every join that reads them has written:
    // the split and the statistics always, the tagged BAM and the fragment
    // store when they are made for this library.
    def joinsOf = { meta ->
        2 + (Flags.on(params.make_tagged_bam) ? 1 : 0) + (storeApplies.call(meta) ? 1 : 0) }
    ch_joins_done = JOIN_EPITOPE_BAMS.out.stats.map { meta, _f -> meta }
        .mix(JOIN_STATS.out.tagstats.map { meta, _f -> meta })
        .mix(ch_tagged_bam.map { meta, _bam, _index -> meta })
        .mix(ch_fragment_store_stats.map { meta, _f -> meta })
        .map { meta -> [ groupKey(meta.id, joinsOf.call(meta)), true ] }
        .groupTuple(by: 0)
        .map { key, _done -> [ [id: key.getGroupTarget()] ] }
    sweep(ch_range_parts.map { key, parts -> [[id: key.id], parts] }, ch_joins_done)

    // Pair each split BAM with its own index by name; relying on the order of
    // two independent globs would silently mismatch them.
    ch_epitope_bams = JOIN_EPITOPE_BAMS.out.bams
        .flatMap { meta, bams, indexes ->
            def bam_list   = (bams instanceof List) ? bams : [bams]
            def index_list = (indexes instanceof List) ? indexes : [indexes]
            def by_name = index_list.collectEntries { index ->
                [ (index.name.replaceAll(/\.(csi|bai)$/, '')), index ]
            }
            def paired = bam_list.findAll { bam -> by_name[bam.name] != null }
            // How many files of each kind this library made for this genome,
            // so the gathers downstream know when they have all of them
            // (gatherExperiment) instead of waiting on every other genome.
            def isRna = { bam -> bam.name.contains("__${References.RNA_LABEL}__") }
            // The ligation mode is the last field of every split's name.
            def modeOf = { bam -> (bam.name - '.bam').split('__')[-1] }
            def epi = paired.findAll { bam -> !isRna.call(bam) }
            def outputs = [
                epi        : epi.size(),
                epi_by_mode: epi.countBy { bam -> modeOf.call(bam) },
                rna        : paired.count { bam -> isRna.call(bam) },
                fragments  : meta.single_cell ? epi.size() : 0,
            ]
            paired.collect { bam ->
                [meta + [ library_outputs: outputs, ligation: modeOf.call(bam) ], bam, by_name[bam.name]] }
        }

    // Every ligation mode that was split gets its own matrices, tracks and
    // looms: ligation_modes chooses the views, and each view is complete.
    // The transcriptome is labelled RNA by the tagger rather than carrying an
    // antibody target, which is what separates it here; it has one ligation,
    // so it only ever comes as 'all'.
    ch_by_assay = ch_epitope_bams.branch { _meta, bam, _index ->
        rna:     bam.name.contains("__${References.RNA_LABEL}__")
        epitope: true
    }

    //
    // One cell whitelist per genome and modality, shared by every matrix
    // builder below. Chromatin counts are summed across all epitopes, so a cell
    // with modest signal in each of several epitopes is kept rather than falling
    // under a per-epitope threshold in all of them.
    //
    // Keyed by experiment and genome (mergedKey's id), not by genome alone:
    // two experiments on the same reference have two whitelists, and joining
    // on the genome would hand every matrix both of them.
    //
    // From the per-cell tables the split kept while writing, one per library
    // and genome: the whitelist never reads the BAMs back, and starts as soon
    // as the experiment's last library for this genome has been split.
    ch_cell_counts = JOIN_EPITOPE_BAMS.out.cell_counts.branch { meta, _table ->
        rna:     meta.modality == 'cDNA'
        epitope: true
    }
    ch_gdna_cells = CELL_WHITELIST(
        gatherWhenComplete(ch_cell_counts.epitope,
                           { meta -> References.mergedKey(meta) + [assay: 'epi'] },
                           { meta -> meta.libraries[meta.modality] }),
        ch_species_tables,
    ).cells.map { meta, cells -> [meta.id, cells] }
    ch_rna_cells = CELL_WHITELIST_RNA(
        gatherWhenComplete(ch_cell_counts.rna,
                           { meta -> References.mergedKey(meta) + [assay: 'rna'] },
                           { meta -> meta.libraries[meta.modality] }),
        ch_species_tables,
    ).cells.map { meta, cells -> [meta.id, cells] }


    // Per-barcode read statistics and the chemistry diagnostics (where reads
    // sit relative to their cut site, which enzyme cut them), counted over
    // the deduplicated library by the range tasks and summed by JOIN_STATS.
    // Not over the epitope-split BAMs: those duplicate homotone reads by
    // design, so counting them would double those rows.
    ch_readstats      = JOIN_STATS.out.readstats
    ch_read_fate      = JOIN_STATS.out.read_fate
    ch_profile_od     = JOIN_STATS.out.od
    ch_profile_motifs = JOIN_STATS.out.motifs

    //
    // Library saturation, from the DEMULTIPLEXED reads.
    //
    // The keys come out of DEMUX rather than from a second pass over the
    // FASTQs, for two reasons. The cell barcode is only known once the read is
    // demultiplexed, and without it two molecules from different cells cut at
    // the same restriction site are one molecule -- 51.7% of the apparent
    // duplicates on a two-genome single-cell library. And the demultiplexed FASTQs are swept as soon
    // as SPLIT_BY_GENOME consumes them, so nothing downstream could read them
    // anyway; the keys are ~13 bytes a read and survive.
    //
    // Grouped back to one entry per library, since the chunks are arbitrary
    // slices of it and saturation is a property of the whole.
    ch_depth = Flags.on(params.make_library_depth)
        ? LIBRARY_DEPTH(
              gatherWhenComplete(
                  DEMUX.out.depth_keys,
                  // Not References.mergedKey: that keys on the genome, which
                  // does not exist yet here -- demultiplexing runs before reads
                  // are routed to a reference -- and saturation is a property
                  // of the library regardless. The chunk index is dropped so
                  // the parts regroup.
                  { meta -> [ id         : meta.origin,
                              stem       : "${meta.library}__${meta.modality}".toString(),
                              experiment : meta.experiment,
                              library    : meta.library,
                              modality   : meta.modality,
                              sample     : meta.sample,
                              single_cell: meta.single_cell ] },
                  { meta -> meta.chunks })
          ).yaml
        : channel.empty()

    // What is actually in the raw reads, reported and never acted on: the
    // trimming settings stay a deliberate choice rather than being inferred.
    ch_adapter_scan = (params.adapter_scan_reads as long) > 0
        ? ADAPTER_SCAN(ch_samplesheet.map { meta, config, reads ->
              [ meta + [ stem: "${meta.library}__${meta.modality}" ], reads[0][0], config ] }).yaml
        : channel.empty()

    //
    // Coverage tracks. The transcriptome gets its own normalisation and no
    // blacklist: RPGC scales by genomic content, which does not describe reads
    // that pile onto exons.
    //
    if (Flags.on(params.make_bigwigs)) {
        ch_coverage_in = ch_epitope_bams
            .map { meta, bam, index ->
                def rna = bam.name.contains("__${References.RNA_LABEL}__")
                [ meta.genome,
                  meta + [ normalization: rna ? params.rna_bigwig_normalization
                                              : params.bigwig_normalization,
                           skip_blacklist: rna ],
                  bam, index ]
            }
            .combine(CHROMOSOME_SET.out.chromosomes, by: 0)
            .combine(CHROMOSOME_SET.out.effective_size, by: 0)
            .combine(CHROMOSOME_SET.out.contig_count, by: 0)
            .combine(ch_blacklist_by_genome, by: 0)
            .map { _genome, meta, bam, index, chroms, size, contigs, blacklist ->
                [ meta, bam, index, chroms, size, contigs,
                  meta.skip_blacklist ? file("${projectDir}/assets/NO_BLACKLIST") : blacklist ]
            }
        ch_bigwig = BAM_COVERAGE(ch_coverage_in).bigwig
    }
    else {
        ch_bigwig = channel.empty()
    }

    //
    // split_outputs decides the grain of the fragment files and the h5ad:
    // per sample and epitope, or per epitope with every sample combined.
    //
    def split_outputs = Flags.on(params.split_outputs)

    //
    // Every split BAM of one genome, epitope and ligation mode, one per sample:
    // what a tile matrix counts, and what a combined fragment file holds. The
    // BAMs of a mode are gathered across the experiment's samples and
    // libraries first, then handed out one epitope at a time.
    //
    ch_epi_by_mode = gatherExperiment(
        ch_by_assay.epitope,
        { meta -> modeKey(meta) },
        { meta -> meta.library_outputs.epi_by_mode[meta.ligation] },
        { meta -> meta.libraries[meta.modality] })
    ch_epi_groups = ch_epi_by_mode
        .flatMap { meta, bams, indexes ->
            def index_of = indexes.collectEntries { index ->
                [ (index.name.replaceAll(/\.(csi|bai)$/, '')), index ] }
            def by_epitope = bams.groupBy { bam -> (bam.name - '.bam').split('__')[-2] }
            by_epitope.collect { epitope, group ->
                def sorted = group.sort(false) { bam -> bam.name }
                [ meta + [ epitope : epitope,
                           // How many groups this mode has, so their outputs
                           // can be regathered for its loom, MuData and stats.
                           epitopes: by_epitope.size(),
                           mode_key: meta,
                           id      : "${meta.id}__${epitope}".toString(),
                           name    : "${meta.experiment}__${epitope}__${meta.ligation}".toString() ],
                  sorted, sorted.collect { bam -> index_of[bam.name] } ]
            }
        }

    //
    // Fragment files describe chromatin intervals, so they are gDNA only. A
    // spliced cDNA pair spans its introns, which would make the interval
    // describe sequence the fragment never contained.
    //
    if (Flags.on(params.make_fragments)) {
        def counters = 'reads,fragments,no_fragment_length,no_barcode'
        if (split_outputs) {
            // One per split BAM, named after it.
            FRAGMENTS(ch_by_assay.epitope
                .filter { meta, _bam, _index -> meta.single_cell }
                .map { meta, bam, index -> [ meta + [ name: bam.name - '.bam' ], [bam], [index] ] })
            // One table for the library rather than one YAML per fragment file:
            // three counters each, times every sample, epitope and ligation mode.
            ch_fragment_stats_in = ch_stats_by_library(FRAGMENTS.out.stats, 'fragments', counters, 'fragments')
        }
        else {
            // One per genome, epitope and ligation mode, its samples combined.
            FRAGMENTS(ch_epi_groups.filter { meta, _bams, _indexes -> meta.single_cell })
            ch_fragment_stats_in = gatherWhenComplete(
                    gatherWhenComplete(FRAGMENTS.out.stats, { meta -> meta.mode_key }, { meta -> meta.epitopes }),
                    { meta -> statsKey(meta, 'gDNA') },
                    { _meta -> Flags.list(params.ligation_modes).size() })
                .map { meta, groups -> [meta, 'fragments', counters, groups.collectMany { files -> files }] }
        }
        ch_fragments = FRAGMENTS.out.fragments
        ch_fragment_stats = COLLECT_FRAGMENT_STATS(ch_fragment_stats_in).csv
    }
    else {
        ch_fragments = channel.empty()
        ch_fragment_stats = channel.empty()
    }

    //
    // Matrices: binned tiles for the epitopes, genes for the transcriptome,
    // one h5ad per split BAM. They are the ONLY place anything is counted:
    // the looms and the MuData are assembled from them, so every container
    // holds the same numbers. They are built whenever any of the three is
    // asked for; make_h5ad only decides whether they are published.
    //
    def matrices_needed = Flags.on(params.make_h5ad) || Flags.on(params.make_loom) || Flags.on(params.make_h5mu)
    if (matrices_needed) {
        // Straight from the epitope-split BAMs. Going via fragment files
        // counted both ends of every fragment and needed a mate to have a
        // length at all, which doubled every count and emptied the matrices in
        // single-end runs.
        //
        // One matrix per genome, epitope and ligation mode -- not per sample:
        // each epitope's BAMs, one per sample, become one stacked matrix. With
        // split_outputs it is also written once per sample, and those are what
        // is published.
        def split_h5ad = split_outputs && Flags.on(params.make_h5ad)
        ch_tiles_in = ch_epi_groups
            .map { meta, bams, indexes -> [meta.rna_key, meta + [ split_h5ad: split_h5ad ], bams, indexes] }
            .combine(ch_gdna_cells, by: 0)
            .map { _id, meta, bams, indexes, cells -> [meta.genome, meta, bams, indexes, cells] }
            .combine(CHROMOSOME_SET.out.chrom_sizes, by: 0)
            .combine(ch_blacklist_by_genome, by: 0)
            .combine(ch_mappability, by: 0)
            .map { _genome, meta, bams, indexes, cells, sizes, blacklist, mappability ->
                [meta, bams, indexes, sizes, cells, blacklist, mappability]
            }

        // The transcriptome has no epitopes and no modes: one gene matrix per
        // genome, every sample's BAM stacked.
        ch_genes_in = gatherExperiment(
                ch_by_assay.rna,
                { meta -> References.mergedKey(meta) + [
                      gdna_libraries: meta.libraries.gDNA ?: 0,
                      split_h5ad    : split_h5ad,
                      name          : "${meta.experiment}__${References.RNA_LABEL}__all".toString() ] },
                { meta -> meta.library_outputs.rna },
                { meta -> meta.libraries[meta.modality] })
            .map { meta, bams, indexes -> [meta.id, meta, bams, indexes] }
            .combine(ch_rna_cells, by: 0)
            .map { _id, meta, bams, indexes, cells -> [meta.genome, meta, bams, indexes, cells] }
            .combine(ch_gtf_by_genome, by: 0)
            .multiMap { _genome, meta, bams, indexes, cells, gtf ->
                bams: [meta, bams, indexes, cells]
                gtf:  gtf
            }

        TILES(ch_tiles_in)
        GENE_MATRIX(ch_genes_in.bams, ch_genes_in.gtf)

        // Collected separately: a tile matrix is counted in bins and a gene
        // matrix in genes, so their counters are not the same columns and a
        // single table would be half empty in both directions. One table per
        // experiment and genome, every mode's matrices as rows.
        ch_tile_stats = COLLECT_TILE_STATS(
            gatherWhenComplete(
                    gatherWhenComplete(TILES.out.stats, { meta -> meta.mode_key }, { meta -> meta.epitopes }),
                    { meta -> statsKey(meta, 'gDNA') },
                    { _meta -> Flags.list(params.ligation_modes).size() })
                .map { meta, groups -> [meta, 'tiles', '', groups.collectMany { files -> files }] }
        ).csv
        ch_gene_stats = COLLECT_GENE_STATS(
            GENE_MATRIX.out.stats.map { meta, stats -> [statsKey(meta, 'cDNA'), 'genes', '', [stats]] }
        ).csv
        ch_mtx = Flags.on(params.make_mtx) ? GENE_MATRIX.out.mtx : channel.empty()

        // One group per experiment, genome and ligation mode for the epitopes
        // -- its epitopes' matrices -- and the one gene matrix per genome for
        // the transcriptome. A loom holds one assay, because it has a single
        // row axis and bins are not genes.
        ch_tiles_by_experiment = gatherWhenComplete(
            TILES.out.h5ad, { meta -> meta.mode_key }, { meta -> meta.epitopes })
        ch_genes_by_experiment = GENE_MATRIX.out.h5ad.map { meta, h5ad -> [meta, [h5ad]] }

        //
        // Loom. Two files, not one: a Loom has a single row axis, and the
        // epitope matrices are genomic bins while the RNA matrix is genes.
        // One epitope loom per ligation mode, <experiment>__<mode>.epi.loom.
        //
        if (Flags.on(params.make_loom)) {
            LOOM_EPITOPES(ch_tiles_by_experiment)
            LOOM_RNA(ch_genes_by_experiment)
            ch_loom = LOOM_EPITOPES.out.loom.mix(LOOM_RNA.out.loom)
            ch_loom_stats = LOOM_EPITOPES.out.stats.mix(LOOM_RNA.out.stats)
        }
        else {
            ch_loom = channel.empty()
            ch_loom_stats = channel.empty()
        }

        // split_outputs: one loom per sample and epitope as well, the
        // experiment's loom restricted to one sample's matrix of one epitope,
        // from the same h5ad group -- so per ligation mode too,
        // <experiment>__<sample>__<epitope>__<mode>.epi.loom -- cells only,
        // blacklist applied, as the h5ad already is. The transcriptome's is
        // one per sample, <experiment>__<sample>__RNA__all.rna.loom.
        def per_sample = Flags.on(params.make_loom) && split_outputs
        if (per_sample) {
            LOOM_EPITOPES_PER_SAMPLE(ch_tiles_by_experiment)
            LOOM_RNA_PER_SAMPLE(ch_genes_by_experiment)
            ch_split_looms = LOOM_EPITOPES_PER_SAMPLE.out.loom.mix(LOOM_RNA_PER_SAMPLE.out.loom)
            ch_loom_stats = ch_loom_stats.mix(LOOM_EPITOPES_PER_SAMPLE.out.stats,
                                              LOOM_RNA_PER_SAMPLE.out.stats)
        }
        else {
            ch_split_looms = channel.empty()
        }

        // One MuData per genome and ligation mode: a modality per epitope, plus
        // 'rna' when the experiment has a transcriptome. The RNA matrices have
        // no mode, so each mode's MuData carries the same ones -- each file is
        // complete on its own. An experiment with only cDNA gets one MuData of
        // its RNA alone.
        if (Flags.on(params.make_h5mu)) {
            ch_tiles_for_h5mu = ch_tiles_by_experiment.branch { meta, _h5ads ->
                with_rna: meta.rna_libraries > 0
                alone:    true
            }
            ch_h5mu_in = ch_tiles_for_h5mu.with_rna
                .map { meta, tiles -> [meta.rna_key, meta, tiles] }
                .combine(ch_genes_by_experiment.map { meta, genes -> [meta.id, genes] }, by: 0)
                .map { _key, meta, tiles, genes -> [meta, tiles + genes] }
                .mix(ch_tiles_for_h5mu.alone)
                .mix(ch_genes_by_experiment.filter { meta, _genes -> meta.gdna_libraries == 0 })
            ch_h5mu = MUDATA(ch_h5mu_in, ch_species_tables).h5mu
        }
        else {
            ch_h5mu = channel.empty()
        }

        // Published: the stacked matrices, or with split_outputs the per-sample
        // ones. The stacked matrices are then intermediates like any other.
        ch_h5ad = !Flags.on(params.make_h5ad) ? channel.empty()
                : split_outputs ? TILES.out.split_h5ad.mix(GENE_MATRIX.out.split_h5ad)
                : TILES.out.h5ad.mix(GENE_MATRIX.out.h5ad)
        if (!Flags.on(params.make_h5ad) || split_outputs) {
            // Intermediates: gone once every container reading them is written.
            // Each mode's epitope matrices wait for that mode's loom and MuData.
            // The RNA matrices feed every mode's MuData, so they wait for all
            // of them -- one per mode -- or, in an RNA-only experiment, for
            // the single MuData of their own.
            def h5mu = Flags.on(params.make_h5mu)
            discardWhenDone(ch_tiles_by_experiment,
                            (Flags.on(params.make_loom) ? [LOOM_EPITOPES.out.loom] : []) +
                            (h5mu ? [ch_h5mu] : []) +
                            (per_sample ? [LOOM_EPITOPES_PER_SAMPLE.out.stats] : []))
            def rna_h5mu_done = h5mu
                ? [gatherWhenComplete(ch_h5mu.filter { meta, _f -> (meta.rna_libraries ?: 0) > 0 },
                                      { meta -> [id: meta.rna_key] },
                                      { _meta -> Flags.list(params.ligation_modes).size() })
                       .mix(ch_h5mu.filter { meta, _f -> meta.rna_key == null && meta.gdna_libraries == 0 })]
                : []
            discardWhenDone(ch_genes_by_experiment,
                            (Flags.on(params.make_loom) ? [LOOM_RNA.out.loom] : []) + rna_h5mu_done +
                            (per_sample ? [LOOM_RNA_PER_SAMPLE.out.stats] : []))
        }
    }
    else {
        ch_h5ad = channel.empty()
        ch_tile_stats = channel.empty()
        ch_gene_stats = channel.empty()
        ch_h5mu = channel.empty()
        ch_mtx = channel.empty()
        ch_loom = channel.empty()
        ch_loom_stats = channel.empty()
        ch_split_looms = channel.empty()
    }


    COLLECT_VERSIONS(channel.topic('versions').collect(flat: false).ifEmpty([]))

    emit:
    versions    = COLLECT_VERSIONS.out.yaml
    tagged_bam  = ch_tagged_bam
    tag_stats   = JOIN_STATS.out.tagstats
    fragment_lengths = JOIN_STATS.out.fragment_lengths
    loom        = ch_loom
    loom_stats  = ch_loom_stats
    genome_stats = ch_genome_split_merged
    demux_stats = ch_demux_stats_merged
    trim_log    = CUTADAPT.out.log
    epitope_bams   = ch_epitope_bams
    epitope_stats  = JOIN_EPITOPE_BAMS.out.stats
    cell_stats     = CELL_WHITELIST.out.stats.mix(CELL_WHITELIST_RNA.out.stats)
    split_looms    = ch_split_looms
    mtx            = ch_mtx
    bigwig         = ch_bigwig
    mappability       = ch_mappability_track
    mappability_stats = ch_mappability_stats
    fragments      = ch_fragments
    fragment_stats = ch_fragment_stats
    fragment_store = ch_fragment_store
    fragment_store_stats = ch_fragment_store_stats
    h5ad           = ch_h5ad
    tile_stats     = ch_tile_stats
    gene_stats     = ch_gene_stats
    h5mu           = ch_h5mu
    readstats      = ch_readstats
    read_fate      = ch_read_fate
    library_depth  = ch_depth
    adapter_scan   = ch_adapter_scan
    rescue_stats   = ch_rescue_stats
    cells          = CELL_WHITELIST.out.cells.mix(CELL_WHITELIST_RNA.out.cells)
    cell_counts    = JOIN_EPITOPE_BAMS.out.cell_counts
    clip_offsets   = ch_clip_offsets
    digest         = DIGEST_HISTOGRAM.out.csv
    profile_od     = ch_profile_od
    profile_motifs = ch_profile_motifs
    barnyard_cells    = BARNYARD_CALL.out.cells.mix(BARNYARD_CALL.out.epitopes)
    barnyard_stats    = BARNYARD_CALL.out.stats.mix(ch_species_split_stats)
}
