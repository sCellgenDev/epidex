process BGZIP_FASTA {
    tag   "${genome}"
    label 'process_low'

    // Cached beside the reference with the aligner indexes: recompressing a
    // 900 MB Ensembl FASTA and faidx-ing it is a pure function of the
    // reference, so no run should pay it twice.
    storeDir { References.indexCache(params, genome) }

    input:
    tuple val(genome), path(fasta)

    output:
    tuple val(genome), path("genome.fa.gz"),     emit: fasta
    tuple val(genome), path("genome.fa.gz.fai"), emit: fai
    tuple val(genome), path("genome.fa.gz.gzi"), emit: gzi
    tuple val(genome), path("chrom.sizes"),      emit: chrom_sizes
    // storeDir accepts only val and path outputs; SAMTOOLS_MERGE_CONCAT reports the
    // samtools version and always runs.

    script:
    // Ensembl distributes plain gzip, which samtools faidx refuses; recompress
    // to bgzip. Already-bgzipped input passes through untouched.
    """
    if [ "${fasta}" != "genome.fa.gz" ]; then
        if gzip -t ${fasta} 2>/dev/null; then
            gzip -cd ${fasta} | bgzip -@ ${task.cpus} > genome.fa.gz
        else
            bgzip -@ ${task.cpus} -c ${fasta} > genome.fa.gz
        fi
    fi
    samtools faidx genome.fa.gz
    cut -f1,2 genome.fa.gz.fai > chrom.sizes
    """
}

process GFF_TO_GTF {
    tag   "${genome}"
    label 'process_low'

    // A genome annotated in GFF3 only: converted once and cached with the
    // other indexes, so STAR, the tagger and the gene matrix all read a GTF.
    // Keyed by genome name like the rest of index/: delete annotation.gtf.gz
    // there after replacing the GFF3.
    storeDir { References.indexCache(params, genome) }

    input:
    tuple val(genome), path(gff)

    output:
    tuple val(genome), path("annotation.gtf.gz"), emit: gtf

    script:
    """
    epidex-gff2gtf ${gff} annotation.gtf.gz
    """
}

process MINIMAP2_INDEX {
    tag   "${genome}"

    // Kept beside the reference, like the STAR index: an .mmi is minutes and
    // several GB written, and it depends only on the FASTA. Drop a hand-built
    // genome.mmi here and this never runs. An index of a restricted reference
    // (map_only_included_chromosomes) lives in a subdirectory of its own.
    storeDir { References.mappingCache(params, genome) }

    // No 'process_high' label: a withLabel selector outranks a process-body
    // directive, so the label would silently override the derived memory below.
    // cpus comes from conf/modules.config, which profiles can override.
    // Sized from the reference itself rather than from a constant that suits
    // one genome. A directive rather than a conf/modules.config entry because
    // config closures cannot see lib/.
    memory { Sizing.indexMemory(fasta) * task.attempt }

    input:
    tuple val(genome), path(fasta)

    output:
    // The -I batch size is IN THE NAME, because storeDir keys on the filename
    // and an .mmi built at a different -I is a different artifact: it holds a
    // different number of parts, which changes both what alignment costs and
    // what it finds. Without this, raising MINIMAP2_SPLIT_BASES would change
    // nothing at all -- storeDir would serve the existing genome.mmi, the
    // build would be skipped, and alignMemory would meanwhile size for parts
    // the index does not have. Silently, and only visible as an unexplained
    // lack of speedup.
    tuple val(genome), path(Sizing.indexName(fasta)), emit: index
    // No eval() version output: storeDir accepts only val and path outputs.
    // MINIMAP2_ALIGN reports the version.

    script:
    // Built once here rather than implicitly inside every alignment task.
    // -I decides how many parts the index has, and that changes the output
    // format of every alignment against it (see MINIMAP2_ALIGN), how long it
    // takes, and which alignments it reports. Left to minimap2's default it
    // is a property of the genome nobody chose; derived here it is one the
    // pipeline knows about downstream.
    def batch = Sizing.minimapIndexBatch(fasta)
    def name  = Sizing.indexName(fasta)
    """
    minimap2 -x sr -t ${task.cpus} -I ${batch} -d ${name} ${fasta}
    """
}

process CHROMOSOME_SET {
    tag   "${genome}"
    label 'process_low'

    input:
    tuple val(genome), path(chrom_sizes)

    output:
    tuple val(genome), path("chromosomes.txt"),          emit: chromosomes
    tuple val(genome), path("selected.chrom.sizes"),     emit: chrom_sizes
    tuple val(genome), env('EFFECTIVE_GENOME_SIZE'),     emit: effective_size
    tuple val(genome), env('CONTIG_COUNT'),              emit: contig_count

    script:
    // include_chromosomes names what to keep: 'standard', contig names, or a
    // mix -- ['standard', 'chrEBV'] is the canonical set plus one extra. Empty
    // keeps every contig. exclude_chromosomes then drops names from whatever
    // that kept.
    //
    // 'standard' is naming agnostic on purpose: Ensembl references call the
    // contigs 1..19,X,Y,MT while UCSC calls them chr1..chr19,chrX,chrY,chrM. A
    // bare '^chr' pattern would select nothing at all on an Ensembl reference.
    //
    // The optional p/q accepts assemblies that name chromosome *arms* rather
    // than chromosomes. Axolotl (AmexG_v6.0-DD) is one: its contigs are
    // chr1p, chr1q ... chr14q, because the chromosomes are large enough that
    // the arms are assembled separately. Without it 'standard' selected
    // nothing there and the run stopped -- correctly, and with a message
    // saying so, but for a reason that is a naming convention rather than a
    // mistake.
    def wanted   = Flags.list(params.include_chromosomes)
    def every    = wanted.isEmpty()
    def standard = 'standard' in wanted
    def named    = (wanted - ['standard']).join(' ')
    def excluded = Flags.list(params.exclude_chromosomes).join(' ')
    def ignore   = Flags.list(params.ignore_for_normalization).join(' ')
    """
    awk -v every='${every ? 1 : 0}' -v standard='${standard ? 1 : 0}' \\
        -v named='${named}' -v excluded='${excluded}' '
        BEGIN {
            n = split(named, wanted, " ");   for (i = 1; i <= n; i++) keep[wanted[i]] = 1
            n = split(excluded, unwanted, " "); for (i = 1; i <= n; i++) drop[unwanted[i]] = 1
        }
        \$1 in drop { next }
        every || \$1 in keep { print \$1; next }
        standard {
            core = \$1; sub(/^chr/, "", core)
            if (core ~ /^[0-9]+(p|q)?\$/ || core ~ /^(X|Y|Z|W|M|MT)(p|q)?\$/) print \$1
        }' ${chrom_sizes} > chromosomes.txt

    if [ ! -s chromosomes.txt ]; then
        echo "No contigs selected from ${chrom_sizes} by include_chromosomes=${wanted} exclude_chromosomes=${Flags.list(params.exclude_chromosomes)}." >&2
        echo "Its first contigs are:" >&2
        cut -f1 ${chrom_sizes} | head -5 | sed 's/^/  /' >&2
        echo "Name contigs in include_chromosomes, or leave it empty to keep every contig." >&2
        exit 1
    fi

    awk 'NR == FNR { keep[\$1] = 1; next } \$1 in keep' chromosomes.txt ${chrom_sizes} \\
        > selected.chrom.sizes

    # Emitted so BAM_COVERAGE can size itself from it. Counted here rather than
    # read from the file in a memory directive: a directive closure gets a
    # TaskPath, which java.nio.file rejects, and the read fails silently.
    CONTIG_COUNT=\$(wc -l < chromosomes.txt)

    # RPGC scales by the genome it normalises over, which excludes the contigs
    # that are ignored for normalisation (sex and mitochondrial).
    EFFECTIVE_GENOME_SIZE=\$(awk -v ignore='${ignore}' '
        BEGIN { n = split(ignore, skip, " "); for (i = 1; i <= n; i++) drop[skip[i]] = 1 }
        !(\$1 in drop) { total += \$2 }
        END { printf "%d", total }' selected.chrom.sizes)
    """
}

// map_only_included_chromosomes: the reference cut down to the chromosome
// selection, which alignment then uses in place of the whole one. Cached
// beside the indexes built from it, in the selection's own subdirectory.
process RESTRICT_FASTA {
    tag   "${genome}"
    label 'process_low'

    storeDir { References.mappingCache(params, genome) }

    input:
    tuple val(genome), path(fasta), path(fai), path(gzi), path(chromosomes)

    output:
    tuple val(genome), path("mapping.fa.gz"), path("mapping.fa.gz.fai"), path("mapping.fa.gz.gzi"), emit: reference
    // Which contigs this reference holds, for whoever finds the directory.
    tuple val(genome), path("contigs.txt"),                                                          emit: contigs

    script:
    """
    cp ${chromosomes} contigs.txt
    samtools faidx ${fasta} -r contigs.txt | bgzip -@ ${task.cpus} > mapping.fa.gz
    samtools faidx mapping.fa.gz
    """
}

// A barnyard well's reads are aligned once, to every member genome at the
// same time, so each read lands on the species it fits best. The hybrid holds
// each member's (mapping) reference with its contigs renamed <genome>|<contig>;
// epidex-split-species strips the prefix again after alignment. Cached like
// any reference, under the hybrid's own name (hg38+mm10/index/).
process HYBRID_REFERENCE {
    tag   "${hybrid}"
    label 'process_low'

    storeDir { References.mappingCache(params, hybrid) }

    input:
    tuple val(hybrid), val(genomes), path(fastas, stageAs: 'member_?/*')

    output:
    tuple val(hybrid), path("hybrid.fa.gz"), emit: fasta

    script:
    // Members in the hybrid's own (sorted) order, whatever order the channel
    // delivered them in, so the contig order is the same on every run.
    def by_genome = [genomes, fastas instanceof List ? fastas : [fastas]].transpose()
        .collectEntries { genome, fasta -> [genome, fasta] }
    def members = hybrid.tokenize('+')
    def parts = members.collect { genome ->
        "gzip -cdf ${by_genome[genome]} | sed 's/^>/>${genome}|/'"
    }.join('\n    ')
    """
    {
    ${parts}
    } | bgzip -@ ${task.cpus} > hybrid.fa.gz
    """
}
