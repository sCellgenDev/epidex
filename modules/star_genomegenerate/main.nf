process STAR_GENOMEGENERATE {
    tag   "${genome}"

    // Built once per genome and kept beside the reference, not in the work
    // directory: the index depends only on the reference, and rebuilding it
    // for every run is 27 minutes and 35 GB of NFS traffic that buys nothing.
    // An index already present here is used as-is and this process never runs,
    // which is also how a hand-built index for a very large genome gets in.
    // An index of a restricted reference lives in a subdirectory of its own.
    storeDir { References.mappingCache(params, genome) }

    // No 'process_high' label: a withLabel selector outranks a process-body
    // directive, so the label would silently override the derived memory below.
    // cpus comes from conf/modules.config, which profiles can override.
    // ~10 bytes/base: the measure behind the usual "32 GB for a mammalian
    // genome", scaled to whatever reference is actually being indexed.
    // Measured: 34.8 GB peak on the full GRCm39, against the 31 GB this
    // allocates -- attempt 2 covers the gap.
    memory { Sizing.starIndexMemory(fasta) * task.attempt }

    input:
    tuple val(genome), path(fasta)
    path  gtf

    output:
    tuple val(genome), path("star_index"), emit: index
    // No eval() version output here: storeDir accepts only val and path
    // outputs, and a cached index would have no command to evaluate anyway.
    // STAR_ALIGN reports the version, and it only runs when STAR was used.

    script:
    // Every STAR sizing parameter is computed from the genome being indexed
    // rather than configured. STAR validates none of them, and a value meant
    // for a mammalian genome silently produces a broken index on a chromosome
    // subset.
    //
    // Anything the caller set explicitly wins: STAR takes the last occurrence
    // of a repeated flag, so the automatic value is simply left out.
    def user_args  = task.ext.args ?: ''
    def ram_bytes  = Math.round(task.memory.toBytes() * 0.9d)
    def auto_sa     = user_args.contains('--genomeSAindexNbases')    ? '' : '--genomeSAindexNbases $SA_INDEX_NBASES'
    def auto_chrbin = user_args.contains('--genomeChrBinNbits')      ? '' : '--genomeChrBinNbits $CHR_BIN_NBITS'
    def auto_sparse = user_args.contains('--genomeSAsparseD')        ? '' : '--genomeSAsparseD $SPARSE_D'
    def auto_ram    = user_args.contains('--limitGenomeGenerateRAM') ? '' : "--limitGenomeGenerateRAM ${ram_bytes}"
    """
    # STAR cannot read compressed references. Decide on the filename rather
    # than with file(1), which is not present in the runtime image.
    case "${fasta}" in
        *.gz) gzip -cd ${fasta} > genome.fa ;;
        *)    cp ${fasta} genome.fa ;;
    esac
    # Only the annotation of contigs the reference has: a restricted
    # reference (map_only_included_chromosomes) is indexed against the
    # full GTF otherwise.
    grep '^>' genome.fa | sed 's/^>//; s/[[:space:]].*//' > contigs.txt
    case "${gtf}" in
        *.gz) gzip -cd ${gtf} ;;
        *)    cat ${gtf} ;;
    esac | awk -F '\t' 'NR == FNR { keep[\$1] = 1; next } /^#/ || (\$1 in keep)' contigs.txt - > genes.gtf

    GENOME_BASES=\$(grep -v '^>' genome.fa | tr -d '\\n' | wc -c)
    NUM_CONTIGS=\$(grep -c '^>' genome.fa)

    # genomeSAindexNbases: min(14, log2(bases)/2 - 1). Too large on a small
    # reference allocates a pre-index bigger than the genome; too small on a
    # large one makes every seed lookup a linear scan.
    SA_INDEX_NBASES=\$(python3 -c 'import math, sys; n = int(sys.argv[1]); print(max(4, min(14, int(math.log2(n) / 2 - 1))))' \$GENOME_BASES)

    # genomeChrBinNbits: STAR reserves 2^n bytes per contig. The default 18
    # (256 kB) is right for chromosomes and ruinous for a draft assembly --
    # 27k axolotl scaffolds would reserve 7 GB of otherwise empty bins.
    CHR_BIN_NBITS=\$(python3 -c 'import math, sys; n, c = int(sys.argv[1]), max(1, int(sys.argv[2])); print(max(11, min(18, int(math.log2(n / c)))))' \$GENOME_BASES \$NUM_CONTIGS)

    # genomeSAsparseD: the suffix array is the bulk of both the memory and the
    # build, and storing every D-th suffix divides it by D. Sensitivity for
    # short reads is unaffected at D=1..3 in STAR's own testing, so the cost is
    # a slower seed search, paid per alignment. Mammalian genomes stay dense;
    # only a reference large enough to make D=1 impractical pays that.
    SPARSE_D=\$(python3 -c 'import sys; n = int(sys.argv[1]); print(1 if n < 4e9 else (2 if n < 12e9 else 3))' \$GENOME_BASES)

    # STAR writes its suffix-array sort chunks into the genome directory: 76 GB
    # of them for a mouse genome, which on a shared filesystem is most of the
    # wall time. Build on node-local disk when there is room for it, then move
    # the finished index across once. Falling back to the task directory
    # matters: an HPC /tmp is often a 10 GB partition, and a build that fills
    # it dies after 20 minutes of work.
    NEEDED=\$(( GENOME_BASES * 15 ))
    SCRATCH_ROOT="\${TMPDIR:-/tmp}"
    AVAILABLE=\$(df -P "\$SCRATCH_ROOT" 2>/dev/null | awk 'NR == 2 { print \$4 * 1024 }')
    if [ -z "\$AVAILABLE" ] || [ "\$AVAILABLE" -lt "\$NEEDED" ]; then
        echo "star_genomegenerate: \$SCRATCH_ROOT has \${AVAILABLE:-0} bytes free, need ~\$NEEDED; building in the task directory instead" >&2
        SCRATCH_ROOT="\$PWD"
    fi
    SCRATCH=\$(mktemp -d "\$SCRATCH_ROOT/star_genomegenerate.XXXXXX")
    trap 'rm -rf "\$SCRATCH"' EXIT

    echo "genome: \$GENOME_BASES bases in \$NUM_CONTIGS contigs" >&2
    echo "  --genomeSAindexNbases \$SA_INDEX_NBASES --genomeChrBinNbits \$CHR_BIN_NBITS --genomeSAsparseD \$SPARSE_D" >&2
    echo "  building in \$SCRATCH" >&2

    mkdir -p "\$SCRATCH/index"
    STAR --runMode genomeGenerate \\
        --genomeDir "\$SCRATCH/index" \\
        --genomeFastaFiles genome.fa \\
        --sjdbGTFfile genes.gtf \\
        --runThreadN ${task.cpus} \\
        --outTmpDir "\$SCRATCH/tmp" \\
        ${auto_sa} \\
        ${auto_chrbin} \\
        ${auto_sparse} \\
        ${auto_ram} \\
        ${user_args}

    mv "\$SCRATCH/index" star_index

    # What was built, for whoever finds this directory later. The cache is
    # keyed by genome name, so this is the only record of which reference the
    # index actually came from.
    {
        echo "genome:    ${genome}"
        echo "fasta:     ${fasta}"
        echo "gtf:       ${gtf}"
        echo "bases:     \$GENOME_BASES"
        echo "contigs:   \$NUM_CONTIGS"
        echo "star:      \$(STAR --version)"
        echo "built:     \$(date -u +%Y-%m-%dT%H:%M:%SZ)"
        echo "sparseD:   \$SPARSE_D"
    } > star_index/mabid_index_source.txt

    rm -f genome.fa genes.gtf
    """
}
