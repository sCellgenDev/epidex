# Reference preparation

Ten processes, run **once per genome and not once per chunk**. Seven of them
use `storeDir` (`BGZIP_FASTA`, `RESTRICT_FASTA`, `MINIMAP2_INDEX`,
`STAR_GENOMEGENERATE`, `CUT_SITE_INDEX`, `HYBRID_REFERENCE`, `MAPPABILITY`), so
their output is written beside the reference under
`<reference_dir>/<genome>/index/` and the process does not run at all when it
is already there. The other three — `CHROMOSOME_SET`, `DIGEST_HISTOGRAM` and
`MAPPABILITY_TRACK` — take seconds and run every time.

```text
references/mm10/
├── Mus_musculus.GRCm39.dna_sm.primary_assembly.fa.gz
├── Mus_musculus.GRCm39.116.chr.gtf.gz
├── mm10-blacklist.v2.bed.gz
└── index/
    ├── genome.fa.gz  .fai  .gzi     BGZIP_FASTA
    ├── chrom.sizes                  BGZIP_FASTA
    ├── genome.mmi                   MINIMAP2_INDEX
    ├── star_index/                  STAR_GENOMEGENERATE
    ├── cut_sites/AGCT-TGCA/         CUT_SITE_INDEX
    ├── mappability/rl150/10000/     MAPPABILITY
    └── restricted_<8 hex>/          only with map_only_included_chromosomes:
        ├── mapping.fa.gz  .fai  .gzi    RESTRICT_FASTA
        ├── contigs.txt
        ├── genome.mmi  star_index/      built from mapping.fa.gz
        └── mappability/...
```

A barnyard run also caches its hybrid reference under the hybrid's own name,
for example `<reference_dir>/hg38+mm10/index/hybrid.fa.gz`
([HYBRID_REFERENCE](#hybrid_reference)).

That directory is the pipeline's **only** write outside `outdir` and the work
directory, which is why the run log names it explicitly:

```text
genome 'mm10': .../references/mm10/Mus_musculus.GRCm39.dna_sm.primary_assembly.fa.gz
         gtf: .../references/mm10/Mus_musculus.GRCm39.116.chr.gtf.gz
         blacklist: .../references/mm10/mm10-blacklist.v2.bed.gz
         index cache: .../references/mm10/index
```

!!! warning "The cache is keyed by genome **name**, not by content"

    Replacing the FASTA or GTF behind a name that already has an index means
    deleting that genome's `index/` directory; nothing detects the swap. The
    alternative — a content hash in the path — would make the directory
    unguessable, and an unguessable directory cannot be populated by hand,
    which is the more valuable property.

    Each STAR index records what it was built from in
    `star_index/mabid_index_source.txt`.

!!! danger "Do not start two runs against the same not-yet-built genome"

    They will both build into the same directory. Build once — any single run
    will do — then fan out.

<div class="io-table" markdown>

| `params.index_dir` | Effect |
|---|---|
| `null` *(default)* | Cache under `<reference_dir>/<genome>/index` |
| `'/scratch/indexes'` | Cache there instead — for a read-only reference tree |
| `false` | No cache; indexes are rebuilt in the work directory (the older behaviour) |

</div>

---

## BGZIP_FASTA

`modules/prepare_genome/main.nf` · `samtools`, `bgzip`

Normalises the reference to **bgzip** and indexes it. Ensembl distributes plain
gzip, which `samtools faidx` refuses; already-bgzipped input passes through
untouched. Decides on the filename and the `gzip -t` result rather than with
`file(1)`, which is not in the runtime image.

<div class="io-table" markdown>

| Input | |
|---|---|
| `genome` | The genome name, used as the `storeDir` key and carried on every downstream channel |
| `fasta` | The reference FASTA, bgzipped or plain gzip |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `fasta` | `genome.fa.gz` |
| `fai` | `genome.fa.gz.fai` |
| `gzi` | `genome.fa.gz.gzi` |
| `chrom_sizes` | `chrom.sizes` — `cut -f1,2` of the `.fai` |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| `storeDir` | `References.indexCache(params, genome)` |
| *(resources)* | `process_low`; `cpus = 4`. SLURM `memory = 8 GB`, `time = 2 h` |

</div>

Measured: 2m 31s for two genomes, paid once rather than every run.

!!! note "No version output"

    `storeDir` accepts only `val` and `path` outputs, so there is no
    `eval()` version channel here. `JOIN_EPITOPE_BAMS` reports the samtools
    version, and it always runs.

---

## RESTRICT_FASTA

`modules/prepare_genome/main.nf` · `samtools faidx -r`, `bgzip`

Cuts the reference down to the chromosome selection, so alignment maps against
those contigs only. **Runs only with `map_only_included_chromosomes`**, and only
when `include_chromosomes` or `exclude_chromosomes` actually leaves something
out (`References.restrictsMapping`). Otherwise alignment uses the whole
`genome.fa.gz`.

Mapping to every contig is the default because a read that belongs on a
left-out scaffold is otherwise placed on whichever chromosome scores next best.
Cut sites are looked up on the whole reference either way.

<div class="io-table" markdown>

| Input | |
|---|---|
| `genome` | Genome name |
| `fasta` `fai` `gzi` | The bgzipped reference from `BGZIP_FASTA` |
| `chromosomes` | `chromosomes.txt` from `CHROMOSOME_SET` |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `reference` | `mapping.fa.gz` + `.fai` + `.gzi` — what `MINIMAP2_INDEX`, `STAR_GENOMEGENERATE`, `MAPPABILITY` and the aligners then use |
| `contigs` | `contigs.txt` — which contigs this reference holds, for whoever finds the directory |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| `storeDir` | `References.mappingCache(params, genome)`: `index/restricted_<8 hex>/`, the hex an MD5 of the include and exclude lists. Each selection gets its own directory, and so do the indexes built from it |
| *(resources)* | `process_low` |

</div>

---

## MINIMAP2_INDEX

`modules/prepare_genome/main.nf` · `minimap2 -x sr -d`

Builds the gDNA aligner's `.mmi` once, rather than letting every alignment task
index the genome on the spot — which is where the previous pipeline burned CPU
across every `.part` file.

<div class="io-table" markdown>

| Input | |
|---|---|
| `genome` | Genome name |
| `fasta` | `genome.fa.gz` from `BGZIP_FASTA`, or `mapping.fa.gz` from `RESTRICT_FASTA` |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `index` | `genome.mmi`, or `genome.I16G.mmi` when the reference is large enough to split |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| `storeDir` | `References.mappingCache(params, genome)` — the index cache, or its `restricted_<8 hex>/` subdirectory |
| `memory` | `Sizing.indexMemory(fasta)` — ~5 bytes/base + 2 GB; for a split index, one 16 Gbp part at ~9 bytes/base with 25% headroom. `× task.attempt` |
| `-I` | `Sizing.minimapIndexBatch(fasta)` — **derived, not configurable** |
| *(resources)* | `cpus = 6` (SLURM: 8), `time = 4 h`. **No resource label** |

</div>

!!! important "The `-I` batch size is in the filename"

    `storeDir` keys on the filename, and an `.mmi` built at a different `-I`
    is a **different artifact**: it holds a different number of parts, which
    changes both what alignment costs and what it finds.

    Without the batch size in the name, raising it would change nothing at all
    — `storeDir` would serve the existing `genome.mmi`, the build would be
    skipped, and `Sizing.alignMemory` would meanwhile size for parts the index
    does not have. Silently, and visible only as an unexplained lack of
    speedup.

!!! danger "Do not set `-I` in `params.minimap2_args`"

    minimap2 takes the **last** occurrence of a repeated flag, so an `-I` there
    silently replaces the derived one. Measured on a 28 Gbp assembly: `-I 8G`
    is **7.6× slower** than the 16G the pipeline now derives, *and* invents
    alignments a single-part search does not make. See
    [Reference indexing](../dev/indexing.md#index-parts-fewer-is-faster-and-more-accurate).

---

## STAR_GENOMEGENERATE

`modules/star_genomegenerate/main.nf` · `STAR --runMode genomeGenerate`

Builds the cDNA aligner's index. The longest single job in the pipeline —
**20m 41s** and ~37 GB on a full mouse genome — and therefore the one that
most benefits from being cached.

It is driven by the **cDNA branch**, not by the reference channel, so a
gDNA-only run builds no STAR index at all even when a GTF happens to sit next
to the FASTA.

<div class="io-table" markdown>

| Input | |
|---|---|
| `genome` | Genome name |
| `fasta` | `genome.fa.gz` (or `mapping.fa.gz`). Decompressed to `genome.fa` in the task, because STAR cannot read a compressed reference |
| `gtf` | The genome's **own** GTF, joined by name. A two-reference run has two annotations, and pairing them by order would be silently wrong rather than an error. Cut to the contigs the FASTA holds before indexing |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `index` | `star_index/`, plus `star_index/mabid_index_source.txt` recording the FASTA, GTF, base count, contig count, STAR version, build date and `sparseD` |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| `storeDir` | `References.mappingCache(params, genome)` |
| `memory` | `Sizing.starIndexMemory(fasta)` — a genome term (~3 bytes/base) plus a suffix-array term (~9 bytes/base ÷ `genomeSAsparseD`) |
| `task.ext.args` | Extra STAR flags. **An explicitly supplied flag suppresses the computed one** rather than being appended alongside it |
| *(resources)* | `cpus = 6` (SLURM: 16), `time = 4 h`. **No resource label** |

</div>

### Four STAR parameters that are computed, not configured

STAR validates none of them, and a value chosen for a mammalian genome silently
produces a broken index on anything else — which is why the previous pipeline
carried a different hardcoded `--genomeSAindexNbases` in every test profile.

<div class="io-table" markdown>

| Flag | Computed as |
|---|---|
| `--genomeSAindexNbases` | `max(4, min(14, log2(bases)/2 - 1))`. Too large on a small reference allocates a pre-index bigger than the genome; too small on a large one makes every seed lookup a linear scan |
| `--genomeChrBinNbits` | `max(11, min(18, log2(bases/contigs)))`. STAR reserves 2^n bytes **per contig**, so the default 18 (256 kB) is right for chromosomes and ruinous for a draft assembly — 27k axolotl scaffolds would reserve 7 GB of empty bins |
| `--genomeSAsparseD` | `1` below 4 Gbp, `2` below 12 Gbp, `3` above. The suffix array is most of both the memory and the build, and storing every D-th suffix divides it. Sensitivity for short reads is unaffected at D = 1..3 in STAR's own testing; the cost is a slower seed search, paid per alignment |
| `--limitGenomeGenerateRAM` | 90% of the task's allocation, so STAR keeps itself inside the budget rather than being killed for leaving it |

</div>

### It builds on node-local scratch

STAR writes its suffix-array sort chunks into `--genomeDir`, **not** into
`--outTmpDir`: measured, `--outTmpDir` stayed empty for an entire build while
the genome directory grew to 26 GB and 76 GB of writes went to NFS.

The module therefore builds into `$TMPDIR` and moves the finished index across
once — **after checking free space**, because an HPC `/tmp` is often a 10 GB
partition and a build that fills it dies twenty minutes in. If there is not
room it falls back to the task directory and says so.

!!! tip "A hand-built index is used as-is"

    If `star_index/` already exists in the cache directory, this process does
    not run. That is the only practical route for a reference too large to
    index inside a pipeline job: build it once with whatever resources it
    takes, drop it in, and every run afterwards just uses it.

---

## CUT_SITE_INDEX

`modules/cut_site_index/main.nf` · calls `epidex-cutsites`

Scans the reference once for every configured restriction motif and stores the
positions as a sorted `int32` array per contig. This is the one thing per-chunk
tagging cannot derive for itself: a chunk's reads are spread across the whole
genome, so each task needs *every* motif position rather than a contig's worth.

GRCh38 with the two restriction-site 4-mers is **27,954,573 sites, 107 MB, loading in
0.02 s**. Scanning the FASTA instead is 1m 5s — affordable once per reference,
not 68 times.

<div class="io-table" markdown>

| Input | |
|---|---|
| `genome` | Genome name |
| `fasta` `fai` `gzi` | The bgzipped reference and its indexes |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `index` | A directory named for the motifs it holds: `AGCT-TGCA/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.restriction_motifs` | `['TGCA', 'AGCT']` | HpyCH4V, AluI. Passed as repeated `--motif` |
| `storeDir` | | `References.indexCache(params, genome, "cut_sites")` |
| `memory` | | `Sizing.cutSiteMemory(fasta, motifs)` — one int32 per site, a site every ~256 bp per motif, held twice while the per-motif scans are concatenated |
| *(resources)* | | `cpus = 1`, `time = 2 h`. **No resource label** |

</div>

!!! note "The motifs are in the path on purpose"

    `index/cut_sites/AGCT-TGCA/` — sorted and joined. A cache built for one
    enzyme pair answers nothing about another, so changing
    `--restriction_motifs` builds a new index rather than silently reusing one
    of the wrong enzymes.

!!! info "`int32` is not a detail"

    The positions are searched with `np.searchsorted` against a window built
    from Python ints, which are `int64`. numpy resolves the mismatch by casting
    the **index** — copying every site on the contig, per read. Measured at
    over 5 ms a call against 2 µs when the dtypes agree: a 2500× difference
    that looks exactly like a hung process. The search bounds are now built in
    the array's own dtype.

---

## DIGEST_HISTOGRAM

`modules/digest_histogram/main.nf` · calls `epidex-digest`

What a **complete digest** of the reference with the configured enzymes would
give: the distance between every pair of neighbouring cut sites, as a
histogram. It is the ceiling the observed fragment lengths are read against.

Read from the `CUT_SITE_INDEX` cache rather than the FASTA, so it costs seconds
and leaves that cache's contents untouched: adding it to `CUT_SITE_INDEX`
itself would invalidate every cached index.

<div class="io-table" markdown>

| Input | |
|---|---|
| `genome` | Genome name |
| `cut_sites` | The `AGCT-TGCA/` cache directory |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `csv` `***` | `<genome>.<motifs>.digest.csv` (columns `fragment_length`, `fragments`) → `reference/` |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| *(resources)* | `process_single` |

</div>

The same summary appears as `in_silico_digest` in each library's
fragment-length file ([JOIN_STATS](tagging.md#the-fragment-length-file)).

---

## CHROMOSOME_SET

`modules/prepare_genome/main.nf` · `awk`

Decides which contigs the results describe (the split BAMs and everything made
from them: coverage tracks, fragment files, matrices), and computes the
effective genome size RPGC needs. **Not cached**, because it depends on the
run's chromosome selection and not only on the reference.

<div class="io-table" markdown>

| Input | |
|---|---|
| `genome` | Genome name |
| `chrom_sizes` | `chrom.sizes` from `BGZIP_FASTA` |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `chromosomes` | `chromosomes.txt` — one selected contig name per line |
| `chrom_sizes` | `selected.chrom.sizes` — the same, with lengths |
| `effective_size` | `EFFECTIVE_GENOME_SIZE` as an `env` value: the selected contigs minus `ignore_for_normalization` |
| `contig_count` | `CONTIG_COUNT` as an `env` value — what `BAM_COVERAGE` sizes itself from |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.include_chromosomes` | `[]` | What to keep: empty keeps every contig; otherwise `standard`, contig names, or both (`['standard', 'chrEBV']`) |
| `params.exclude_chromosomes` | `[]` | Contig names dropped from whatever `include_chromosomes` kept |
| `params.map_only_included_chromosomes` | `false` | Also align against the selection only (see [Configuration options](../configuration.md#chromosome-selection)) |
| `params.ignore_for_normalization` | `['X','Y','M','MT','chrX','chrY','chrM']` | Excluded from the effective genome size. Both naming conventions, so one default serves both reference styles |
| *(resources)* | | `process_low`; SLURM `cpus = 1`, `memory = 2 GB`, `time = 15 m` |

</div>

### `standard` is naming-agnostic

It matches on the contig **core** — the name with any `chr` prefix removed —
so it selects Ensembl `1..19,X,Y,MT` and UCSC `chr1..chr19,chrX,chrY,chrM`
alike. A bare `^chr` pattern would select **nothing at all** on an Ensembl
reference, which is why `standard` is not a pattern.

The optional trailing `p`/`q` accepts assemblies that name chromosome **arms**
rather than chromosomes. Axolotl (`AmexG_v6.0-DD`) is one: its contigs are
`chr1p`, `chr1q` … `chr14q`, because the chromosomes are large enough that the
arms are assembled separately. Without it, `standard` selected nothing there
and the run stopped — correctly, and with a message, but for a reason that is a
naming convention rather than a mistake.

### It fails loudly on an empty selection

```text
No contigs selected from chrom.sizes by include_chromosomes=[standard] exclude_chromosomes=[].
Its first contigs are:
  scaffold_0001
  scaffold_0002
  ...
Name contigs in include_chromosomes, or leave it empty to keep every contig.
```

An empty selection would otherwise be a run that reports success having written
almost nothing.

!!! note "`CONTIG_COUNT` is emitted as a value, not read from the file"

    A `memory {}` closure is handed a `nextflow.processor.TaskPath`, whose
    `toString()` is the staged name and which `java.nio.file.Files` rejects
    with `ProviderMismatchException`. Reading `chromosomes.txt` there returned
    0, `Sizing.coverageMemory` fell back to its floor, and all nine coverage
    tasks were killed at 2 GB while asking for the 6 GB the function exists to
    give them.

---

## HYBRID_REFERENCE

`modules/prepare_genome/main.nf` · `gzip`, `sed`, `bgzip`

For **barnyard wells** — wells the workbook assigns to more than one genome
(`hg38+mm10`). Their reads are aligned once, against every member genome at the
same time, so each read lands on the species it fits best. This concatenates
the members' mapping references into one FASTA, with every contig renamed
`<genome>|<contig>`; `SPLIT_BY_SPECIES` strips the prefix again after
alignment.

Runs only when some library routes reads to a hybrid. Its index is built by
`MINIMAP2_INDEX_HYBRID`, the same process as `MINIMAP2_INDEX` under another
name. Nothing else is built for a hybrid: cut sites, chromosome sets and
annotation stay per member genome, because the reads are divided before
tagging. cDNA of barnyard wells is not aligned (the run logs a warning).

<div class="io-table" markdown>

| Input | |
|---|---|
| `hybrid` | The route name, members joined by `+` |
| `genomes` `fastas` | Each member's mapping reference, staged as `member_?/*` |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `fasta` | `hybrid.fa.gz`, members in the hybrid's own (sorted) order, so the contig order is the same on every run |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| `storeDir` | `References.mappingCache(params, hybrid)` — e.g. `<reference_dir>/hg38+mm10/index/` |
| *(resources)* | `process_low`. SLURM: `cpus = 2`, `memory = 4 GB`, `time = 2 h` |

</div>

---

## MAPPABILITY

`modules/mappability/main.nf` · calls `epidex-mappability`

Measures, per bin, the fraction of simulated reads that align back to where
they came from — using **this run's own aligner, index and MAPQ threshold**,
because the question is not "is this region unique in principle" but "would a
read from here have survived this pipeline".

Off by default: it costs one alignment pass over the reference. Measured on the
full GRCm39: 13.3M simulated reads, **under 5 minutes** at 12 threads.

<div class="io-table" markdown>

| Input | |
|---|---|
| `genome` | Genome name |
| `fasta` `fai` `gzi` | The mapping reference: `genome.fa.gz`, or `mapping.fa.gz` with `map_only_included_chromosomes` |
| `index` | The same `.mmi` `MINIMAP2_ALIGN` uses |
| `chrom_sizes` | `selected.chrom.sizes` from `CHROMOSOME_SET` |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `counts` | `mappability.npz` — the measurement, and the only cached part |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.mappability` | `false` | |
| `params.mappability_read_length` | `150` | Match the reads being mapped: shorter reads are less uniquely placeable, so a track built at the wrong length flatters or penalises the wrong regions |
| `params.mappability_stride` | `200` | ~50 simulated reads per 10 kb bin, giving a binomial standard error of ~0.07 — enough to separate 1.0 from 0.5, which is the distinction that matters. Halving it doubles the cost and halves nothing that is used |
| `params.bin_size` | `10000` | In the cache path, because a track at one bin size answers a different question than another |
| `params.mapq_threshold` | `10` | The run's own threshold |
| `storeDir` | | `References.mappingCache(params, genome, "mappability/rl<read_length>/<bin_size>")` |
| `memory` | | `Sizing.alignMemory(index, task.cpus, fasta)` — sized by the resident index part, as for `MINIMAP2_ALIGN`. `cpus = 8` |

</div>

!!! warning "Memory is derived from the `.mmi`, not fixed"

    This loads the whole index exactly as `MINIMAP2_ALIGN` does, so it needs
    the same memory. A flat 8 GB was enough on a chromosome and 5 GB short on
    the mouse genome, where the index alone is 7 GB — minimap2 was killed, its
    stdout closed, and the only visible symptom was an empty SAM stream.

---

## MAPPABILITY_TRACK

`modules/mappability/main.nf` · calls `epidex-mappability --from-npz`

Renders the cached measurement into a publishable bigWig and a statistics YAML.

**No `storeDir`, deliberately.** It is seconds of work from the cached `.npz`,
and rendering it per run is also more correct — the track follows the run's
selected chromosome set, which the genome-wide measurement cannot know. A
`storeDir` output also lives beside the reference rather than in a task
directory, and the publisher leaves it there: the files would exist but never
reach `outs/`.

<div class="io-table" markdown>

| Input | |
|---|---|
| `genome` | Genome name |
| `counts` | `mappability.npz` from `MAPPABILITY` |
| `chrom_sizes` | `selected.chrom.sizes` |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `bigwig` `***` | `<genome>.rl<read_length>.<bin_size>.mappability.bw` → `outs/<genome>/bigwig/` |
| `stats` `***` | `<genome>.mappability.yaml` → `statistics/` |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| *(resources)* | `cpus = 1`, `memory = 8.GB × task.attempt`. **No resource label** |

</div>

Bins with no simulated reads at all — an assembly gap — are `NaN`, deliberately
distinct from `0.0`, and absent from the track rather than zero.
See [Mappability](../dev/mappability.md) for why it is a mask rather than a rescaling, and what it replaced.
