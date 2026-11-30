# Alignment

gDNA goes through minimap2, cDNA through STAR. `RESCUE_CIS` is a second
minimap2 pass, on by default, over the small fraction of pairs whose mates
landed on different contigs. Barnyard chunks, aligned to a hybrid reference,
are then divided by species (`SPLIT_BY_SPECIES`) and every barcode gets a
species call (`BARNYARD_CALL`).

The three aligning processes carry **no resource label**, because their memory
is derived from the reference at runtime and a `withLabel` selector would
silently override it.

---

## MINIMAP2_ALIGN

`modules/minimap2_align/main.nf` · `minimap2 -ax sr | samtools view`

Aligns one gDNA chunk against its **own genome's** prebuilt `.mmi`. The chunk
and the index are joined by `meta.genome`, so a two-reference run cannot pair a
chunk with the wrong reference. A barnyard chunk's genome is its hybrid route
(`hg38+mm10`), so it is joined to the `MINIMAP2_INDEX_HYBRID` index instead.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `r1` `r2` | One trimmed chunk |
| `index` | The `.mmi` for this chunk's genome, prebuilt by `MINIMAP2_INDEX` |
| `read_mode` | `pe` \| `r1` \| `r2` — from `params.gdna_read_mode` |
| `fasta` | **Only to size the task.** Never read. `Sizing` needs the reference size to work out whether the index is split, and therefore how much of it is resident at once |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `bam` | `<id>.bam` — unsorted, name-grouped as the aligner emits it |
| `versions` | `minimap2 --version` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.gdna_read_mode` | `pe` | `r1`/`r2` map a single mate, for libraries where the other is unusable |
| `params.minimap2_args` | `''` | Appended **after** the derived flags |
| `-K` | *derived* | Query bases held per batch: `Sizing.batchSize(index, Sizing.alignMemory(index, task.cpus, fasta))`, 50M–500M. Derived from the base estimate rather than `task.memory`, so a retry with more memory does not change the command. An explicit `-K` in `minimap2_args` wins |
| `--split-prefix` | *derived* | Added by `Sizing.splitPrefix(fasta, ...)` whenever the index has parts to merge |
| `memory` | *derived* | `Sizing.alignTaskMemory(index, task.cpus, fasta)` — the resident index **part**, not the file, plus what the `-K` batch uses |
| `cpus` | `6` | SLURM: 8. Measured at 7.1 cores, 17.6 GB on the full run |
| `errorStrategy` | `retry` ×2 | See below |

</div>

### `-K` is the setting that decides whether it fits

`-K` is the number of query bases held per batch, and minimap2's own default of
500M assumes the index is comfortably resident. The pipeline scales it with
what is *left* after the index and never exceeds that default.

### A split index changes the output format

Past `-I`, minimap2 splits its index — and against a split index it emits **no
`@SQ` header lines at all** and repeats every read once per part. Measured on a
deliberately two-part index over 110 Mbp:

<div class="io-table dense" markdown>

| | records for 10,000 reads | `@SQ` lines | mapped |
|---|---:|---:|---:|
| one part | 10,175 | present | 2,157 |
| two parts, no `--split-prefix` | **20,280** | **0** | rejected |
| two parts, `--split-prefix` | 10,185 | present | 2,174 |

</div>

`samtools view` fails with *no SQ lines present in the header*, so the task dies
rather than corrupting anything — but the run stops, and nothing in the old code
chose `-I` or passed `--split-prefix`. Both are now derived.

`--split-prefix` writes temp files, so it is only asked for when the index
actually has parts to merge.

### The exit status is the aligner's, not the reader's

```bash
set -o pipefail
minimap2 ... | samtools view -bh -o out.bam -
status=(${PIPESTATUS[@]})
if [ "${status[0]}" -ne 0 ]; then ... fi
```

`set -o pipefail` reports the **rightmost** failure. So an aligner killed for
memory — which says nothing on the way out — surfaced as samtools'
"fail to read the header from -", exit 1. That names the wrong program and
hides the 137 that would have said what actually happened. The module now
checks `PIPESTATUS[0]` and, on 137, says so:

```text
minimap2 exited 137
  killed -- it needs more memory than this task reserved
```

!!! note "Why the aligners retry, when nothing else does"

    `conf/base.config` retries only on a signal, on the reasonable grounds
    that exit 1 usually means the data is wrong. An aligner is the exception:
    each task reads the whole index off shared storage — 8.1 GB for GRCh38,
    and a 32-chunk two-genome run does that 64 times — and neither minimap2
    nor STAR verifies what it got back.

    Observed once on the full two-genome library: minimap2 reported the index loaded,
    with the right contig count and the right total length, then emitted one
    `@SQ` line whose name was truncated to `KI`, and samtools refused the
    header. The same command on the same inputs and the same index then
    succeeded. The index was intact (194 `@SQ` lines, none malformed) and had
    been written 41 minutes earlier, so it was neither corrupt nor
    half-visible.

    One transient read should cost two minutes, not a run that is already an
    hour in. Genuinely bad input still fails — three times first.

---

## STAR_ALIGN

`modules/star_align/main.nf` · `STAR`

Aligns one cDNA chunk. cDNA is **spliced**, so it goes through STAR rather than
minimap2: `minimap2 -ax sr` has no splice awareness and systematically loses
reads that cross exon junctions.

Runs only when at least one reference has a GTF. Without any, no STAR index is
built and cDNA chunks are aligned by `MINIMAP2_ALIGN` instead; with no
annotation to assign genes from, every one of their reads is then rejected
`RR=no_gene`.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `r1` `r2` | One trimmed cDNA chunk |
| `index` | `star_index/` for this chunk's genome |
| `read_mode` | From `params.cdna_read_mode`. **Not** the genomic read mode |
| `fasta` | **Only to size the task.** Never read — see the note below |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `bam` | `<id>.bam`, renamed from `Aligned.out.bam` |
| `log` | `<id>.Log.final.out` |
| `versions` | `STAR --version` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.cdna_read_mode` | `r1` | The only value that works with 150 bp chemistry |
| `task.ext.args` | `''` | Extra STAR flags |
| `memory` | *derived* | `Sizing.starAlignMemory(fasta)` — the index size estimated from the FASTA, (3 + 5/`sparseD`) bytes/base, × 1.2 + 2 GB |
| `cpus` | `6` | SLURM: 8 |
| `errorStrategy` | `retry` ×2 | Same reasoning as minimap2 |

</div>

Fixed flags: `--outSAMtype BAM Unsorted`, `--outSAMunmapped Within`,
`--outSAMattributes NH HI AS nM NM`, `--readFilesCommand gzip -cd`.

!!! danger "Memory comes from the FASTA, not from the index STAR loads"

    A `memory` directive runs **before staging** and is handed a `TaskPath`, on
    which every way of enumerating a directory throws
    `ProviderMismatchException`. The previous version summed the index
    directory, caught that, returned 0, and handed every task the floor —
    which OOM-killed **all 77** STAR tasks of the gDNA + cDNA test library.

    So the figure is derived from the reference the index was built from. The
    FASTA travels down the channel purely to make that possible; nothing reads
    it.

!!! note "No `--limitBAMsortRAM`"

    The module writes `BAM Unsorted` and the sort happens downstream in
    `TAG_CHUNK`, so STAR never runs its own sorter.

!!! tip "Two flags worth considering"

    ```groovy
    ext.args = '--outFilterMultimapNmax 1'         // keep only unique alignments
    ext.args = '--outFilterMismatchNoverLmax 0.1'  // stricter mismatch rate
    ```

### Why `r1` is the only working cDNA mode

With 150 bp reads, cDNA R2 is barcode construct end to end — the Round 3, 2 and 1
tags, the UMI and its flanks, then polyT — with no genomic sequence in it. Pairing
therefore makes a well-formed read unalignable: measured, **1.44% mapped paired
against 7.59% once R2 was dropped**. `pe` and `r2` are wired up for 300 bp
chemistry, where R2 would run past the construct into transcript.

---

## RESCUE_CIS

`modules/rescue_cis/main.nf` · calls `epidex-cisrescue`

On by default. Re-aligns only the **trans-looking pairs** with their
near-misses kept, takes the best-scoring reading that puts both mates on one
contig, and **moves the records onto it**.

It sits here, before the tagger, on purpose: everything downstream — cut sites,
duplicate ranks, coverage tracks, matrices — then needs no knowledge of it at
all.

gDNA paired-end only: it runs when `rescue_cis_ties` is on **and**
`gdna_read_mode = 'pe'`. A single mate has no pair to reclassify.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `bam` | One aligned chunk from `MINIMAP2_ALIGN` |
| `index` | **The same** `.mmi` the chunk was aligned against, re-joined by genome. Alignment tasks finish out of order, so pairing its output against a separately-ordered index channel would hand a chunk the wrong reference |
| `fasta` | Only to size the index part; never read |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `bam` | `<id>.rescued.bam` |
| `stats` `***` | `<id>.cis_rescue.yaml` → `statistics/cis_rescue/`. Per chunk: how many pairs looked trans, how many had a free cis reading, how many survived the margin |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.rescue_cis_ties` | `true` | Switches the whole stage on or off |
| `params.rescue_min_margin` | `50` | How far the winning cis reading must beat the best **rival cis** reading, in alignment score. The pair-aware analogue of MAPQ |
| `params.rescue_max_alternatives` | `20` | minimap2 `-N` for this pass only. Recall against cost on hg38 trans pairs: 5 → 17,593 rescues in 100s; 10 → 24,543 in 108s; 20 → 32,627 in 128s |
| `params.rescue_min_pair_score` | `0` | Floor on the winning pair's total score, both mates. Off by default and deliberately so |
| `params.rescue_max_dinucleotide` | `0.5` | `--max-dinucleotide-fraction`: a pair is skipped when either mate's commonest 2-mer covers more than this fraction of it. Such a read matches thousands of places equally, so it could never clear the margin, and it is minimap2's worst case |
| `params.minimap2_args` | `''` | Passed through, so a candidate is re-scored the way it was first aligned |
| `params.max_fragment_length` | `5000` | Used as `--locus-window`: two placements closer together than a fragment are the same locus, not rival readings |
| `params.rescue_passes_mapq` | `true` | Read by `TAG_CHUNK`, not here — it lets an `mR` read past `mapq_threshold` |
| `memory` | *derived* | `Sizing.alignMemory(index, task.cpus, fasta)` — the resident index part, as for `MINIMAP2_ALIGN` |
| `cpus` | `6` | Must be set in `conf/modules.config`: with no label and no `withName` entry it would get 1 |

</div>

### What it writes on a rescued read

<div class="io-table" markdown>

| Tag | |
|---|---|
| `mR` | `tie` — the cis reading scores exactly what the aligner's own placement scored. `better` — it scores strictly higher (rare: 0.4% of hg38 trans pairs, 0.7% of axolotl's) |
| `mQ` | The margin: how far the winning reading beats the best rival reading that puts the counted mate elsewhere, capped at 255. `0` means the pair sits equally well in two places; `255` means nothing else can hold it |

</div>

Reads without `mR` were not touched, so filtering is straightforward:

```bash
samtools view -e '![mR]' ...       # exclude everything the rescue moved
samtools view -e '[mQ] >= 50' ...  # keep only the confident rescues
```

!!! info "The first alignment pass is left untouched, deliberately"

    Asking *it* for the near-misses would be cheaper, but measured on 3.6M
    hg38 pairs it changes **227,012 primary records (3.1%)** and shifts 0.27%
    of counted reads — minimap2 picks its primary at the chaining stage, and
    retaining more candidates reorders what wins. A run with the flag on would
    then differ from one without it for reasons unrelated to the rescue.

    The second pass costs an extra alignment of the trans fraction instead:
    ~1.4% of reads on hg38, ~17% on a fragmented assembly like AmexG.

See [The cis rescue](../dev/rescue.md) for the full argument, including the `oD` calibration that chose `rescue_min_margin = 50`.

---

## SPLIT_BY_SPECIES

`modules/split_by_species/main.nf` · calls `epidex-split-species`

Divides a **barnyard** chunk — aligned once against the hybrid of its well's
genomes — into one BAM per member genome, with each genome's own contig names
restored. From here each part is an ordinary chunk of its genome: tagged
against that genome's cut sites and merged with its other chunks.

A fragment goes where its primary alignments are: both mates on one genome go
there; a chimera with mates on two genomes goes to the mate with the higher
MAPQ (a tie to the first member, and counted); an unaligned fragment goes to the
first member, so it is still counted as unaligned rather than lost. A read of
sequence the two genomes share gets a low MAPQ on the hybrid and is rejected
downstream like any other multi-mapper.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `bam` | One aligned chunk whose genome is a hybrid route |
| `adapter_config` | The library's, for the barcode of each counted fragment |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `bams` | `species/<id>.<genome>.bam`, one per member genome |
| `counts` | `<id>.species_counts.tsv.gz` — per barcode (and per epitope), the fragments that aligned at or above `mapq_threshold` to each genome. The input to `BARNYARD_CALL` |
| `stats` `***` | `<id>.species_split.yaml`, per chunk. Summed per library by `MERGE_SPECIES_STATS` into `<library>__<modality>__<hybrid>.species_split.yaml` → `statistics/barnyard/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.mapq_threshold` | `10` | What counts as a confident alignment for the species call |
| *(resources)* | | `process_low`. SLURM: `cpus = 2`, `memory = 4 GB`, `time = 2 h` |

</div>

gDNA only: cDNA of barnyard wells is not aligned, and the run logs a warning
saying so.

---

## BARNYARD_CALL

`modules/barnyard/main.nf` · calls `epidex-barnyard`

Calls the species of every barcode in a library's barnyard wells, from every
chunk's `SPLIT_BY_SPECIES` counts:

<div class="io-table" markdown>

| Call | |
|---|---|
| `<genome>` | At least `barnyard_min_fraction` of the barcode's fragments are on that genome |
| `mixed` | No genome reaches that fraction, and the barcode has at least `barnyard_min_fragments` fragments: two cells of different species shared a barcode |
| `uncertain` | No genome reaches it, and there are too few fragments to tell |

</div>

Each call also carries a `confidence`: the lower end of the 95% Wilson interval
of the majority fraction.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | `<library>__<modality>__<hybrid>` |
| `counts` | Every chunk's `species_counts.tsv.gz` |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `cells` `***` | `<stem>.species.tsv.gz` — one call per barcode → `statistics/barnyard/` |
| `epitopes` `***` | `<stem>.species_epitopes.tsv.gz` — the same per epitope → `statistics/barnyard/` |
| `stats` `***` | `<stem>.barnyard.yaml` — the per-library summary → `statistics/barnyard/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.barnyard_min_fraction` | `0.9` | Share of a barcode's fragments on one genome to call it |
| `params.barnyard_min_fragments` | `100` | Below this an undecided barcode is `uncertain`, not `mixed` |
| *(resources)* | | `process_low`. SLURM: `cpus = 2`, `memory = 4 GB`, `time = 2 h` |

</div>

The calls are handed to both `CELL_WHITELIST`s and to `MUDATA`. A barnyard
barcode is kept only on the genome it is called for, so a `mixed` barcode is in
no matrix, and a mouse cell's few fragments that align to hg38 do not make it a
human cell as well. The tables themselves keep every barcode.
