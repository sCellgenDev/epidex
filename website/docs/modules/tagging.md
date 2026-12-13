# Tagging and range tasks

The biology goes onto the reads here. The work is split by what it needs:

<div class="io-table" markdown>

| | Needs the other chunks? | |
|---|---|---|
| Cut-site assignment | no | Depends only on the read and the reference |
| Epitope, sample, well, cell | no | Read from the record's own encoded QNAME |
| Mate topology, fragment length | no | `SPLIT_FASTQ` keeps mates in lockstep, so a pair is never split across chunks |
| QC verdicts (MAPQ, splice, demux) | no | Properties of one record |
| **Duplicate ranking** | **yes** | Copies of one molecule land in arbitrary different chunks, so the group only exists in a globally sorted stream |

</div>

So everything in the first four rows is `TAG_CHUNK`, once per chunk, and only
the last is the duplicate ranking, one range of the library per task, merged
straight out of the chunks. That split took the critical path
from 41.3 minutes to 13.1 (**3.2×**) while using *less* total CPU — see
[Parallelism over the merged BAM](../dev/parallelism.md).

---

## MEASURE_CLIP

`modules/measure_clip/main.nf` · calls `epidex-tag --stage measure`

Measures how far each mate's 5' adapter block runs **past what the read layout
describes**: the part of the soft clip that is adapter, not genome, beyond the
DPM (R1) or barcode stack (R2) the layout accounts for. It reads the library's
**first aligned gDNA chunk** with a widened window and takes the most common
distance from the layout-derived read start to the nearest cut site. Every
chunk of that library and genome is then tagged with that offset, which is what
keeps `oD` at 0 for a correctly placed read.

Once per library and genome (a genome fed by two routes is measured once). Not
for cDNA, which has no cut sites to measure against, and not at all when
`adapter_clip_length` is set.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `bam` | The library's first aligned chunk (`part == 1`) for this genome |
| `adapter_config` | The read layout, for the adapter lengths it describes |
| `cut_sites` | The genome's `CUT_SITE_INDEX` directory |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `yaml` `***` | `<library>__<modality>__<genome>.adapter_clip.yaml` — the offset per mate, with the `oD` histogram it was read from → `statistics/adapter_clip/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.adapter_clip_length` | `null` | `null` runs this process; a value replaces the measurement altogether |
| `params.restriction_motifs` | `['TGCA','AGCT']` | |
| `params.mapq_threshold` | `10` | |
| `params.gdna_read_mode` | `pe` | |
| *(resources)* | | `process_low` |

</div>

---

## TAG_CHUNK

`modules/tag_chunk/main.nf` · `epidex-bamtags` | `samtools fixmate` | `epidex-tag --stage chunk` | `samtools sort`

Everything a read can be told from **itself and the reference**, decided one
chunk at a time.

It runs as a **single pipe** so the chunk is read and written once: `bamtags`
decodes the QNAME, `fixmate` fills in the mate coordinates the fragment length
needs, `epidex-tag` adds the biology, and the sort at the end is the one
the range tasks require anyway. No intermediate BAM is materialised for it.

```bash
epidex-bamtags --bam-in in.bam --bam-out tags.unsorted.bam
samtools fixmate -m -u tags.unsorted.bam - \
  | epidex-tag --stage chunk --bam-in - --bam-out - ... \
  | samtools sort -o out.bam -
```

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | Chunk identity, carrying `modality`, `genome`, `sample` |
| `bam` | One aligned chunk, from `MINIMAP2_ALIGN`/`RESCUE_CIS` or `STAR_ALIGN` |
| `adapter_config` | The read layout, barcode set and plate map, so a `BC` string can be interpreted into epitope, sample and well |
| `cut_sites` | The genome's `CUT_SITE_INDEX` directory — every motif position, because a chunk's reads span the whole genome |
| `clip_offsets` | The library's `MEASURE_CLIP` YAML, or the `NO_CLIP_OFFSETS` sentinel for cDNA and when `adapter_clip_length` is set |
| `gtf` | The genome's own GTF, for the cDNA gene assignment. May be empty |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `bam` | `<id>.tags.bam` — coordinate-sorted, with its CSI index `<id>.tags.bam.csi`, written by the sort as it goes; the range plan counts the reads with it, and each range task reads its own range through it |
| `fragment_lengths` | `<id>.fragment_lengths.yaml` — a per-chunk histogram, summed in `JOIN_STATS` |
| `versions` | `pysam` version |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.restriction_motifs` | `['TGCA','AGCT']` | Repeated `--motif` |
| `params.motif_upstream` | `10` | Maximum `oD` upstream of the assigned cut site |
| `params.motif_downstream` | `4` | …and downstream |
| `params.mapq_threshold` | `10` | Below this a read is failed `RR=low_mapq` |
| `params.max_fragment_length` | `5000` | Pairs spanning more are treated as religated: they keep their mate tags but get the `fL=0` sentinel |
| `params.adapter_clip_length` | `null` | How much of the 5' soft clip is ligated adapter rather than genome. `null` derives it per read from the barcodes it carries, plus the offset `MEASURE_CLIP` measured for the library; a number applies to both mates; `'R1=10,R2=93'` sets them apart. **Quoted in the command**, since a shell would otherwise split on the comma |
| `params.require_mate_cut_site` | `true` | `pe` only: both mates must be on a restriction site, not only the counted one. A mate whose partner is not is failed `RR=mate_no_motif_nearby` |
| `params.gdna_read_mode` / `cdna_read_mode` | | Passed as `--read-mode`; also decides whether `fixmate` runs at all |
| `params.rescue_passes_mapq` | `true` | Adds `--rescue-passes-mapq`, so an `mR` read is not failed as `low_mapq` |
| *(resources)* | | `process_low`, `cpus = 2`, `memory = 4.GB`. SLURM: `cpus = 2`, `memory = 6 GB` — measured at **1.8 cores, 2.7 GB** on the full library, so 2 is the fit rather than a guess |

</div>

### What it writes

<div class="io-table" markdown>

| Tags | |
|---|---|
| `DS` `oD` `RZ` | The assigned cut site, the signed distance to it, and which motif it matched |
| `ep` | The epitope **pair**, `_`-joined, in ligation order with R1's DPM first |
| `sm` `we` `LB` `dt` | Sample, well, library, modality |
| `CB` `RX` `R0` | Cell identity, and the UMI with its start in R2. Single cell / cDNA |
| `BC` `OK` | The full resolved barcode string, and whether every slot resolved (`1`) — both moved out of the QNAME by `epidex-bamtags` |
| `cM` | Which mate is the one that counts for the fragment |
| `mT` `mc` `mD` `fL` | Mate topology, mate contig, mate distance, fragment length |
| `RR` | The rejection reason, with the QC-fail flag set alongside it |
| `GN` `gn` | Assigned gene id and gene name (cDNA) |

</div>

Full definitions on the [SAM tag reference](tags.md).

### `fixmate` runs before the sort, not after

`samtools fixmate` needs **name-grouped** input, which is what both aligners
emit and what retagging preserves — so it runs before the coordinate sort rather
than needing a `sort -n` of its own. It adds the `MC` (mate CIGAR) tag, without
which a fragment length falls back to the sentinel. In single-end mode it is
replaced by a plain `cat`.

### Why the cut-site index is a separate process

A chunk's reads are spread across the whole genome, so this task needs *every*
motif position rather than a contig's worth. Scanning 3.1 Gbp of FASTA is 1m 5s
— affordable once per reference, and not 68 times. Hence
[`CUT_SITE_INDEX`](reference.md#cut_site_index).

!!! tip "Two optimisations that are invisible from outside"

    **The barcode is interpreted once, not per read.** Splitting a `BC` string,
    mapping its slots through the adapter layout and formatting an epitope
    label was the most expensive per-read operation, and every read carrying
    the same barcode got the same answer. A plate has thousands of distinct
    barcodes against hundreds of millions of reads.

    **The motif search stops at distance 0.** Each motif costs a binary
    search, and a read sitting exactly on a site cannot be improved on. With
    the clip correction in place 98.6% of reads are, and a tie goes to the
    motif configured first either way — so stopping there changes no answer.

    Together, on 3M records: **51.77 µs/read → 26.44 µs/read**.

---

## Range tasks (RANGE_PLAN, RANGE_TASK and the joins)

`modules/ranges/main.nf` · calls `epidex-range plan`, `run`, `join-split`,
`join-stats` and `join-fragments`

Everything after `TAG_CHUNK` is a pass over a library's reads in coordinate
order, and only one of those passes looks across reads at all: duplicate
ranking, over a window of a few kilobases. So the library is never merged into
one BAM. It is cut into **ranges**, and each range goes the whole way in one
task:

1. `RANGE_PLAN` cuts the library into ranges of about `params.range_records`
   records, from the chunks' indexes alone, and writes them to `ranges.jsonl`,
   one per line. The line count is how many range tasks follow. Grouped by
   `(sample, library, modality, experiment, genome, single_cell)`, and
   released as soon as the library has delivered every chunk to that genome,
   whatever the other genomes are still doing.
2. `RANGE_TASK` merges its range out of every chunk (`samtools merge -L`, only
   the chunks' blocks the range touches), ranks the duplicates, writes the
   result to a scratch `tagged.bam`, and runs these passes over it side by
   side, one process each:
    - the epitope split, into per-range shards of the split BAMs
      ([JOIN_EPITOPE_BAMS](matrices.md#join_epitope_bams));
    - the per-barcode read statistics and read fate (`make_readstats`);
    - the oD histogram and motif counts (`make_library_profile`);
    - the fragment store's rows, single-cell gDNA (`make_fragment_store`).
3. The joins put the ranges back together: the split BAMs by `samtools cat`
   in range order, every statistic by summing. `JOIN_STATS` writes the
   ranking statistics, the fragment lengths, the read statistics and the
   profile; `JOIN_EPITOPE_BAMS` the split BAMs; `JOIN_FRAGMENT_STORE` the
   store ([tracks](tracks.md#join_fragment_store)); and, only with
   `make_tagged_bam`, `JOIN_TAGGED_BAM` the deduplicated library BAM.

Every output is the same read for read, and count for count, as merging the
library, ranking it and running each pass over the merged BAM, whatever the
number of ranges. A missing range is an error in every join, not a hole in an
output.

**Ranking recomputes nothing.** The cut position is already in `DS`, the
barcode in `BC`, the gene in `GN`: ranking reads them off the record, ranks
duplicates, counts, and writes. The adapter configuration decides whether the
library is deduplicated at all, as it did when tagging was one pass.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | The library's key: `id` = `<sample>_<modality>.<genome>`, `stem` = `<library>__<modality>__<genome>` |
| `chunks` `indexes` | Every `TAG_CHUNK` output of the library for that genome, with its CSI index. The plan reads the indexes; a range task its own range of each chunk |
| `adapter_config` | `RANGE_TASK`, `JOIN_FRAGMENT_STORE` |
| `ranges` `k` | `RANGE_TASK`: the plan and which line of it to run |
| `chrom_sizes` `blacklist` | `RANGE_TASK`: the tile matrices' chromosome set, which restricts the split BAMs and the fragment store, and the blacklist, which marks the per-cell tally |
| `parts` `ranges` | The joins: every range's directory, and how many there should be |
| `cut_sites` | `JOIN_STATS`: so the fragment-length file can also report what a **complete digest** of this reference would have given |
| `fragment_length_parts` | `JOIN_STATS`: every chunk's histogram, to be summed |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `ranges` | `RANGE_PLAN`: `ranges.jsonl` and its line count |
| `part` | `RANGE_TASK`: `range_<index>/`, holding `dedup.json`, `split/` and `split.json`, and whichever of `readstats.csv`, `read_fate.csv`, `od_histogram.csv`, `motif_counts.csv`, `fragments.npz`/`.json` and `tagged.bam` were asked for. The chunks are deleted once every range is in, the range directories once every join is done, unless `keep_intermediates` |
| `tagstats` `***` | `JOIN_STATS`: `<library>__<modality>__<genome>.tagstats.yaml` → `statistics/` |
| `fragment_lengths` `***` | `JOIN_STATS`: `<library>__<modality>__<genome>.fragment_lengths.yaml` → `statistics/fragment_lengths/` |
| `readstats` `read_fate` `od` `motifs` `***` | `JOIN_STATS`: see [statistics](statistics.md#read-statistics-join_stats) |
| `bam` `***` | `JOIN_TAGGED_BAM`, with `make_tagged_bam` only: `<library>.<modality>.tagged.bam` + `.csi`/`.bai` → `outs/<genome>/bam/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.range_records` | `20000000` | Records per range; a smaller library is one range. `conf/local-small.config` sets 1000000 |
| `params.make_tagged_bam` | `false` | Keep each range's deduplicated reads and concatenate them into the library's tagged BAM |
| `params.bam_index` | `csi` | |
| `params.gdna_read_mode` / `cdna_read_mode` | | In single-end mode no `--fragment-lengths-in` parts are passed, because a measured fragment length is a property of a pair |
| *(resources)* | | `RANGE_PLAN` 1 cpu; `RANGE_TASK` 4 cpus and 4 GB × attempt (SLURM 6 GB, 2 h); `JOIN_EPITOPE_BAMS` 4 cpus (SLURM 8); `JOIN_STATS` 1 cpu; `JOIN_FRAGMENT_STORE` 2 cpus and 8 GB × attempt (SLURM 24 GB); `JOIN_TAGGED_BAM` 4 cpus for the index (SLURM 8) |

</div>

### How the library is cut

A range is one of three things:

- **A run of small contigs**, merged whole (a BED of whole contigs for
  `samtools merge -L`). Contigs with no reads are dropped from the plan.
- **A stretch of one large contig.** Large contigs are cut into stretches of
  about equal **bytes** of BAM, found by probing the largest chunk's CSI index
  every 1 Mb, so a dense region gets a shorter stretch. The chunks are
  consecutive slices of the FASTQ, so each is spread over the genome as the
  library is.
- **A block of chunks' unplaced reads** (no position at all). These sort
  after every contig, chunk by chunk, so a block of consecutive chunks
  (ordered by name) is a contiguous stretch of what the merged library would
  hold.

The record counts come from the chunks' index statistics, summed, so planning
reads no reads. **At most 256 ranges are planned, however many contigs the
reference has**: on an assembly with 27k contigs, of which ~200 are
chromosomes, the scaffolds are grouped into runs and a library is still at
most 256 tasks, not 27k.

### Ranking a stretch of a contig

Cutting inside a contig used to be ruled out, because two duplicates either
side of a cut would land in different workers and both rank 0. That made chr1
an indivisible floor: on a full PBMC lane chr1, chr2 and two contig runs each
took ~89 minutes while most workers sat idle. Now each stretch is merged and
ranked with the reads around it:

- reads from **50 kb before** the stretch (5 dedup windows) rebuild the state
  a single pass would have arrived with, and
- reads from **30 kb after** it (3 windows) settle its last pairs.

Only reads starting inside the range are written and counted. Duplicate keys
carry their position and pending mates expire after the 10 kb window, so the
state at a range start depends only on the reads just before it, and the
output is the same read for read as a single pass.

### Nothing is sorted afterwards

A read's rank is simply **how many of its group came before it**, and the stream
is already sorted — so the rank is known the moment the read arrives. Nothing
has to be held back.

The duplicate window used to hold reads until their group could not grow, then
release the group at once. That scrambled a sorted file, which is why a full
`samtools sort` of the merged BAM was part of tagging, and it is where the
8.5 GB peak RSS came from. `DedupWindow` now stamps `ri` on arrival and passes
the read straight through; the window survives only to bound the key table.

Output order is therefore input order, the ranges are concatenated in file
order, and every output is **coordinate-sorted by construction**. The sort is
gone, not faster.

```bash
# Index AFTER the data file exists, so the index is never older than the BAM.
samtools index -@ ${task.cpus} -c out.bam
```

### Why no merged BAM

On a full PBMC lane (98 chunks, 188 GB in; 1.56 billion records, 123 GB out)
the merged stages ran one after another, each a full pass over the library:

<div class="io-table dense" markdown>

| | |
|---|---|
| one `samtools merge` | 55.5 min (18.5 min as 16 contig groups) |
| duplicate ranking | 1 h 58 min in one task; ~22 min as one task per range of the merged BAM |
| `SPLIT_BY_EPITOPE`, `READSTATS`, `LIBRARY_PROFILE`, `FRAGMENT_STORE` | 55 to 88 min each, side by side |

</div>

Per range, from the chunks, on two ranges of that lane (~20M records each):
the merge took 42–45 s, the ranking 457–492 s, and the four passes over the
result, side by side, 284–300 s, each under 0.6 GB. So a range task is about
14 minutes, and with the ranges running together the stretch from tagging to
the split BAMs is expected to take about 20 minutes rather than about two
hours. No 123 GB merged BAM is written and read back, and the tagged BAM,
which nothing in the pipeline reads, is made only when asked for.

### The fragment-length file

Three things, so it is useful in either read mode:

<div class="io-table" markdown>

| Key | |
|---|---|
| `fragment_lengths` | The measured histogram, summed from the per-chunk files. Concordant same-contig pairs only |
| `statistics` | Its mean, median, quartiles and size classes. **`null` in single-end mode** — which says plainly that nothing was measured rather than leaving a reader to guess |
| `in_silico_digest` | The same summary for a complete digest of the reference with the configured motifs |

</div>

Observed well **above** in-silico means under-digestion; **below** it means the
long fragments were lost in cleanup.
