# Tagging and merging

The biology goes onto the reads here. The work is split by what it needs:

<div class="io-table" markdown>

| | Needs the merged library? | |
|---|---|---|
| Cut-site assignment | no | Depends only on the read and the reference |
| Epitope, sample, well, cell | no | Read from the record's own encoded QNAME |
| Mate topology, fragment length | no | `seqkit` keeps mates in lockstep, so a pair is never split across chunks |
| QC verdicts (MAPQ, splice, demux) | no | Properties of one record |
| **Duplicate ranking** | **yes** | Copies of one molecule land in arbitrary different chunks, so the group only exists in a globally sorted stream |

</div>

So everything in the first four rows is `TAG_CHUNK`, once per chunk, and only
the last is `DEDUP_READS`, once per library. That split took the critical path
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
the merge requires anyway. No intermediate BAM is materialised for it.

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
| `bam` | `<id>.tags.bam` — coordinate-sorted, with its CSI index `<id>.tags.bam.csi`, written by the sort as it goes; the merge groups read through it |
| `fragment_lengths` | `<id>.fragment_lengths.yaml` — a per-chunk histogram, summed in `DEDUP_READS` |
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

## SAMTOOLS_MERGE_GROUP

`modules/samtools_merge/main.nf` · `samtools idxstats`, `samtools merge -L`

One library's coordinate-sorted chunks for one genome, merged one group of
whole contigs at a time: `params.merge_groups` tasks (16 by default), plus one
for the reads with no position. Grouped by `(sample, library, modality,
experiment, genome, single_cell)`. The group is released as soon as it holds
every chunk the library delivers to that genome, whatever the other genomes
are still doing.

Every task reads the chunk indexes (`samtools idxstats`, which reads the index
only) and works out the same partition, then keeps its own group:

- **Contiguous in header order**, so the joined groups are coordinate-sorted
  without a sort.
- **Whole contigs**, because a region query returns every read overlapping it,
  so a boundary inside a contig would put the reads across it in two groups.
- **As even in reads as the contigs allow.** The smallest possible largest
  group is found by bisection. On GRCh38 with 16 groups, chr1 alone is the
  largest, at 8.6% of the reads.

The `unplaced` task extracts each chunk's reads with no position
(`samtools view <chunk> '*'`; `merge -R` does not take `*`) and concatenates
them in list order, which is the order a merge gives them. A group left with
no contigs, when there are fewer contigs than groups, is a header-only BAM.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | The merged BAM's own key: `id` = `<sample>_<modality>.<genome>`, `stem` = `<library>__<modality>__<genome>` |
| `bams`, `indexes` | Every `TAG_CHUNK` output for that group, with its CSI index |
| `group` | `001` … `<merge_groups>`, or `unplaced` |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `piece` | `<id>.group_<group>.bam` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.merge_groups` | `16` | Group tasks per library and genome; `conf/local-small.config` sets 4 |
| *(resources)* | | `cpus = 2`, `memory = 2 GB` × attempt. Time from the input size: the group's share taken as twice the even split, at 2 MB/s, at least 1 h, × attempt, at most 12 h (`Sizing.mergeGroupTime`) |

</div>

---

## SAMTOOLS_MERGE_CONCAT

`modules/samtools_merge/main.nf` · `samtools cat`, `samtools index`

Joins the groups in header order, then the unplaced reads, and indexes the
result. `samtools cat` copies the compressed blocks without decoding them and
keeps the first group's header, which is the merged one. The task fails if a
group is missing rather than writing an incomplete BAM.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | As above |
| `pieces` | Every `SAMTOOLS_MERGE_GROUP` output for it |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `bam` | `<id>.merged.bam` and `<id>.merged.bam.{csi,bai}` |
| `versions` | `samtools --version` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.bam_index` | `csi` | `-c` for CSI, `-b` for BAI |
| *(resources)* | | `cpus = 4` (for the index), `memory = 2 GB` × attempt. Time: two passes over the pieces at 20 MB/s, at least 1 h, × attempt, at most 12 h (`Sizing.mergeConcatTime`) |

</div>

!!! note "Why the merge is split"

    On a 25-chunk test library the single merge took 2.1 s and was not the
    bottleneck. At full depth it was: a PBMC library of 98 chunks (188 GB)
    took 55.5 min as one `samtools merge`, held by its one merge loop, and on
    a cluster with slower storage it timed out at 4, 8 and 12 h. Split into 16
    groups it took 18.5 min here, with an identical output
    ([performance](../dev/performance.md#merging-the-chunks)).

---

## DEDUP_READS

`modules/dedup_reads/main.nf` · calls `epidex-tag --stage dedup`

The half of tagging that needs the whole library in one coordinate-sorted
stream: two reads are the same molecule only if nothing between them says
otherwise, and "between" spans chunks.

**It recomputes nothing.** The cut position is already in `DS`, the barcode in
`BC`, the gene in `GN` — this reads them off the record, ranks duplicates,
counts, and writes.

Its output is the pipeline's headline product: `<library>.<modality>.tagged.bam`,
e.g. `EXP001.gDNA.tagged.bam`.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | The merged library's key |
| `bam` `bai` | The merged BAM and its index (`.csi` by default, whatever the input's name) |
| `adapter_config` | The same source tagging used when it was one pass — it is what decides whether the library is deduplicated at all. Deriving that from anything else could drift |
| `cut_sites` | So the fragment-length file can also report what a **complete digest** of this reference would have given |
| `fragment_length_parts` | Every chunk's histogram, to be summed |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `bam` `***` | `<library>.<modality>.tagged.bam` + `.csi`/`.bai` → `outs/<genome>/bam/` |
| `stats` `***` | `<library>__<modality>__<genome>.tagstats.yaml` → `statistics/` |
| `fragment_lengths` `***` | `<library>__<modality>__<genome>.fragment_lengths.yaml` → `statistics/fragment_lengths/` |
| `versions` | `epidex` version |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.bam_index` | `csi` | |
| `params.gdna_read_mode` / `cdna_read_mode` | | In single-end mode no `--fragment-lengths-in` parts are passed, because a measured fragment length is a property of a pair |
| *(resources)* | | `process_high`, `cpus = 12`, `memory = 4.GB`. SLURM: `cpus = 12`, `memory = 16 GB`, `time = 2 h` — pileups on satellite repeats peaked at 10.8 GB |

</div>

### Nothing is sorted afterwards

A read's rank is simply **how many of its group came before it**, and the stream
is already sorted — so the rank is known the moment the read arrives. Nothing
has to be held back.

The duplicate window used to hold reads until their group could not grow, then
release the group at once. That scrambled a sorted file, which is why a full
`samtools sort` of the merged BAM was part of tagging, and it is where the
8.5 GB peak RSS came from. `DedupWindow` now stamps `ri` on arrival and passes
the read straight through; the window survives only to bound the key table.

Output order is therefore input order, the per-contig parts are concatenated in
header order, and the result is **coordinate-sorted by construction**. The sort
is gone, not faster.

```bash
# Index AFTER the data file exists, so the index is never older than the BAM.
samtools index -@ ${task.cpus} -c out.bam
```

### It is the longest task in the run, and within 2% of its floor

Scaling on the two-genome library's 365M records:

<div class="io-table dense" markdown>

| processes | wall | speedup | efficiency |
|---|---|---|---|
| 1 | 6043 s | 1.00× | 100% |
| 6 | 1410 s | 4.29× | 71% |
| **12** | **724 s** | **8.35×** | **70%** |
| 20 | 558 s | 10.83× | 54% |
| 32 | 543 s | 11.13× | 35% |

</div>

The floor is **chromosome 1**: no partition can divide a contig, and chr1 at
~22–30M records is ~490 s of indivisible work. Against 558 s measured at 20
processes, with ~51 s of serial spawn, planning and `samtools cat`, that is
within 2%.

Going below it means splitting *within* a contig, and that breaks duplicate
detection — two duplicates either side of the cut land in different workers and
both rank 0. That is a redesign of the dedup boundary handling, not a tuning
change.

It gets 12 cores rather than the 6.6 it filled because there is only one of
these tasks per library and genome, and they are on the critical path: cores
bought here are cores that shorten the run.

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
