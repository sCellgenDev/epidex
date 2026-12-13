# Read processing

The per-chunk stages: split, demultiplex, route by genome, trim. Everything
here runs once per chunk and in parallel, which is where the pipeline's
throughput comes from.

`LIBRARY_DEPTH` sits on this page because its input comes from `DEMUX`, even
though it produces a statistics file rather than reads.

---

## SPLIT_FASTQ

`modules/split_fastq/main.nf` · `python-isal` · GNU `split` · `bgzip`

Splits the library's FASTQ pair into chunks for parallel processing. R1 and R2
are split as two streams at the same time: each is decompressed by python-isal,
cut every 4 × `chunk_size` lines by GNU `split`, and each chunk is compressed by
`bgzip` at level 1. Cutting both files at the same line numbers keeps the mates
**in lockstep**, and the chunks share a `.part_NNN` suffix, so pairing is
recovered from that index rather than by sorting a flat file list and cutting it
in half. The task then checks that R1 and R2 hold the same number of reads, and
fails if they don't (a truncated file, say).

A library on several lanes is split as one stream, lane after lane, so its
chunks are numbered as one library's.

This is the **one serial gate** at the head of the pipeline: nothing downstream
starts until the whole library is split. On a 129 GB lane it takes 13 minutes,
against 25 for the `seqkit split2` it replaced, whose single-threaded gzip
reader was the limit.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | Library identity |
| `reads` | `[R1, R2]` |
| `chunk_size` | Reads per chunk. Derived per library by `Sizing.chunkSize(R1.size())` unless `params.chunk_size` is set |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `reads` | `chunks/*.part_*.fastq.gz` — both mates, paired downstream by the part number |
| `versions` | python-isal and `bgzip` versions |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.chunk_size` | `null` | `null` derives it from the size of R1, aiming at **32 chunks**, clamped to 1–10M reads per chunk |
| *(resources)* | | `process_medium`, `cpus = 8`, `memory = 4.GB`. SLURM: `cpus = 8`, `memory = 2 GB`, `time = 2 h` |

</div>

### Why chunk size is derived

A fixed read count either starves the cluster on a large library or floods the
final merge with thousands of tiny BAMs on a small one. `Sizing.chunkSize`
reads the size of R1, divides by a target of 32, and clamps:

<div class="io-table dense" markdown>

| Library | R1 | reads | chunk size | chunks |
|---|---|---|---|---|
| 1M subsample | 0.06 GB | 0.8M | 1.00M | **1** |
| two-genome library, full | 17 GB | 255M | 7.96M | **32** |
| axolotl library, full | 6.8 GB | 114M | 3.2M | 32 |
| hypothetical | 35 GB | 500M | 10.0M *(capped)* | 50 |

</div>

A subsampled library falls under the floor and becomes a single chunk, which is
correct — and also means the **test profiles do not exercise chunking at all**
unless `--chunk_size` forces it. `conf/local-small.config` sets `500000` for
exactly that reason.

!!! note "8 threads, and no further"

    Measured on 4M read pairs: **7.7s at 4 threads, 5.9s at 8, 6.0s at 12**.
    Compression level is deliberately left at the default —
    `--compress-level 1` was the same speed and produced 23% larger chunks, so
    the step is bound by I/O rather than by deflate.

---

## DEMUX

`modules/demux/main.nf` · calls `epidex-demux`

Resolves every barcode in a read pair and writes the result **into the QNAME**,
in one pass. This single process replaces the previous pipeline's SPRITE Java
jar plus a separate Python recoder — and with it the JVM, which is why the
container has no Java in it.

What it resolves, per pair:

<div class="io-table" markdown>

| | |
|---|---|
| DPM from R1, DPM2 from R2 | The two ligation events, which is what makes `ep` a pair |
| `TAG1`, `TAG2`, `TAG3` from R2 | The Round 1, 2 and 3 tags: the cell barcode in single cell; in bulk only `TAG3`, for complexity |
| LIGTAG | The constant tag marking a completed ligation; it also places the R2 DPM |
| The UMI | cDNA only, cut out by offset from its two flanks |
| The sample | From the Round 1 barcode via the plate map, or the workbook's `Sample` in bulk |
| The genome | From the Round 1 barcode via `Well to genome`, for the split downstream |

</div>

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | Chunk identity, carrying `origin` (the library) and `stem` |
| `r1` `r2` | One chunk's mate pair |
| `adapter_config` | The generated `.txt`: read layout, barcode sequences, mismatch tolerances, plate map |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `reads` | `<id>.demux_R1.fastq.gz`, `<id>.demux_R2.fastq.gz` — barcodes in the read name |
| `stats` `***` | `<stem>.demux.stats.yaml`, per chunk. Summed per library by `MERGE_STATS` into `<library>__<modality>.demux.stats.yaml` → `statistics/demultiplexing/` |
| `depth_keys` | `<id>.depthkeys.npz` — `optional`, produced only when `make_library_depth` is on |
| `versions` | `epidex` version |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.make_library_depth` | `true` | Adds `--depth-keys`, so a run with it off costs nothing |
| `params.allow_one_dpm` | `false` | Accept a fragment when only one of its two DPMs resolved. A run setting: it overrides any `ALLOW_ONE_DPM` line in the adapter config |
| `params.align_incomplete_barcodes` | `false` | Single cell: also write (and so align) reads whose barcode did not resolve. Off, they are dropped here and only counted; bulk always keeps them |
| *(from the adapter config)* | | `READ1`/`READ2` layout, `SPACER`, `LAXITY`, `NUM_MISMATCHES`, the UMI flanks and their Hamming tolerance |
| *(resources)* | | `process_medium`, `cpus = 2`, `memory = 4.GB`. SLURM: `cpus = 1`, `memory = 2 GB` — measured at 1.0 core and 0.3 GB |

</div>

### The statistics file

```yaml
usable_total: 803214
unusable_total: 196786
unusable_not_written: 196786
incomplete=DPM,TAG3|TAG2|TAG1|.|.: 61700
incomplete=.|.|.|.|.: 12040
not_written=hg38;DPM,TAG3|TAG2|TAG1|.|.: 30210
depth_keys: 803214
```

An `incomplete=` key is the **presence string** for the layout: which slots
resolved and which did not, so a systematic failure is visible as a pattern
rather than as one number. On a single-cell library those reads are not
written (`unusable_not_written`), and in a multi-genome run each
`not_written=` key also names the genome the Round 1 tag routed it to, so each
genome's losses can be read on their own. An `ambiguous_variants=` key appears
only when two tags of one category expand to the same sequence. On the full two-genome library the largest single failure
class was `DPM,TAG3|TAG2|TAG1|.|.` at **6.17% (16.3M reads)** — a complete triplet
and DPM1, but no LIGTAG and no DPM2.

Demultiplexing is 78–84% usable on gDNA, and that is library chemistry rather
than the matcher: of barcodes that fail to resolve, **92–99% are genuinely
absent from the read**.

!!! note "Pure Python, and that is fine"

    ~90–125k read pairs/s single-threaded, and it is embarrassingly parallel
    across chunks. Memory is the barcode variant table, tens of MB. See
    [Demultiplexing and barcodes](../dev/demux.md) for the matcher.

### Saturation keys, collected here

The cell barcode is only known **after** demultiplexing, and a molecule on this
assay is `(R1 start, cell barcode)` — so the keys for the saturation curve are
collected in this pass, which is already reading every read. They are ~9 stored
bytes per read.

Two consequences: only reads that demultiplex contribute, so the curve
describes the **usable** library rather than the flowcell (80.3% of reads on
the two-genome library); and nothing has to re-read the FASTQs, which matters because they
are swept as soon as `SPLIT_BY_GENOME` consumes them.

---

## SPLIT_BY_GENOME

`modules/split_by_genome/main.nf` · calls `epidex-splitgenome`

Routes each read to the reference it belongs to, **before** alignment. The
genome is carried by the barcode — the workbook's `Well to genome` sheet — so
this is a lookup on already-resolved barcodes rather than a second pass over
sequence.

**Runs only when the run uses more than one reference.** That is derived from
the reference count, not configured: a flag that disagreed with the count would
map reads against the wrong genome and produce plausible-looking output. A
library whose workbook names its own genome (samples side by side, each with a
`Genome(s)` entry) skips it and goes straight to that genome.

A well assigned to several genomes is a **barnyard** well: its reads go to a
hybrid route such as `hg38+mm10`, are aligned against
[HYBRID_REFERENCE](reference.md#hybrid_reference), and are divided by species
afterwards by [SPLIT_BY_SPECIES](alignment.md#split_by_species).

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | Chunk identity |
| `r1` `r2` | One chunk's demultiplexed pair |
| `adapter_config` | For the well → genome map |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `reads` | `split/<id>.<route>.R1.fastq.gz` and `.R2.fastq.gz`: one pair per genome or hybrid route, plus one for `undetermined`. Every route's file is written, even when empty |
| `stats` `***` | `<stem>.genome_split.yaml`, per chunk. Summed per library by `MERGE_GENOME_STATS` into `<library>__<modality>.genome_split.yaml` → `statistics/genome_split/` |
| `versions` | `epidex` version |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| *(derived)* | Runs when `references.size() > 1` |
| *(resources)* | `process_low`, `cpus = 2`, `memory = 4.GB`. SLURM: `cpus = 1`, `memory = 2 GB` — measured at 1.0 core and **0.03 GB**; it is I/O bound |

</div>

!!! note "`undetermined` is not a failure"

    A read with no genome assignment resolved its barcode perfectly — it just
    names a well the workbook did not assign. It goes to `undetermined`, which
    is a **distinct category** from a demultiplexing failure and is counted
    under its own key in the genome-split statistics, so unused plate
    positions are visible without contaminating a real sample. There is no
    `undetermined` reference, so those reads are not aligned.

The workflow pairs the per-genome R1 and R2 files back up by the genome
**embedded in their filename**, not by list ordering:

```groovy
def genome = (read.name =~ /\.([^.]+)\.R1\.fastq\.gz$/)[0][1]
```

---

## CUTADAPT

`modules/cutadapt/main.nf` · `cutadapt`

Removes 3' read-through. **The 5' DPM is deliberately kept.**

That is the single most important thing about this process. The DPM has to
survive as a soft clip, because the tagger subtracts its known length to
recover the restriction cut site — and hard-trimming it is what broke `oD` in
the previous pipeline, rejecting good reads as `RR=no_motif_nearby`.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | Chunk identity, carrying `modality` |
| `r1` `r2` | One chunk's pair |
| `adapter_config` | cDNA only: the read-through sequence is **derived from the library's own** `AFTER_UMI_SEQUENCE` via `epidex-adapterinfo`, rather than being a separate setting |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `reads` | `<id>.trim_R1.fastq.gz`, `<id>.trim_R2.fastq.gz` |
| `log` | `<id>.cutadapt.log`. Published to `adapter_trimming/` only with `publish_trimming_logs`; otherwise deleted immediately (unless `keep_intermediates`), since it has no consumer |
| `versions` | `cutadapt --version` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.gdna_adapter` | `AAACACCCAAGACT` | Constant 3' adapter on genomic R1. Doing real work: 104 trims in one chunk of the gDNA + cDNA test library, 3812 in one of the two-genome library |
| `params.sequencing_adapter` | `AGATCGGAAGAGC` | Illumina read-through. A property of the **prep kit**, not the sequencer: AVITI needs no change, MGI/DNBSEQ needs `AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA`, Nextera `CTGTCTCTTATACACATCT` |
| `params.cdna_tso` | `TAAGCAGTGGTATCAACGCAGAGTACATGGG;min_overlap=10` | cDNA 5' only. The TSO plus the three riboguanosines the template switch adds. `min_overlap` guards against cutadapt's default 3 bp match, which would clip any read merely starting with `TAA` and shift its alignment |
| `params.cdna_min_length` | `20` | gDNA uses a fixed `12` |
| `params.publish_trimming_logs` | `false` | |
| *(resources)* | | `process_medium`, `cpus = 4`, `memory = 4.GB`. SLURM: `memory = 2 GB`, `time = 1 h` |

</div>

### What is removed and what is kept

=== "gDNA"

    **Removed**

    <div class="io-table" markdown>

    | | |
    |---|---|
    | `AAACACCCAAGACT` | Constant 3' adapter on genomic R1 |
    | `AGATCGGAAGAGC` | Illumina read-through — the first 13 bases of the TruSeq adapter, met when the insert is shorter than the read |

    </div>

    **Deliberately kept**

    <div class="io-table" markdown>

    | | |
    |---|---|
    | DPM at R1 5' | Must survive as a soft clip; the tagger subtracts its known length to recover the cut site |
    | `revcomp(DPM2)` | 3' read-through into the far-end construct. Measured at 470 → 465 mapped reads, i.e. nothing: the aligner soft-clips it. Reported by `ADAPTER_SCAN` instead |

    </div>

=== "cDNA"

    Everything is removed here, for a reason that does not apply to gDNA:
    nothing downstream recovers a cut site from a cDNA clip, and STAR's
    `outFilterMatchNminOverLread` defaults to 0.66 — so a read that is a third
    adapter is rejected as "too short" even when its genomic part aligns
    perfectly.

    <div class="io-table" markdown>

    | | Measured on the gDNA + cDNA test library |
    |---|---|
    | TSO at R1 5' + `GGG` | 7.2% of reads |
    | `A{20}` — the mRNA polyA tail | 24.7%. An adapter rather than `--poly-a`, so everything downstream of the tail goes with it: **198 uniquely mapped reads against 162** |
    | `AGATCGGAAGAGC` | 32.9% |
    | `revcomp(RPM)` | 3.8%. The R2 construct read back into R1 on a short insert, derived from the library's own `AFTER_UMI_SEQUENCE` |

    </div>

!!! note "No extra cutadapt flags"

    The module does not read `ext.args`, so cutadapt options cannot be added
    from a config file. `conf/modules.config` suggests `--quality-cutoff 20`
    (trim low-quality 3' bases) and `--nextseq-trim 20` (2-colour chemistry,
    NextSeq/NovaSeq) in a comment; using either means editing
    `modules/cutadapt/main.nf`.

---

## LIBRARY_DEPTH

`modules/library_depth/main.nf` · calls `epidex-depth`

Builds the saturation curve: at 10% … 100% of the library, what fraction of
reads are duplicates. Flat by 100% means deeper sequencing buys little; still
rising means there is complexity left.

Fed from `DEMUX`'s keys, grouped back to **one entry per library** — the chunks
are arbitrary slices of it, and saturation is a property of the whole.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | The library: `id` is the library's sample id (`meta.origin`), `stem` is `<library>__<modality>`. Deliberately **not** keyed on genome: demultiplexing runs before reads are routed to a reference, and saturation is a property of the library regardless |
| `keys` | Every chunk's `depthkeys.npz` |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `yaml` `***` | `<library>__<modality>.library_depth.yaml` → `statistics/library_depth/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.make_library_depth` | `true` | |
| `params.depth_key_length` | `32` | Bases of R1 used to tell two molecules apart, alongside the cell barcode (1–32). Passed as `--key-length`, but in the pipeline it changes nothing: `DEMUX` writes the keys at the full 32 bases and they are read as they are. It only applies to `epidex-depth`'s raw-R1 mode |
| `params.depth_max_reads` | `null` | Not passed on at all; a read cap for the tool's raw-R1 mode |
| `cpus` | `1` | A single sort and a few numpy passes |
| `memory` | | `Sizing.depthKeysMemory(keys)` — **derived**, because it holds one packed key per read. **No resource label** |

</div>

!!! important "Why memory is derived here"

    It measured **18.0 GB** on the full two-genome library — the largest memory
    consumer in the run after the aligners — and it scales with read count. A
    flat 32 GB fitted that library and would fail on one twice the size.
    (Since being fed from `DEMUX` rather than re-reading R1 it is also much
    cheaper: 25m 36s / 18.0 GB → **1m 50s / 6.7 GB**.)

### A molecule is `(R1 start, cell)`, not R1 alone

Not a cosmetic distinction on this assay. R1 begins at a restriction cut site,
so two molecules from **different cells** cut at the same AluI/HpyCH4V site have
byte-identical R1 starts. Measured on the two-genome library:

<div class="io-table" markdown>

| keyed on | duplication at 100% |
|---|---|
| R1 start only | 77.7% |
| **R1 start + cell** | what the pipeline reports |
| the tagger's own dedup (position + barcode) | 54.6% (hg38) |

</div>

Of the reads an R1-only key called duplicates, **51.7% span more than one cell
barcode** — they are provably different cells. The R1-only curve also saturates
against the number of restriction fragments in the genome (~55M for GRCh38,
against 58.7M "unique" reads observed) rather than against library complexity.

Subsamples are **nested** — a read's bucket is a hash of its name — so
10% ⊂ 20%, as real deeper sequencing would be.

!!! note "What it still does not correct"

    Sequence matching is exact, so a sequencing error in the first
    `depth_key_length` bases splits a duplicate off as a new molecule. At Q30
    that is `1 − 0.999³² ≈ 3.1%` of reads, and the 5′ bases are the
    highest-quality part of a read, so realistically 1–3% relative. It
    **understates** duplication — the opposite direction to the cut-site
    collision it replaced, and roughly twenty times smaller.
