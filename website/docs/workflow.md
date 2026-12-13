# Workflow

## The technology

**ChromaPlex** profiles histone modifications and chromatin-binding proteins.
Each antibody carries its own
DNA barcode, a **DPM**. Chromatin is cut with two restriction enzymes, AluI
(`AG^CT`) and HpyCH4V (`TG^CA`), and the DPMs are ligated to the cut ends
next to the epitope their antibody bound. The barcode names the antibody, so
many antibodies can be incubated together and told apart afterwards: one
library reports many marks at once.

The kits differ in what else is barcoded:

<div class="io-table" markdown>

| Kit | Library |
|---|---|
| `ChromaPlex` | Single cell. Three rounds of combinatorial barcoding (Round 1, 2 and 3) name the cell; Round 1 is a 96-well plate, so its well also names the sample. gDNA only |
| `ChromaPlex-Tx` | ChromaPlex plus the matched transcriptome: a cDNA library of the same cells, with a UMI per molecule |
| `bulkMAbID` and its variants | Bulk. No cell barcodes; a mix of 16 Round 3 tags in R2 adds library complexity. One FASTQ pair per sample |

</div>

## What epidex does

epidex turns the sequencer's FASTQ pairs into analysis-ready files. It reads
the barcodes off each read pair to find its cell, sample and antibodies, maps
the pair to the sample's own genome, finds the restriction site it was cut
at, and counts every ligation. Out come a BAM per sample and epitope (and,
on request, one tagged BAM per library), coverage tracks, fragment files, count matrices, statistics
on what happened to every read, and an optional QC report.

Everything is driven by one Excel workbook per experiment: which sample is in
which well, which DPM marks which antibody, and which genome each sample
belongs to.

<div class="metro">
--8<-- "includes/workflow-diagram.svg"
</div>

## The steps

<div class="io-table" markdown>

| Step | What happens | Details |
|---|---|---|
| Check the workbook | `epidex run` reads the workbook, matches it to the FASTQs and writes a samplesheet plus the barcode configuration per modality | [Input preparation](modules/input.md) |
| Prepare the reference | Once per genome: bgzip the FASTA, build the minimap2 (and STAR) index and the cut-site index. Cached beside the FASTA and reused | [Reference preparation](modules/reference.md) |
| Split into chunks | Each FASTQ pair is cut into chunks that run in parallel up to the merge | [Read processing](modules/reads.md) |
| Demultiplex | Resolve the DPMs and the cell barcode (Round 1, 2, 3) of every pair and write them into the read name | [Read processing](modules/reads.md) |
| Split by genome | Only with more than one reference: send each read to its own sample's genome before alignment | [Read processing](modules/reads.md) |
| Trim | Remove 3' read-through adapter (and TSO and polyA for cDNA). The 5' DPM is kept on gDNA reads | [Read processing](modules/reads.md) |
| Align | minimap2 for gDNA (paired-end by default), STAR for cDNA | [Alignment](modules/alignment.md) |
| Cis rescue | gDNA in paired-end mode (`rescue_cis_ties`, on by default): re-place pairs whose mates landed on different chromosomes when a cis placement is as good | [Alignment](modules/alignment.md) |
| Tag | Cut site and its distance (`DS`, `oD`), epitope pair (`ep`), sample, cell, UMI, mate topology, fragment length, and why a read is not counted (`RR`) | [Tagging and range tasks](modules/tagging.md) |
| Rank duplicates, split | One range of a library per task, merged from its chunks: duplicates ranked, then split into a BAM per sample and epitope and counted; the ranges joined. The library's `*.tagged.bam` only with `make_tagged_bam` | [Tagging and range tasks](modules/tagging.md) |
| Split by epitope | One BAM per sample, epitope and ligation mode | [Splitting and matrices](modules/matrices.md) |
| Coverage, fragments | bigWig tracks (RPGC by default) and, for single cell, fragment files | [Tracks and fragments](modules/tracks.md) |
| Matrices | Binned tiles per epitope and genes for the transcriptome: h5ad, loom, and one MuData (h5mu) per genome and ligation mode | [Splitting and matrices](modules/matrices.md) |
| QC report | Off by default: one HTML report per genome | [The QC report](report.md) |

</div>

Statistics are written along the way: barcode resolution, genome split,
adapter clipping, cut-site distances, fragment lengths, library depth, and the
fate of every read. See [Outputs](outputs.md#statistics).

## The output tree

A single-cell run on one genome with the default settings. Each directory is
described file by file on [Outputs](outputs.md).

```text
<outdir>/
├── outs/
│   └── hg38/                                    one directory per genome
│       ├── bam/
│       │   ├── EXP001.gDNA.tagged.bam (+ .csi)  every read of the library, tagged
│       │   ├── EXP001.cDNA.tagged.bam (+ .csi)  ChromaPlex-Tx only
│       │   └── split/
│       │       ├── EXP001__tumour-1__H3K27me3__all.bam (+ .csi)
│       │       └── EXP001__tumour-1__H3K27me3__homotone.bam ...
│       ├── bigwig/        EXP001__tumour-1__H3K27me3__all.bw ...
│       ├── fragments/     EXP001__tumour-1__H3K27me3__all.fragments.tsv.gz (+ .csi) ...
│       ├── h5ad/          EXP001__tumour-1__H3K27me3__all.h5ad ...
│       ├── loom/          EXP001__all.epi.loom, EXP001__all.rna.loom, split/ per sample
│       ├── h5mu/          EXP001__all.h5mu, EXP001__homotone.h5mu
│       └── cells/         EXP001.epi.cells.txt, the cell whitelist
├── reference/             hg38.AGCT-TGCA.digest.csv: the in-silico digest
├── statistics/
│   ├── EXP001__gDNA__hg38.tagstats.yaml          what happened to the reads, in numbers
│   ├── EXP001__gDNA__hg38.readstats.csv
│   ├── demultiplexing/  adapters/  adapter_clip/  chemistry/  fragment_lengths/
│   ├── library_depth/   cells/     matrices/      fragments/  split_by_epitope/
│   └── read_fate/       loom/      cis_rescue/    genome_split/ (several genomes)
├── pipeline_info/         params, kit, software versions, execution trace and report
└── report/                EXP001-hg38.html  (make_report)
```

File names follow one pattern, `<experiment>__<sample>__<epitope>__<ligation>`,
with the genome given by the directory. `all` counts every ligation once;
`homotone` keeps fragments whose two DPMs name the same epitope; `heterotone`
(off by default) the ones whose DPMs differ. See
[Counting](dev/counting.md).

## Detailed diagrams

The rest of this page traces the pipeline process by process: the reference
preparation that both formats share, the single-cell flow, the bulk flow, and
the read architecture the barcodes sit in. Process names in `[ BRACKETS ]` are
the pipeline's own processes, each documented in the
[Modules](modules/index.md) tab.

!!! info "Reading the notation"

    <div class="io-table" markdown>

    | | |
    |---|---|
    | `[ NAME ]` | A Nextflow process. One box is one task type, not one task |
    | bare text | A file, or a set of files |
    | `:` `...` | Fan-out: the same box runs once per chunk, in parallel |
    | `(opt-in)` | Runs only when its parameter is switched on |
    | `***` | Published to `<outdir>`; everything else is an intermediate |

    </div>

---

### 1. Reference preparation

Once per genome, and **not once per run**: everything here is a pure function of
the reference, so it is cached beside the FASTA under
`<reference_dir>/<genome>/index/` and skipped entirely on later runs. A
hand-built index dropped into that directory is used as-is.

```{.text .ascii-diagram}
   <reference_dir>/<genome>/
     Mus_musculus.GRCm39.dna_sm.primary_assembly.fa.gz      (FASTA, required)
     Mus_musculus.GRCm39.116.chr.gtf.gz                     (GTF or GFF3, cDNA only)
     mm10-blacklist.v2.bed.gz                               (blacklist, optional)
            |
            |  discovered by name: exactly 1 FASTA, <=1 GTF/GFF3, <=1 *blacklist*.bed
            v
   [ BGZIP_FASTA ]  ---->  genome.fa.gz  genome.fa.gz.fai  genome.fa.gz.gzi
            |                  chrom.sizes
            |
            +--->  [ MINIMAP2_INDEX ]        ---->  genome.mmi          (gDNA aligner)
            |                                       genome.I16G.mmi     (if split)
            |
            +--->  [ STAR_GENOMEGENERATE ]   ---->  star_index/         (cDNA aligner)
            |            ^                              + mabid_index_source.txt
            |            |
            |          GTF  <---  [ GFF_TO_GTF ]  (a GFF3 only, once: annotation.gtf.gz)
            |
            +--->  [ CUT_SITE_INDEX ]        ---->  cut_sites/AGCT-TGCA/
            |                                       every motif position, once
            |
            +--->  [ CHROMOSOME_SET ]        ---->  chromosomes.txt
            |                                       selected.chrom.sizes
            |                                       effective genome size
            |                                       contig count
            |
            +--->  [ MAPPABILITY ]  (opt-in) ---->  mappability/rl150/10000/
                          |                         mappability.npz
                          v
                   [ MAPPABILITY_TRACK ]     ---->  <genome>.rl150.10000.mappability.bw  ***
```

`CHROMOSOME_SET` is the one box above that is **not** cached: it depends on the
run's chromosome selection (`include_chromosomes`, `exclude_chromosomes`),
not only on the reference.

---

### 2. Single cell (ChromaPlex)

gDNA plus an optional matched cDNA library; cells named by their Round 1, 2
and 3 barcodes; one or many reference genomes.

```{.text .ascii-diagram}
 ================================================================================================
   SINGLE CELL                gDNA (+ cDNA) | cell triplet | 1..N reference genomes
 ================================================================================================

                              <experiment>_config.xlsx
                                        |
                                        |  <--- assets/tags/<modality>_tags.csv   (tag library:
                                        |          barcode sequences, read layout, plate map)
                                        v
                            [ SAMPLESHEET_FROM_XLSX ]
                                        |
                        samplesheet.csv  +  gdna_adapter_config.txt  ***
                                            cdna_adapter_config.txt  ***
                                        |
                     +------------------+------------------+
                     |                                     |
                gDNA R1 + R2                          cDNA R1 + R2
                     |                                     |
                     |                                     |
              [ ADAPTER_SCAN ]  ***                  [ ADAPTER_SCAN ]  ***
                (reports only; never changes what is trimmed)
                     |                                     |
                     v                                     v
              [ SPLIT_FASTQ ]                       [ SPLIT_FASTQ ]
                     |     ~32 chunks, R1/R2 kept in lockstep by .part_NNN
                     |                                     |
              ......+......                         ......+......
              :           :                         :           :
              v           v                         v           v
         [ DEMUX ]  .. [ DEMUX ]               [ DEMUX ]  .. [ DEMUX ]
              |                                       |
              |   barcodes resolved and written into the QNAME
              |   + demux.stats.yaml  ***   + depthkeys.npz
              |                                       |
              v                                       v
       [ SPLIT_BY_GENOME ]                   [ SPLIT_BY_GENOME ]     only when >1 reference;
              |                                       |              derived, not a flag
              |   <chunk>.hg38.R1.fastq.gz
              |   <chunk>.mm10.R1.fastq.gz
              |   <chunk>.undetermined.R1.fastq.gz
              |   + genome_split.yaml  ***
              v                                       v
         [ CUTADAPT ]                            [ CUTADAPT ]
              |                                       |
              |   3' read-through, gDNA adapter       |   + 5' TSO, polyA, RPM read-through
              |   5' DPM DELIBERATELY KEPT            |
              v                                       v
       [ MINIMAP2_ALIGN ]                        [ STAR_ALIGN ]
              |   -ax sr, per-genome .mmi              |   per-genome star_index/
              |                                        |   cdna_read_mode = r1
              v                                        |
       [ RESCUE_CIS ]  (paired-end)                    |
              |   re-align trans-looking pairs;        |
              |   move the ones that can sit cis       |
              |   + cis_rescue.yaml  ***               |
              v                                        v
        [ TAG_CHUNK ]                             [ TAG_CHUNK ]
              |                                        |
              |   one pipe:  epidex-bamtags | samtools fixmate | epidex-tag | sort
              |   cut site (DS oD RZ), epitope pair (ep), sample (sm), well (we),
              |   cell (CB), UMI (RX), mate topology (mT mc mD), fragment length (fL),
              |   QC verdicts (RR) -- everything one read and the reference can settle
              |   + fragment_lengths.yaml (per chunk)
              |                                        |
              :............:                     :............:
                     |                                 |
                     |  collect per (sample, modality, genome)
                     v                                 v
                [ RANGE_PLAN ]                    [ RANGE_PLAN ]
                     |   ranges of ~range_records      |
                     v   records, from chunk indexes   v
             [ RANGE_TASK ×N ]                 [ RANGE_TASK ×N ]
                     |                                 |
                     |   per range: merge it out of the chunks, rank duplicates (ri),
                     |   then side by side: epitope split, readstats, profile,
                     |   fragment-store rows. No merged BAM is written.
                     |                                 |
                     +----------------+----------------+
                                      |   the ranges joined, per library and genome:
                                      |
     [ JOIN_STATS ]  tagstats.yaml, fragment_lengths.yaml, readstats.csv,
                     read_fate.csv, od_histogram.csv, motif_counts.csv  ***
     [ JOIN_TAGGED_BAM ]  make_tagged_bam only:
                     outs/<genome>/bam/<exp>.<modality>.tagged.bam  ***
     [ JOIN_FRAGMENT_STORE ]  make_fragment_store only: outs/<genome>/stores/  ***
     [ LIBRARY_DEPTH ]  from the DEMUX depth keys: library_depth.yaml  ***
                                      |
                                      +-------------------+
                                                          v
                                                [ JOIN_EPITOPE_BAMS ]
                                                          |  one BAM per sample x epitope x mode
                                                          |  + split_by_epitope.csv  ***
                                                          |  + cell_counts.tsv.gz    ***
                                                          v
              <exp>__<sample>__<epitope>__{homotone|heterotone|all}.bam
                                                          |
              cells from "all" only  <-----+--------------+--------------+
                                           |              |              |
                                           v              v              v
                                  [ CELL_WHITELIST ]  [ BAM_COVERAGE ] [ FRAGMENTS ]
                                           |              |              |
                                     cells.txt  ***       v              v
                                   + cells.yaml ***    *.bw ***  *.fragments.tsv.gz
                                           |                          + .csi  ***
                     +---------------------+---------------------+
                     |                     |                     |
                     v                     v                     v
                [ TILES ]           [ GENE_MATRIX ]    [ LOOM_EPITOPES ]  [ LOOM_*_PER_SAMPLE ]
          (epitope, per mode)         (RNA, all)       [ LOOM_RNA ]         (split_outputs)
                     |                     |                     |
              *.h5ad ***            *.h5ad ***        <exp>__<mode>.epi.loom  ***
                     |              mtx/ *** (opt-in) <exp>__all.rna.loom     ***
                     +----------+----------+          loom/split/ per sample  ***
                                |
                          [ MUDATA ]
                                |
                     <exp>__<mode>.h5mu  ***
```

Two things in that diagram are easy to miss and change what the numbers mean:

- **`LIBRARY_DEPTH` is fed from `DEMUX`, not from the FASTQs.** Saturation keys
  are collected during demultiplexing, because a molecule here is
  `(R1 start, cell barcode)` and the cell is only known once the read is
  demultiplexed. Keying on R1 alone counts two cells cut at the same AluI site
  as one molecule — 51.7% of the apparent duplicates on the two-genome library.
- **Cells are called on the `all` split only.** It is the one mode that
  accounts for every ligation exactly once, so its counts are additive. The
  matrices are built for every ligation mode, on that one set of cells;
  `homotone` and `heterotone` are views of the same reads, so their counts
  must not be added to `all`. See [Counting](dev/counting.md).

---

### 3. Bulk

Same chemistry without the cell barcodes. There is no plate, so the sample name
comes from the workbook's `Sample` field rather than from `Well to sample`, and
the 16 Round 3 (`TAG3`) tags supply library complexity instead of cell
identity; they appear in R2 only, and a bulk barcode is that tag alone (`308`).

```{.text .ascii-diagram}
 ================================================================================================
   BULK                       gDNA only | 16 Round 3 tags for complexity  | no cells
 ================================================================================================

                              <experiment>_config.xlsx
                                        |
                                        |  <--- assets/tags/bulk_gdna_tags.csv
                                        |          (is_single_cell = FALSE lives in the kit)
                                        v
                            [ SAMPLESHEET_FROM_XLSX ]
                                        |
                          samplesheet.csv + gdna_adapter_config.txt  ***
                                        |
                                   gDNA R1 + R2
                                        |
                               [ ADAPTER_SCAN ]  ***
                                        |
                                        v
                               [ SPLIT_FASTQ ]
                                        |   chunk size derived from the size of R1
                                 ......+......
                                 :           :
                                 v           v
                            [ DEMUX ]  .. [ DEMUX ]
                                        |
                                        |   DPM from R1, Round 3 tag from R2.
                                        |   No Round 1/2, so no cell barcode: CB is absent
                                        |   and `sm` falls back to the workbook's Sample.
                                        |   + demux.stats.yaml  ***
                                        v
                             ( SPLIT_BY_GENOME )      only if >1 reference; a bulk plate
                                        |             normally has one
                                        v
                                 [ CUTADAPT ]
                                        |   3' read-through + the constant gDNA adapter
                                        |   5' DPM kept for the cut-site recovery
                                        v
                              [ MINIMAP2_ALIGN ]
                                        |
                                 ( RESCUE_CIS )  (paired-end)
                                        |
                                        v
                                 [ TAG_CHUNK ]
                                        |   cut site, epitope pair, DPM-derived target.
                                        |   No UMI and no dedup key from a cell, so bulk
                                        |   libraries are not deduplicated per cell.
                                 :............:
                                        |
                                        v
                                 [ RANGE_PLAN ]
                                        |
                               [ RANGE_TASK ×N ]
                                        |   per range: merge, rank duplicates,
                                        |   split, readstats, profile
                     +------------------+--------------------+
                     v                                       v
               [ JOIN_STATS ]                      [ JOIN_EPITOPE_BAMS ]
       tagstats.yaml ***  fragment_lengths.yaml ***          |
       readstats.csv ***                                     |
                                                             |
      ( JOIN_TAGGED_BAM, make_tagged_bam:                    |
        outs/<genome>/bam/<exp>.gDNA.tagged.bam  *** )       |
                                                             v
                             <exp>__<sample>__<epitope>__{homotone|heterotone|all}.bam
                                                             |
                                    +------------------------+-----------+
                                    |                                    |
                                    v                                    v
                            [ BAM_COVERAGE ]                       [ CELL_WHITELIST ]
                                    |                                    |
                                *.bw  ***                                v
                                                                    [ TILES ]
                                                                         |
                                                                  *.h5ad ***
                                                                         |
                                                                   [ MUDATA ]
                                                                         |
                                                          <exp>__<mode>.h5mu ***
                                                                  [ LOOM_EPITOPES ]
                                                                         |
                                                      <exp>__<mode>.epi.loom ***
```

What is absent in bulk, and why:

<div class="io-table" markdown>

| Not produced | Because |
|---|---|
| `fragments/*.tsv.gz` | A fragment file's first column after the interval is a cell barcode. `FRAGMENTS` runs only when `meta.single_cell` is set |
| `rna.loom`, RNA `h5ad`, `mtx/` | No cDNA library, so nothing to count per gene |
| `CB` tag | No cell to name |
| Per-cell QC in `statistics/cells/` | Still written, but the "cells" are the 16 Round 3 tags; set `min_gdna_counts_per_cell = 1` (see `conf/test_bulk.config`) |

</div>

---

### 4. Read architecture

What the barcodes sit in, which is what the layout in the tag library describes
and what `DEMUX` walks.

![gDNA library architecture](assets/images/placeholder-chemistry-gdna.svg)

```{.text .ascii-diagram}
   gDNA
   ----
   R1   [ DPM ]------[ genomic sequence .................... ]---[ 3' read-through ]
        |<-- 9 bp -->|                                            AAACACCCAAGACT
        8 variable + 1 common T, then a T from A-tailing           AGATCGGAAGAGC
        KEPT on the read: the aligner soft-clips it, and the
        tagger subtracts its length to recover the cut site
                        ^
                        |
                        starts AT an AluI (AGCT) or HpyCH4V (TGCA) cut site,
                        which is what makes oD = 0 the expected value

   R2   [ TAG3 ][ TAG2 ][ TAG1 ][ LIGTAG ][ DPM2 ]---[ genomic sequence ..... ]
        |<------------ the barcode stack, ~93 bp ------->|
        Round 3, 2, 1 (spacers between)   the second ligation event
        single cell; in bulk only TAG3,   (so ep names two epitopes)
        one of 16, then LIGTAG and DPM2

   cDNA
   ----
   R1   [ TSO + GGG ]---[ transcript ................. ]---[ polyA ]---[ read-through ]
        trimmed: nothing downstream recovers a cut site from a cDNA clip,
        and STAR rejects a read as "too short" once adapter takes it below
        outFilterMatchNminOverLread

   R2   [ TAG3 ][ TAG2 ][ TAG1 ][ flank ][ UMI ][ RPM ][ polyT ]
        |<--------------- barcode construct, end to end -------->|
        At 150 bp cycles there is NO transcript in R2, which is why
        cdna_read_mode = 'r1' is the only working setting.
```

![cDNA library architecture](assets/images/placeholder-chemistry-cdna.svg)

The UMI is cut out by its offset from two fixed flanks
(`BEFORE_UMI_SEQUENCE` and `RPM`), each matched with a Hamming
tolerance declared per kit. Indels are deliberately not tolerated: a shifted
flank would take the wrong bases. See
[Demultiplexing and barcodes](dev/demux.md).
