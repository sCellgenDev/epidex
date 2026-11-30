# Changes and legacy formats

What changed between pipeline versions in the files a run writes, how older
files are still read, and which names were replaced. The current formats are
described in [Outputs](outputs.md); this page is for reading results made by
an earlier version, and for knowing why something is named the way it is.

## Barcodes

### Numeric barcodes (0.3.0)

From 0.3.0 the round tags are named by number: the round's digit, then the
tag's index in that round in two digits. Round 1 tag 96 is `196`, Round 2 tag
94 is `294`, Round 3 tag 39 is `339`.

| Where | Before 0.3.0 | From 0.3.0 |
|---|---|---|
| `CB` (cell identity) | `library|sample|Odd2Bo96|Even2Bo94|NYBot39_Stg` | `library|sample|196294339` |
| `readstats` `barcode` column | the round tags by name, in read order, Round 3 first: `NYBot39_Stg|Even2Bo94|Odd2Bo96` | the cell barcode as in `CB`, Round 1 first: `196294339` |
| `BC` | names, LIGTAG included | numbers, LIGTAG matched but not written: `DPM6C12|339|294|196|DPM6C12` |
| an unresolved round in the cell barcode | | the round's digit and `..`: `1962..339`, so the width and the decoding hold |

The tag libraries keep the lab's oligo names in a `LEGACY_NAME` column
(`196` = `Odd2Bo96`), for reference; no code reads it.

The QC report stops on a run whose barcodes predate 0.3.0 and asks for it to
be processed again: the reports read the numeric form only. Its readers for the
older result layouts (per-output YAML statistics, the flat `statistics/cells`
layout, cell lists with a header, unnamed software versions, `outs/stores`)
were removed for the same reason.

### Bulk barcodes

A bulk library carries only the Round 3 tag, and its barcode is that tag alone:
`308`. Bulk runs of 0.3.0 made before this was settled wrote the missing rounds
as placeholders, `1..2..308`; the report reads both as bulk, because only a
round that resolved counts.

### Tag categories (0.3.0)

The tag-library categories were renamed to match the rounds, like `DPM` and
`LIGTAG` already named what they are:

| Before | From 0.3.0 | Round |
|---|---|---|
| `ODD` | `TAG1` | 1 |
| `EVEN` | `TAG2` | 2 |
| `Y` | `TAG3` | 3 (single-cell Round 3 and the bulk terminal mix) |

The single-cell READ2 layout is `TAG3|SPACER|TAG2|SPACER|TAG1|SPACER|LIGTAG|SPACER|DPM`,
the bulk one `TAG3|SPACER|LIGTAG|SPACER|DPM`.

### The separator

Sample, cell and barcode fields are joined with `|`. The original pipeline used
`_`, which was ambiguous because the Round 3 tag names contain `_` themselves
(`NYBot10_Stg`).

## Read names (0.2.1)

Up to 0.2.0 the recoded read name also carried the derived values, repeating
the experiment and sample names (`sm`, `CB`, `LB`). On a long experiment name
that reached 236 of the 254 characters SAM allows, and a longer one broke the
aligner ("query name too long"). From 0.2.1 the read name carries only `BC`,
`OK` and, for cDNA, `R0`/`RX`; sample, cell, library and modality are written
as tags by the tagger from the same configuration. The tagger still reads read
names in the older format.

## Renamed outputs, columns and options

| Before | Now | Why |
|---|---|---|
| `--greedy` (original pipeline) | `ligation_modes` value `all` | names the result rather than the implementation |
| `split_by_epitope` column `kept` | `unique_reads` | it counts unique reads |
| `split_by_epitope` `rejected` | one row per rejection reason (`qcfail>` rows carry the tagger's own reason) | `rejected` was one number for eight different things |
| `ep` of a gDNA fragment with no resolved DPM: `gDNA` | `None_None` | it looked like a library summary and was not |
| `RR=barcode_incomplete` for a cDNA read with perfect barcodes but no UMI | `RR=umi_missing` | a different failure: usually a gDNA molecule carried over into the cDNA pull-down |
| tag category `AFTER_UMI_SEQUENCE` | `RPM` | names what it is, the RNA primer marker; the old name is still accepted |
| the `MX` tag | removed | |
| `ConstantRCtrunc` (truncated constant) | removed; the full `ConstantRC` is matched | |
| the tag libraries' `ENABLED` column | removed | the `DPM tag` table and the READ1/READ2 layout already select what is used; a workbook's own `ENABLED` column in its adapter configuration is still honoured |

`ALLOW_ONE_DPM` once collapsed the two DPM slots into a single `BC` field,
which rewrote `ep` for the whole library (`H3K36me3_None` where the R1 DPM was
missing, instead of `None_H3K36me3`). `BC` always has one field per layout
slot; the flag only relaxes which fragments are valid.

## Workbooks

### Kit names

The single-cell kits are `ChromaPlex` and `ChromaPlex-Tx` (chromatin plus
transcriptome). The earlier names are not accepted: change the workbook's
`Kit` field. The bulk kits keep their names.

### Report and fragment store off by default

`make_report` and `make_fragment_store` now default to `false`. A workbook
that sets them to `TRUE` keeps them on.

### Tag libraries and the migration tool

Read layouts, tag sequences and the plate map are properties of the kit, so
they live in the pipeline's tag libraries (`assets/tags/`), selected by the
workbook's `Kit` field, rather than in the workbook. A workbook that still has
those sheets overrides the library. Convert a workbook written for the old
layout with

```bash
epidex-migrate-config old.xlsx --out new.xlsx --kit ChromaPlex
```

`epidex workbook` adds the `Site`, `Pipeline settings` and `Report` sheets to
any workbook; values equal to the defaults are not passed to the run, so a
workbook made for an older version does not pin defaults that have since
changed.

## Against the original pipeline

epidex was written from scratch to replace the original Nextflow pipeline. The
choices that change results or how a run behaves:

- **One image.** The original pulled five images (the main scellgen image, a
  SPRITE image, cutadapt, seqkit and an aligner), about 2.5 GB of `.sif` from
  one unversioned HTTP host. epidex runs from one, report included.
- **Demultiplexing.** `epidex-demux` replaces the SPRITE `BarcodeIdentification`
  jar *and* the separate read-recoding step; it reads the same configuration
  format.
- **The DPM is not trimmed.** The original hard-trimmed the DPM with cutadapt,
  which destroyed the soft clip the cut-site distance is recovered from and put
  the cut site, and so `oD`, in the wrong place. The 3' read-through trim at the
  reverse-complemented DPMs is kept.
- **Cut sites.** The motif centre was hard-coded as `+2`, wrong for any motif
  that is not 4 bp; it is `len(motif) // 2`. Soft clips were all added back to
  the read start, which overshoots by the DPM length now that the DPM stays on
  the read; only the part of the clip beyond the known adapter is genomic.
- **Paired-end alignment**, with the mate tags, fragment lengths and the cis
  rescue that come with it ([The cis rescue](dev/rescue.md)).
- **Indexes are built once** per reference and cached (minimap2 `.mmi`, STAR,
  the cut-site index), instead of indexing the genome inside every alignment
  task.
- **One QC predicate.** The original scripts disagreed: `bam2bams` rejected a
  read on any `RR` tag and `bam_readstats` on only two of them, so one BAM gave
  different counts depending on the tool. epidex uses one predicate, the
  qcfail flag that is set whenever an `RR` is written.
- **Matrices from cut sites.** The h5ad tile matrices are counted from cut
  sites, one per fragment in every read mode, instead of from both ends of each
  fragment in a fragment file (which doubled every value and left single-end
  runs empty). The looms are assembled from the h5ad matrices instead of
  counted again from the BAMs.
- **Ligation modes in one pass.** The split by epitope writes every ligation
  mode in one coordinate-sorted streaming pass, instead of forking per contig
  into temporary BAMs and merging them back.
- **STAR parameters** are computed from the genome instead of a hard-coded
  `--genomeSAindexNbases` per profile, and minimap2's batch size from the
  task's memory instead of a fixed `-K 100M` (`--cap-kalloc=500m` was minimap2's
  own default and changed nothing).
- **No internet at run time.** No nf-core configs, igenomes or test-data URLs
  are fetched; once the image exists, the pipeline runs offline.
