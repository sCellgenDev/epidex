# The configuration workbook

One `.xlsx` workbook per library. It holds what is specific to *your*
experiment; the barcode sequences and read layouts live in the pipeline's
[tag libraries](#the-tag-libraries), selected by the workbook's `Kit` field.

`epidex run` reads it, checks it against the FASTQs, writes the per-modality
adapter configurations into `pipeline_info/` and starts the run:

```bash
epidex run EXP001_config.xlsx --input /data/EXP001 --outdir /data/EXP001/results
epidex run EXP001_config.xlsx --dry-run          # check only
```

## Directory layout

The FASTQs are not named in the workbook. They are found in `--input`'s `gDNA/`
and `cDNA/` directories, or beside the workbook when `--input` is not given:

=== "Single cell, gDNA + cDNA"

    ```text
    EXP001/
    ├── EXP001_config.xlsx
    ├── gDNA/
    │   ├── ..._R1_001.fastq.gz
    │   └── ..._R2_001.fastq.gz
    └── cDNA/
        ├── ..._R1_001.fastq.gz
        └── ..._R2_001.fastq.gz
    ```

=== "Bulk, several samples"

    ```text
    BULK002/
    ├── BULK002_config.xlsx
    └── gDNA/
        ├── BULK002_H3K27me3_S1_L001_R1_001.fastq.gz
        ├── BULK002_H3K27me3_S1_L001_R2_001.fastq.gz
        ├── BULK002_FANCD2_S2_L001_R1_001.fastq.gz
        └── BULK002_FANCD2_S2_L001_R2_001.fastq.gz
    ```

Nothing inside a workbook is an absolute path, so a tree of libraries can be
copied to a cluster without editing anything. Different libraries belong in
their own folders, each with its own workbook.

### Several lanes or sequencing runs

**Lanes of one sequencing run** are combined automatically. When a library
(or, in bulk, a sample) has several FASTQ pairs whose names differ in the lane
number alone, they are read as one library, as if the FASTQs had been
concatenated, and `epidex run` says so:

```text
gDNA/
├── EXP001_S1_L001_R1_001.fastq.gz
├── EXP001_S1_L001_R2_001.fastq.gz
├── EXP001_S1_L002_R1_001.fastq.gz      the same run, lane 2
└── EXP001_S1_L002_R2_001.fastq.gz
```

```text
NOTE: EXP001 gDNA: 2 FASTQ pairs (lanes of one run) are read as one library
```

Pairs whose names differ in anything else are not combined: another sequencing
run (another flowcell or sample number), a chunked file (`_R1_002`), or an
`Undetermined` pair left in the folder. `epidex run` stops and names them,
rather than merging reads that may not belong to the library. A bulk sample's
FASTQ pattern that names a lane (`S1_L001`) picks that lane only.

**Separate sequencing runs of the same library**, such as a re-sequencing to
add depth, are combined by concatenating the FASTQs before the run. Gzipped
FASTQs can be concatenated as they are. Keep R1 with R1 and R2 with R2, in the
same order, so the mates stay paired:

```bash
cat run1/EXP001_S1_L001_R1_001.fastq.gz run2/EXP001_S1_L001_R1_001.fastq.gz \
    > gDNA/EXP001_merged_R1_001.fastq.gz
cat run1/EXP001_S1_L001_R2_001.fastq.gz run2/EXP001_S1_L001_R2_001.fastq.gz \
    > gDNA/EXP001_merged_R2_001.fastq.gz
```

Then keep only the merged pair in `gDNA/` (and do the same for `cDNA/`). In
bulk, name the merged files so they still name their sample, or give the
sample a FASTQ pattern that matches them. The merged FASTQs need as much space
as the originals; delete or move the originals once the run is done.

Separate *libraries* are not combined this way: run each on its own and
combine the results afterwards.

## The configuration sheet

Start from one of the templates in `assets/workbooks/`:

| Template | For |
|---|---|
| `ChromaPlex_config_template.xlsx` | single cell, with or without cDNA (`Kit` `ChromaPlex` or `ChromaPlex-Tx`) |
| `sCellgen/ChromaPlex_config_template.xlsx` | the same, with the standard seven-antibody DPM panel filled in |
| `bulk_ChromaPlex_config_template.xlsx` | bulk, primary antibodies: one DPM table for all samples |
| `bulk_ChromaFlex_config_template.xlsx` | bulk, secondary antibodies: a column per sample |

Filled-in examples are in `assets/workbooks/examples/`:

| Example | Shows |
|---|---|
| `ChromaPlex_one-genome_EXP001.xlsx` | single cell, one reference |
| `ChromaPlex_mixed-genomes_EXP002.xlsx` | mouse and human samples on one plate, each routed to its own reference |
| `ChromaPlex_Transcriptomics_EXP003.xlsx` | `ChromaPlex-Tx`: chromatin and transcriptome (`gDNA/` and `cDNA/`) |
| `ChromaPlex_barnyard_EXP004.xlsx` | barnyard wells, `hg38;mm10` |
| `bulk_ChromaPlex_BULK001.xlsx` | bulk, four samples sharing one antibody panel |
| `bulk_ChromaFlex_BULK002.xlsx` | bulk, secondary antibodies: a different target per sample |

The light-blue cells are the ones to fill in, and every label carries a hover
comment.

Everything about the experiment is on one sheet whose name contains
`configuration`. Settings are label/value pairs in the first column; tables are
found by their label, wherever they sit on the sheet.

| Label | Holds |
|---|---|
| `Experiment` | The experiment name. **Required**; it names every output and becomes `LB` on every read |
| `Sample` | The sample name where the plate does not say (bulk). Defaults to `Experiment` |
| `Kit` | Which tag library to use, see [Kits](#kits). **Required** |
| `Kit version` | The version of the kit's barcodes and layout (`v1`; empty means `v1`), matched against the tag libraries' `KIT_VERSION` |
| `Description` | Free text |
| `Well to sample` | Plate table: which well is which sample |
| `Well to target` | Plate table: which well carries which antibody target (optional) |
| `Well to genome` | Plate table: which reference a well's reads belong to (multi-species plates) |
| `DPM tag` | Two-column table: which DPM barcodes are present, and their targets |
| `Sample to genome` | Single cell: a shorthand for `Well to genome`, giving every well of a sample that sample's reference. Bulk: the samples, one per row (each its own FASTQ pair, sharing the `DPM tag` table), with an optional `FASTQ` column |
| `DPM tag(s)`, `Genome(s)`, `FASTQ` | Bulk: several samples side by side, [below](#several-samples-side-by-side) |

Whether a library resolves single cells is a property of the chemistry, so it
follows the kit (`IS_SINGLE_CELL` in its tag library) rather than being a
field of the workbook.

### Well to sample

![Workbook: Well to sample](assets/images/placeholder-workbook-well2sample.svg)

A 96-well grid, rows A-H and columns 1-12, naming the sample in each well. The
Round 1 barcode identifies the well, so this table is what turns a barcode into
a sample name (`sm`) and a well (`we`).

**A blank cell is meaningful.** Reads from a well with no sample go to the
sample `undetermined`, a category distinct from a demultiplexing failure: the
barcode resolved, it names a well you did not assign. They get their own
outputs, so an unused part of the plate is visible without contaminating a
real sample.

### Well to target and DPM tag

![Workbook: Well to target](assets/images/placeholder-workbook-well2target.svg)

`Well to target` names the antibody target per well, for when the *well*
encodes the epitope. When the **DPM** encodes it, fill in `DPM tag` instead:

![Workbook: DPM tag](assets/images/placeholder-workbook-dpmtag.svg)

```text
DPM tag      Target
DPM6A1       H3K27me3
DPM6B1       H3K4me3
DPM6F1       H3K27ac
```

`DPM tag` also **narrows the barcode search** to the DPMs actually used, so an
antibody you did not use costs nothing and needs no change to the tag library.

!!! danger "Target names must not contain an underscore"

    `_` is the separator in the `ep` tag, which names both of a fragment's
    ligations (`H3K9me3_H3K27me3`).

### Well to genome and Sample to genome

![Workbook: Well to genome](assets/images/placeholder-workbook-well2genome.svg)

The reference per well, for multi-species plates: reads are routed by their
Round 1 barcode to the reference they belong to *before* alignment, instead of
being mapped against one genome and filtered afterwards. The values are genome
names resolved against `reference_dir` (or paths to a FASTA):

```text
Well to genome              reference_dir /refs, genomes hg38,mm10
A1..A6   hg38          ->   /refs/hg38/
A7..A12  mm10          ->   /refs/mm10/
B1..B12  (blank)       ->   undetermined, not aligned
```

`Sample to genome` names each sample's reference once instead of every well.
A well whose cells come from more than one species lists its genomes with `;`
(`hg38;mm10`): a barnyard well, aligned to both references at once and called
per barcode ([Running the pipeline](running.md#barnyard-wells-and-xenografts-several-genomes-in-one-well)).

### Several samples side by side

A bulk workbook may describe several samples at once, one per column, each its
own library with its own FASTQ pair:

| | B | C | D | … |
|---|---|---|---|---|
| **DPM tag(s)** | `H3K27me3-2nd` | `7x3µg` | `7x1µg` | sample names, right until the first blank |
| `DPM6F1, DPM6B12, DPM6D8` | `H3K27me3-2nd` | | | one or more DPMs, and the target they report in each sample |
| `DPM6D8` | | `H3K27me3` | `H3K27me3` | a blank cell: that sample does not use these DPMs |
| … | | | | the table ends at the first row with no DPM |
| **Genome(s)** | `mm10` | `mm10` | `mm10` | each sample's reference |

- Samples need not share antibodies or tags, and one DPM may report different
  targets in different samples. Within one sample a DPM reports one target;
  several DPMs may report the same one.
- All FASTQs sit in `--input`'s `gDNA/`. A sample with a `FASTQ` pattern takes
  the pair(s) whose R1 name contains it; otherwise a pair is matched by the
  sample name in its file name, `<experiment>_<sample>_S<n>_L<lane>_R1_001.fastq.gz`
  (the experiment prefix is optional, and anything after the sample and an
  underscore is allowed; the longest sample name that fits wins). A pair no
  column names stops the run, unless every sample has a `FASTQ` pattern: then
  the other pairs are left out with a note. A column with no FASTQs is skipped
  with a note. A sample with several pairs is one library when they are lanes
  of one run ([Several lanes or sequencing runs](#several-lanes-or-sequencing-runs)).
- In file names, characters other than letters, digits and underscores become
  a dash, and `µ` becomes `u` (`7x1µg` becomes `7x1ug`).

## The settings sheets: Site, Pipeline settings, Report

`epidex workbook EXP001_config.xlsx` adds (or refreshes) three sheets with the
pipeline's current defaults, a drop-down where a setting has fixed choices, a
hover comment on every setting, and every cell locked except the values:

| Sheet | Holds |
|---|---|
| `Site` | the machine: `profile` (`slurm`, `local`, `local-small`), `container_engine`, `slurm_tmp_request`, `slurm_tmp_max`, `slurm_queue`, `max_cpus`, `max_memory`, `max_time`, `work_dir`, `tmp_dir`, `reference_dir`, `index_dir`, `container_image`, `container_binds`, `email`, `email_on_fail` |
| `Pipeline settings` | the run: `input`, `outdir`, `genomes`, and every pipeline parameter, described as in the [Parameter reference](modules/parameters.md) |
| `Report` | the [QC report](report.md): `make_report`, the reference annotation (`gtf`, `reference_presets`, `cell_types`), cells, regions and tracks, tornado plots, theme and figure dpi |

`--set key=value` fills in a setting on the sheet that has it (`--set
report.gtf=PATH` for the two names on two sheets, `gtf` and `bin_size`); `--out`
writes a copy instead of updating the workbook. `epidex run` passes only the values that differ from the
pipeline's defaults, so a workbook made for an older version does not pin
defaults that have since changed. Precedence, last wins: `nextflow.config`,
then the workbook, then the command line.

## Kits

The `Kit` field picks the tag library:

| Kit | Library | |
|---|---|---|
| `ChromaPlex` | `gdna_tags.csv` | single cell, gDNA |
| `ChromaPlex-Tx` | `gdna_tags.csv` + `cdna_tags.csv` | single cell, gDNA and cDNA |
| `bulkMAbID`, `bulkMAbID_dev` | `bulk_gdna_tags.csv` | bulk; a mix of sixteen Round 3 tags for complexity |
| `bulkMAbID_6TAG3` | `bulk_6TAG3_gdna_tags.csv` | the older bulk kit: same layout and DPMs, a Round 3 mix of six tags (301, 304, 310, 335, 354, 390) instead of sixteen |

Kit names are matched exactly (case aside), with no aliases. A workbook with a
`Kit` the tag libraries do not serve stops with
`no tag library for kit '...'. Available: ...`.

## The tag libraries

Barcode sequences live in `assets/tags/`, one CSV per kit and modality, so they
can be edited without a rebuild or a spreadsheet, and two workbooks cannot
disagree about what a tag is. Each file has a commented layout block and a CSV
body.

### The layout block

```text
#@layout KIT = ChromaPlex, ChromaPlex-Tx
#@layout KIT_VERSION = v1
#@layout MODALITY = gDNA
#@layout IS_SINGLE_CELL = 1
#@layout READ1 = DPM
#@layout READ2 = TAG3|SPACER|TAG2|SPACER|TAG1|SPACER|LIGTAG|SPACER|DPM
#@layout SPACER = 7
#@layout LAXITY = 6
#@layout TRIM_N_DPM_SUFFIX_BASES = 2
```

| Key | |
|---|---|
| `KIT` | Matched against the workbook's `Kit`. A comma-separated list serves several kits |
| `KIT_VERSION` | Matched against the workbook's `Kit version` (`v1` when either is empty) |
| `MODALITY` | `gDNA` or `cDNA` |
| `IS_SINGLE_CELL` | `1` enables the per-cell outputs: fragment files, tile matrices, the cell whitelist, `CB` |
| `READ1` / `READ2` | Tag order along each mate, `|`-separated |
| `SPACER` | Fixed-width gap that is never captured |
| `LAXITY` | How far the demultiplexer may look ahead for a tag that is not where the layout says |
| `TRIM_N_DPM_SUFFIX_BASES` | Bases after the DPM that belong to the construct rather than the genome |
| `UMI_LENGTH`, `BEFORE_UMI_SEQUENCE`, `RPM`, `UMI_FLANK_MISMATCHES` | cDNA only: the UMI's length, its two fixed flanks (`RPM` is the RNA primer marker after the UMI) and the Hamming tolerance per flank |

The read layouts of the shipped kits:

| Library | READ1 | READ2 |
|---|---|---|
| single cell gDNA | `DPM` | `TAG3|SPACER|TAG2|SPACER|TAG1|SPACER|LIGTAG|SPACER|DPM` |
| single cell cDNA | | `TAG3|SPACER|TAG2|SPACER|TAG1|BEFORE_UMI_SEQUENCE|UMI|RPM` |
| bulk gDNA | `DPM` | `TAG3|SPACER|LIGTAG|SPACER|DPM` |

### The body

```text
CATEGORY,NAME,SEQUENCE,NUM_MISMATCHES,WELL,LEGACY_NAME
DPM,DPM6A1,TGGGTGTT,auto:max:2,,
TAG1,101,TTCGTGGAATCTAGC,auto:max:2,A1,Odd2Bo1
```

| Column | |
|---|---|
| `CATEGORY` | `DPM`, `TAG1`, `TAG2`, `TAG3`, `LIGTAG`; must match a name used in `READ1`/`READ2` |
| `NAME` | What the tag is called in `BC`, `CB` and every output. Round tags are numbers: the round digit, then the tag's index in two digits (Round 1 `101`-`196`, Round 2 `201`-`296`, Round 3 `301`-`396`), so a cell barcode is the three names run together, Round 1 first: `196294339` |
| `SEQUENCE` | The barcode |
| `NUM_MISMATCHES` | An integer, or `auto` / `auto:max:N` to derive the tolerance from how far apart the sequences in play are. `auto` is `(min_distance - 1) // 2` per sequence length, so it cannot produce an ambiguous call |
| `WELL` | Plate position of the Round 1 (`TAG1`) tags; empty for bulk, which has no plate |
| `LEGACY_NAME` | The tag's name on the lab's oligo lists (`Odd2Bo1`, `Even2Bo94`, `NYBot39_Stg`), also its name in results before 0.3.0. For reference only |

The single-cell gDNA library holds 96 DPM, 96 `TAG1`, 96 `TAG2`, 96 `TAG3` and
one LIGTAG sequence. Every row is in play: to take a tag out of circulation,
delete its row. DPMs are narrowed to the `DPM tag` table, and categories not
named in `READ1`/`READ2` are dropped from the generated configuration.

!!! tip "`auto` is the right default"

    A fixed `NUM_MISMATCHES` of 2 is ambiguous when two barcodes are 3 apart,
    and needlessly strict when they are 8 apart. `auto:max:2` computes the
    largest tolerance that cannot mis-assign, capped at 2, and recomputes when
    the `DPM tag` table narrows the set, so narrowing the antibodies can widen
    the tolerance safely.

## Older workbooks

A workbook that still carries the sheets that became the tag library (`Tags`,
`Well`, `Adapter configuration`, `Transcriptome adapter conf.`) keeps working:
those sheets override the kit. To tidy one up:

```bash
epidex-migrate-config old.xlsx --out new.xlsx --kit ChromaPlex
```

## What the run records

```text
pipeline_info/
├── adapter_configs/
│   ├── EXP001_gDNA_gdna_adapter_config.txt
│   └── EXP001_cDNA_cdna_adapter_config.txt
├── kit.yml                 the kit record
├── workbook_params.json    what the workbook set
├── workbook_limits.config  the Site sheet's max_cpus/max_memory/max_time, when set
├── params.json             every parameter of the run, and the input FASTQs
└── report_settings.yml     the Report sheet, for the report
```

The adapter configurations hold every DPM, round tag and LIGTAG sequence the
run used: the record of what its barcodes were. The kit record names the kit,
its version, the tag library (with its checksum) and the pipeline version, and
is also written into the tagged BAM header. Editing a tag file changes its
checksum in the kit record of later runs.
