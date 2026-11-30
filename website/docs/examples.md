# Examples

Complete runs for each kind of experiment. Every example starts from one of
the filled-in workbooks shipped in `<pipeline_dir>/assets/workbooks/examples/`;
the FASTQs are your own.

| Example | Workbook | Kit |
|---|---|---|
| [One genome](#one-genome-the-minimal-run) | `ChromaPlex_one-genome_EXP001.xlsx` | `ChromaPlex` |
| [Chromatin and transcriptome](#chromatin-and-transcriptome-chromaplex-tx) | `ChromaPlex_Transcriptomics_EXP003.xlsx` | `ChromaPlex-Tx` |
| [Several genomes on one plate](#several-genomes-on-one-plate) | `ChromaPlex_mixed-genomes_EXP002.xlsx` | `ChromaPlex` |
| [Barnyard](#barnyard-two-species-in-one-well) | `ChromaPlex_barnyard_EXP004.xlsx` | `ChromaPlex` |
| [Bulk, primary antibodies](#bulk-primary-antibodies) | `bulk_ChromaPlex_BULK001.xlsx` | `bulkMAbID` |
| [Bulk, secondary antibodies](#bulk-secondary-antibodies) | `bulk_ChromaFlex_BULK002.xlsx` | `bulkMAbID_dev` |

Further down: [a laptop run](#a-laptop-run), [one read only](#when-one-read-is-unusable),
and [changing a setting for one run](#changing-a-setting-for-one-run).

## The steps every example shares

```bash
# 1. the workbook, next to the data
cp <pipeline_dir>/assets/workbooks/examples/<example>.xlsx /data/<experiment>/<experiment>_config.xlsx

# 2. the machine: once per workbook, or copy a filled-in Site sheet
epidex workbook /data/<experiment>/<experiment>_config.xlsx \
    --set profile=slurm --set reference_dir=/refs

# 3. check, then run
epidex run /data/<experiment>/<experiment>_config.xlsx --dry-run
epidex run /data/<experiment>/<experiment>_config.xlsx --outdir /data/<experiment>/results
```

On a Slurm cluster, wrap the last command in a job of its own
([Running epidex](running.md#on-a-slurm-cluster)). The examples below show
what differs: the workbook, the files, and what comes out.

---

## One genome: the minimal run

Six tumour cell lines on one plate, eight antibodies, all human.

**Workbook** (`ChromaPlex_one-genome_EXP001.xlsx`):

```text
Experiment   EXP001
Kit          ChromaPlex

Well to sample     1         2         3         4      ...  11        12
A                  tumour-1  tumour-1  tumour-2  tumour-2  ... tumour-6  tumour-6
...                (rows B-H the same)

DPM tag   Target        Sample to genome   Genome
DPM6B7    H3K27ac       tumour-1           hg38
DPM6D8    H3K36me3      tumour-2           hg38
DPM6C12   H3K4me1       ...                ...
DPM6C4    H3K4me3       tumour-6           hg38
DPM6B12   H3K27me3
DPM6F6    H3K9me3
DPM6H1    LaminB1
DPM6H12   Rpb1
```

The *Sample to genome* column lists every sample from the plate by itself;
only the genome is typed in.

**Files:**

```text
/refs/hg38/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
/data/EXP001/
├── EXP001_config.xlsx
└── gDNA/
    ├── EXP001_S1_L001_R1_001.fastq.gz
    └── EXP001_S1_L001_R2_001.fastq.gz
```

**Run:**

```bash
epidex run /data/EXP001/EXP001_config.xlsx --outdir /data/EXP001/results
```

**Out** (in `results/outs/hg38/`):

```text
bam/EXP001.gDNA.tagged.bam                            every read, tagged
bam/split/EXP001__tumour-1__H3K27ac__all.bam          one per sample, epitope and ligation mode
bigwig/EXP001__tumour-1__H3K27ac__all.bw
fragments/EXP001__tumour-1__H3K27ac__all.fragments.tsv.gz
h5ad/EXP001__tumour-1__H3K27ac__all.h5ad
loom/EXP001__all.epi.loom
h5mu/EXP001__all.h5mu                                 one modality per epitope
cells/EXP001.epi.cells.txt
```

plus `homotone` versions of the split files. The full tree is on
[Workflow](workflow.md#the-output-tree).

---

## Chromatin and transcriptome: ChromaPlex-Tx

Two donors' PBMCs, with a cDNA library of the same cells.

**Workbook** (`ChromaPlex_Transcriptomics_EXP003.xlsx`): the same layout, with
kit `ChromaPlex-Tx`:

```text
Experiment   EXP003-Tx
Kit          ChromaPlex-Tx

Well to sample     1 ... 12
A-D                PBMC-donor-1
E-H                PBMC-donor-2

DPM tag   Target      Sample to genome   Genome
DPM6B7    H3K27ac     PBMC-donor-1       hg38
DPM6D8    H3K36me3    PBMC-donor-2       hg38
...
```

**Files:** a `cDNA/` directory beside `gDNA/`, and a GTF beside the FASTA. The
GTF is required: STAR's index and the gene counts are built from it.

```text
/refs/hg38/
├── Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
└── Homo_sapiens.GRCh38.116.chr.gtf.gz
/data/EXP003/
├── EXP003_config.xlsx
├── gDNA/   EXP003-Tx_..._R1_001.fastq.gz  + R2
└── cDNA/   EXP003-Tx_..._R1_001.fastq.gz  + R2
```

**Out**, besides everything of the one-genome run:

```text
bam/EXP003-Tx.cDNA.tagged.bam                         with gene (GN, gn) and UMI (RX) tags
bam/split/EXP003-Tx__PBMC-donor-1__RNA__all.bam
h5ad/EXP003-Tx__PBMC-donor-1__RNA__all.h5ad           cells x genes
loom/EXP003-Tx__all.rna.loom
h5mu/EXP003-Tx__all.h5mu                              the epitopes plus an 'rna' modality
```

The first run on a genome also builds its STAR index: about half an hour and
35 GB of memory for a mammalian genome.

---

## Several genomes on one plate

Mouse ES cells and human K562 cells in separate wells of one plate.

**Workbook** (`ChromaPlex_mixed-genomes_EXP002.xlsx`): each sample names its
own genome.

```text
Well to sample   1             2             ...  7             8            ...
A-H              mESC-3+FrA+L  mESC-6+FrA+L  ...  K562-3+FrA+L  K562-6+FrA+L ...

Sample to genome   Genome
mESC-3+FrA+L       mm10
...                mm10
K562-3+FrA+L       hg38
...                hg38
```

**Files:** one directory per genome under the reference directory.

```text
/refs/hg38/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
/refs/mm10/Mus_musculus.GRCm39.dna_sm.primary_assembly.fa.gz
```

**Run:** the same command. Naming two genomes is all it takes: the reads are
split by their Round 1 barcode before alignment, and each genome is aligned,
tagged and counted on its own.

**Out:** one directory per genome, and the split's own statistics:

```text
outs/hg38/   bam/EXP002.gDNA.tagged.bam, split/, bigwig/, h5ad/, ...   the K562 samples
outs/mm10/   bam/EXP002.gDNA.tagged.bam, split/, bigwig/, h5ad/, ...   the mESC samples
statistics/genome_split/EXP002__gDNA.genome_split.yaml                reads per genome
statistics/EXP002__gDNA__hg38.tagstats.yaml, EXP002__gDNA__mm10.tagstats.yaml
```

Reads from a well left empty in *Well to sample* are counted as
`undetermined` and not aligned. To run only one of the genomes, set
`genomes` to it: `-- --genomes hg38`.

---

## Barnyard: two species in one well

Mouse and human cells mixed in the same wells, to measure how often two cells
share a barcode.

**Workbook** (`ChromaPlex_barnyard_EXP004.xlsx`): a sample whose wells hold both
species names both genomes, separated by `;`. Wells A1 and A2 hold two samples
each, also separated by `;`, and their genomes pair with the samples in order:

```text
Well to sample   1                          2                          3             ...
A                mESCs-7x03ug;K562-7x03ug   mESCs-7x03ug;K562-7x03ug   mESCs-7x06ug  ...
B-H              mESCs-7x03ug               mESCs-7x03ug               mESCs-7x06ug  ...

Sample to genome            Genome
mESCs-7x03ug;K562-7x03ug    mm10;hg38      two samples in one well: mouse cells are mESCs, human K562
mESCs-7x03ug                mm10
mESCs-7x06ug                mm10
mESCs-7x12ug                hg38;mm10      one sample, both species in its wells
K562-7x03ug                 hg38
K562-7x06ug                 hg38
K562-7x12ug                 hg38;mm10
```

**Files:** the two genome directories, as above. On its first run the
pipeline builds a combined index of both, `/refs/hg38+mm10/index/`, about
twice the size of one.

**Run:** the same command.

**What happens:** reads from the barnyard wells are aligned once to both
genomes together. Each fragment goes to the genome it aligned to, and every
barcode gets a species call: the genome holding at least 90% of its
confidently aligned fragments (`barnyard_min_fraction`), otherwise `mixed`
(two cells of different species shared the barcode) or `uncertain` (too few
fragments). A cell is kept only in its own genome's matrices.

**Out**, besides the per-genome outputs:

```text
statistics/barnyard/EXP004-BY__gDNA__hg38+mm10.species.tsv.gz    every barcode: call, fraction, fragments per genome
statistics/barnyard/EXP004-BY__gDNA__hg38+mm10.barnyard.yaml     cells per call, mixed rate, implied doublet rate
outs/hg38/h5mu/EXP004-BY__all.h5mu                               obs: species_call, species_fraction, ...
```

The rules for one sample on two genomes (a xenograft) versus two samples in
one well are on
[Running epidex](running.md#barnyard-wells-and-xenografts-several-genomes-in-one-well).

---

## Bulk, primary antibodies

Four samples, one antibody panel, each sample sequenced as its own FASTQ pair.

**Workbook** (`bulk_ChromaPlex_BULK001.xlsx`): one table, a sample per row.
The `FASTQ` column is optional: a part of the file names that picks that
sample's pair.

```text
Experiment   BULK001
Kit          bulkMAbID

DPM tag   Target      Sample to genome   Genome   FASTQ (optional)
DPM6D8    H3K27me3    mESC-7x1ug         mm10     S1_L001
DPM6C4    H3K4me3     mESC-7x3ug         mm10     S2_L001
DPM6B12   H3K36me3    K562-7x1ug         hg38     S3_L001
DPM6E5    H3K9me3     K562-7x3ug         hg38     S4_L001
```

**Files:** one pair per sample.

```text
/data/BULK001/gDNA/
├── BULK001_mESC-7x1ug_S1_L001_R1_001.fastq.gz   + R2
├── BULK001_mESC-7x3ug_S2_L001_R1_001.fastq.gz   + R2
├── BULK001_K562-7x1ug_S3_L001_R1_001.fastq.gz   + R2
└── BULK001_K562-7x3ug_S4_L001_R1_001.fastq.gz   + R2
```

Without the `FASTQ` column, a pair belongs to the sample its file name
contains.

**Out:** each sample is its own library, so its name joins the experiment's:

```text
outs/mm10/bam/BULK001__mESC-7x1ug.gDNA.tagged.bam
outs/mm10/bam/split/BULK001__mESC-7x1ug__H3K27me3__all.bam
outs/mm10/bigwig/BULK001__mESC-7x1ug__H3K27me3__all.bw
outs/hg38/...                                              the K562 samples
statistics/BULK001__mESC-7x1ug__gDNA__mm10.tagstats.yaml
```

Bulk has no cells: there are no fragment files and no cell barcode. The
h5ad and loom files still exist, with the 16 Round 3 tags in place of cells.

---

## Bulk, secondary antibodies

ChromaFlex: one primary antibody per sample, detected by DPM-barcoded
secondary antibodies, so the same DPM reports a different target in each
sample.

**Workbook** (`bulk_ChromaFlex_BULK002.xlsx`): a column per sample; each row
names the DPM(s) and what they report in that sample.

```text
Experiment   BULK002
Kit          bulkMAbID_dev

Sample(s)                 H3K27me3       FANCD2         RAD52       PARP1       ...
DPM tag(s)
DPM6E5                                                  RAD52-2nd   PARP1-2nd   ...
DPM6D8,DPM6F1,DPM6B12     H3K27me3-2nd   FANCD2-2nd                             ...
Genome(s)                 hg38           hg38           hg38        hg38        ...
FASTQ (optional)          H3K27me3_S1    FANCD2_S2      RAD52_S3    PARP1_S4    ...
```

**Files:** the sequencer's own names can stay, because the `FASTQ` row picks
each sample's pair:

```text
/data/BULK002/gDNA/
├── H3K27me3_S1_L001_R1_001.fastq.gz   + R2
├── FANCD2_S2_L001_R1_001.fastq.gz     + R2
└── ...
```

When every sample has a `FASTQ` pattern, other pairs in `gDNA/` (an
`Undetermined` pair) are left out with a note.

**Out:** as for the primary-antibody bulk run, one library per sample:
`outs/hg38/bam/BULK002__FANCD2.gDNA.tagged.bam`, and so on.

---

## A laptop run

On a laptop with 8 threads and 16 GB, use the `local-small` profile and a
small reference. Keep the genome's name, so the workbook needs no change: make
a second reference directory holding a two-chromosome version under the same
name.

```bash
# a small hg38 with chr1 and chr2 only (see Installation, "A small test reference")
ls /refs-small/hg38/
#   genome.fa.gz  genes.gtf.gz  ...

epidex workbook EXP001_config.xlsx --set profile=local-small --set reference_dir=/refs-small
epidex run EXP001_config.xlsx --outdir /data/EXP001/results-small
```

Reads from the other chromosomes do not align, so this is a check that
everything runs, not a result.

## When one read is unusable

If R2 (or R1) of a gDNA library failed in sequencing, map the other read
alone. The pair is still demultiplexed from both reads where it can be, and
both ligations are still counted; only the alignment uses one read.

```bash
epidex run EXP001_config.xlsx --outdir /data/EXP001/results-r1 -- --gdna_read_mode r1
```

`gdna_read_mode` is `pe` (default), `r1` or `r2`. See
[Configuration options](configuration.md#the-cut-site-test-in-each-read-mode).

## Changing a setting for one run

Three ways, the later winning:

1. type the value on the workbook's Pipeline settings sheet;
2. `epidex workbook EXP001_config.xlsx --set mapq_threshold=20`, the same from
   the command line;
3. `epidex run EXP001_config.xlsx -- --mapq_threshold 20`, for this run only.

For example, all three ligation modes, bigWigs normalised by CPM, and the
intermediates kept so the run can be resumed:

```bash
epidex run EXP001_config.xlsx --outdir /data/EXP001/results -- \
    --ligation_modes all,homotone,heterotone \
    --bigwig_normalization CPM \
    --keep_intermediates true
```

Every setting is in the [Parameter reference](modules/parameters.md).
