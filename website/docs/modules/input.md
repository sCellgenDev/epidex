# Input preparation

Two processes, both at the very head of the run and neither on the critical
path. One turns the experiment's spreadsheet into machine inputs; the other
checks the raw reads against the trimming settings and reports.

---

## SAMPLESHEET_FROM_XLSX

`modules/samplesheet_from_xlsx/main.nf` · calls `epidex-samplesheet`

Reads the experiment's `.xlsx` configuration workbook(s) and writes the two
things the rest of the pipeline needs: one combined `samplesheet.csv`, and a
per-modality adapter config `.txt` describing the read layout, the barcode
sequences in play and the plate map.

It runs **before any other task is submitted**, so a malformed workbook stops
the run in seconds rather than after an hour of alignment. `epidex run` performs the same
checks before Nextflow starts, so most mistakes are caught before a run is
submitted at all.

Skipped entirely when `--config` is already a `.csv`.

The folder holding the workbook is deliberately not an input. Nextflow keys a
folder on its own modification time, which changes whenever a file in it is
created, removed or renamed. A project folder changes at every launch from it
(`.nextflow.log` is rotated) and when results are written or files cleaned up.
So `-resume` would run this task again, and every task after it. Staging only
the workbook and the FASTQ directories means `-resume` reruns it only when the
workbook is edited or FASTQs are added, removed or renamed.

<div class="io-table" markdown>

| Input | |
|---|---|
| `items` `layout` | Each workbook and the FASTQ directories (`gDNA/`, `cDNA/`, `gDNA_negative_control/`) beside it, or under `--input` when that is set. Each is staged as `in/<n>/` and linked back into the layout the converter reads: the workbook beside its FASTQ directories in `libraries/<k>/`, or the `--input` directories under `data/` |
| `workbook_names` | The filenames `--config` actually selected |
| `tag_library` | `assets/tags/*_tags.csv`, staged as `tag_library/*`. The read layouts, barcode sequences and plate map that used to be workbook sheets |
| `has_input` | Whether `--input` was given |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `csv` | `samplesheet.csv` — one row per library and modality |
| `configs` `***` | `adapter_configs/*.txt` — published to `pipeline_info/`. These hold every DPM, round tag (`TAG1`, `TAG2`, `TAG3`) and LIGTAG sequence the run used, and are the only record of what this run's barcodes actually were |
| `kit` `***` | `kit.yml` — published to `pipeline_info/`. The kit, kit version and tag library (with its checksum) of every library |
| `versions` | `epidex` version, on the `versions` topic |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| `params.config` | The workbook, a glob of workbooks, or a ready `samplesheet.csv` |
| `params.input` | The directory holding the library's `gDNA/` and `cDNA/` FASTQ directories (default: beside the workbook) |
| *(resources)* | `process_low`; `cpus = 1`, `memory = 2.GB` |

</div>

!!! note "A workbook's own sheets still win"

    The tag library supplies the layout and sequences, but a workbook that
    still carries the old `Tags`, `Well`, `Adapter configuration` and
    `Transcriptome adapter conf.` sheets overrides it. So nothing has to be
    migrated in one go. See
    [The configuration workbook](../workbook.md#older-workbooks).

The output configs are written into `adapter_configs/` inside the task
directory, never beside the user's data — a pipeline run does not write into
the directory it read from.

---

## ADAPTER_SCAN

`modules/adapter_scan/main.nf` · calls `epidex-adapters`

Scans the **raw, untrimmed** R1 for adapter-like sequence and reports what it
finds: the sequencing read-through, the polyA tail, the TSO, the constant gDNA
adapter, and read-through into the opposite construct — each with the fraction
of reads carrying it and where along the read it sits.

**It reports; it never trims.** The trimming settings stay a deliberate choice
rather than being inferred from a scan, so a run is reproducible from its
parameters alone. What the scan is for is telling you whether those parameters
are right for this library — which matters most on an unfamiliar kit or a
change of sequencing platform, where the alternative is guessing from the
instrument model.

<div class="io-table" markdown>

| Input | |
|---|---|
| `fastq` | The library's raw R1, before `SEQKIT_SPLIT` |
| `adapter_config` | The generated `.txt`, so the scan knows the library's own barcode sequences and can look for read-through into them |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `yaml` `***` | `<library>__<modality>.adapters.yaml` — published to `statistics/adapters/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.adapter_scan_reads` | `200000` | Reads sampled per FASTQ; `0` turns the scan off. The answer is a fraction, so it converges quickly. Cheap: 1.9 s at full depth |
| *(resources)* | | `process_low`; SLURM `cpus = 1`, `memory = 2 GB`, `time = 1 h` |

</div>

!!! tip "When to look at it"

    <div class="io-table" markdown>

    | If | |
    |---|---|
    | You changed sequencer or library-prep kit | MGI/BGI DNBSEQ needs `sequencing_adapter = 'AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA'`; Nextera-style kits `CTGTCTCTTATACACATCT`. Element AVITI runs Illumina-compatible libraries and needs no change |
    | cDNA mapping rate is low | Check the TSO and polyA fractions. Measured on the gDNA + cDNA test library: TSO 7.2% at the 5' end, read-through 32.9%, polyA 24.7% |
    | gDNA `oD` looks wrong | Check that the DPM is still at the R1 5' end and has **not** been trimmed. It must survive as a soft clip |

    </div>
