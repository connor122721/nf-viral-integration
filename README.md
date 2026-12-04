# nf-viral-integration (SMRTcap: 2026)

- This is a Nextflow pipeline for detecting HIV viral integration sites in long-read
sequencing data — **PacBio HiFi** (Revio) and **Oxford Nanopore** (see
[Sequencing platform](#sequencing-platform-pacbio-and-ont)). Designed for longitudinal patient studies where
the same insertion can be tracked across multiple time-course samples, or standalone identification of inserts.

- This pipeline takes per-sample, demultiplexed reads, aligns them to a
hybrid host + HIV reference, identifies chimeric reads spanning the
host/virus junction, calls integration breakpoints, annotates them against
gene models and RepeatMasker tracks for T2T-CHM13v2.0, and writes an HTML
diagnostics report per sample and one for the whole run.

## Quick start

```bash
# Load in singularity (or apptainer)
module load singularity
```

**PacBio HiFi** (this is the default, so `--platform` can be omitted):

```bash
nextflow run main.nf \
    --samples      samples.csv \
    --host_genome  T2T-CHM13v2.0.fa.gz \
    --annotation   T2T-CHM13v2.0.gtf.gz \
    --platform     pacbio \
    --outdir       results/ \
    -profile       singularity,slurm
```

**Oxford Nanopore**:

```bash
nextflow run main.nf \
    --samples      samples_ont.csv \
    --host_genome  T2T-CHM13v2.0.fa.gz \
    --annotation   T2T-CHM13v2.0.gtf.gz \
    --platform     ont \
    --outdir       results/ \
    -profile       singularity,slurm
```

> **The flag is `--samples`, not `--samplesheet`.** Nextflow silently accepts
> unknown `--` flags, so a typo here means no input mode is selected and the run
> dies later with the unhelpful `ERROR ~ No such variable: input_reads_ch`.
> If you see that error, check this flag first.

Before your first run, pre-download the RepeatMasker track — see
[RepeatMasker: download this before you run](#repeatmasker-download-this-before-you-run).
This is the most common failure for new users.

## Sequencing platform: PacBio and ONT

`--platform` switches the two places the pipeline is chemistry-specific:

| | `--platform pacbio` *(default)* | `--platform ont` |
|---|---|---|
| minimap2 preset | `-ax map-hifi` | `-ax map-ont` |
| `pbmarkdup` duplicate marking | runs | **skipped** (PacBio-only tool) |
| typical input | Revio HiFi `bam` (often multiplexed, demuxed by `lima`) | MinKNOW `fastq.gz` (already demuxed into `barcodeNN/`) |

Everything else — reference selection, masking, breakpoint calling,
annotation, reporting — is identical.

To override the preset without changing platform (for example `lr:hq` for
high-accuracy ONT basecalls):

```bash
nextflow run main.nf --platform ont --minimap2_preset lr:hq ...
```

### Notes when running ONT

- MinKNOW writes many small chunked FASTQs per barcode. Concatenate each
  barcode into one file per sample, or point the samplesheet `fastq` column at
  a per-barcode concatenation — one row per final sample.
- ONT data is usually already demultiplexed by MinKNOW/dorado, so leave `demux`
  blank (or pass `--skip_demux`). `lima`'s barcode presets are PacBio-specific,
  so do not route ONT reads through it.
- The breakpoint tolerances in `bin/parseSAM_v3.pl` (`MAX_INTEGRATION_DIFF`,
  `MAX_HIV_DIFF`, `MAX_HIV_POS_DIFF`, `MAX_SHEAR_DIFF`) were tuned on HiFi
  reads and are tight (10 bp). ONT indel error may push junctions outside them
  and split what should be one clone. Treat ONT clone counts as provisional
  until these are retuned.
- Proviral intactness (`MATCH_TYPE`, `IPDA_*`) comes from BLAST of gene
  regions, which is sensitive to indel error. Intactness calls on ONT will be
  more conservative than on HiFi.

## Required Input

```
--samples               Metadata sheet csv that organizes input (see below).
   Sample input alternatives:
      --patient_dir           Directory containing patient BAM/FASTQ files.
      --patient_bam           Single patient BAM file.
      --patient_fastq         Single patient FASTQ file (already demultiplexed).
      --multiplexed_fastq     Multiplexed FASTQ(s) to demultiplex with lima.

--host_genome           Path to host genome FASTA.          (required)
--annotation            Gene annotation: GTF, GFF or GFF3.  (optional)
--viral_genomes         Glob for the viral reference panel.
                        Default: data/hiv_genome_panel_broad/*fasta
--platform              'pacbio' (default) or 'ont'.
--report_genome         't2t' (default) or 'hg38'. Annotation set used by the
                        reporting step.
--outdir                Output directory.
--run_name              Display name used in the HTML reports.
```

`--host_genome` is the only hard requirement besides an input source. Without
`--annotation` the pipeline still calls integrations, but the breakpoints are
not assigned to genes.

### Compressed or uncompressed references — either works

**The host genome and the annotation may each be gzipped or plain, in any
combination.** You do not need to decompress anything, and you do not need to
supply a `.fai` index.

| input | accepted extensions |
|---|---|
| `--host_genome` | `.fa` `.fasta` `.fna`, each optionally `.gz` |
| `--annotation` | `.gtf` `.gff` `.gff3`, each optionally `.gz` |
| `--viral_genomes` | plain or gzipped FASTA |

The hybrid host+viral reference is built with `gzip -cdf`, which passes plain
files through untouched and decompresses gzip and bgzip alike, so plain, gzip
and bgzip (multi-member) inputs all behave identically. The hybrid itself is
written uncompressed and handed straight to `minimap2`, which builds its own
index in memory — **no `.fai` is needed at any point**.

Any other extension is rejected up front with a clear message rather than
failing mid-run.

## Samplesheet (metadata) used for input

Ready-to-edit templates live in [`assets/`](assets/):

- [`assets/samplesheet_example_pacbio.csv`](assets/samplesheet_example_pacbio.csv)
- [`assets/samplesheet_example_ont.csv`](assets/samplesheet_example_ont.csv)

Pass one with `--samples`. Use **absolute paths**.

| column          | required                 | notes                                                                                   |
|-----------------|--------------------------|-----------------------------------------------------------------------------------------|
| `sample`        | yes                      | Unique per row — a *final*, post-demultiplex sample. Aliases accepted: `sample_id`, `sampleid`, `sample_name`, `samplename`, `id`, `name` |
| `fastq`         | yes, unless `bam` is set | Path to a FASTQ (`.fastq` / `.fastq.gz`). Typical for ONT                                |
| `bam`           | yes, unless `fastq` is set | Path to a BAM. May be multiplexed if `demux=true`. Typical for PacBio                   |
| `demux`         | optional, default false  | `true`/`false`. If `true`, the BAM is run through lima and `barcode` selects this row's output |
| `barcode`       | required if `demux=true` | lima output token (e.g. `bc1001--bc1001`)                                                |
| `barcode_fasta` | required if `demux=true` | Barcode FASTA for lima (or set `--default_barcode_fasta`)                                |
| `patient_id`    | optional                 | Same value across all samples for one patient. Carried as metadata                       |
| `timepoint`     | optional                 | ISO date or any sortable string (`t0`, `t1`, …). Carried as metadata                     |

Every row must have a value in **`fastq` or `bam`**; a row with neither is a
hard error. If a row sets both, `bam` wins.

**One row per FINAL sample.** When demultiplexing is needed, write multiple rows
that share the same `bam` path with `demux=true` and unique `barcode` values —
the pipeline groups by parent BAM and runs lima exactly once per multiplexed
input, then dispatches each output to the right downstream sample.

PacBio example, mixing both modes:

```csv
sample,patient_id,timepoint,bam,demux,barcode,barcode_fasta
PT1_T0,PT1,T0,/abs/path/runs/run1.hifi.bam,true,bc1001--bc1001,/abs/path/refs/Sequel_16_barcodes.fasta
PT1_T1,PT1,T1,/abs/path/runs/run1.hifi.bam,true,bc1002--bc1002,/abs/path/refs/Sequel_16_barcodes.fasta
PT2_T0,PT2,T0,/abs/path/runs/run1.hifi.bam,true,bc1003--bc1003,/abs/path/refs/Sequel_16_barcodes.fasta
PT3_T0,PT3,T0,/abs/path/runs/run2.demuxed.bam,false,,
```

The first three rows trigger one lima invocation on `run1.hifi.bam`; the
fourth row is already demultiplexed and skips lima.

ONT example (MinKNOW output, already demultiplexed):

```csv
sample,patient_id,timepoint,fastq
barcode17,PT1,T0,/abs/path/ont_run/barcode17.fastq.gz
barcode18,PT1,T1,/abs/path/ont_run/barcode18.fastq.gz
```

A pooled FASTQ can also be demultiplexed by lima into *all* of its barcodes
with a single row, using `*` as the barcode:

```csv
sample,fastq,demux,barcode,barcode_fasta
pool1,/abs/path/runs/pool.fastq.gz,true,*,/abs/path/refs/bc.fa
```

Note that lima cannot emit BAM from FASTQ input, so FASTQ demultiplexing
produces `<prefix>.<barcode>.fastq[.gz]`.

To force the entire pipeline to assume pre-demultiplexed inputs (ignoring
`demux` columns altogether), pass `--skip_demux` on the command line.

> If the samplesheet header looks right but the run fails with
> *"Samplesheet row has no usable sample name"*, the file probably has a UTF-8
> BOM or CRLF line endings. Check with `head -1 samples.csv | od -c | head -2`.

## Reference genome download (T2T)

```bash
# Reference genome
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz

# Gene annotation file
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0/GCF_009914755.1_T2T-CHM13v2.0_genomic.gtf.gz
```

Leave them gzipped or decompress them — both work (see
[Compressed or uncompressed references](#compressed-or-uncompressed-references--either-works)).

## RepeatMasker: download this before you run

**This is the step most new users fail on.** Do it once, before your first run.

### Why it fails

`REPEATMASKER_DOWNLOAD` fetches a bigBed track from UCSC and converts it to
BED. It is deliberately pinned to `executor = 'local'`, so it runs on whichever
machine is running Nextflow — never on a SLURM worker — because that is usually
the only machine with outbound internet. It fails when:

- **the machine running Nextflow has no outbound internet** (a compute node, or
  a login node behind a proxy), so the `wget` hangs or returns nothing;
- **UCSC is slow or the URL has moved** — the process has a 50-minute wall
  clock, and a large bigBed over a throttled link can exceed it. Repoint it
  with `--repeatmasker_url_t2t <url>` if UCSC reorganises;
- **no container engine is in play** — without `-profile singularity` /
  `apptainer` the process runs on the bare host, where `bigBedToBed` must be on
  `PATH` (inside the container it is already there).

The process is skipped entirely when the cached file already exists, so
pre-downloading sidesteps all of it.

### Where the file goes

| | |
|---|---|
| Default cache directory | `<pipeline>/refs/repeatmasker/` |
| Override with | `--repeatmasker_cache_dir /some/shared/path` |
| **Required filename** | `t2t.repeatmasker.bed.gz` |

The name must match exactly — the skip check looks for
`${repeatmasker_cache_dir}/t2t.repeatmasker.bed.gz`.

### Do this once, on a node with internet

```bash
cd /path/to/nf-viral-integration
mkdir -p refs/repeatmasker

# 1. Fetch the RepeatMasker bigBed for T2T-CHM13v2.0 (hs1)
wget -O t2t.rmsk.bb "https://hgdownload.soe.ucsc.edu/gbdb/hs1/t2tRepeatMasker/chm13v2.0_rmsk.align.bb"

# 2. Convert bigBed -> BED
bigBedToBed t2t.rmsk.bb t2t.repeatmasker.bed

# 3. Sort and gzip into the cache directory, under the exact expected name
sort -k1,1 -k2,2n t2t.repeatmasker.bed | gzip -n > refs/repeatmasker/t2t.repeatmasker.bed.gz

# 4. Clean up the intermediates
rm -f t2t.rmsk.bb t2t.repeatmasker.bed
```

Confirm it landed correctly — the pipeline will now skip the download:

```bash
ls -lh refs/repeatmasker/t2t.repeatmasker.bed.gz
zcat refs/repeatmasker/t2t.repeatmasker.bed.gz | head -3
```

### If you don't have `bigBedToBed`

It is a single static binary from UCSC:

```bash
wget -O bigBedToBed https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bigBedToBed
chmod +x bigBedToBed
export PATH="$PWD:$PATH"
```

### Sharing the cache across a group

Put it somewhere everyone can read and point every run at it:

```bash
nextflow run main.nf --repeatmasker_cache_dir /shared/refs/repeatmasker ...
```

## HPC settings you must change outside UofL

The defaults in `nextflow.config` are specific to the University of Louisville
cluster:

| param | default | what it is |
|---|---|---|
| `--partition` | `cpu384g` | SLURM partition — **almost certainly wrong elsewhere** |
| `--threads` | `8` | default CPUs per job |
| `--memory` | `50 GB` | default memory per job |

The `slurm` profile builds its submit line as:

```groovy
clusterOptions = "--partition=${params.partition} --oversubscribe"
```

For a different partition, that is just a flag:

```bash
nextflow run main.nf -profile singularity,slurm --partition general ...
```

**If your cluster requires an account / allocation**, there is no `--account`
param — `clusterOptions` has to be replaced. Do that with an override file
rather than editing the repo, so you can still `git pull`:

```groovy
// my_cluster.config
process {
    clusterOptions = '--partition=general --account=my_allocation --qos=normal'
}
params {
    threads = 16
    memory  = '64 GB'
}
```

```bash
nextflow run main.nf -profile singularity,slurm -c my_cluster.config ...
```

Anything in `-c` wins over the profile, and `clusterOptions` is replaced
wholesale — so include `--partition` in your own string if you set it there.

Other executors: `-profile hyperqueue` (HyperQueue) and the default local
executor both work and ignore `--partition`.

## Pipeline stages

1. **Optional demultiplexing** (`modules/demux.nf`, `modules/nf-core/lima/`) — runs `lima` once per multiplexed parent BAM
2. **QC** (`bin/qc_mods.nf`) — FastQC per sample, aggregated by MultiQC
3. **Reference selection** (`bin/select_best_reference.py`) — picks the best
   HIV subtype reference per sample by competitive mapping across the panel
4. **Alignment & integration calling** (`bin/genomic_processes.nf`,
   `bin/integration_annotation.nf`) — hybrid host+viral mapping, masking,
   breakpoint and clone calling
5. **Annotation** (`bin/1.annotate_integrations_HIV.R`,
   `bin/findHIVSIVGeneRegionsV9.6`) — gene models, RepeatMasker overlap, and
   proviral structure / IPDA probe calls
6. **Diagnostics reporting** (`modules/diagnostics.nf`,
   `bin/5.Create_Diagnostics_HTML.R`) — one HTML per sample and one for the
   run, plus a combined database

## Expected Output Layout

- `01_reference_selection`: all mapping results to the viral and viral+host genomes across the viral panel.
- `02_phylogenetics`: viral alignments and hypermut3 (hypermutation G → A statistics) output.
- `final_results`: the annotated viral insertions, BLAST proviral results, **the HTML diagnostics reports, and the combined database**.
- `converted_fastq` & `lima`: processed fastqs prior to mapping, and demultiplexing output.
- `genome_files`: the processed GTF/GFF3 used for annotation.
- `00_QualityControl`: FastQC and MultiQC output.
- `pipeline_info`: nextflow logs and run metrics so you can track CPU time & memory usage.

### Reports and the combined database

| file | what it is |
|---|---|
| `final_results/<run_name>_diagnostics.html` | **Project-wide report.** Per-sample summary, reads mapped to each viral genome, integration sites, clones, proviral structure, read lengths |
| `final_results/<sample>/<sample>_diagnostics.html` | **Per-sample report.** Same sections for one sample. Written for **every** sample, including samples with no viral reads at all |
| `final_results/<run_name>_all_samples_annotated.csv` | **Combined database.** Every sample's `annotated.csv` concatenated, with a leading `sample` column |

`--run_name` sets the title and the filename; without it the run is named
`viral_integration_run`.

Samples where no viral reference could be selected are listed in
`failed_best_reference_samples.txt`, and still get a per-sample report showing
their read counts and a note for each empty section.

After a successful run with `--outdir output/`, the tree looks like
(simplified, one sample):

```
output/
├── 00_QualityControl
│   ├── fastqc
│   └── multiqc
├── 01_reference_selection
│   └── sample1321R
│       ├── sample1321R_best_reference.fa
│       ├── sample1321R_best_reference.txt
│       ├── sample1321R_detailed_metrics.txt
│       ├── sample1321R.final.hostflanks.fa
│       ├── sample1321R.final.masked.fa
│       ├── sample1321R.final.unmasked.fa
│       ├── sample1321R_mapping_comparison.txt
│       ├── sample1321R_vs_<ref>.primary.sam
│       ├── sample1321R_vs_<ref>.sorted.bam
│       ├── sample1321R_vs_<ref>.sorted.sam.fa
│       ├── sample1321R_vs_<ref>.stats.txt
│       ├── sample1321R_vs_<ref>.viralreads.fa
│       └── <ref>.fasta
├── 02_phylogenetics
│   └── sample1321R
│       ├── sample1321R.final.unmasked.fa.aln
│       ├── sample1321R.hypermutargs.csv
│       ├── sample1321R.hypermutpositions.csv
│       ├── sample1321R.hypermutsummary.csv
│       └── viralmsa.log
├── converted_fastq
│   └── sample1321R.fastq.gz
├── failed_best_reference_samples.txt
├── final_results
│   ├── myrun_diagnostics.html                 <- project-wide report
│   ├── myrun_all_samples_annotated.csv        <- combined database
│   └── sample1321R
│       ├── sample1321R_diagnostics.html       <- per-sample report
│       ├── sample1321R.annotated.csv
│       ├── sample1321R_mapping_comparison.txt
│       ├── blast_output
│       │   └── sample1321R.viral.txt_LTR_matches.fa
│       ├── fastas
│       │   ├── sample1321R.final.hostflanks.fa
│       │   ├── sample1321R.final.masked.fa
│       │   └── sample1321R.final.unmasked.fa
│       └── logs_intermediates
│           ├── sample1321R.combined.csv
│           ├── sample1321R.viral.txt
│           ├── LTR3_Histogram.png
│           ├── LTR5_Histogram.png
│           ├── LTRBOTH_Histogram.png
│           └── LTRUsage.png
├── genome_files
│   └── host.gtf
├── lima
│   └── sample1321R
│       └── sample1321R.bam
└── pipeline_info
    ├── report.html
    └── timeline.html
```

## Output column dictionaries

### `<sample_id>.annotated.csv` (per-sample integration / proviral table)

One row per read per integration site. The columns come from three merged
sources, so the exact set varies with what each stage produced.

**Integration call** (from `parseSAM_v3.pl` + `1.annotate_integrations_HIV.R`):

| column              | description                                                            |
|---------------------|------------------------------------------------------------------------|
| `READ`              | Read name (BAM QNAME, strand suffix stripped)                          |
| `chromosome`        | Host chromosome where the integration was called                       |
| `integration_pos`   | Host base coordinate of the breakpoint                                 |
| `CLONE_ID`          | Clone grouping — reads sharing a breakpoint and shear site             |
| `FLANK_TYPE`        | Which side of the provirus the host flank came from                    |
| `HIV_LEN`           | Length of the viral portion of the read                                |
| `gene_id`           | Overlapping gene model, where the breakpoint falls in one              |

**Proviral structure** (from `findHIVSIVGeneRegionsV9.6`):

| column              | description                                                            |
|---------------------|------------------------------------------------------------------------|
| `STRAND`            | Orientation of the provirus on the read                                |
| `GENE_MATCH_STRING` | Which viral gene regions were detected, in order                       |
| `MATCH_TYPE`        | `INTACT`, `PUTATIVELY INTACT`, `INDETERMINATE`, `INTERNAL DELETION`, `TRUNCATED`, `HEAVILY TRUNCATED` |
| `IPDA_PSI`, `IPDA_RRE` | IPDA probe hits                                                     |
| `IPDA_INTACT`       | Both PSI and RRE present                                               |
| `IPDA_LTR_GAG`, `IPDA_POL`, `IPDA_ENV` | IPDA v2 probe hit counts (PMC9525950)               |
| `IPDA_V2_INTACT`    | All three v2 probes ≥ 3                                                |
| `EPISOME_FLAG`      | Read looks episomal rather than integrated                             |

### `<run_name>_all_samples_annotated.csv`

The same columns as above, with a leading `sample` column, for every sample in
the run. Columns are unioned across samples, so a sample missing one does not
drop it for the others.

### Why "reads mapped" and "HIV reads" differ

In the per-sample summary you will see `best_ref_mapped_reads` larger than
`hiv_reads`, and `hiv_reads` larger than `integration_reads`. Both gaps are
expected:

- **`best_ref_mapped_reads` counts SAM alignment records, not reads.**
  `select_best_reference.py` counts every record that is not flagged unmapped,
  which includes secondary (`0x100`) and supplementary (`0x800`) alignments. A
  chimeric virus–host read — exactly what SMRTcap produces — contributes
  several records. `hiv_reads` is taken from `samtools fastq -F 0x904`, which
  excludes all three, so it counts distinct reads.
- **`hiv_reads` → `integration_reads` is mostly biology.** A read only yields
  an integration call if it actually spans a host–virus junction. Reads that
  are entirely viral have no host breakpoint. Reads filtered out by
  `parseSAM_v3.pl` are also dropped at the merge.

## Reproducing the RepeatMasker step without internet (HPC)

See [RepeatMasker: download this before you run](#repeatmasker-download-this-before-you-run)
above — the same pre-download works whether your nodes merely lack internet or
you simply want to avoid re-fetching the track on every run.

## Demultiplexing details

When `demux=true` rows are present in the samplesheet (and `--skip_demux` is
not set), the pipeline:

1. Parses the samplesheet and tags each row as either pass-through (no demux)
   or demux-required.
2. Groups demux-required rows by their `bam` + `barcode_fasta` pair, so a
   given multiplexed BAM is only fed to lima once even if many final samples
   come from it.
3. Invokes the vendored `nf-core/modules/lima` process (one call per parent
   BAM) with `params.lima_args` (default: `--hifi-preset SYMMETRIC
   --min-score 80`).
4. Routes each per-barcode output BAM back to the correct `sample_id` using a
   barcode→sample_id routing table built from the samplesheet.
5. Concatenates pass-through and demuxed BAMs into a single per-sample
   channel that the rest of the pipeline consumes — so downstream stages do
   not need to know whether a sample was demuxed.

Per-run lima outputs (summary, counts, report) are still published under
`results/<demux_run_id>/lima/` for QC review.

## Citation & Other Resources

### This is the original paper describing the SMRTcap methodology with HIV:
Sadri G, Nadakal ST, Lauer W, Kos J, Singh PK, et al. (2026) Development and validation of HIV SMRTcap for the characterization of HIV-1 reservoirs across tissues and subtypes. PLOS Pathogens 22(1): e1013171. (https://doi.org/10.1371/journal.ppat.1013171)

### This is our pre-print that uses the SMRTcap methodology on lentiviral vectors (LLVs):
Catherine W. Kaiser, Ghazal S. Mehs, Erin M. Elliott, Joanna E. Mroczkowska, Ankita Jain, Michael Ferguson, Alfred L. Garfall, Frederic D. Bushman, Joseph A. Fraietta, Eric C. Rouchka, Melissa L. Smith (2026). LVV SMRTcap reveals extensive proviral variation in lentiviral vector-transduced CAR T cells. bioRxiv. (https://doi.org/10.64898/2026.05.13.724601)

### This is the original bioinformatics pipeline prior to adapation to chimeric read support & nextflow: 
SMRTcap analysis pipeline (2025): (https://github.com/SmithLabLouisville/SMRTCap)