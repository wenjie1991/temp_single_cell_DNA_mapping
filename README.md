# scDNA-seq Preprocessing Pipeline

This repository now provides a Nextflow implementation of the single-cell DNA-seq preprocessing workflow that was previously orchestrated with Snakemake. The pipeline keeps the same core steps, the same manifest format, and the same tool environments while giving you resumable execution, clearer runtime metadata, and a cleaner execution model for local or cluster use.

## Workflow

The pipeline performs the following steps:

1. `FastQC` on every input FASTQ file.
2. `STAR` alignment using a manifest file and a prebuilt STAR genome index.
3. `samtools split` to separate the merged BAM by read group.
4. `samtools sort/fixmate/addreplacerg/markdup` on each split BAM.
5. `bedtools bamtobed` on duplicate-filtered BAMs.
6. `qualimap bamqc` per deduplicated BAM.
7. `MultiQC` summary reports for FastQC and Qualimap outputs.

## Repository Files

- `main.nf`: Nextflow pipeline entrypoint.
- `nextflow.config`: default parameters and execution profiles.
- `config.template.yaml`: example params file for `-params-file`.
- `config.demo.yaml`: runnable demo params file for the bundled KO52 subset.
- `manifest.template.tsv`: example sample manifest.
- `envs/*.yaml`: Conda environments used by Nextflow processes.
- `Snakefile`: previous Snakemake implementation kept for reference during migration.

## Input Format

The manifest is a tab-separated file with three columns and no header:

```tsv
<read1.fastq.gz>    <read2.fastq.gz>    ID:<sample_id>
```

Example:

```tsv
./data/KO52_DNASeq/L532R01_R1_500k.fastq.gz	./data/KO52_DNASeq/L532R01_R2_500k.fastq.gz	ID:L532R01
./data/KO52_DNASeq/L532R02_R1_500k.fastq.gz	./data/KO52_DNASeq/L532R02_R2_500k.fastq.gz	ID:L532R02
```

Relative FASTQ paths are resolved relative to the manifest file location. Sample identifiers may include the `ID:` prefix; the pipeline strips that prefix when generating downstream filenames.

## Requirements

- Nextflow 23.x or newer with DSL2 support.
- Conda, Mamba, or Micromamba if you run with the `conda` profile.
- A prebuilt STAR genome index directory.
- Access to the input FASTQ files listed in the manifest.

## Quick Start

1. Copy the template parameters file and edit it for your dataset.

```sh
cp config.template.yaml config.yaml
```

2. Update at least:

- `sample_table`
- `genome_dir`
- `run_name`
- `output_prefix`

3. Run the pipeline with Conda environments:

```sh
nextflow run main.nf -profile conda -params-file config.yaml
```

4. Resume a previous run after fixing an issue or changing process code:

```sh
nextflow run main.nf -profile conda -params-file config.yaml -resume
```

## Demo Run

The repository includes a bundled demo dataset under `data/KO52_DNASeq/` and a ready-to-run parameter file in `config.demo.yaml`.

Run the demo locally with a 5-core cap:

```sh
nextflow run main.nf -profile conda,local5 -params-file config.demo.yaml -resume
```

The `local5` profile limits the local executor to 5 CPUs total. Demo outputs are published under `tmp/demo_results/`.

## Parameters

The pipeline uses the following parameters:

```yaml
output_prefix: "results"
sample_table: "manifest.template.tsv"
genome_dir: "/path/to/STAR/index"
run_name: "example_run"
threads:
  star: 12
  samtools: 12
memory:
  per_thread: "5G"
```

Parameter notes:

- `output_prefix`: destination for published pipeline results.
- `sample_table`: manifest TSV described above.
- `genome_dir`: path to the STAR genome index directory.
- `run_name`: label used in output filenames and directories.
- `threads.star`: CPU count for STAR alignment.
- `threads.samtools`: CPU count for samtools and Qualimap steps.
- `memory.per_thread`: memory passed to `samtools sort` and Qualimap JVM settings.

## Output Layout

Published results are written under `output_prefix`:

```text
results/
├── STAR_out/
│   └── <run_name>Aligned.sortedByCoord.out.bam
├── bed_<run_name>/
│   └── <sample>_rmdup.bam.bed
├── fastqc_<run_name>/
│   ├── *_fastqc.html
│   └── *_fastqc.zip
├── markdup_bam_<run_name>/
│   ├── <sample>_rmdup.bam
│   └── <sample>_rmdup.bam.bai
├── qualimap_<run_name>/
│   └── <sample>_rmdup/
│       └── qualimapReport.html
├── split_bam_<run_name>/
│   └── <run_name>Aligned.sortedByCoord.out_<sample>.bam
├── multiqc_fastqc_<run_name>.html
└── multiqc_qualimap_<run_name>.html
```

Temporary execution state is stored in Nextflow's `work/` directory. That directory is required for `-resume`.

## Execution Notes

- The STAR step still aligns from a manifest file, matching the previous pipeline behavior.
- The pipeline rewrites manifest entries to absolute FASTQ paths before running STAR. This avoids failures caused by relative paths inside Nextflow work directories.
- Deduplication output names are normalized to `<sample>_rmdup.bam`, matching the Snakemake targets.
- `MultiQC` is generated separately for FastQC and Qualimap outputs.

## Migration Notes

This migration intentionally keeps the biological processing logic close to the original Snakemake workflow:

- same manifest structure
- same tools and Conda environments
- same split-by-read-group strategy
- same deduplication and BAM-to-BED logic
- same report types and top-level result names

The old `Snakefile` remains in the repository as a reference implementation but is no longer the primary entrypoint.

## Apptainer

An Apptainer definition file is still available in `bk/toolchain.def` if you want to build a containerized environment manually.

Build:

```sh
apptainer build --sandbox toolchain/ bk/toolchain.def
```

Interactive shell:

```sh
apptainer shell \
  --writable \
  --bind $(pwd):/workspace \
  --pwd /workspace \
  toolchain/
```

