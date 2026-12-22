# nf-rnaseqprofiling

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/kubranarci/nf-rnaseqprofiling)
[![GitHub Actions CI Status](https://github.com/kubranarci/nf-rnaseqprofiling/actions/workflows/nf-test.yml/badge.svg)](https://github.com/kubranarci/nf-rnaseqprofiling/actions/workflows/nf-test.yml)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)
[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)


## Introduction


**nf-rnaseqprofiling** is a bioinformatics pipeline that processes bulk RNA sequencing data (both single-end and paired-end) to perform comprehensive alignment, quality control, multi-algorithmic expression quantification, and fusion transcript detection. 

It is designed for high-throughput, robust analysis. The pipeline leverages standard genomic and transcriptomic references to dynamically map reads using STAR, while providing highly parallelized multi-tool quantification using featureCounts, Kallisto, RSEM, and Salmon. It incorporates FPKM/DEXSeq calculation arrays, and structural fusion plotting. Data is accurately routed through a Nextflow architecture to output sorted alignments, extensive aggregated QC metrics, raw count matrices, rescaled transcript abundances, and annotated fusion calls.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/metromap.svg">
  <img alt="nf-rnaseqprofiling metro map" src="docs/images/metromap.svg">
</picture>

### Pipeline Steps

1. **Reference preparation** (only what is not given): FASTA index, STAR index (`--sjdbOverhang` from the read length), chrX/Y/M + rRNA exclude list, DEXSeq exonic parts, collapsed gene model for RNA-SeQC 2, transcript FASTA, Salmon/Kallisto/RSEM indices, Arriba database files.
2. **Input**: FASTQ (single- or paired-end, multiple lanes per sample) or BAM files to re-align.
3. **Alignment**: STAR 2-pass with the parameters of the Roddy workflow, one read group per lane, TruSeq adapter clipping; duplicate marking (`sambamba`), flagstat, md5 for the main BAM (no chimeric BAM: Arriba runs on its own alignment).
4. **Quality control**: RNA-SeQC 2, QC JSON (Roddy-compatible keys), fingerprinting, RustQC (reimplementations of dupRadar, RSeQC, preseq, samtools stats and Qualimap rnaseq), FastQC, MultiQC.
5. **Gene and exon counts**: featureCounts with all three strand settings and the DKFZ FPKM/TPM tables (gene level and DEXSeq exonic parts); the library strandedness is detected per sample (RSeQC infer_experiment by RustQC) and reported with the columns that fit.
6. **Transcript quantification**: Kallisto (detected strandedness by default, or unstranded/forward/reverse; rescaled TPM), Salmon, RSEM (optional, `--run_rsem` with `--adapters none`).
7. **Fusion detection**: Arriba as nf-arriba (own alignment, viral genomes, virus expression); optional SOPHIA SV annotation; fusion plots and supporting alignments.

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/usage/installation) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/usage/introduction#how-to-run-a-pipeline) with `-profile test` before running the workflow on actual data.

Prepare a samplesheet (one row per lane/run; rows with the same `sample`, `status` and `replica` are aligned together):

```csv
sample,lane,fastq_1,fastq_2,status,replica,library,platform_unit
PID001,L001,tumor_L001_R1.fastq.gz,tumor_L001_R2.fastq.gz,tumor,1,lib_tumor,HXXXXDSXX
PID001,L002,tumor_L002_R1.fastq.gz,tumor_L002_R2.fastq.gz,tumor,1,lib_tumor,HXXXXDSXX
PID001,L001,control_L001_R1.fastq.gz,control_L001_R2.fastq.gz,control,1,lib_control,HYYYYDSXX
```

Optional columns: `bam` (BAM instead of FASTQ: a STAR BAM is used as the alignment, others are re-aligned; `--bam_input`), `transcriptome_bam` (STAR transcriptome BAM for RSEM), `sophia_svs` (SOPHIA SVs for Arriba). See [usage](docs/usage.md) for all columns and options, and [differences to the original pipelines](docs/differences_to_original.md) for everything that behaves differently from the Roddy RNAseqWorkflow and nf-arriba.

Run the pipeline on the cluster:

```bash
nextflow run kubranarci/nf-rnaseqprofiling -r dev \
   -profile singularity \
   --input samplesheet.csv \
   --fasta <reference.fa> \
   --gtf <gencode.gtf> \
   --genome GRCh38 \
   --outdir <OUTDIR>
```

`--genome` is only needed to download missing Arriba database files. Tools can be switched off with `--skip_tools` (e.g. `--skip_tools salmon,rustqc`).

### Running parts of the pipeline

On the DKFZ cluster the profiles `dkfz_cluster_hg38` / `dkfz_cluster_hg37` set the ODCF references (see [usage](docs/usage.md#dkfz-cluster-profiles)). They set `--skip_tools kallisto,salmon` as in the original workflow; a `--skip_tools` on the command line replaces that list. Examples (cluster):

```bash
# everything as RNAseqWorkflow + Arriba (STAR, QC, featureCounts, DEXSeq, fingerprinting, Arriba with viruses)
nextflow run . -profile dkfz_cluster_hg38,singularity --input samplesheet.csv --outdir results

# expression and QC only, no Arriba
nextflow run . -profile dkfz_cluster_hg38,singularity --input samplesheet.csv --outdir results \
   --skip_tools arriba,kallisto,salmon

# Arriba only: fusions and virus expression (without 'star' only FastQC, Salmon, Kallisto and Arriba can run)
nextflow run . -profile dkfz_cluster_hg38,singularity --input samplesheet.csv --outdir results \
   --skip_tools star,fastqc,kallisto,salmon

# Kallisto only, all three strand settings (index built from --fasta and --gtf when --kallisto_index is not given;
# single-end samples also need --kallisto_fragment_length and --kallisto_fragment_length_sd)
nextflow run . -profile dkfz_cluster_hg38,singularity --input samplesheet.csv --outdir results \
   --skip_tools star,fastqc,salmon,arriba --run_kallisto unstranded,reverse,forward

# Salmon only (the index is built from --fasta and --gtf when --salmon_index is not given)
nextflow run . -profile dkfz_cluster_hg38,singularity --input samplesheet.csv --outdir results \
   --skip_tools star,fastqc,kallisto,arriba

# add RSEM (needs STAR's transcriptome BAM without adapter clipping)
nextflow run . -profile dkfz_cluster_hg38,singularity --input samplesheet.csv --outdir results \
   --run_rsem --adapters none

# QC, featureCounts and DEXSeq from existing STAR BAMs (samplesheet column 'bam'; no re-alignment)
nextflow run . -profile dkfz_cluster_hg38,singularity --input samplesheet_bam.csv --outdir results \
   --bam_input aligned --skip_tools fastqc,arriba,kallisto,salmon
```

On a Mac, use `-profile docker` and give the references (`--fasta`, `--gtf`, ...) instead of a cluster profile. `--skip_tools` also takes `qc` (all alignment QC) or single QC tools (`rnaseqc`, `rustqc`, `fingerprinting`, `qcjson`), `featurecounts` and `dexseq`; see [usage](docs/usage.md) for all options.

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/usage/getting_started/configuration#custom-configuration-files).

## Credits


nf-rnaseqprofiling was ported to Nextflow by kubranarci.

This pipeline is a modern Nextflow adaptation of the original HIPO2 RNAseq workflow developed at the German Cancer Research Center (DKFZ). We thank the original authors for their extensive assistance and foundational architecture:

- Naveed Ishaque

- Michael Heinold

- Jeongbin Park

The Arriba branch follows [DKFZ-ODCF/nf-arriba](https://github.com/DKFZ-ODCF/nf-arriba) by Sebastian Uhrig (MIT license); `bin/convert_sophia_svs.awk` is taken from it. `bin/collapse_annotation.py` is the GTEx gene model collapse script by Francois Aguet ([broadinstitute/gtex-pipeline](https://github.com/broadinstitute/gtex-pipeline)), with the bx-python dependency replaced.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](.github/CONTRIBUTING.md).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use nf-rnaseqprofiling for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

<!-- TODO nf-core: Add bibliography of tools and data used in your pipeline -->

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
