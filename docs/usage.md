# nf-rnaseqprofiling: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema (`nextflow run . --help`) and can no longer be found in markdown files._

## Introduction

nf-rnaseqprofiling is a Nextflow port of the DKFZ/ODCF Roddy [RNAseqWorkflow](https://github.com/DKFZ-ODCF/RNAseqWorkflow) and of [nf-arriba](https://github.com/DKFZ-ODCF/nf-arriba). It reproduces their processing (STAR 2-pass alignment, duplicate marking, RNA-SeQC/flagstat QC JSON, featureCounts with the DKFZ FPKM/TPM tables, DEXSeq exon counts, Kallisto, Arriba fusion calling, fingerprinting) and adds Salmon, RSEM and RustQC (which also gives the Qualimap rnaseq metrics) and automatic reference preparation.

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. Use this parameter to specify its location. It is a comma-separated file with a header row.

```bash
--input '[path to samplesheet file]'
```

### One row per run / lane

Rows with the same `sample`, `status` and `replica` are one sample: their reads are aligned together in one STAR run, with one read group per row. Example for a tumor/control pair, where the tumor was sequenced on two lanes:

```csv title="samplesheet.csv"
sample,lane,fastq_1,fastq_2,status,replica,library,platform_unit
PID001,L001,tumor_L001_R1.fastq.gz,tumor_L001_R2.fastq.gz,tumor,1,lib_tumor,HXXXXDSXX
PID001,L002,tumor_L002_R1.fastq.gz,tumor_L002_R2.fastq.gz,tumor,1,lib_tumor,HXXXXDSXX
PID001,L001,control_L001_R1.fastq.gz,control_L001_R2.fastq.gz,control,1,lib_control,HYYYYDSXX
```

Single-end data: leave `fastq_2` empty. Runs of one sample must all be single-end or all paired-end.

### Columns

| Column          | Required | Description |
| --------------- | -------- | ----------- |
| `sample`        | yes      | Patient / sample identifier (PID). No spaces. |
| `status`        | yes      | Sample type, e.g. `tumor`, `control`, `metastasis`. Output goes to `<outdir>/<sample>/<status>/<replica>/`. |
| `replica`       | yes      | Integer replicate number. |
| `library`       | yes      | Library name, written to the read group `LB`. Rows of the same physical library must share it: duplicate marking works per library. |
| `platform_unit` | yes      | Flowcell (+ lane) identifier, read group `PU`. |
| `lane`          | no       | Lane; read group `ID` is `<platform_unit>.<lane>`. |
| `fastq_1`       | yes¹     | Gzipped FASTQ, read 1 (`.fastq.gz` / `.fq.gz`). |
| `fastq_2`       | no       | Gzipped FASTQ, read 2. Empty for single-end data. |
| `bam`           | yes¹     | BAM file instead of FASTQ files, see [BAM input](#bam-input). Single-/paired-end is detected from the reads. |
| `transcriptome_bam` | no   | Only with a STAR BAM in `bam` and `--bam_input aligned`: STAR's `Aligned.toTranscriptome.out.bam` of the same alignment, for RSEM. |
| `sophia_svs`    | no       | SOPHIA structural variants of the matching WGS sample. Arriba uses them to annotate fusions with genomic support. |

¹ each row needs either `fastq_1` or `bam`, not both.

Read groups are written like the original workflow: `ID:<platform_unit>.<lane> LB:<library> PL:<--seq_platform> SM:sample_<status>_<sample> PU:<platform_unit>` (plus `CN:<--seq_center>` if given).

An [example samplesheet](../assets/samplesheet.csv) is provided with the pipeline.

## BAM input

What happens with the files of the `bam` column is set with `--bam_input`:

| `--bam_input` | BAM aligned with STAR (`@PG` header line with `PN:STAR` or `ID:STAR`) | Any other BAM |
| ------------- | ---------------------------------------------------------------------- | ------------- |
| `aligned` (default) | used as the alignment: STAR is skipped, the BAM is sorted and duplicate marked again (`sambamba markdup`), then counted and QC'ed like a new alignment | converted to FASTQ and re-aligned |
| `realign` | converted to FASTQ and re-aligned | converted to FASTQ and re-aligned |

FASTQ is made from a STAR BAM (`samtools collate \| samtools fastq`) only if FastQC, Salmon, Kallisto or Arriba is switched on, and only these tools get it. A STAR BAM cannot give everything a new STAR run gives:

- RSEM (only with `--run_rsem`, see [RSEM](#rsem)) needs STAR's transcriptome BAM: give it in the `transcriptome_bam` column, otherwise RSEM is skipped for the sample.

A sample can have only one STAR BAM (merge lanes first); FASTQ and BAM rows cannot be mixed in one sample. With `--skip_tools star`, STAR BAMs are not used.

## Reference files

Only `--fasta` and `--gtf` (or `--genome`) are required. With `--genome`, `--fasta`, `--fai`, `--gtf` and `--star` come from iGenomes (`conf/igenomes.config`), unless both `--fasta` and `--fai` are given: then iGenomes is not used for any of them, so that local genome is never combined with iGenomes files. `--igenomes_ignore` switches iGenomes off completely. Everything else the enabled tools need is built in one place (`PREPARE_GENOME`) when it is not given, and published to `<outdir>/genome` and `<outdir>/indexes`. Every run writes `<outdir>/genome/references.yaml` with the paths of all references it used.

Recommended for production: build the references once per genome / annotation / tool version, then always run with them and `--references given`, so nothing is rebuilt:

```bash
# first run: missing references are built next to the results
nextflow run kubranarci/nf-rnaseqprofiling -r dev -profile singularity \
    --input samplesheet.csv --fasta genome.fa --gtf gencode.gtf --genome GRCh38 --outdir refs_GRCh38_gencode39

# later runs
nextflow run kubranarci/nf-rnaseqprofiling -r dev -profile singularity \
    -params-file refs_GRCh38_gencode39/genome/references.yaml --references given \
    --input samplesheet.csv --outdir results
```

| Parameter | Behaviour |
| --------- | --------- |
| `--references build` (default) | missing references are built; the log lists which ones |
| `--references given` | nothing is built; the run stops with the list of missing reference parameters |

What is derived from what:

| Parameter | Derived from | Notes |
| --------- | ------------ | ----- |
| `--fai` | `--fasta` | `samtools faidx` |
| `--star` | `--fasta`, `--gtf` | `--sjdbOverhang` defaults to the longest read length - 1 |
| `--gencode_gtf` | `--gtf` | GENCODE annotation used for counting and QC |
| `--gencode_exclude` | `--gencode_gtf` | chrX, chrY, chrM and rRNA genes, left out of the library size of the FPKM/TPM and Kallisto rescaled TPM values |
| `--gencode_dexseq` | `--gencode_gtf` | flattened exonic parts (`dexseq_prepare_annotation2.py`) |
| `--rnaseqc_gtf` | `--gencode_gtf` | collapsed gene model for RNA-SeQC 2 (GTEx `collapse_annotation.py`) |
| `--transcriptome` | `--fasta`, `--gencode_gtf` | `gffread`, for Salmon and Kallisto |
| `--kallisto_index`, `--salmon_index`, `--rsem_index` | see above | |
| Arriba database files | Arriba release | needs `--genome` GRCh38/GRCh37/GRCm38/GRCm39 and internet access on the compute node; or give `--arriba_blacklist`, `--arriba_known_fusions`, `--arriba_protein_domains`, `--arriba_cytobands` |

> [!NOTE]
> A STAR index only works with the STAR version that built it. Pre-built indices from iGenomes or older DKFZ reference folders may need to be rebuilt (`--generate_star_index`).

## Adapter clipping

STAR clips 3' adapters as in the original workflow. Choose the library kit with `--adapters` (`truseq` default, `truseq_dname`, `truseq_srna`, `truseq_ribo`, `nextera`, `nextera_mp`, `none`), or give custom sequences with `--clip3pAdapterSeq_R1` / `--clip3pAdapterSeq_R2`, which take precedence. The sequences of each preset are listed in [differences to the original pipelines](differences_to_original.md#32-adapter-clipping--same).

## Strandedness

The strandedness of each sample is detected from its STAR alignment (RSeQC `infer_experiment`, run by RustQC) and written to `strandedness/strandedness.tsv` and the MultiQC report: `forward`, `reverse` (e.g. TruSeq stranded), `unstranded` or `undetermined`, with the featureCounts FPKM/TPM columns that fit the library. A library is stranded when at least `--stranded_threshold` (default 0.8) of the reads with a known orientation agree, and unstranded when the two orientations differ by at most `--unstranded_threshold` (default 0.1); in between it is undetermined (warning). These are the rules of nf-core/rnaseq.

The detected strandedness is used by Kallisto (`--run_kallisto auto`, the default) and RSEM. featureCounts still writes all three strand settings (`*_unstranded`, `*_stranded`, `*_reverse_stranded` columns), as in the original; Salmon detects the library type itself (`-l A`); RustQC runs unstranded. Without detection (STAR, `qc` or `rustqc` skipped) or when undetermined, Kallisto `auto` and RSEM run unstranded.

## RSEM

RSEM is off by default; switch it on with `--run_rsem`. It quantifies STAR's transcriptome BAM (`--quantMode TranscriptomeSAM`, only added when RSEM runs) and needs `--adapters none`:

STAR's 3' adapter clipping (`--adapters truseq` by default, as in the original workflow) leaves the clipped bases soft clipped in the transcriptome BAM, e.g. CIGAR `149M1S` when the last base of a read matches the first adapter base. RSEM rejects soft-clipped alignments ("RSEM currently does not support gapped alignments"). With `--run_rsem` and adapter clipping on, RSEM is therefore not run and a warning explains why; the rest of the pipeline runs as usual.

RSEM uses the detected strandedness (`--strandedness forward` / `reverse`, see [Strandedness](#strandedness)), unstranded when undetermined or not detected.

## Fusion detection with Arriba

Arriba runs as in [nf-arriba](https://github.com/DKFZ-ODCF/nf-arriba): a separate STAR alignment with the parameters recommended by Arriba (multimappers, chimeric alignments within the BAM), optionally against the genome plus RefSeq viral genomes. Outputs fusions, discarded fusions, fusion plots, fusion-supporting alignments and, with viral contigs, `virus_expression.tsv` and viral alignments. `--viral_contigs false` aligns without viral genomes and reuses the main STAR index.

RNAseqWorkflow ran Arriba on the main alignment and its chimeric BAM instead. This pipeline does not: the main alignment uses the ODCF chimeric settings (`--chimSegmentMin 15 --chimJunctionOverhangMin 15`), with which short or weakly supported fusions are missed (the known fusion of the nf-arriba test reads, BCR-ABL1, was discarded that way). The main alignment therefore no longer detects chimeric reads, and no chimeric BAM is written.

## Selecting tools

`--skip_tools` takes a comma-separated list of: `fastqc`, `star`, `qc` (all alignment QC), `fingerprinting`, `rnaseqc`, `rustqc`, `qcjson`, `featurecounts`, `dexseq`, `arriba`, `rsem`, `salmon`, `kallisto`. Without `star`, only FastQC, Salmon, Kallisto and Arriba run.

Kallisto runs once per entry of `--run_kallisto`: `auto` (default: the detected strandedness, see [Strandedness](#strandedness); it waits for STAR and RustQC), `unstranded`, `forward`, `reverse`; results in `kallisto_un`, `kallisto_fr`, `kallisto_rf`. Single-end samples need `--kallisto_fragment_length` and `--kallisto_fragment_length_sd`.

## Coming from the Roddy RNAseqWorkflow

All differences in behaviour and results are listed in [differences to the original pipelines](differences_to_original.md).


| Roddy configuration value | nf-rnaseqprofiling |
| ------------------------- | -------------- |
| `GENOME_FA` | `--fasta` |
| `GENOME_STAR_INDEX` | `--star` |
| `GENOME_KALLISTO_INDEX` | `--kallisto_index` |
| `GENE_MODELS` | `--gencode_gtf` (and `--gtf`) |
| `GENE_MODELS_NOGENE` | not needed (RNA-SeQC 2 uses `--rnaseqc_gtf`) |
| `GENE_MODELS_EXCLUDE` | `--gencode_exclude` |
| `GENE_MODELS_DEXSEQ` | `--gencode_dexseq` |
| `ARRIBA_KNOWN_FUSIONS` / `ARRIBA_TAGS` | `--arriba_known_fusions` |
| `ARRIBA_BLACKLIST` | `--arriba_blacklist` |
| `ARRIBA_PROTEIN_DOMAINS` | `--arriba_protein_domains` |
| `ARRIBA_CYTOBANDS` | `--arriba_cytobands` |
| `fingerprintingSitesFile` | `--fingerprinting_sites` |
| `ADAPTER_SEQ`, `STAR_PARAMS_CLIP` | `--adapters` (`truseq`, `truseq_dname`, `truseq_srna`, `truseq_ribo`, `nextera`, `nextera_mp`, `none`; default `truseq`), `--clip3pAdapterSeq_R1/_R2` for custom sequences |
| `RUN_*` switches | `--skip_tools`, `--run_kallisto` |
| `useSingleEndProcessing` | detected per sample from the samplesheet |

## Tests

| Suite | Data | Where | Command |
| ----- | ---- | ----- | ------- |
| Unit tests of local modules and functions (`modules/local/**/tests`, `subworkflows/local/**/tests`) | small fixtures in `tests/data/unit` | GitHub CI, laptop | `nf-test test modules/local subworkflows/local --profile +docker` |
| Pipeline stub tests (`tests/stub.nf.test`): every scenario (both Arriba modes, SOPHIA SVs, BAM input, STAR skipped, single-end Kallisto, `--references given`) | nf-core test FASTQs, no tools run | GitHub CI, laptop | `nf-test test tests/stub.nf.test --profile +docker` |
| BAM input with real tools (`tests/bam_input.nf.test`): a STAR BAM of this pipeline (`tests/data/bam`) used as the alignment | `tests/data/bam/test_paired_tumor_rep1_STAR.bam` | GitHub CI | `nf-test test tests/bam_input.nf.test --profile +singularity` |
| Pipeline test (`tests/default.nf.test`), real tools | nf-core chr22 test data (`-profile test`) | GitHub CI, laptop | `nf-test test tests/default.nf.test --profile +docker` |
| Cluster tests (`tests/cluster/`), real tools on ODCF GRCh38 references (profile `dkfz_cluster_hg38`) | expression part: ENCODE GM12878 subsample (`tests/cluster/prepare_gm12878.sh`); Arriba part: nf-arriba test reads in `tests/data/arriba`; references under `/omics` | DKFZ cluster only, never in CI | `nf-test test --config nf-test.cluster.config --profile +singularity` |

### DKFZ cluster profiles

As in the other DKFZ nf workflows, `conf/dkfz_internal/` holds complete configurations for the DKFZ cluster: jobs go to LSF, Singularity binds `/omics`, and the ODCF references of RNAseqWorkflow are set. Each profile also points to a test samplesheet; give your own `--input` for real data.

| Profile | References | Tools |
| ------- | ---------- | ----- |
| `dkfz_cluster_hg38` | as RNAseqWorkflow's `analysisRNAseqGRCh38.xml`: `GRCh38_decoy_ebv_phiX` (`by-species`), GENCODE v39, STAR 2.7.10a index, fingerprinting sites. Arriba: nf-arriba 0.4.0 references (GRCh38 + viral genomes, GENCODE 38, Arriba v2.4.0 files) | RNAseqWorkflow defaults: no Kallisto (the ODCF Kallisto 0.46 index does not work with Kallisto 0.51), no Salmon; Arriba with viral genomes |
| `dkfz_cluster_hg37` | as `analysisRNAseq.xml`: `hs37d5_PhiX`, GENCODE 19, fingerprinting sites. The ODCF STAR index is from STAR 2.5.2b, which STAR 2.7.10a cannot read: the index is built once (reuse it with `-params-file <outdir>/genome/references.yaml`). Arriba: ODCF Arriba v2.2.1 files; no prepared hs37d5 viral references are known, so the RefSeq viral genomes are downloaded and the Arriba STAR index is built once | as `dkfz_cluster_hg38` |
| `dkfz_arriba_hg38` | add to `dkfz_cluster_hg38`: Arriba test input (nf-arriba test reads) | Arriba only (counting and QC skipped) |
| `dkfz_arriba_hg37` | add to `dkfz_cluster_hg37`: Arriba test input | Arriba only |

```bash
nextflow run . -profile dkfz_cluster_hg38,singularity --outdir results_hg38
nextflow run . -profile dkfz_cluster_hg38,dkfz_arriba_hg38,singularity --outdir results_hg38_arriba
nextflow run . -profile dkfz_cluster_hg37,singularity --outdir results_hg37
```

Test data, prepared once with `bash tests/cluster/prepare_gm12878.sh [OUTDIR] [N] [BYTES]`:

- ENCODE GM12878 (lymphoblastoid cell line, run SRR3192657, paired-end, strand-specific): the script downloads the start of both FASTQ files (BYTES, default 500 MB each, continuing after broken connections) and takes the first 3 x N read pairs (default N = 1,000,000) into two paired-end lanes of sample `GM12878` and a single-end sample `GM12878_SE` (`samplesheet.csv`, used by `dkfz_cluster_hg38/hg37`). The default OUTDIR is the path the profiles read (`/omics/groups/OE0608/internal/kubran/data/GM12878_SRR3192657`); with another OUTDIR, pass `--input <OUTDIR>/samplesheet.csv`.
- Arriba: the nf-arriba test reads alone (one known fusion, the virus NC_001357), in the four cases of nf-arriba's test: paired-end and single-end, each from one file and from two lanes (`samplesheet_arriba.csv`, used by `dkfz_arriba_hg38/hg37`).
- BAM input, `tests/cluster/bam_input.nf.test`: the GM12878 STAR BAM of a `dkfz_cluster_hg38` run (`tests/cluster/samplesheet_bam_input.csv`), copied once next to the GM12878 FASTQs:
  `cp results_cluster/GM12878/control/1/star_alignment/GM12878_control_rep1_STAR.Aligned.sortedByCoord.out_markdup.bam /omics/groups/OE0608/internal/kubran/data/GM12878_SRR3192657/GM12878_control_rep1_STAR.bam`

The cluster nf-tests (all: `nf-test test --config nf-test.cluster.config --profile +singularity`; one file, e.g. Arriba only: `nf-test test tests/cluster/arriba.nf.test --config nf-test.cluster.config --profile +singularity`; files: `default.nf.test` GM12878, `arriba.nf.test`, `bam_input.nf.test`) use the references and test data of `dkfz_cluster_hg38`, but do not submit to LSF: `tests/cluster/nextflow.config` runs them on the node where nf-test is started (local executor, at most 64 GB at a time, one STAR alignment at a time).

GRCh37: `tests/cluster/hg37/default.nf.test` runs the GM12878 data with `dkfz_cluster_hg37` and has its own config: `nf-test test tests/cluster/hg37/default.nf.test --config nf-test.cluster_hg37.config --profile +singularity`. The first run builds the STAR index of hs37d5 and the Arriba STAR index with the RefSeq viral genomes (downloaded from NCBI), which takes a few hours.

`nf-test.config` ignores `tests/cluster/`, so GitHub CI never picks up the cluster tests. Snapshots of the unit tests contain only data outputs (no tool versions), so they do not change when a container is updated.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run kubranarci/nf-rnaseqprofiling -r dev --input ./samplesheet.csv --outdir ./results --fasta genome.fa --gtf gencode.gtf -profile singularity
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run kubranarci/nf-rnaseqprofiling -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
genome: 'GRCh37'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull kubranarci/nf-rnaseqprofiling
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-rnaseqprofiling releases page](https://github.com/kubranarci/nf-rnaseqprofiling/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow ` 24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/usage/configuration#max-resources) and [tuning workflow resources](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/usage/configuration#updating-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/usage/configuration#customising-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
