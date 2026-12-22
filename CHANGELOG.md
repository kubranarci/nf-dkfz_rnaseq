# nf-rnaseqprofiling: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [date]

Initial release of nf-rnaseqprofiling, created with the [nf-core](https://nf-co.re/) template.

Renamed from `nf-dkfz_rnaseq` (workflows `NF_RNASEQPROFILING` / `RNASEQPROFILING`, `subworkflows/local/utils_nfcore_rnaseqprofiling_pipeline`, versions file `rnaseqprofiling_software_mqc_versions.yml`).

### `Added`

- Reference preparation in one place (`PREPARE_GENOME`): FASTA index, exclude GTF, DEXSeq annotation, collapsed RNA-SeQC gene model, transcript FASTA and all indices (STAR, Salmon, Kallisto, RSEM, Arriba) are built from `--fasta`/`--gtf` when not given; `--references build|given`, `<outdir>/genome/references.yaml` for `-params-file`
- `--sjdbOverhang` derived from the read length when the STAR index is built
- Arriba as nf-arriba (own STAR alignment, viral genomes) for every run; RNAseqWorkflow's Arriba on the main + chimeric BAM is not ported (its results were not used, and the ODCF chimeric settings miss fusions)
- Samplesheet column `sophia_svs`: SOPHIA SVs passed to Arriba `-d`
- Arriba 2.5.1 (Bioconda container) instead of 2.5.0: 2.5.0's virus quantification drops all viral reads with mawk
- Samplesheet column `bam`: with `--bam_input aligned` (default) a STAR BAM is used as the alignment (sorted and duplicate marked again; optional `transcriptome_bam` column for RSEM), other BAMs are re-aligned (`BAM_TO_FASTQ`); `--bam_input realign` re-aligns every BAM
- md5 files of the main BAM are published, as in the Roddy workflow; no chimeric BAM (the main alignment no longer detects chimeric reads, Arriba runs on its own alignment)
- `--kallisto_fragment_length`/`--kallisto_fragment_length_sd` to quantify single-end samples with Kallisto
- `--adapters` presets with the adapter sets of the original workflow (`truseq` default); `--clip3pAdapterSeq_R1/_R2` for custom sequences
- `--rnaseqc_gtf`
- DKFZ cluster profiles as in the other DKFZ nf workflows (`conf/dkfz_internal/`): `dkfz_cluster_hg38` (ODCF GRCh38_decoy_ebv_phiX, GENCODE v39, as RNAseqWorkflow's analysisRNAseqGRCh38.xml) and `dkfz_cluster_hg37` (hs37d5, GENCODE 19, as analysisRNAseq.xml), LSF executor; `dkfz_arriba_hg38/hg37` add Arriba standalone with viral genomes. They replace `test_cluster` and `test_cluster_arriba`
- Cluster Arriba tests: nf-arriba test reads plus GM12878 reads per sample (Arriba needs ordinary reads), known fusion and EBV checks; only one STAR run at a time on the worker node (`executor.$local.memory`); STAR argument blocks removed from the cluster profiles (they were overridden by `conf/modules.config` and never took effect)
- BAM input tests with real tools: `tests/bam_input.nf.test` (CI, STAR BAM of `-profile test` in `tests/data/bam`) and `tests/cluster/bam_input.nf.test` (GM12878 STAR BAM on `/omics`)
- nf-schema 2.5.1 → 2.7.3, minimum Nextflow 25.04.0 → 25.10.0: Nextflow 26.04 passes command-line values as strings, so boolean flags such as `--run_rsem` failed validation (`Value is [string] but should be [boolean]`); nf-schema ≥ 2.7.2 casts command-line values to their schema type
- Cluster tests split: `test_cluster` on an ENCODE GM12878 subsample (`tests/cluster/prepare_gm12878.sh`) for the expression part, `test_cluster_arriba` on the nf-arriba test reads for Arriba
- RSEM off by default (`--run_rsem`); it needs `--adapters none`, because STAR's adapter clipping soft clips bases in the transcriptome BAM, which RSEM rejects (warning and RSEM skipped otherwise). `--quantMode TranscriptomeSAM` only when RSEM runs
- iGenomes is not used when both `--fasta` and `--fai` are given: that local genome is never combined with iGenomes files
- Tests: unit tests for the local modules (GTF_EXCLUDE, GTF_COLLAPSE, DEXSEQ_ANNOTATION, QC_JSON, KALLISTO_RESCALE, FKPM_CALCULATOR(_DEXSEQ), ARRIBA_SOPHIA_SVS, FINGERPRINTING) and the helper functions with fixtures in `tests/data/unit`; `tests/stub.nf.test` with six pipeline scenarios; assertion-based `tests/default.nf.test`; DKFZ cluster tests in `tests/cluster/` (`nf-test.cluster.config`, excluded from CI); profiles `test_cluster` and `test_cluster_arriba`
- `docs/differences_to_original.md`: all differences to DKFZ-ODCF/RNAseqWorkflow and DKFZ-ODCF/nf-arriba; PR template checkbox to keep it current

### `Fixed`

- featureCounts: all three strand runs used `-s 0`; s0/s1/s2 could be passed to the FPKM script in the wrong order; paired-end reads were counted as reads, not fragments (`--countReadPairs`)
- DEXSeq counting ran against the plain GTF when no DEXSeq annotation was given
- QC JSON contained no RNA-SeQC metrics with RNA-SeQC 2; invalid JSON when the last value was NaN
- Kallisto: index built from the genome instead of transcripts; all modes wrote to the same directory; TPM rescaling did not exclude any gene
- STAR: missing intron/mate gap options of the original, no adapter clipping by default, all lanes shared one read group, `--sjdbOverhang` at mapping time conflicted with pre-built indices
- Arriba: cytobands were passed as `-d` (structural variants); downloaded database files replaced given ones; fusion alignments and virus expression were never published; plots used the viral-only BAM
- FPKM/TPM and Kallisto rescaled TPM values changed in the last digits between runs (Perl hash order in sums)
- `--skip_tools` matched substrings (`rnaseqc` switched off all QC); skipping STAR or RNA-SeQC crashed the pipeline
- RustQC strandedness hard-coded to `forward` (now `unstranded`, as the original sets no strandedness)
- Fingerprinting (`bsnp.py`) failed with pysam 0.22 (`PileupRead.qpos` removed): uses `query_position`, skips spliced reads without a base at the SNP, and applies the base-quality filter `--baseQ 20`, which the original never applied (Python 2 str/int comparison)
- RustQC failed on BAMs without any duplicate-flagged reads (e.g. small test data): `--skip-dup-check`, the BAM is always duplicate marked by sambamba before
- Schema keys that never matched a parameter (`genecode_*`, trailing spaces)

### `Dependencies`

- nf-core modules added: `samtools/faidx`, `samtools/collatefastq`, `gffread`, `md5sum`; unused `rseqc/inferexperiment` removed
- `qualimap/rnaseq` replaced by RustQC's Qualimap rnaseq reimplementation (`rustqc/qualimap/`, Qualimap section of MultiQC); `--skip_tools qualimap` no longer exists, use `--skip_tools rustqc`
- RustQC's preseq results are added to the MultiQC report
- Library strandedness detected per sample from RustQC's RSeQC infer_experiment (nf-core/rnaseq rules, `--stranded_threshold`, `--unstranded_threshold`): `strandedness/strandedness.tsv` and MultiQC table; used by Kallisto (new default `--run_kallisto auto`) and RSEM
- STAR no longer writes the unsorted BAM (only Qualimap used it)
- All Arriba modules in `modules/local/arriba/`; `arriba/arriba`, `arriba/download`, `arriba/visualisation` taken over from nf-core/modules (no longer in `modules.json`), `arriba/arriba` with the `-d`/`-t` fix

### `Deprecated`

- Parameters renamed to snake_case: `viralContigs` → `viral_contigs`, `ignoreViruses` → `ignore_viruses`, `blacklist` → `arriba_blacklist`, `knownfusions`/`knownFusions` → `arriba_known_fusions`, `proteinDomains` → `arriba_protein_domains`, `cytobands` → `arriba_cytobands`
