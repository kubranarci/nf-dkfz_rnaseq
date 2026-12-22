# nf-rnaseqprofiling: Differences to the original pipelines

This document lists every place where nf-rnaseqprofiling behaves differently from the pipelines it was ported from. It is meant for anyone comparing results with old runs, writing a methods section, or deciding whether a re-run is needed.

**Keep it up to date:** every change that makes the pipeline behave differently from the originals must add or update an entry here, in the same pull request (see the checkbox in the PR template).

## Reference versions of the originals

| Pipeline | Repository | Version compared |
| -------- | ---------- | ---------------- |
| RNAseqWorkflow (Roddy) | [DKFZ-ODCF/RNAseqWorkflow](https://github.com/DKFZ-ODCF/RNAseqWorkflow) | `master`, commit `f41259c` (2024-06-12); `resources/analysisTools/rnaseqworkflow/rnaseq_processing.sh`, `resources/configurationFiles/analysisRNAseq.xml`, `analysisRNAseqGRCh38.xml` |
| nf-arriba | [DKFZ-ODCF/nf-arriba](https://github.com/DKFZ-ODCF/nf-arriba) | `master`, commit `b6c6684` (2023-02-24), release 0.4.0; `bin/main.sh`, `nextflow.config` |

Below, "RNAseqWorkflow" and "nf-arriba" refer to these versions, and "this pipeline" to nf-rnaseqprofiling.

## How to read the entries

Each difference is tagged:

| Tag | Meaning |
| --- | ------- |
| **Same** | Same tool, same options; listed only where it is not obvious. |
| **Changed (results)** | Intentional deviation that can change numbers in the output. Compare with care. |
| **Changed (technical)** | Different implementation, file names or layout; the results are expected to be the same. |
| **Fixed in original** | Behaviour of the original that is a bug; this pipeline does it correctly. Results differ from the original where the bug had an effect. |
| **Added** | Not part of either original. Can be switched off. |
| **Not ported** | Original feature that this pipeline does not reproduce. |

## Overview

| Step | RNAseqWorkflow | nf-arriba | This pipeline | Tags |
| ---- | -------------- | --------- | ------------- | ---- |
| Input | FASTQ from the Roddy directory structure | FASTQ or one BAM (re-aligned) | Samplesheet with FASTQ or BAM per row | Changed (technical), Added |
| References | Prepared manually (`prepare_gencode_annotation.sh`) | `download_references.sh` presets | Derived automatically when missing | Changed (technical) |
| STAR alignment | 2-pass, `analysisRNAseq.xml` parameters | Arriba parameters, viral genomes | Same parameters as the originals, without chimeric detection; `TranscriptomeSAM` only for RSEM | Same / Not ported / Added |
| Read groups | One per lane | none | One per samplesheet row | Changed (technical) |
| Duplicates, flagstat, md5 | sambamba 0.6.5 | – | sambamba 1.0.1 | Same |
| RNA-SeQC | 1.1.8, `GENE_MODELS_NOGENE` | – | 2.4.2, collapsed gene model | Changed (results) |
| QC JSON | `qcJson` | – | `qcJson.pl`, reads RNA-SeQC 1 and 2 | Changed (technical) |
| Qualimap | off by default | – | replaced by RustQC, which reimplements Qualimap rnaseq; on by default | Changed (results) |
| Fingerprinting | `bsnp.py` (Python 2) | – | `bsnp.py` (Python 3), base-quality filter active | Fixed in original |
| featureCounts + FPKM/TPM | subread 1.6.5, `-s 0/1/2` | – | subread 2.0.6, `-s 0/1/2`, `--countReadPairs` | Same (see entry) |
| DEXSeq exon counts | subread 1.6.5 | – | subread 2.0.6 | Same |
| Kallisto | 0.46.0, off by default | – | 0.51.1, on by default with the detected strandedness | Changed (results) |
| Kallisto TPM rescaling | `kallistoRescaleTPM` | – | transcripts mapped to genes | Fixed in original |
| Arriba | 2.2.1 on the main + chimeric BAM | 2.4.0 on its own alignment | 2.5.1 on its own alignment, as nf-arriba | Changed (results) |
| Strandedness | not determined (open TODO) | – | detected from the alignment (RSeQC infer_experiment by RustQC); used by Kallisto `auto` and RSEM | Added, Changed (results) |
| Salmon, RSEM, RustQC, FastQC, MultiQC | – | – | yes | Added |

## 1. Input

### 1.1 Samplesheet instead of the Roddy directory structure — Changed (technical)

RNAseqWorkflow collected lane files from `${inputBaseDirectory}/${pid}/${sample}/${library}/${SEQUENCER_PROTOCOL}/${run}/sequence`. This pipeline takes a CSV samplesheet with one row per lane/run. Rows with the same `sample`, `status` and `replica` are aligned together, which matches the RNAseqWorkflow merging of all lanes of a sample into one STAR run.

Mapping of the Roddy terms: `pid` → `sample`, Roddy `sample` (tumor/control/…) → `status`. A `replica` column was added because the Roddy structure had no replicate level.

### 1.2 Single-end data — Changed (technical)

RNAseqWorkflow switched the whole run with `useSingleEndProcessing=true`. This pipeline detects single- or paired-end per sample (empty `fastq_2`). Runs of one sample must have the same layout.

### 1.3 BAM input — Changed (technical) / Added

nf-arriba accepted one BAM file and re-aligned it, reading it with `bin/bam_file_reader.sh` (`samtools collate`, singletons and invalid flags dropped, secondary/supplementary alignments removed, SAM tags removed). This pipeline accepts a `bam` column for every sample. With `--bam_input aligned` (default) a BAM aligned with STAR is used as the alignment: the STAR run is skipped and the BAM is sorted and duplicate marked again; RSEM needs the `transcriptome_bam` column Any other BAM, and every BAM with `--bam_input realign`, is converted with `samtools collate | samtools fastq` (secondary and supplementary alignments dropped, singletons written to a separate file that is not used) and re-aligned, as nf-arriba did. From a STAR BAM, FASTQ is only made for FastQC, Salmon, Kallisto and Arriba. Several BAMs per sample are allowed for re-alignment (one per row), one for a STAR BAM. RNAseqWorkflow had no BAM input.

## 2. Reference files

### 2.1 Automatic preparation — Changed (technical)

RNAseqWorkflow expected pre-built files (`GENE_MODELS_EXCLUDE`, `GENE_MODELS_DEXSEQ`, `GENE_MODELS_NOGENE`, STAR and Kallisto indices), produced manually with `prepare_reference_data/prepare_gencode_annotation.sh` and the ODCF refmake workflow. This pipeline builds whatever is not given:

| File | Original | This pipeline |
| ---- | -------- | ------------- |
| Exclude GTF (`--gencode_exclude`) | `grep -P "^chr[X\|Y\|MT]\|\brRNA" \| awk '$3=="gene"'` | Same regular expression (`GTF_EXCLUDE`), gene records only. Needs `chr` contig names, as the original. |
| DEXSeq annotation (`--gencode_dexseq`) | `dexseq_prepare_annotation2.py` (no transcript list), Python 2 environment | Same script under Python 3 / HTSeq 2.1.2, with `PYTHONHASHSEED=0` (see 2.2) |
| `GENE_MODELS_NOGENE` | `awk '$3 != "gene"'` | Not needed: RNA-SeQC 2 uses `--rnaseqc_gtf` (see 4.1) |
| STAR index | Pre-built, `--sjdbOverhang 200` (hg19) / `100` (GRCh38) | Built when `--star` is missing; `--sjdbOverhang` = longest read − 1 unless given (see 3.6) |
| Kallisto index | Pre-built `*.noGenes.index` | Built from transcript sequences (`gffread`) when `--kallisto_index` is missing |
| FASTA index | Pre-built | `samtools faidx` when `--fai` is missing |

Given files are always used as they are, so passing the old ODCF reference files reproduces the old references. Building is controlled with `--references build|given`; every run writes `<outdir>/genome/references.yaml` (see docs/usage.md, "Reference files"). With `--references given` the pipeline behaves like the original and expects every reference to exist.

Origin of the scripts in `bin/` used for this:

| Script | Origin | Changes |
| ------ | ------ | ------- |
| `dexseq_prepare_annotation2.py` | RNAseqWorkflow `prepare_reference_data/dexseq_prepare_annotation2.py` | `python3` shebang only |
| `collapse_annotation.py` | GTEx pipeline (`broadinstitute/gtex-pipeline`, `gene_model/collapse_annotation.py`), previously kept in this repository as `tests/collapse_annotation.py` | bx-python `IntervalTree` replaced by a pure Python class; `pandas` imported only for `--transcript_blacklist` (see 4.1) |
| `convert_sophia_svs.awk` | nf-arriba `bin/convert_sophia_svs.awk` | none |

### 2.2 DEXSeq annotation is reproducible — Fixed in original

The aggregate gene IDs (`ENSG…+ENSG…`) are joined from a Python set, so their order depended on the Python hash seed and could differ between two runs of `dexseq_prepare_annotation2.py`. This pipeline sets `PYTHONHASHSEED=0`, and the file is identical between runs. The exonic parts and their coordinates are the same; only the order of IDs inside an aggregate `gene_id` can differ from a file made with the original script.

### 2.3 Arriba database files — Changed (technical)

nf-arriba used `data/download_references.sh` with fixed presets (`hs37d5+GENCODE19`, `GRCh38+GENCODE38`, `GRCm38+GENCODEM25`, `GRCm39+GENCODEM27`), including a pre-built STAR index with viral genomes. This pipeline downloads only the missing database files (blacklist, known fusions, protein domains, cytobands, RefSeq viral genomes) from the Arriba **2.5.0** release for `--genome`. It concatenates genome and viral genomes and builds the STAR index itself, using the annotation given with `--gtf` / `--arriba_gtf` rather than a preset GENCODE version.

## 3. STAR alignment

### 3.1 Parameters — Same, except chimeric detection (3.9)

The main alignment uses the parameters of `analysisRNAseq.xml` (`STAR_PARAMS_BASIC`, `_OUT`, `_2PASS`, `_CHIMERIC`, `_INTRONS`, `_CLIP`): `--runRNGseed 1234`, `--outSAMtype BAM SortedByCoordinate` (the original's `BAM Unsorted SortedByCoordinate` without the unsorted BAM, 4.4), `--outBAMsortingThreadN 1`, `--outSAMstrandField intronMotif`, `--outSAMunmapped Within KeepPairs`, `--outFilterMultimapNmax 1`, `--outFilterMismatchNmax 5`, `--outFilterMismatchNoverLmax 0.3`, `--twopassMode Basic --twopass1readsN -1`, `--genomeLoad NoSharedMemory`, `--alignSJstitchMismatchNmax 5 -1 5 5`, `--alignIntronMax 1100000 --alignMatesGapMax 1100000 --alignSJDBoverhangMin 3 --alignIntronMin 20`.

STAR version: 2.7.10a, as in `analysisRNAseq.xml`.

### 3.2 Adapter clipping — Same

The original always clipped 3' adapters with STAR (`STAR_PARAMS_CLIP`: `--clip3pAdapterSeq ${ADAPTER_SEQ} --clip3pAdapterMMp 0.1 0.1`), with `ADAPTER_SEQ` set to one of the named sequence sets in `analysisRNAseq.xml`, by default `ADAPTER_SEQ_TRUSEQ_LT_HT`. This pipeline keeps the same sets under `--adapters`:

| `--adapters` | Original name | Sequences |
| ------------ | ------------- | --------- |
| `truseq` (default) | `ADAPTER_SEQ_TRUSEQ_LT_HT` | `AGATCGGAAGAGCACACGTCTGAACTCCAGTCA AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT` |
| `truseq_dname` | `ADAPTER_SEQ_TRUSEQ_DNAME` | `AGATCGGAAGAGCACACGTCTGAAC AGATCGGAAGAGCGTCGTGTAGGGA` |
| `truseq_srna` | `ADAPTER_SEQ_TRUSEQ_SRNA` | `TGGAATTCTCGGGTGCCAAGG` |
| `truseq_ribo` | `ADAPTER_SEQ_TRUSEQ_RIBO` | `AGATCGGAAGAGCACACGTCT` |
| `nextera` | `ADAPTER_SEQ_NEXTERA` | `CTGTCTCTTATACACATCT` |
| `nextera_mp` | `ADAPTER_SEQ_NEXTERA_MP` | `CTGTCTCTTATACACATCT AGATGTGTATAAGAGACAG` |
| `none` | – | no clipping |

`--clip3pAdapterSeq_R1/_R2` override the preset for other kits; `--clip3pAdapterMMp_R1/_R2` default to 0.1 as in the original. Differences: for single-end data only the read 1 adapter and one mismatch value are passed (the original always passed the full set), and clipping can be switched off (`--adapters none`).

### 3.3 Additional STAR output — Added

- `--quantMode TranscriptomeSAM` for RSEM, only with `--run_rsem` and `--adapters none` (see 9).

It does not change the genome alignment.

### 3.4 `--limitBAMsortRAM` — Changed (technical)

The original used a fixed 100 GB. This pipeline uses 80 % of the memory of the task.

### 3.5 `--sjdbOverhang` at mapping time — Changed (technical)

The original passed `--sjdbOverhang` to the mapping command as well. This pipeline only uses it when building the index: STAR reads the value stored in the index, and passing a different value with a pre-built index makes STAR stop with an error.

### 3.6 Automatic `--sjdbOverhang` — Added

This closes TODO (a) of `rnaseq_processing.sh` ("parse read length, specify sjdbOverhang based on read length"). When the pipeline builds the STAR index and `--sjdbOverhang` is not given, the value is the longest read among the first 1000 reads of each sample, minus 1. The original used a fixed 200 (hg19) or 100 (GRCh38).

### 3.7 Read groups — Changed (technical)

| Tag | RNAseqWorkflow | This pipeline |
| --- | -------------- | ------------- |
| ID | `<run>_<laneId>` | `<platform_unit>.<lane>` |
| LB | `<sample>_<pid>` (one per sample) | samplesheet `library` |
| PL | `ILLUMINA` | `--seq_platform` (default `ILLUMINA`) |
| SM | `sample_<sample>_<pid>` | `sample_<status>_<sample>` (same scheme) |
| PU | flowcell of the run | samplesheet `platform_unit` |
| CN | – | `--seq_center`, if given |

The original gave all lanes of a sample the same LB, so duplicate marking treated them as one library. Here LB comes from the samplesheet: give the same `library` to all rows of one library to get the same behaviour.

nf-arriba wrote no read groups. This pipeline writes the same read groups for the Arriba alignment.

### 3.8 STAR temporary files and BAM names — Changed (technical)

The file names are those of the earlier versions of this pipeline (STAR prefix `<id>_STAR`, `_sorted` / `_markdup` appended by samtools sort / sambamba markdup), not the Roddy names:

| RNAseqWorkflow | This pipeline (`star_alignment/`) |
| -------------- | ------------- |
| `${SAMPLE}_${pid}_merged.mdup.bam` | `<id>_STAR.Aligned.sortedByCoord.out_markdup.bam` |
| `${SAMPLE}_${pid}_chimeric_merged.mdup.bam` | – (3.9) |
| `*.mdup.bam.md5` | `<bam>.md5` |
| `*.mdup.bam.flagstat` | `<id>.stats` (sambamba flagstat of the main BAM) |
| `${SAMPLE}_${pid}_chimeric_merged.junction` | – (3.9) |
| `${SAMPLE}_${pid}_star_logs_and_files/` | `<id>_STAR.Log*.out`, `<id>_STAR.SJ.out.tab` |

`<id>` is `<sample>_<status>_rep<replica>`. As in the original cleanup step, the unsorted BAM, the non-duplicate-marked sorted BAM and the chimeric SAM are not published.

### 3.9 Chimeric alignments — Not ported

The original detected chimeric reads in the main alignment (`--chimSegmentMin 15 --chimScoreMin 1 --chimScoreJunctionNonGTAG 0 --chimJunctionOverhangMin 15 --chimSegmentReadGapMax 3 --chimOutType Junctions SeparateSAMold`) and wrote a duplicate-marked chimeric BAM and the chimeric junctions, only as input for Arriba. Arriba now runs on its own alignment (7), so these options are left out and no chimeric BAM, md5 or junction file is written. `--alignSJstitchMismatchNmax 5 -1 5 5`, which the original listed with the chimeric options, is kept.

## 4. Quality control

### 4.1 RNA-SeQC 2 instead of 1 — Changed (results)

The original used RNA-SeQC **1.1.8** (Java, GATK based) with `-n 1000`, Depth of Coverage switched off and `GENE_MODELS_NOGENE`. This pipeline uses RNA-SeQC **2.4.2** (C++ rewrite) with a collapsed gene model (GTEx `collapse_annotation.py`, one transcript per gene, overlaps between genes removed), which RNA-SeQC 2 expects.

The two versions compute some metrics differently, for example the mapping, exonic and intronic rates and the duplicate rate, so values are not directly comparable with RNA-SeQC 1 results. The output files differ too: `metrics.tsv` layout, `*.gene_reads.gct`, `*.gene_tpm.gct`, `*.exon_reads.gct`, `*.coverage.tsv`.

`bin/collapse_annotation.py` is the GTEx script with the bx-python `IntervalTree` replaced by a small pure Python version. It was checked to give byte-identical output to the original GTEx script on the test GTF and on a synthetic GTF with 4,500 overlapping genes, in all three modes.

The original started RNA-SeQC twice per sample into the same directory: once inside the single-/paired-end `if`, and once more unconditionally, without `-singleEnd` (`rnaseq_processing.sh`, RNAseQC block, both in the background). This pipeline runs it once, with the right single-end option. — Fixed in original

### 4.2 QC JSON — Changed (technical)

`bin/qcJson.pl` is the original `qcJson` with these changes:

- It reads both the RNA-SeQC 1 `metrics.tsv` (header row + value row) and the RNA-SeQC 2 file (one `name<TAB>value` per line). Without this, the JSON contained no RNA-SeQC metrics.
- RNA-SeQC 2 names are mapped to the RNA-SeQC 1 names, so the JSON keys are the same as before:

  | RNA-SeQC 2 | JSON key (as before) | Note |
  | ---------- | -------------------- | ---- |
  | Duplicate Rate of Mapped | `duplicatesRate` | |
  | Base Mismatch | `baseMismatchRate` | |
  | Alternative Alignments | `alternativeAlignments` | |
  | Failed Vendor QC | `failedVendorQCCheck` | |
  | Mapped Reads | `mapped` | |
  | Mapped Unique Reads | `mappedUnique` | |
  | Total Mapped Pairs | `mappedPairs` | |
  | Estimated Library Complexity | `estimatedLibrarySize` | |
  | Average Fragment Length | `insertSizeMean` | |
  | Fragment Length Std | `insertSizeSD` | |
  | rRNA Reads / rRNA Rate | `rRNAReads` / `rRNARate` | |
  | Unique Mapping, Vendor QC Passed Reads | `totalPurityFilteredReadsSequenced` | |
  | End 1/2 Sense Rate | `end1PercentageSense` / `end2PercentageSense` | ×100: RNA-SeQC 2 reports a rate, RNA-SeQC 1 a percentage |
  | (derived) Mapped Unique Reads / Unique Mapping, Vendor QC Passed Reads | `mappedUniqueRateOfTotal` | computed, RNA-SeQC 2 does not report it |
  | Mapping Rate, End 1/2 Mapping Rate, End 1/2 Mismatch Rate, End 1/2 Sense/Antisense, Exonic/Intronic/Intergenic/Intragenic Rate, Expression Profiling Efficiency, Genes Detected, Read Length, Split Reads, Unpaired Reads | unchanged names | |

- JSON keys of RNA-SeQC 1 metrics without an RNA-SeQC 2 equivalent are missing: `threePNorm`, `fivePNorm`, `chimericPairs`, `cumulGapLength`, `gapPercentage`, `meanCV`, `meanPerBaseCov`, `noCovered5P`, `numGaps`, `transcriptsDetected`.
- Output is valid JSON in all cases. The original wrote a trailing comma when the last value was `NaN`. Non-numeric values are now quoted.
- Output for RNA-SeQC 1 input is identical to the original script's (checked).

### 4.3 Fingerprinting — Fixed in original

`bsnp.py` of RNAseqWorkflow (`resources/analysisTools/rnaseqworkflow/bsnp.py`), ported to Python 3 and pysam 0.22. It runs only when `--fingerprinting_sites` is given, as `runFingerprinting=true` required a sites file in the original. Changes:

| | RNAseqWorkflow | This pipeline |
| - | -------------- | ------------- |
| Interpreter, pysam | Python 2.7.9, old pysam | Python 3, pysam 0.22.0 (`argparse` version option adapted; `PileupRead.qpos` is now `query_position`) |
| Base-quality filter (`-Q/--baseQ`, default 20) | **never applied**: `qual[qpos] < baseQ+33` compares a quality character with a number, which Python 2 always evaluates as False | applied: bases with Phred quality below 20 are not counted, as the option's help text says |
| Reads spanning the SNP with a splice gap (`N` in the CIGAR) | not distinguished | skipped: they have no base at the position (in pysam >= 0.22 their position is undefined and the script would stop) |
| pysam's own base-quality cut-off in `pileup()` | none in the old pysam | switched off (`min_base_quality=0`; newer pysam drops bases below 13 by default), so `--baseQ` is the only base-quality filter |

**Effect:** the reference/alternative allele counts in `<id>.bsnp.txt` can be lower than in a Roddy run on the same BAM, because low-quality bases are no longer counted. Allele frequencies of well-covered SNPs are expected to stay close; positions covered only by low-quality bases can change from covered to not covered. Compare fingerprints across both pipelines with care.

### 4.4 Qualimap — replaced by RustQC, Changed (results)

The original had Qualimap off by default (`RUN_QUALIMAP=false`) and ran Qualimap 2.2.1 `rnaseq` non-strand-specific (`-s -pe`) on the unsorted BAM. This pipeline gets the Qualimap rnaseq metrics from RustQC (4.6), which reimplements Qualimap rnaseq: on by default, non-strand-specific as before, but on the duplicate-marked, coordinate-sorted BAM and from a different implementation, so the numbers can differ from a Qualimap run. Output: `rustqc/qualimap/`, and the Qualimap section of the MultiQC report. There is no Qualimap container or `--skip_tools qualimap` any more; `--skip_tools rustqc` switches it off. STAR no longer writes the unsorted BAM (`--outSAMtype BAM SortedByCoordinate` instead of the original's `BAM Unsorted SortedByCoordinate`): only Qualimap used it.

### 4.5 Flagstat — Same

sambamba flagstat on the duplicate-marked main BAM, as in the original.

### 4.6 RustQC — Added

RustQC 0.2.1 (`rustqc rna`) reads the duplicate-marked, coordinate-sorted BAM once and writes the results of several QC tools that it reimplements. All of them are published under `<sample>/<status>/<replica>/rustqc/`:

| RustQC module | Reimplements | Output folder | In MultiQC |
| ------------- | ------------ | ------------- | ---------- |
| dupRadar | dupRadar (duplication rate against expression) | `dupradar/` | yes |
| featureCounts | featureCounts gene counts with biotype summary | `featurecounts/` | yes (QC only; the DKFZ FPKM/TPM tables come from the real featureCounts, section 5) |
| RSeQC | 8 RSeQC tools: bam_stat, infer_experiment, read_duplication, read_distribution, junction_annotation, junction_saturation, inner_distance, TIN | `rseqc/` | yes |
| preseq | preseq library complexity | `preseq/` | yes |
| samtools | samtools stats | `samtools/` | yes |
| Qualimap | Qualimap rnaseq (replaces Qualimap, 4.4) | `qualimap/` | yes |

None of these tools ran in the original, except Qualimap (off by default). RustQC runs non-strand-specific (`--stranded unstranded`): the original sets no library strandedness. Its duplicate-flag check is switched off (`--skip-dup-check`): the BAM is always duplicate marked by sambamba first, and the check fails on libraries without any duplicates.

## 5. featureCounts and FPKM/TPM tables

### 5.1 Strand settings and FPKM/TPM scripts — Same

As in the original: featureCounts runs with `-s 0`, `-s 1` and `-s 2`, and the three count files go, in this order, to `featureCounts_2_FpkmTpm.pl` / `featureCountsDexseq_2_FpkmTpm.pl` (unchanged DKFZ scripts). Options: gene level `-t exon -g gene_id -Q 255 -F GTF`; exonic parts `-f -O -F GTF -t exonic_part -Q 255`. Raw counts are archived in `*_raw.tgz`.

### 5.2 Fragment counting with subread 2.x — Same (different option)

The original used subread **1.6.5**, where `-p` counted fragments. Since subread 2.0.2, `-p` alone counts reads, so this pipeline (subread **2.0.6**) adds `--countReadPairs`:

| | RNAseqWorkflow | This pipeline |
| - | -------------- | ------------- |
| Gene level, paired-end | `-p -B` | `-p --countReadPairs -B` |
| Exonic parts, paired-end | `-p` | `-p --countReadPairs` |
| Single-end | `--donotsort` | `--donotsort` |

The counted unit (fragments) is the same as in the original.

### 5.3 Library size exclude list — Same

Genes on chrX, chrY, chrM and rRNA genes are left out of the library size of the `*_customLibSize_*` columns, using the same selection as the original (see 2.1).

### 5.4 Reproducible FPKM/TPM and rescaled TPM values — Fixed in original

`featureCounts_2_FpkmTpm`, `featureCountsDexseq_2_FpkmTpm` and `kallistoRescaleTPM` summed values over Perl hashes, whose order is random in every run. Because floating-point addition depends on the order, the last digits of the FPKM/TPM values (around the 15th significant digit) could change between two runs on the same input. The scripts in `bin/` now sum in sorted key order, so the output is identical between runs. Compared with the original scripts, values differ by at most about 1e-15 relative (measured: 3.8e-15).

### 5.5 Library strandedness — Added, Changed (results)

The original left the strandedness open (TODO (b) of `rnaseq_processing.sh`) and wrote all three featureCounts strand settings. This pipeline still writes all three (5.1), and now detects the strandedness of each sample from its STAR alignment, with the RSeQC `infer_experiment` report that RustQC writes (`rustqc/rseqc/infer_experiment/`). The rule is that of nf-core/rnaseq: of the reads whose orientation is known, a share of at least `--stranded_threshold` (default 0.8) in one orientation is `forward` (read 1 on the gene strand) or `reverse` (read 1 on the opposite strand, e.g. TruSeq stranded); forward and reverse shares that differ by at most `--unstranded_threshold` (default 0.1) are `unstranded`; anything between is `undetermined`, with a warning.

| Used by | How |
| ------- | --- |
| Report | `strandedness/strandedness.tsv` and a MultiQC table: shares, call and the featureCounts FPKM/TPM columns that fit (`*_stranded`, `*_reverse_stranded` or `*_unstranded`) |
| Kallisto | `--run_kallisto auto` (default): `--fr-stranded` / `--rf-stranded` / unstranded as detected (6.2) |
| RSEM | `--strandedness forward` / `reverse` as detected, else unstranded (the original had no RSEM) |
| Salmon | not used: Salmon detects the library type itself (`-l A`) |
| RustQC | not used: it runs once, unstranded, and its own report is the detection |
| featureCounts | not used: all three strand settings, as in the original |

Undetermined or not detected (STAR, `qc` or `rustqc` skipped): Kallisto `auto` and RSEM run unstranded.

## 6. Kallisto

### 6.1 Runs and output directories — Same

`--run_kallisto unstranded,forward,reverse` reproduces `RUN_KALLISTO`, `RUN_KALLISTO_FR` (`--fr-stranded`) and `RUN_KALLISTO_RF` (`--rf-stranded`), each with `-b 100`. Output goes to `kallisto_un/`, `kallisto_fr/` and `kallisto_rf/` as in the original.

### 6.2 Defaults — Changed (results)

The original ran no Kallisto by default. This pipeline runs `--run_kallisto auto` by default: one run with the strandedness detected from the STAR alignment (5.5), into `kallisto_un`, `kallisto_fr` or `kallisto_rf` as the detected type says. It waits for the detection; without it (STAR, `qc` or `rustqc` skipped) or when undetermined, it runs unstranded. The original's runs are still available explicitly (`--run_kallisto unstranded,forward,reverse`). Switch off with `--skip_tools kallisto`.

### 6.3 Version and index — Changed (results)

Kallisto **0.51.1** instead of 0.46.0. Indices are not compatible between these versions, and the quantification results differ slightly. The index is built from the transcripts of the given annotation (`gffread`) unless `--kallisto_index` is given.

### 6.4 Single-end samples — Changed (technical)

The original skipped Kallisto (and Arriba) for single-end runs. This pipeline also skips Kallisto for single-end samples unless `--kallisto_fragment_length` and `--kallisto_fragment_length_sd` are given.

### 6.5 TPM rescaling — Fixed in original

`kallistoRescaleTPM` compared Kallisto target IDs (transcripts) with the gene IDs of the exclude GTF. Unless the index used gene IDs as target names, nothing matched, and `abundance.rescaled.tsv` contained the input TPMs unchanged. It also skipped the first transcript when summing TPMs (two header reads).

`bin/kallistoRescaleTPM.pl` gets the annotation GTF as an optional third argument and maps transcripts to genes, or reads GENCODE-style `ENST…|ENSG…|…` target IDs. Transcripts of excluded genes are now left out of the library size, as the script intended. Without the third argument it behaves as before, except for the first-transcript fix.

**Effect:** rescaled TPMs are scaled up by the fraction of TPM on chrX/Y/M and rRNA genes, so they no longer equal the original's output. The `abundance.tsv` files are not affected.

## 7. Arriba

Arriba runs as in nf-arriba: on its own STAR alignment with the parameters recommended by Arriba, optionally against the genome plus RefSeq viral genomes. RNAseqWorkflow's way of running Arriba, on the main alignment and its chimeric BAM, is not ported: its results were not used, and with the ODCF chimeric settings of the main alignment (`--chimSegmentMin 15 --chimJunctionOverhangMin 15`) short or weakly supported fusions are missed. On the nf-arriba test reads with GM12878 background, the known fusion BCR-ABL1 was found with the nf-arriba settings but discarded (`no_coverage`, 0 + 2 split reads) on the main alignment. The main alignment no longer detects chimeric reads (3.9).

### 7.1 Compared with RNAseqWorkflow

| | RNAseqWorkflow | This pipeline |
| - | -------------- | ------------- |
| Input | `-x` main and `-c` chimeric duplicate-marked BAM | its own STAR alignment with the nf-arriba parameters (7.2) — Changed (results) |
| Arriba version | 2.2.1 | 2.5.1 — Changed (results) |
| Reference / annotation | `-a GENOME_FA -g GENE_MODELS` | `-a` genome plus viral genomes, `-g --arriba_gtf` (default: GENCODE GTF) — Changed (technical) |
| Viral genomes, virus expression | – | yes (`--viral_contigs false` to switch off) — Added |
| Known fusions | `-k` and `-t` | `-k` and `-t` — Same |
| Blacklist | `-b` | `-b` — Same |
| Protein domains | only for the plots | also `-p` for Arriba (adds the `retained_protein_domains` column) — Changed (technical) |
| Filters | Arriba defaults | `-f no_genomic_support,genomic_support -I`, as nf-arriba — Changed (results) |
| SVs | – | `-d` from the `sophia_svs` column — Added |
| Plots | `draw_fusions.R` with annotation, protein domains, cytobands, alignments | same — Same |
| Fusion-supporting alignments | – | `<id>_fusions_alignments.bam` — Added |
| Discarded fusions | gzipped | uncompressed — Changed (technical) |
| Single-end | Arriba skipped | Arriba runs — Changed (results) |
| STAR BAM as input | – (no BAM input) | Arriba re-aligns from FASTQ made from the BAM — Added |

### 7.2 Compared with nf-arriba

Arriba 2.5.1 (not 2.5.0 as nf-core/modules): Arriba 2.5.0's `quantify_virus_expression.sh` filters tandem repeats with `(AA.?){8}|…`, which the mawk of the Arriba containers (1.3.4 20240123) evaluates wrongly, so every viral read is dropped and no virus is reported (nf-arriba's test virus NC_001357 was missing). 2.5.1 has a mawk-compatible pattern ("mawk-compatible regex for tandem repeats") and also fixes the strand assignment of single-end reads. Container: Bioconda `arriba:2.5.1--h87b9561_0`; the database download keeps the 2.5.0 container (it needs wget).


| | nf-arriba | This pipeline |
| - | --------- | ------------ |
| STAR parameters | `bin/main.sh` | same options (`--outFilterMultimapNmax 50 --peOverlapNbasesMin 10 --alignSJstitchMismatchNmax 5 -1 5 5 --alignSplicedMateMapLminOverLmate 0.5 --chimSegmentMin 10 --chimScoreDropMax 30 --chimScoreSeparation 1 --chimScoreJunctionNonGTAG 0 --chimJunctionOverhangMin 10 --chimOutType WithinBAM HardClip --chimSegmentReadGapMax 3 --chimMultimapNmax 50`) — Same |
| Read groups | none | one per samplesheet row — Changed (technical) |
| Execution | one streaming job (STAR \| samtools view \| tee \| arriba) | separate steps: STAR → samtools view → samtools sort → arriba — Changed (technical) |
| Arriba input | unsorted stream | coordinate-sorted BAM (same alignments) — Changed (technical) |
| Viral filter | `samtools view -e 'rname!~"Coliphage"'` | same, `--ignore_viruses` — Same |
| Arriba options | `-b -k -t -p -d -f no_genomic_support,genomic_support -I` | same — Same |
| Arriba / STAR / samtools | 2.4.0 / 2.7.10a / 1.14 | 2.5.1 / 2.7.10a / 1.21–1.22 — Changed (results) |
| Reference | preset with viral genomes and pre-built index | built from `--fasta` + RefSeq viral genomes, or `--fasta_with_virus` / `--star_arriba_index` — Changed (technical) |
| Without viral genomes | not possible | `--viral_contigs false` reuses the main STAR index — Added |
| Virus expression | `quantify_virus_expression.sh` | same; writes an empty table with header if no viral reads — Changed (technical) |
| Viral / fusion alignments | `samtools view -M -L`, `extract_fusion-supporting_alignments.sh` | same commands — Same |
| Plots | `draw_fusions.R` on the sorted full alignment | same — Same |
| Output names | `fusions.tsv`, `fusions.pdf`, … (one sample per run) | `<id>.fusions.tsv`, `<id>.pdf`, `<id>_fusions_alignments.bam`, `<id>.virus_expression.tsv`, `<id>_virus_alignments.bam` — Changed (technical) |
| Discarded fusions | `fusions_discarded.tsv.gz` | `<id>.fusions.discarded.tsv` (uncompressed) — Changed (technical) |
| SOPHIA SVs | `--sophiaSVs`, one file | `sophia_svs` column per sample, same `convert_sophia_svs.awk` — Same |
| Full alignment | not kept | not published — Same |
| Multiple FASTQs per sample | merged | merged (one read group each) — Same |

### 7.3 Bug fixed in the nf-core Arriba module

The nf-core module `arriba/arriba` passes the cytobands file to Arriba as `-d`, which is the option for WGS structural variants. The pipeline's copy (`modules/local/arriba/arriba`) uses `-d` for the SOPHIA SVs instead and adds `-t` for known fusions. Cytobands are only used for the plots, as in both originals.

All Arriba modules are kept in `modules/local/arriba/`: `arriba`, `download` and `visualisation` come from nf-core/modules (commits `025a6f7` / `6d46786`, origin noted at the top of each file) and are no longer updated by `nf-core modules update`; `fusion_alignments`, `quantify_virus`, `viral_alignments` and `sophia_svs` are pipeline-specific.

## 8. Software versions

| Tool | RNAseqWorkflow | nf-arriba 0.4.0 | This pipeline |
| ---- | -------------- | --------------- | ------------- |
| STAR | 2.7.10a | 2.7.10a | 2.7.10a |
| samtools | 1.9 | 1.14 | 1.21 (STAR module), 1.22.1 (sort/view), 1.25 (faidx, collatefastq) |
| sambamba | 0.6.5 | – | 1.0.1 |
| subread (featureCounts) | 1.6.5 | – | 2.0.6 |
| RNA-SeQC | 1.1.8 | – | 2.4.2 |
| Qualimap | 2.2.1 | – | – (reimplemented by RustQC 0.2.1) |
| Kallisto | 0.46.0 | – | 0.51.1 |
| Arriba | 2.2.1 | 2.4.0 | 2.5.1 (database download: 2.5.0 release files) |
| Python (bsnp.py, DEXSeq annotation) | 2.7.9 | – | 3.x (pysam 0.22.0; HTSeq 2.1.2 / Python 3.13) |
| Perl (FPKM/TPM, qcJson, Kallisto rescaling) | system Perl | – | 5.26 (biocontainers) |
| R (draw_fusions.R) | 3.4.2 | from Arriba package | from the Arriba 2.5.1 container |
| Salmon / RSEM / RustQC / FastQC / MultiQC | – | – | 1.10.3 / 1.3.3 / 0.2.1 / 0.12.1 / 1.32 |

The exact versions of every run are in `pipeline_info/rnaseqprofiling_software_mqc_versions.yml` and in the MultiQC report.

## 9. Additions not in the originals

| Addition | Default | Switch off |
| -------- | ------- | ---------- |
| Salmon (`-l A`) | on | `--skip_tools salmon` |
| RSEM on the STAR transcriptome BAM. Needs `--adapters none`: clipped bases are soft clipped in the transcriptome BAM, which RSEM rejects; with clipping on, RSEM is skipped with a warning | off (`--run_rsem`) | – |
| RustQC | on | `--skip_tools rustqc` |
| FastQC | on | `--skip_tools fastqc` |
| MultiQC report | on | – |
| BAM input for all samples: STAR BAMs used as the alignment, other BAMs re-aligned | `--bam_input aligned` | `--bam_input realign` |
| Automatic reference preparation | when files are missing | give the files |

## 10. Not ported

| Original feature | Reason |
| ---------------- | ------ |
| Roddy runtime: `outputFileGroup`, `outputUMask`, access rights, `useCentralAnalysisArchive`, job profiling, `TEST_RUN` | Handled by Nextflow/the cluster configuration, not by the pipeline |
| `DO_FIRST`, environment module scripts (`tbi-cluster.sh`), nf-arriba `dkfzModules` profile | Replaced by containers (`-profile singularity`) |
| Explicit cleanup job (`cleanupScript.sh`, `RUN_CLEANUP`) | Intermediate files stay in the Nextflow work directory and are not published |
| Archiving the RNA-SeQC output as `*_RNAseQC.tgz` | RNA-SeQC 2 writes a few small files, which are published directly |
| `env_dump.txt` per job | `.command.*` files in the work directory and `pipeline_info/` |
| Selection of the STAR index by read length (`GENOME_STAR_INDEX_50/100/200`) | Replaced by automatic `--sjdbOverhang` (3.6) |
| nf-arriba `--memory` / `--threads` | Nextflow resource configuration |

## 11. Checklist for comparing with old Roddy results

- featureCounts gene and exon tables: expected to agree when the same GTF, exclude list and DEXSeq annotation are given (subread 2.0.6 vs 1.6.5 aside).
- QC JSON: RNA-SeQC metrics come from a different RNA-SeQC version (4.1), and some keys are gone (4.2). Flagstat keys are unchanged.
- Kallisto `abundance.rescaled.tsv`: differs on purpose (6.5); `abundance.tsv` differs only by the Kallisto version.
- Arriba: not comparable. It runs on its own alignment with the nf-arriba parameters instead of the main alignment, with version 2.5.1 and viral genomes (7.1).
- Read group IDs and LB values differ (3.7), which can matter for tools that merge BAMs.
- Fingerprints (`bsnp.txt`): bases below quality 20 are not counted any more (4.3), so allele counts can be lower than in Roddy runs.
