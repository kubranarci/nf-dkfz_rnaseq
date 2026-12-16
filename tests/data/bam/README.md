# STAR BAM for the BAM input test (`--bam_input aligned`)

`test_paired_tumor_rep1_STAR.bam`: the duplicate-marked STAR alignment of sample `test_paired` from a
`-profile test` run of this pipeline (nf-core test reads `test_rnaseq_1/2.fastq.gz`, chr22 test genome).
It carries STAR's `@PG` header line, so the pipeline uses it as the alignment: STAR is skipped, the BAM is
sorted and duplicate marked again. It only fits the `-profile test` references.

Made with, from the repository folder on the cluster:

```bash
nextflow run . -profile test,singularity --outdir results_test
cp results_test/test_paired/tumor/1/star_alignment/test_paired_tumor_rep1_STAR.Aligned.sortedByCoord.out_markdup.bam \
   tests/data/bam/test_paired_tumor_rep1_STAR.bam
```

Used by `tests/data/bam/samplesheet_bam.csv` (paths relative to the repository folder) and `tests/bam_input.nf.test`.

The same test on real-sized data runs on the cluster: `tests/cluster/bam_input.nf.test` with the GM12878 STAR BAM
(`tests/cluster/samplesheet_bam_input.csv`).
