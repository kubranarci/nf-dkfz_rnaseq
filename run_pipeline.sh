#!/bin/bash
nextflow run main.nf -profile dkfz_cluster_hg38,dkfz_arriba_hg38,singularity --outdir results2 -resume
