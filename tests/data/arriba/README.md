# Arriba test reads

Taken unchanged from [DKFZ-ODCF/nf-arriba](https://github.com/DKFZ-ODCF/nf-arriba), `test/` at commit `b6c6684` (release 0.4.0), MIT license (Copyright (c) 2020 DKFZ).

Six reads per file. nf-arriba's `test/test1.sh` expects from them one fusion with 2 split reads per side,
annotated `Mitelman` (known fusion) and with a kinase protein domain, and expression of the virus `NC_001357`.

Used by the cluster Arriba tests (profile `dkfz_arriba_hg38`, Arriba test in `tests/cluster/arriba.nf.test`): `tests/cluster/prepare_gm12878.sh` copies them next to the GM12878 data and writes `samplesheet_arriba.csv` with the same four cases as nf-arriba's test: paired-end and single-end, each from one file and from two lanes.
