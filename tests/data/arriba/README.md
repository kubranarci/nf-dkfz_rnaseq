# Arriba test reads

Taken unchanged from [DKFZ-ODCF/nf-arriba](https://github.com/DKFZ-ODCF/nf-arriba), `test/` at commit `b6c6684` (release 0.4.0), MIT license (Copyright (c) 2020 DKFZ).

Six reads per file. nf-arriba's `test/test1.sh` expects from them one fusion with 2 split reads per side,
annotated `Mitelman` (known fusion) and with a kinase protein domain, and expression of the virus `NC_001357`.

Used by `assets/samplesheet_cluster_arriba.csv` (profile `test_cluster_arriba`) and the Arriba tests in `tests/cluster/default.nf.test`.
