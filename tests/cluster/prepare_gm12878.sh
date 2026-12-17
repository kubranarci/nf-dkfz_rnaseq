#!/usr/bin/env bash
#
# Real-sized public test data for the cluster tests of the expression part (profile test_cluster):
# ENCODE GM12878, a lymphoblastoid cell line (no patient data), run SRR3192657
# (GEO GSE78551 / GSM2072350, ENCODE library ENCLB038ZZZ): paired-end, strand-specific, Illumina HiSeq 2000.
# Listed in the nf-core/rnaseq test-datasets README with these ENA links.
#
# Only the start of each FASTQ file is downloaded (the run has about 93.5 M read pairs): BYTES bytes
# per file, fetched with HTTP range requests that continue where a broken connection stopped.
# From them:
#   GM12878, lanes L1 and L2   paired-end, N read pairs each (one sample, two read groups)
#   GM12878_SE                 read 1 of the next N pairs, as a single-end sample
# and a samplesheet with absolute paths is written next to them (samplesheet.csv, profile test_cluster).
#
# For the Arriba tests (profile test_cluster_arriba) it also writes samplesheet_arriba.csv: the nf-arriba
# test reads (tests/data/arriba, copied to OUTDIR/arriba; one known fusion and the virus NC_001357)
# plus one lane of M GM12878 reads per sample, so Arriba sees ordinary reads too and runs on real data.
# Files that are already complete are not downloaded again.
#
# Usage (on a node with internet access):
#   bash tests/cluster/prepare_gm12878.sh [OUTDIR] [N] [BYTES]
#   OUTDIR default: /omics/groups/OE0608/internal/kubran/data/GM12878_SRR3192657
#   N      default: 1000000 read pairs per lane
#   BYTES  default: 500000000 (500 MB of each gzipped FASTQ; increase if it holds fewer than 3 x N reads)
#   M      fourth argument, default: 200000 GM12878 reads (pairs) per Arriba test sample
#
set -euo pipefail

OUT=$(readlink -m "${1:-/omics/groups/OE0608/internal/kubran/data/GM12878_SRR3192657}")
N=${2:-1000000}
BYTES=${3:-500000000}
M=${4:-200000}
REPO=$(readlink -f "$(dirname "${BASH_SOURCE[0]}")/../..")
URL=${GM12878_URL:-https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR319/007/SRR3192657/SRR3192657}
ATTEMPTS=30

mkdir -p "$OUT/download"
cd "$OUT"

# download the first BYTES bytes of a file, continuing after broken connections
fetch() {
    local url=$1 out=$2 have attempt size target
    # file size from the server: never ask for more than the whole file
    local headers
    headers=$(curl -fsSIL --connect-timeout 60 "$url") || headers=""
    size=$(printf '%s\n' "$headers" | tr -d '\r' | awk 'tolower($1) == "content-length:" { n = $2 } END { print n + 0 }')
    target=$BYTES
    if [ "$size" -gt 0 ] && [ "$size" -lt "$target" ]; then
        target=$size
    fi
    touch "$out"
    for attempt in $(seq 1 "$ATTEMPTS"); do
        have=$(stat -c %s "$out")
        if [ "$have" -ge "$target" ]; then
            return 0
        fi
        echo "  ${url##*/}: ${have} of ${target} bytes (attempt ${attempt})" >&2
        curl -fsSL --connect-timeout 60 -r "${have}-$((target - 1))" "$url" >> "$out" || sleep "${RETRY_WAIT:-10}"
    done
    if [ "$(stat -c %s "$out")" -lt "$target" ]; then
        echo "ERROR: could not download ${url} after ${ATTEMPTS} attempts" >&2
        exit 1
    fi
}

# complete files from an earlier run are kept
complete=true
for f in GM12878_L1_R1 GM12878_L1_R2 GM12878_L2_R1 GM12878_L2_R2 GM12878_SE_R1; do
    if [ ! -s "$f.fastq.gz" ] || [ "$(gzip -dc "$f.fastq.gz" | wc -l)" -ne $((4 * N)) ]; then
        complete=false
    fi
done

if [ "$complete" = true ]; then
    echo "GM12878 FASTQ files are complete: no download" >&2
else
    for r in 1 2; do
        fetch "${URL}_${r}.fastq.gz" "download/SRR3192657_${r}.part.gz"
    done

    for r in 1 2; do
        echo "Extracting read ${r} ..." >&2
        # the downloaded piece ends inside the gzip stream: gzip reports that at the end, which is expected
        (gzip -dc "download/SRR3192657_${r}.part.gz" 2>/dev/null | awk -v n=$((4 * N)) -v r="$r" '
            NR <= n     { print | ("gzip -c > GM12878_L1_R" r ".fastq.gz"); next }
            NR <= 2 * n { print | ("gzip -c > GM12878_L2_R" r ".fastq.gz"); next }
            NR <= 3 * n { if (r == 1) print | "gzip -c > GM12878_SE_R1.fastq.gz"; next }
            { exit }
        ') || true
    done
fi

# every file must hold exactly N reads
for f in GM12878_L1_R1 GM12878_L1_R2 GM12878_L2_R1 GM12878_L2_R2 GM12878_SE_R1; do
    lines=0
    [ -s "$f.fastq.gz" ] && lines=$(gzip -dc "$f.fastq.gz" | wc -l)
    if [ "$lines" -ne $((4 * N)) ]; then
        echo "ERROR: $f.fastq.gz has $((lines / 4)) reads instead of $N: download more (third argument, BYTES)" >&2
        exit 1
    fi
done

cat > samplesheet.csv <<CSV
sample,lane,fastq_1,fastq_2,status,replica,library,platform_unit
GM12878,L1,$OUT/GM12878_L1_R1.fastq.gz,$OUT/GM12878_L1_R2.fastq.gz,control,1,ENCLB038ZZZ,SRR3192657_part1
GM12878,L2,$OUT/GM12878_L2_R1.fastq.gz,$OUT/GM12878_L2_R2.fastq.gz,control,1,ENCLB038ZZZ,SRR3192657_part2
GM12878_SE,L1,$OUT/GM12878_SE_R1.fastq.gz,,control,1,ENCLB038ZZZ_SE,SRR3192657_part3
CSV

rm -rf download
echo "Done: $OUT/samplesheet.csv ($N reads per file)" >&2

#
# Arriba test samples: nf-arriba test reads plus a lane of M GM12878 reads
#
if [ "$M" -gt "$N" ]; then
    echo "ERROR: M ($M) must not be larger than N ($N)" >&2
    exit 1
fi
mkdir -p arriba
cp "$REPO"/tests/data/arriba/*.fastq.gz arriba/
for f in GM12878_L1_R1 GM12878_L1_R2 GM12878_SE_R1; do
    (gzip -dc "$f.fastq.gz" | head -n $((4 * M)) | gzip -c > "arriba/${f/GM12878_/GM12878_bg_}.fastq.gz") || true
done
A="$OUT/arriba"
cat > samplesheet_arriba.csv <<CSV
sample,lane,fastq_1,fastq_2,status,replica,library,platform_unit
arriba_pe_single,L1,$A/all_reads_paired-end_1.fastq.gz,$A/all_reads_paired-end_2.fastq.gz,tumor,1,lib_pe_1,pu_pe_1
arriba_pe_single,L2,$A/GM12878_bg_L1_R1.fastq.gz,$A/GM12878_bg_L1_R2.fastq.gz,tumor,1,lib_pe_1,pu_pe_1_gm12878
arriba_pe_multi,L1,$A/half1_reads_paired-end_1.fastq.gz,$A/half1_reads_paired-end_2.fastq.gz,tumor,1,lib_pe_2,pu_pe_multi_1
arriba_pe_multi,L2,$A/half2_reads_paired-end_1.fastq.gz,$A/half2_reads_paired-end_2.fastq.gz,tumor,1,lib_pe_2,pu_pe_multi_2
arriba_pe_multi,L3,$A/GM12878_bg_L1_R1.fastq.gz,$A/GM12878_bg_L1_R2.fastq.gz,tumor,1,lib_pe_2,pu_pe_multi_gm12878
arriba_se_single,L1,$A/all_reads_single-end.fastq.gz,,tumor,1,lib_se_1,pu_se_1
arriba_se_single,L2,$A/GM12878_bg_SE_R1.fastq.gz,,tumor,1,lib_se_1,pu_se_1_gm12878
arriba_se_multi,L1,$A/half1_reads_single-end.fastq.gz,,tumor,1,lib_se_2,pu_se_multi_1
arriba_se_multi,L2,$A/half2_reads_single-end.fastq.gz,,tumor,1,lib_se_2,pu_se_multi_2
arriba_se_multi,L3,$A/GM12878_bg_SE_R1.fastq.gz,,tumor,1,lib_se_2,pu_se_multi_gm12878
CSV
echo "Done: $OUT/samplesheet_arriba.csv (nf-arriba reads + $M GM12878 reads per sample)" >&2
