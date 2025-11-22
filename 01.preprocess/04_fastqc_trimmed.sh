#!/usr/bin/env bash
set -euo pipefail

export PRJ=/mnt/d12b/NSCLC/bulkrna/data
TRIM_DIR="$PRJ/02_trimmed"
FQCT_DIR="$PRJ/01_fastqc/trimmed"

mkdir -p "$FQCT_DIR"

# FastQC on trimmed paired reads only
fastqc -t 8 -o "$FQCT_DIR" "$TRIM_DIR"/*_paired.fastq.gz

# MultiQC aggregation (raw + trimmed)
multiqc -o "$PRJ/01_fastqc" "$PRJ/01_fastqc"
