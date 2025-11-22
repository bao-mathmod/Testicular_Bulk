#!/usr/bin/env bash
set -euo pipefail

# === Project root (same as in your other scripts) ===
export PRJ=/mnt/d12b/NSCLC/bulkrna/data

# === I/O folders ===
RAW_DIR="$PRJ/00_raw_fastq"
TRIM_DIR="$PRJ/02_trimmed"
LOG_DIR="$PRJ/logs"
mkdir -p "$TRIM_DIR" "$LOG_DIR"

# === Threads ===
THREADS=8

# === Trimming parameters (your choices) ===
MINLEN=35                # Minimum length of reads to keep
WINDOW=4                 # Sliding window size
MEANQ=24                 # Required mean quality in the window

# === Locate Trimmomatic and its adapters ===
# If installed via conda/mamba, 'trimmomatic' wrapper is usually on PATH and adapters are shipped.
# Common adapter file path (adjust if needed):
#   $(dirname $(dirname $(which trimmomatic)))/share/trimmomatic-*/adapters/TruSeq3-PE.fa
# If that doesn't exist on your system, set ADAPTERS manually to an absolute path.
TRIM_BIN=$(command -v trimmomatic || true)
if [[ -z "${TRIM_BIN}" ]]; then
  echo "[ERROR] 'trimmomatic' not found on PATH. Install with: mamba install -c bioconda trimmomatic" >&2
  exit 1
fi

# Try to auto-find the Trimmomatic adapters file; fall back to a common location if detection fails.
ADAPTERS_CANDIDATE=$(dirname "$(dirname "$TRIM_BIN")")/share/trimmomatic*/adapters/TruSeq3-PE.fa
ADAPTERS=$(ls $ADAPTERS_CANDIDATE 2>/dev/null | head -n1 || true)

# If not found, you can keep your own copy under $PRJ/ref/adapters/TruSeq3-PE.fa
if [[ -z "${ADAPTERS}" ]]; then
  ADAPTERS="$PRJ/ref/adapters/TruSeq3-PE.fa"
fi

if [[ ! -f "$ADAPTERS" ]]; then
  echo "[ERROR] Could not find TruSeq3-PE adapters file at: $ADAPTERS" >&2
  echo "        Put 'TruSeq3-PE.fa' at $PRJ/ref/adapters/TruSeq3-PE.fa or adjust ADAPTERS." >&2
  exit 1
fi

echo "[INFO] Using adapters: $ADAPTERS"
echo "[INFO] Using Trimmomatic: $TRIM_BIN"
echo "[INFO] Reading samples from: $RAW_DIR/samples.txt"

# === Pairing list produced by your download_fastq.sh ===
if [[ ! -f "$RAW_DIR/samples.txt" ]]; then
  echo "[ERROR] $RAW_DIR/samples.txt not found. Run download_fastq.sh first." >&2
  exit 1
fi

# === Loop over samples ===
while read -r sample; do
  R1="$RAW_DIR/${sample}_R1_001.fastq.gz"
  R2="$RAW_DIR/${sample}_R2_001.fastq.gz"

  # If your files are like ${sample}_R1.fastq.gz (without _001), uncomment these lines instead:
  # R1="$RAW_DIR/${sample}_R1.fastq.gz"
  # R2="$RAW_DIR/${sample}_R2.fastq.gz"

  if [[ ! -f "$R1" || ! -f "$R2" ]]; then
    echo "[ERROR] Missing R1/R2 for sample: $sample" >&2
    exit 1
  fi

  OUT1_P="$TRIM_DIR/${sample}_R1_paired.fastq.gz"
  OUT1_U="$TRIM_DIR/${sample}_R1_unpaired.fastq.gz"
  OUT2_P="$TRIM_DIR/${sample}_R2_paired.fastq.gz"
  OUT2_U="$TRIM_DIR/${sample}_R2_unpaired.fastq.gz"

  echo "[INFO] Trimming $sample ..."
  trimmomatic PE -threads "$THREADS" \
    "$R1" "$R2" \
    "$OUT1_P" "$OUT1_U" \
    "$OUT2_P" "$OUT2_U" \
    ILLUMINACLIP:"$ADAPTERS":2:30:10 \
    SLIDINGWINDOW:${WINDOW}:${MEANQ} \
    MINLEN:${MINLEN} \
    2> "$LOG_DIR/${sample}.trimmomatic.log"

  # Optional: remove unpaired to keep folder tidy (STAR usually ignores unpaired for PE)
  # Comment the next two lines if you want to keep unpaired reads.
  rm -f "$OUT1_U" "$OUT2_U"

done < "$RAW_DIR/samples.txt"

echo "[OK] Trimming finished. Paired outputs in: $TRIM_DIR"