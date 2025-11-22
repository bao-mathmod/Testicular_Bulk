#!/usr/bin/env bash
set -euo pipefail

# === Project root (consistent with your previous scripts) ===
export PRJ=/mnt/d12b/NSCLC/bulkrna/data

# === Reference input files (put them here before running) ===
# Use the SAME GTF for alignment and counting.
REF_DIR="$PRJ/ref"
FASTA="$REF_DIR/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
GTF="$REF_DIR/Homo_sapiens.GRCh38.109.gtf"

# === STAR index output ===
STAR_INDEX="$REF_DIR/STAR_index"

# === Read length (after trimming, nominal is fine). For 100bp, set SJDB_OVERHANG=99 (= readLen - 1)
READ_LEN=100
SJDB_OVERHANG=$((READ_LEN-1))

mkdir -p "$REF_DIR" "$STAR_INDEX"

# --- guards ---
if [[ ! -f "$FASTA" ]]; then
  echo "[ERROR] FASTA not found: $FASTA"; exit 1
fi
if [[ ! -f "$GTF" ]]; then
  echo "[ERROR] GTF not found: $GTF"; exit 1
fi

# --- build STAR index ---
echo "[INFO] Building STAR index in: $STAR_INDEX"
STAR --runThreadN 16 \
  --runMode genomeGenerate \
  --genomeDir "$STAR_INDEX" \
  --genomeFastaFiles "$FASTA" \
  --sjdbGTFfile "$GTF" \
  --sjdbOverhang "$SJDB_OVERHANG"

echo "[OK] STAR index complete."
