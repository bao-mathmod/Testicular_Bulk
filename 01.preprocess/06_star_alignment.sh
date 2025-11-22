#!/usr/bin/env bash
set -euo pipefail

# === Project root ===
export PRJ=/mnt/d12b/NSCLC/bulkrna/data

# === Inputs/outputs ===
STAR_INDEX="$PRJ/ref/STAR_index"
TRIM_DIR="$PRJ/02_trimmed"
PASS1_DIR="$PRJ/03_align/pass1"
PASS2_DIR="$PRJ/03_align/pass2"
RAW_DIR="$PRJ/00_raw_fastq"     # for samples.txt
LOG_DIR="$PRJ/logs"

mkdir -p "$PASS1_DIR" "$PASS2_DIR" "$LOG_DIR"

# === Threads ===
THREADS=16

# --- guards ---
if [[ ! -d "$STAR_INDEX" ]]; then
  echo "[ERROR] STAR index missing at: $STAR_INDEX. Run build_reference_and_star_index.sh first."; exit 1
fi
if [[ ! -f "$RAW_DIR/samples.txt" ]]; then
  echo "[ERROR] $RAW_DIR/samples.txt not found. Run your download/pairing step first."; exit 1
fi

# ---------------------------
# Pass 1: discover junctions
# ---------------------------
echo "[INFO] PASS1: discovering splice junctions"
while read -r sample; do
  R1="$TRIM_DIR/${sample}_R1_paired.fastq.gz"
  R2="$TRIM_DIR/${sample}_R2_paired.fastq.gz"
  [[ -f "$R1" && -f "$R2" ]] || { echo "[ERROR] Missing trimmed reads for $sample"; exit 1; }

  OUT="$PASS1_DIR/$sample"; mkdir -p "$OUT"
  STAR --runThreadN "$THREADS" \
    --genomeDir "$STAR_INDEX" \
    --readFilesIn "$R1" "$R2" \
    --readFilesCommand zcat \
    --outFileNamePrefix "${OUT}/" \
    --outSAMtype BAM Unsorted \
    --outSAMattributes NH HI AS nM XS \
    --outFilterType BySJout \
    --outFilterMultimapNmax 20 \
    --alignSJoverhangMin 8 \
    --alignSJDBoverhangMin 1 \
    --outFilterMismatchNoverReadLmax 0.04 \
    --alignIntronMin 20 \
    --alignIntronMax 1000000 \
    --alignMatesGapMax 1000000 \
    > "$LOG_DIR/${sample}.star.pass1.log" 2>&1
done < "$RAW_DIR/samples.txt"

# Concatenate junctions from all samples
cat "$PASS1_DIR"/*/SJ.out.tab > "$PASS1_DIR/all.SJ.out.tab"

# ---------------------------
# Pass 2: final alignment
# ---------------------------
echo "[INFO] PASS2: final alignment to produce sorted, indexed BAMs"
while read -r sample; do
  R1="$TRIM_DIR/${sample}_R1_paired.fastq.gz"
  R2="$TRIM_DIR/${sample}_R2_paired.fastq.gz"
  OUT="$PASS2_DIR/$sample"; mkdir -p "$OUT"

  STAR --runThreadN "$THREADS" \
    --genomeDir "$STAR_INDEX" \
    --readFilesIn "$R1" "$R2" \
    --readFilesCommand zcat \
    --outFileNamePrefix "${OUT}/" \
    --sjdbFileChrStartEnd "$PASS1_DIR/all.SJ.out.tab" \
    --outSAMtype BAM SortedByCoordinate \
    --limitBAMsortRAM 8000000000 \
    --outSAMattributes NH HI AS nM XS \
    --twopassMode Basic \
    > "$LOG_DIR/${sample}.star.pass2.log" 2>&1

  # BAM index
  samtools index -@ 8 "${OUT}/Aligned.sortedByCoord.out.bam"
done < "$RAW_DIR/samples.txt"

# Produce a simple list of BAMs for downstream tools
ls "$PASS2_DIR"/*/Aligned.sortedByCoord.out.bam > "$PRJ/03_align/bams.pass2.txt"

echo "[OK] STAR alignment complete. BAM list at: $PRJ/03_align/bams.pass2.txt"
