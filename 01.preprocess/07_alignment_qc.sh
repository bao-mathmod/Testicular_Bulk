#!/usr/bin/env bash
set -euo pipefail

# === Project root ===
export PRJ=/mnt/d12b/NSCLC/bulkrna/data

# === Inputs/outputs ===
BAM_LIST="$PRJ/03_align/bams.pass2.txt"
QC_DIR="$PRJ/04_qc"
SAMTOOLS_DIR="$QC_DIR/samtools"
RSEQC_DIR="$QC_DIR/rseqc"
PICARD_DIR="$QC_DIR/picard"
PICARD_TMP="$PICARD_DIR/tmp"
REF_DIR="$PRJ/ref"

# === Reference files (built or derived from your GTF) ===
GTF="$REF_DIR/Homo_sapiens.GRCh38.109.gtf"
REF_FLAT="$REF_DIR/genes.refFlat"   # Picard needs this
BED12="$REF_DIR/genes.bed"          # RSeQC needs this

mkdir -p "$SAMTOOLS_DIR" "$RSEQC_DIR" "$PICARD_TMP" "$PICARD_DIR"

# --- guards ---
if [[ ! -f "$BAM_LIST" ]]; then
  echo "[ERROR] BAM list not found: $BAM_LIST"; exit 1
fi
if [[ ! -f "$GTF" ]]; then
  echo "[ERROR] GTF not found: $GTF"; exit 1
fi

# --- Build refFlat and BED12 from GTF (one-time) ---
# Requires UCSC tools: gtfToGenePred and genePredToBed
if [[ ! -f "$REF_FLAT" || ! -f "$BED12" ]]; then
  echo "[INFO] Creating refFlat and BED12 from GTF"
  gtfToGenePred "$GTF" "$REF_FLAT"
  genePredToBed "$REF_FLAT" "$BED12"
fi

# -------------------------------
# 1) samtools flagstat & stats
# -------------------------------
echo "[INFO] Running samtools QC"
while read -r BAM; do
  SAMPLE=$(basename "$(dirname "$BAM")")
  samtools flagstat -@ 8 "$BAM" > "$SAMTOOLS_DIR/${SAMPLE}.flagstat.txt"
  samtools stats    -@ 8 "$BAM" > "$SAMTOOLS_DIR/${SAMPLE}.stats.txt"
done < "$BAM_LIST"

# -------------------------------
# 2) RSeQC suite
# -------------------------------
echo "[INFO] Running RSeQC (infer_experiment, geneBody_coverage, read_distribution, junction_saturation)"
while read -r BAM; do
  SAMPLE=$(basename "$(dirname "$BAM")")

  infer_experiment.py  -r "$BED12" -i "$BAM" > "$RSEQC_DIR/${SAMPLE}.infer_experiment.txt"
  geneBody_coverage.py -r "$BED12" -i "$BAM" -o "$RSEQC_DIR/${SAMPLE}.geneBody"
  read_distribution.py -r "$BED12" -i "$BAM" > "$RSEQC_DIR/${SAMPLE}.read_distribution.txt"
  junction_saturation.py -r "$BED12" -i "$BAM" -o "$RSEQC_DIR/${SAMPLE}.junction_sat"
done < "$BAM_LIST"

# -------------------------------
# 3) Picard RNA metrics (optional but useful)
#    IMPORTANT: set STRAND to match your library.
#    If RSeQC 'infer_experiment' shows FIRST STRAND (~>90%), use:
#      STRAND=FIRST_READ_TRANSCRIPTION_STRAND
#    If SECOND STRAND, use:
#      STRAND=SECOND_READ_TRANSCRIPTION_STRAND
#    If unstranded:
#      STRAND=NONE
# -------------------------------
STRAND=FIRST_READ_TRANSCRIPTION_STRAND   # <-- CHANGE if your library differs
echo "[INFO] Picard STRAND mode: $STRAND"

for BAM in $(cat "$BAM_LIST"); do
  SAMPLE=$(basename "$(dirname "$BAM")")
  picard CollectRnaSeqMetrics \
    I="$BAM" \
    O="$PICARD_DIR/${SAMPLE}.rna_metrics.txt" \
    REF_FLAT="$REF_FLAT" \
    STRAND="$STRAND" \
    TMP_DIR="$PICARD_TMP" \
    VALIDATION_STRINGENCY=SILENT
done

# -------------------------------
# 4) MultiQC aggregation
# -------------------------------
echo "[INFO] Aggregating QC with MultiQC"
multiqc -o "$QC_DIR" "$QC_DIR" "$PRJ/01_fastqc"

echo "[OK] Alignment QC complete. See MultiQC report in: $QC_DIR"