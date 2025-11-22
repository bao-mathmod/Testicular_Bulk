# #!/usr/bin/env bash
# set -euo pipefail
# IFS=$'\n\t'

# # =========================
# # Config (edit paths if needed)
# # =========================
# EVENTS="/mnt/d12b/NSCLC/bulkrna/data/06_rmats/out_20250817_161302/MXE.MATS.JC.txt"
# OUTDIR="/mnt/d12b/NSCLC/bulkrna/data/06_rmats/rmats_mxe_multi"

# # Labels + aesthetics (same as your single-pair run)
# L1="Control"
# L2="Treatment"
# EXON_S=1
# INTRON_S=5

# # Replicates (comma-separated, exactly as you provided)
# B1="/mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Cont1_S25/Aligned.sortedByCoord.out.bam,/mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Cont2_S26/Aligned.sortedByCoord.out.bam,/mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Cont3_S27/Aligned.sortedByCoord.out.bam"
# B2="/mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Zn1_S28/Aligned.sortedByCoord.out.bam,/mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Zn2_S29/Aligned.sortedByCoord.out.bam,/mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Zn3_S30/Aligned.sortedByCoord.out.bam"

# # =========================
# # Minimal checks
# # =========================
# command -v rmats2sashimiplot >/dev/null || { echo "[ERR] rmats2sashimiplot not found in PATH"; exit 1; }
# command -v samtools >/dev/null         || { echo "[ERR] samtools not found in PATH"; exit 1; }
# [[ -f "$EVENTS" ]] || { echo "[ERR] Events file not found: $EVENTS"; exit 1; }

# mkdir -p "$OUTDIR"

# IFS=, read -r -a BAMS1 <<< "$B1"
# IFS=, read -r -a BAMS2 <<< "$B2"

# for B in "${BAMS1[@]}" "${BAMS2[@]}"; do
#   [[ -f "$B" ]] || { echo "[ERR] BAM not found: $B"; exit 1; }
#   [[ -f "${B}.bai" ]] || samtools index -@ 8 "$B"
# done

# # -------------------------
# # chr-prefix harmonization (simple + safe)
# # If events have 'chr' but BAMs do not, remove the prefix in events.
# # If both match, no flag is added.
# # -------------------------
# BAM_FIRST_CONTIG=$(samtools idxstats "${BAMS1[0]}" | awk 'NR==1{print $1}')
# EVT_FIRST_CONTIG=$(awk -F'\t' 'NR==2{print $1; exit}' "$EVENTS")  # first data row

# CHR_FLAG=()
# if [[ "$EVT_FIRST_CONTIG" == chr* && "$BAM_FIRST_CONTIG" != chr* ]]; then
#   CHR_FLAG=(--remove-event-chr-prefix)
# fi

# echo "[INFO] BAM contig example:  $BAM_FIRST_CONTIG"
# echo "[INFO] Event contig sample: $EVT_FIRST_CONTIG"
# echo "[INFO] Extra chr-flag: ${CHR_FLAG[*]:-(none)}"

# # =========================
# # Run (simple) + log
# # =========================
# LOG="${OUTDIR}/rmats2sashimiplot_mxe.log"
# rm -rf "${OUTDIR}/Sashimi_index" "${OUTDIR}/Sashimi_plot" 2>/dev/null || true

# rmats2sashimiplot \
#   --b1 "$B1" \
#   --b2 "$B2" \
#   --event-type MXE \
#   -e "$EVENTS" \
#   "${CHR_FLAG[@]}" \
#   --l1 "$L1" \
#   --l2 "$L2" \
#   --exon_s "$EXON_S" \
#   --intron_s "$INTRON_S" \
#   -o "$OUTDIR" |& tee "$LOG"

# # =========================
# # Simple success check
# # =========================
# if compgen -G "${OUTDIR}/Sashimi_plot/*.pdf" > /dev/null; then
#   pdf_n=$(ls "${OUTDIR}/Sashimi_plot"/*.pdf | wc -l | tr -d ' ')
#   total_events=$(( $(wc -l < "$EVENTS") - 1 ))
#   echo "[OK] ${pdf_n} PDFs generated in ${OUTDIR}/Sashimi_plot (events in table: ~${total_events})."
# else
#   echo "[ERR] No PDFs found. See log: ${LOG}"
#   echo "     Tip: add --min-counts 10 to skip ultra-low-coverage events."
#   exit 1
# fi

#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

# =========================
# Config (edit paths if needed)
# =========================
EVENTS="/mnt/d12b/NSCLC/bulkrna/data/06_rmats/out_20250817_161302/MXE.MATS.JC.txt"
OUTDIR="/mnt/d12b/NSCLC/bulkrna/data/06_rmats/rmats_mxe_multi_top10"

# Labels + aesthetics (same as your single-pair run)
L1="Control"
L2="Treatment"
EXON_S=1
INTRON_S=5

# Replicates (comma-separated, exactly as you provided)
B1="/mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Cont1_S25/Aligned.sortedByCoord.out.bam,/mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Cont2_S26/Aligned.sortedByCoord.out.bam,/mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Cont3_S27/Aligned.sortedByCoord.out.bam"
B2="/mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Zn1_S28/Aligned.sortedByCoord.out.bam,/mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Zn2_S29/Aligned.sortedByCoord.out.bam,/mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Zn3_S30/Aligned.sortedByCoord.out.bam"

# =========================
# Minimal checks & setup
# =========================
command -v rmats2sashimiplot >/dev/null || { echo "[ERR] rmats2sashimiplot not found in PATH"; exit 1; }
command -v samtools >/dev/null         || { echo "[ERR] samtools not found in PATH"; exit 1; }
[[ -f "$EVENTS" ]] || { echo "[ERR] Events file not found: $EVENTS"; exit 1; }

mkdir -p "$OUTDIR"

IFS=, read -r -a BAMS1 <<< "$B1"
IFS=, read -r -a BAMS2 <<< "$B2"

for B in "${BAMS1[@]}" "${BAMS2[@]}"; do
  [[ -f "$B" ]] || { echo "[ERR] BAM not found: $B"; exit 1; }
  [[ -f "${B}.bai" ]] || samtools index -@ 8 "$B"
done

# -------------------------
# chr-prefix harmonization
# -------------------------
BAM_FIRST_CONTIG=$(samtools idxstats "${BAMS1[0]}" | awk 'NR==1{print $1}')
EVT_FIRST_CONTIG=$(awk -F'\t' 'NR==2{print $1; exit}' "$EVENTS")

CHR_FLAG=()
if [[ "$EVT_FIRST_CONTIG" == chr* && "$BAM_FIRST_CONTIG" != chr* ]]; then
  CHR_FLAG=(--remove-event-chr-prefix)
fi

echo "[INFO] BAM contig example:  $BAM_FIRST_CONTIG"
echo "[INFO] Event contig sample: $EVT_FIRST_CONTIG"
echo "[INFO] Extra chr-flag: ${CHR_FLAG[*]:-(none)}"

# =========================
# Step 1: Identify and create a file with the top 10 most significant events
# =========================
echo "[INFO] Finding top 10 most significant events..."

# The FDR (q-value) is in the second to last column
TOP10_EVENTS_FILE="${OUTDIR}/top10_mxe_events.txt"

# Get the header and then append the sorted top 10 events
head -n 1 "$EVENTS" > "$TOP10_EVENTS_FILE"
tail -n +2 "$EVENTS" | sort -k23,23g | head -n 10 >> "$TOP10_EVENTS_FILE"

echo "[INFO] Created top 10 events file: $TOP10_EVENTS_FILE"

# =========================
# Step 2: Run rmats2sashimiplot on the filtered events
# =========================
LOG="${OUTDIR}/rmats2sashimiplot_mxe_top10.log"
rm -rf "${OUTDIR}/Sashimi_index" "${OUTDIR}/Sashimi_plot" 2>/dev/null || true

rmats2sashimiplot \
  --b1 "$B1" \
  --b2 "$B2" \
  --event-type MXE \
  -e "$TOP10_EVENTS_FILE" \
  "${CHR_FLAG[@]}" \
  --l1 "$L1" \
  --l2 "$L2" \
  --exon_s "$EXON_S" \
  --intron_s "$INTRON_S" \
  -o "$OUTDIR" |& tee "$LOG"

# =========================
# Simple success check
# =========================
if compgen -G "${OUTDIR}/Sashimi_plot/*.pdf" > /dev/null; then
  pdf_n=$(ls "${OUTDIR}/Sashimi_plot"/*.pdf | wc -l | tr -d ' ')
  echo "[OK] ${pdf_n} PDFs generated in ${OUTDIR}/Sashimi_plot."
else
  echo "[ERR] No PDFs found. See log: ${LOG}"
  echo "     Tip: Check your rMATS output for events with a low FDR."
  exit 1
fi