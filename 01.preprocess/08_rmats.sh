#!/usr/bin/env bash
set -euo pipefail

export PRJ=/mnt/d12b/NSCLC/bulkrna/data
PASS2=$PRJ/03_align/pass2
OUT=$PRJ/06_rmats
LOG=$OUT/logs
mkdir -p "$OUT" "$LOG"

# 1) Build group lists (comma-separated, as rMATS likes)
CTRL=$(ls -1 $PASS2/Tien_Cont*/Aligned.sortedByCoord.out.bam | paste -sd, -)
TRET=$(ls -1 $PASS2/Tien_Zn*/Aligned.sortedByCoord.out.bam   | paste -sd, -)

# Save also as text (one line per group). rMATS accepts inline lists or these files.
echo "$CTRL" > $OUT/b1.txt
echo "$TRET" > $OUT/b2.txt

echo "[INFO] CTRL BAMs: $(cat $OUT/b1.txt)"
echo "[INFO] TREAT BAMs: $(cat $OUT/b2.txt)"

# 2) Strandedness check (from your RSeQC: FIRST strand ≈ use 'fr-firststrand')
#    If your 'alignment_qc.sh' showed FIRST ≈ 90–100%, set FR=fr-firststrand
#    If SECOND, set FR=fr-secondstrand; if unstranded, FR=unstranded
FR=fr-firststrand   # <-- change if RSeQC infer_experiment indicates otherwise
echo "[INFO] Library type for rMATS: $FR"

# 3) Read length: after trimming MINLEN=35, lengths vary; we'll use variable mode.
#    Still provide the nominal pre-trim length (e.g., 75). rMATS uses it for model priors.
READ_LEN=75
echo "[INFO] Nominal read length: $READ_LEN (variable length will be enabled)"

# 4) GTF and output folders
GTF=$PRJ/ref/Homo_sapiens.GRCh38.109.gtf
[[ -f "$GTF" ]] || { echo "[ERROR] GTF not found: $GTF"; exit 1; }

echo "[OK] Prep complete. Lists: $OUT/b1.txt $OUT/b2.txt"
