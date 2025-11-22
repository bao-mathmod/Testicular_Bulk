#!/usr/bin/env bash
set -euo pipefail

# ====== Activate your conda env that has rMATS 4.3.0 ======
# If you're already in it, this is a no-op.
# conda activate rmats

# ====== Project layout ======
export PRJ=/mnt/d12b/NSCLC/bulkrna/data
OUTROOT=$PRJ/06_rmats
mkdir -p "$OUTROOT"

# Inputs prepared by 08_rmats_prep.sh
B1=$OUTROOT/b1.txt            # one line, comma-separated BAMs for Control
B2=$OUTROOT/b2.txt            # one line, comma-separated BAMs for Treatment
GTF=$PRJ/ref/Homo_sapiens.GRCh38.109.gtf

# ---- sanity checks ----
[[ -s "$B1" ]] || { echo "[ERROR] $B1 missing/empty"; exit 1; }
[[ -s "$B2" ]] || { echo "[ERROR] $B2 missing/empty"; exit 1; }
[[ -f "$GTF" ]] || { echo "[ERROR] GTF not found: $GTF"; exit 1; }

# ====== Library & read settings ======
# Set according to RSeQC infer_experiment:
LIBTYPE=fr-firststrand      # fr-unstranded | fr-firststrand | fr-secondstrand
READ_LEN=75                 # nominal pre-trim length
THREADS=16                  # CPU threads (prep + post). Use --tstat to split if you like.

# ====== Output dirs ======
STAMP=$(date +%Y%m%d_%H%M%S)
OD=$OUTROOT/out_$STAMP
TMP=$OUTROOT/tmp_$STAMP
mkdir -p "$OD" "$TMP"

echo "[INFO] rMATS 4.3.0 run"
echo "[INFO]   b1: $B1"
echo "[INFO]   b2: $B2"
echo "[INFO]   gtf: $GTF"
echo "[INFO]   libType: $LIBTYPE"
echo "[INFO]   readLength: $READ_LEN (variable-read-length enabled)"
echo "[INFO]   od: $OD"
echo "[INFO]   tmp: $TMP"

# ====== Run rMATS ======
# Notes for 4.3.0:
# - --b1/--b2 take *file paths* to comma-separated BAM lists
# - --novelSS and --variable-read-length are flags (no value)
# - -t defaults to paired (your data are paired-end)
# - Use --paired-stats ONLY for true paired designs (same subject pre/post); not your case
# - Consider --individual-counts to get per-sample columns (useful for QC)
rmats.py \
  --b1 "$B1" \
  --b2 "$B2" \
  --gtf "$GTF" \
  --od  "$OD" \
  --tmp "$TMP" \
  -t paired \
  --libType "$LIBTYPE" \
  --readLength "$READ_LEN" \
  --variable-read-length \
  --novelSS \
  --nthread "$THREADS" \
  --cstat 0.0001 \
  --individual-counts \
  > "$OD/rmats.run.log" 2>&1

echo "[OK] rMATS finished."
echo "     Results: $OD"
echo "     Key files: {SE,A5SS,A3SS,RI,MXE}.MATS.{JC,JCEC}.txt, fromGTF.*, summary.txt"
