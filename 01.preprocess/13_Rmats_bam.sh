# Set project root
PRJ=/mnt/d12b/NSCLC/bulkrna/data

# Make comma-separated lists in the correct order
# Corrected ls command for "Cont" samples
ls -1 /mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Cont*/Aligned.sortedByCoord.out.bam > /tmp/b1.list

# Corrected ls command for "Zn" samples
ls -1 /mnt/d12b/NSCLC/bulkrna/data/03_align/pass2/Tien_Zn*/Aligned.sortedByCoord.out.bam > /tmp/b2.list

# (Adjust the globbing if your sample names differ)

# Ensure BAI present (index if missing)
while read -r B; do [[ -f "${B}.bai" ]] || samtools index -@ 8 "$B"; done < /tmp/b1.list
while read -r B; do [[ -f "${B}.bai" ]] || samtools index -@ 8 "$B"; done < /tmp/b2.list

# Export comma-separated strings for rmats2sashimiplot
B1=$(paste -sd, /tmp/b1.list)
B2=$(paste -sd, /tmp/b2.list)
echo "B1=${B1}"
echo "B2=${B2}"