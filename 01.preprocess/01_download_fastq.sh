# === Choose a project root ===
export PRJ=/mnt/d12b/NSCLC/bulkrna/data
mkdir -p $PRJ/{raw_data,00_raw_fastq,01_fastqc,02_trimmed,03_align/pass1,03_align/pass2,04_qc,05_counts,ref,logs}

# === Tools you need on PATH (via conda or modules) ===
# mamba install -c bioconda gdown fastqc multiqc fastp star samtools subread rseqc ucsc-gtftogenepred ucsc-genepredtobed picard

cd $PRJ

# ----- Control -----
# gdown 1-xc2YYm_qfy6vzKQ585sy0WkV-sYiOyB -O raw_data/ && \
# gdown 1BzTKma83xLec5BQ5Jk9gLmHbpz6wBjOh -O raw_data/ && \
# gdown 1asb0W-yF8OO_znkOWNtQ_d6DYymRxdUs -O raw_data/ && \
# gdown 1JR0cgTKJdEvAR06-iQc5hTE4QWBSvdIb -O raw_data/ && \
# gdown 1rQ0Z9t5S8ZocKLAySszorAgzFCxwmpq5 -O raw_data/ && \
# gdown 1SGy4BWRwdtr8TOZSFTvzarAuuHhWQd1c -O raw_data/

# ----- Treatment -----
#gdown 1MbAcgotnkoIiH7Nkvym6uHBQaWpvbomr -O raw_data/ &&
#gdown 1uqyuQqeeXtXGqzrwiCbb9q3r_fF4R8dX -O raw_data/ &&
#gdown 1qORjkugohLvtNT8gjAX6ANZD5U_LTNOa -O raw_data/ &&
#gdown 12nrROJ-CDX3tnm5T8PDgaQhuQ2NtlP3i -O raw_data/ &&
#gdown 1kRSXKR5Iiup9a-njIhoAqMo08ONZYOnb -O raw_data/ &&
gdown 1maCZdywgkAroB2jWCuTSIWNTcozMZX8V -O raw_data/

# Extract if any tar/zip present; otherwise just move .fastq.gz
find raw_data -type f -name "*.tar.gz" -exec tar -xzvf {} -C raw_data \;
find raw_data -type f -name "*.zip"    -exec unzip -d raw_data {} \;

# Move all fastqs into 00_raw_fastq
find raw_data -type f -name "*.fastq.gz" -exec mv {} 00_raw_fastq/ \;

# Quick inventory
ls -1 00_raw_fastq | wc -l

cd $PRJ/00_raw_fastq

# Build sample IDs from filenames; adjust the pattern if needed.
ls *_R1*.fastq.gz | sed -E 's/_R1[^/]*\.fastq\.gz$//' | sort -u > samples.txt