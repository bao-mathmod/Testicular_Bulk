cd /mnt/d12b/NSCLC/bulkrna/data
mkdir -p 01_fastqc/raw
fastqc -t 8 -o 01_fastqc/raw 00_raw_fastq/*fastq.gz
multiqc -o 01_fastqc 01_fastqc/raw
