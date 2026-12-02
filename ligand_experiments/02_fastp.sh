#!/bin/bash

cd /media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/raw_fastq

# Loop through all 12 paired-end samples
for r1 in *_R1.fastq.gz; do
    # Derive the corresponding R2 filename and base sample name
    r2="${r1/_R1.fastq.gz/_R2.fastq.gz}"
    base="${r1/_R1.fastq.gz/}"
    
    echo "Processing sample: ${base}"
    
    echo "Read 1 is: $r1"
    echo "Read 2 is: $r2"
    # Run fastp with default filtering and adapter trimming
    fastp \
      -i "$r1" \
      -I "$r2" \
      -o "../trimmed_fastq/${base}_trimmed_R1.fastq.gz" \
      -O "../trimmed_fastq/${base}_trimmed_R2.fastq.gz" \
      --html "../trimmed_fastq/fastp_reports/${base}_fastp.html" \
      --json "../trimmed_fastq/fastp_reports/${base}_fastp.json"
done
