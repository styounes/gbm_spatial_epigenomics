#!/bin/bash

salmon_dir=/media/styounes/WData/reference/hg38/Salmon/salmon_index

mamba activate salmon

cd /media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/

# Create the main output directory for Salmon results
mkdir -p ./salmon_quant

# Loop through the trimmed R1 files in the trimmed directory
for r1 in ./trimmed_fastq/*_trimmed_R1.fastq.gz; do
    # Derive the matching R2 path
    r2="${r1/_trimmed_R1.fastq.gz/_trimmed_R2.fastq.gz}"
    
    # Extract just the clean sample name (e.g., GSC16_BMP7_1)
    base=$(basename "$r1" _trimmed_R1.fastq.gz)
    
    echo "Quantifying sample: ${base}"
    echo "Read 1 is: $r1"
    echo "Read 2 is: $r2"
    
    # Run Salmon quantification
    salmon quant \
      -i $salmon_dir \
      -l A \
      -1 "$r1" \
      -2 "$r2" \
      -p 28 \
      --validateMappings \
      -o "./salmon_quant/${base}_quant"
done
