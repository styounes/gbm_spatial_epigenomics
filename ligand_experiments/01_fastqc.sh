#!/bin/bash

mamba activate fastqc

cd /media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/raw_fastq

fastqc *.fastq.gz -o fastqc_results/ --threads 16

multiqc fastqc_results/ -o multiqc_report --title "ligand_experiments" --filename "ligand_RNAseq_multiqc.html"
