#!/bin/bash

mamba activate salmon

gencode_dir=/media/styounes/WData/reference/hg38/GENCODE
hg38_dir=/media/styounes/WData/reference/hg38

cd /media/styounes/WData/reference/hg38/

grep "^>" hg38.fa | cut -d " " -f 1 | sed -e 's/>//g' > ./Salmon/decoys.txt
cat $gencode_dir/gencode.v49.transcripts.fa $hg38_dir/hg38.fa > ./Salmon/hg38_gentrome.fa

cd ./Salmon

gzip hg38_gentrome.fa

salmon index -t hg38_gentrome.fa.gz -d decoys.txt -p 16 -i salmon_index --gencode
