#!bin/bash
export APPDIR=/media/styounes/SData/projects/spatial_gbm/apps/CopyscAT-master
export DATADIR=/media/styounes/SData/projects/spatial_gbm/data/snATAC/
export OUTDIR=/media/styounes/SData/projects/spatial_gbm/analysis/copyscAT/
samples=("4218_hg38" "4250_hg38" "4275_hg38")

mamba activate copyscAT
cd $APPDIR

for sample in "${samples[@]}"; do
    echo "Processing $sample..."
    python3 process_fragment_file.py -i $DATADIR/$sample/outs/fragments.tsv.gz -o $OUTDIR/${sample}_copyscAT_output.tsv -b 1000000 -f 10000 -g $DATADIR/copyscAT_reference/hg38_chrom_sizes.tsv