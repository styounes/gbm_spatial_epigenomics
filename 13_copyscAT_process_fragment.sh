export APPDIR=/media/styounes/SData/projects/spatial_gbm/apps/CopyscAT-master
export DATADIR=/media/styounes/SData/projects/spatial_gbm/data/snATAC/spatial_gbm_snATAC_aggr/outs/
export OUTDIR=/media/styounes/SData/projects/spatial_gbm/analysis/copyscAT/

mamba activate copyscAT
cd $APPDIR

python3 process_fragment_file.py -i $DATADIR/fragments.tsv.gz -o $OUTDIR/aggr_copyscAT_output.tsv -b 1000000 -f 1000 -g /media/styounes/SData/projects/spatial_gbm/data/snATAC/copyscAT_reference/hg38_chrom_sizes.tsv