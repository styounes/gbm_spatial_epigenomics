export PATH=/media/styounes/WData/Bioinformatics/apps/cellranger-atac-2.1.0/bin:$PATH
export DATADIR=/media/styounes/SData/projects/spatial_gbm/data/snATAC
export REFDIR=/media/styounes/WData/Bioinformatics/reference/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/

cd $DATADIR

cellranger-atac aggr  --id=spatial_gbm_snATAC_aggr --csv=cellranger_aggr.csv --reference=$REFDIR --localcores=28