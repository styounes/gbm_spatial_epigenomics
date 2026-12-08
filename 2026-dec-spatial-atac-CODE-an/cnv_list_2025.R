setwd("/work/nikolic_lab/ana")
inputDir="/work/nikolic_lab/ana/2024-jan-spatial-copyscat/"
library(CopyscAT)
source("2024-jun-spatial-cnv/copyscat_spatial.R")
initialiseEnvironment(genomeFile="~/hg38_chrom_sizes.tsv",
                      cytobandFile="~/hg38_1e+06_cytoband_densities_granges.tsv",
                      cpgFile="~/hg38_1e+06_cpg_densities.tsv",
                      binSize=1e6,
                      minFrags=1e4,
                      cellSuffix=c("-1","-2"),
                      lowerTrim=0.15,
                      upperTrim=0.85)

library(tidyverse)
#fragment loc
#../2024-jan-spatial-copyscat/
spatialCoordDir = "/work/nikolic_lab/ana/spatial_atac/"
targetFiles = list.files("/work/nikolic_lab/ana/2024-jan-spatial-copyscat/",pattern = "*_frags.tsv")
targetSamples = str_match(targetFiles,"[SMD]+[_]{0,1}[0-9]+[CN]{0,1}")
coords_dir = "/work/nikolic_lab/ana/2024-jun-spatial-cnv/coords"
#run D1319 separate since it's an odd one ? oligo
print(targetSamples)
#targetSamplesFinal = targetSamples[!str_detect(targetSamples,"^D_10") & !str_detect(targetSamples,"^D_01")]
targetSamplesFinal = targetSamples[!str_detect(targetSamples,"^D_10")]
targetSamples = targetSamplesFinal
#samps2 = targetSamples[str_detect(targetSamples,"^D")]
#samps2 = c(str_c(samps2,"N"),str_c(samps2,"C"))
#print(samps2)
#targetSamplesFinal = c(samps2,targetSamplesFinal)
#targetSamplesFinal = targetSamplesFinal[1]
#currentSamp = "D1319"
for (currentSamp in targetSamples)
{
setOutputFile("/work/nikolic_lab/ana/2024-jun-spatial-cnv/output",currentSamp)
scData<-readInputTable(sprintf("%s%s_fragments_frags.tsv",inputDir,currentSamp))
#scData<-scDataSamp
library(limma)
library(edgeR)
#exclude poor Q samps
if (nrow(scData)<550) next

#load coords
spatial_coord<-read.csv(sprintf("%s/%s_tissue_positions_list.csv",coords_dir,currentSamp),header=FALSE)
colnames(spatial_coord)<-c("barcode","blank","x","y","xcoord","ycoord")

#scData_k_norm <- normalizeMatrixN(scData,logNorm = FALSE,maxZero=2000,imputeZeros = FALSE,blacklistProp = 0.8,blacklistCutoff=250,dividingFactor=1,upperFilterQuantile = 0.995,cpmNorm=F)
scData_k_norm <- normalizeMatrixN(scData,logNorm = FALSE,maxZero=2500,imputeZeros = F,blacklistProp = 0.85,blacklistCutoff=800,dividingFactor=1,upperFilterQuantile = 0.995,cpmNorm = FALSE,spatialCoord = spatial_coord) #better if drop top off
#changed upper quantile threshold to 0.99 from 0.95
#when using your own data, please make sure you don't have any excess / alt chromosomes
summaryFunction<-cutAverage
library(ggplot2)

#test123 = summariseSpatialData(scData_k_norm,rawMatrix=scData,meanThreshold=0.55,cpgThreshold = 200)
#test123 = summariseSpatialData(scData_k_norm,rawMatrix=scData,meanThreshold=0.50,cpgThreshold = 200,cnvFactor = 0.7,makeHeatmap=F,middleBound = 0.45,contractLevel=1.5)
#test123 = summariseSpatialData(scData_k_norm,rawMatrix=scData,meanThreshold=0.60,cpgThreshold = 200,cnvFactor = 0,makeHeatmap=F,middleBound = 0.50,contractLevel=1.1,pseudocount=100,madThreshold=0.3)
test123 = summariseSpatialData(scData_k_norm,rawMatrix=scData,meanThreshold=0.60,cpgThreshold = 200,cnvFactor = 0,makeHeatmap=F,middleBound = 0.60,expandLevel=3.5,pseudocount=1000,madThreshold = 0.6,
                               madConstant = 1,shrinkageFactor = 0.15) #from 0.8

#TODO: test CpG threshold to see if we can minimize zeros
#TEST EFFECTS OF DIFFERENT CUTAVG PARAMS for trimming
write.table(test123$chromMatrix,file=sprintf("%s%s_chrom_counts.tsv",scCNVCaller$locPrefix,scCNVCaller$outPrefix),sep="\t",quote=F,col.names=T,row.names=T)
#winsorization is suboptimal as it loses extrema such as EGFR amp

makeSpatialCnvPlot <- function(positionFile,segmentData,segmentName,scaleMax=3.5)
{
  if (segmentName %in% colnames(segmentData))
  {
     spatial_coord<-read.csv(positionFile,header=FALSE)
     colnames(spatial_coord)<-c("barcode","blank","x","y","xcoord","ycoord")
     spatial_plot = left_join(spatial_coord,
                           rownames_to_column(data.frame(segmentData),var="barcode") %>% mutate(barcode=str_remove(barcode,"[-.]1")),
                           by="barcode") %>% dplyr::filter(blank==1)
     plot1 = ggplot(spatial_plot,aes(x,y,color=.data[[segmentName]])) + geom_point(shape=15,size=2.0) + coord_fixed() + scale_y_reverse() + scale_color_gradient2(midpoint = 2,low = muted("blue"),high=muted("red"),limits=c(0.5,scaleMax),oob = scales::squish) + theme_classic() +
    theme(axis.line.x = element_blank(),axis.line.y = element_blank(),
          axis.ticks = element_blank(),axis.text = element_blank()) + 
    ylab("") + xlab("")
    return(plot1)
  }
  return(0) 
}

#dev.off()
print(sprintf("%s/%s_tissue_positions_list.csv",coords_dir,currentSamp))
pdf(sprintf("%s_key_cnv.pdf",currentSamp),width=5.5,height=4.5)
print(makeSpatialCnvPlot(sprintf("%s/%s_tissue_positions_list.csv",coords_dir,currentSamp),test123$chromMatrix,"chr7q"))
print(makeSpatialCnvPlot(sprintf("%s/%s_tissue_positions_list.csv",coords_dir,currentSamp),test123$chromMatrix,"chr7p"))

print(makeSpatialCnvPlot(sprintf("%s/%s_tissue_positions_list.csv",coords_dir,currentSamp),test123$chromMatrix,"chr10p"))
print(makeSpatialCnvPlot(sprintf("%s/%s_tissue_positions_list.csv",coords_dir,currentSamp),test123$chromMatrix,"chr10q"))
print(makeSpatialCnvPlot(sprintf("%s/%s_tissue_positions_list.csv",coords_dir,currentSamp),test123$chromMatrix,"chr2q"))
print(makeSpatialCnvPlot(sprintf("%s/%s_tissue_positions_list.csv",coords_dir,currentSamp),test123$chromMatrix,"chr3p"))
dev.off()

#0.05 and 0.95 seems superior actually

#TODO: troubleshoot below for low purity samples
#lambda threshold for not found 
#chr1p_segLoss = estimateSpotCopyNumberBySeg(test123$perCell,quantileProb=0.45,spatial_coord,normalizedSegments = test123$normalizedSegs, segmentChoice=chromSets[1,],numSpots=1.2e3,segmentMeans=test123$segmentMeans)
#D1319
#chr1p_segLoss = estimateSpotCopyNumberBySeg(test123$perCell,quantileProb=0.45,spatial_coord,normalizedSegments = test123$normalizedSegs, segmentChoice=chromSets[2,],numSpots=2.0e3,segmentMeans=test123$segmentMeans,nComponents=3)
#D1317
#chr7_egfr = estimateSpotCopyNumberBySeg(test123$perCell,quantileProb=0.45,spatial_coord,normalizedSegments = test123$normalizedSegs, segmentChoice=chromSets[30,],numSpots=1.2e3,segmentMeans=test123$segmentMeans,segmentMax=40)

#D1315
#chr7_egfr = estimateSpotCopyNumberBySeg(test123$perCell,quantileProb=0.45,spatial_coord,normalizedSegments = test123$normalizedSegs, segmentChoice=chromSets[32,],numSpots=2.0e3,segmentMeans=test123$segmentMeans,segmentMax=40,nComponents = 3)
#chr4_pdgfr = estimateSpotCopyNumberBySeg(test123$perCell,quantileProb=0.45,spatial_coord,normalizedSegments = test123$normalizedSegs, segmentChoice=chromSets[17,],numSpots=1.2e3,segmentMeans=test123$segmentMeans,segmentMax=40)
#egfr_vs_pdgfr = data.frame(egfr=chr7_egfr$rawValues,pdgfr=chr4_pdgfr$rawValues)
#pdf("~/D1319_pdgfr_vs_egfr_amp_copies.pdf",width=5,height=5)
#ggplot(egfr_vs_pdgfr,aes(egfr,pdgfr)) + geom_point() + theme_classic()
#dev.off()
if (ncol(test123$perCell)>1100)
{
	if ("chr7q" %in% colnames(test123$chromMatrix))
	{
	cellularityResults_7q = estimateSpotCopyNumberV2(normalizedSegments=test123$chromMatrix,quantileProb = 0.45, spatial_coord,segmentChoice="chr7q", numSpots = 1.2e3,numComponents=3,estimatedCellularity=0.60)
	cellularityResults_7qh = estimateSpotCopyNumberV2(normalizedSegments=test123$chromMatrix,quantileProb = 0.45, spatial_coord,segmentChoice="chr7q", numSpots = 0.6e3,numComponents=3,estimatedCellularity=0.85)
write.table(data.frame(cellularity_chr7q=cellularityResults_7q$estimatedCellularity), file = sprintf("%s%s_chr7_cellularity.tsv",scCNVCaller$locPrefix,scCNVCaller$outPrefix),quote=F,col.names=T,row.names=T,sep="\t")
write.table(data.frame(cellularity_chr7q=cellularityResults_7qh$estimatedCellularity), file = sprintf("%s%s_chr7_cellularity_hi.tsv",scCNVCaller$locPrefix,scCNVCaller$outPrefix),quote=F,col.names=T,row.names=T,sep="\t")
	}
	if ("chr7p" %in% colnames(test123$chromMatrix))
	{
	cellularityResults_7p = estimateSpotCopyNumberV2(normalizedSegments=test123$chromMatrix,quantileProb = 0.45, spatial_coord,segmentChoice="chr7p", numSpots = 0.2e3,numComponents=3,estimatedCellularity=0.60)
write.table(data.frame(cellularity_chr7p=cellularityResults_7p$estimatedCellularity), file = sprintf("%s%s_chr7p_cellularity_hi.tsv",scCNVCaller$locPrefix,scCNVCaller$outPrefix),quote=F,col.names=T,row.names=T,sep="\t")
	}

}

#for D1315 this seems to correlate to cellularity
#pdf(sprintf("%s%s_cluster_chr7_cellularity.pdf",scCNVCaller$locPrefix,scCNVCaller$outPrefix),width=3.5,height=3.5)
#clusters_and_chr7_cellularity = bind_cols(data.frame(cluster=nmfClusterInfo$clusterNmf),data.frame(cellularity=cellularityResults_7q$estimatedCellularity))
#print(ggplot(clusters_and_chr7_cellularity %>% mutate(cluster=factor(cluster)),aes(x=cluster,y=cellularity)) + geom_boxplot())
#clusters_and_chr7_cellularity = bind_cols(data.frame(cluster=nmfBySegment$clusterNmf),data.frame(cellularity=cellularityResults_7q$estimatedCellularity))
#print(ggplot(clusters_and_chr7_cellularity %>% mutate(cluster=factor(cluster)),aes(x=cluster,y=cellularity)) + geom_boxplot())
#dev.off()
#clusters_and_chr10_cellularity = bind_cols(data.frame(cluster=nmfBySegment$clusterNmf),data.frame(cellularity=cellularityResults_10q$estimatedCellularity))
#pdf(sprintf("%s%s_cluster_chr10_cellularity.pdf",scCNVCaller$locPrefix,scCNVCaller$outPrefix),width=3.5,height=3.5)
##for D1315 this seems to correlate to cellularity
#print(ggplot(clusters_and_chr10_cellularity %>% mutate(cluster=factor(cluster)),aes(x=cluster,y=cellularity)) + geom_boxplot())
#dev.off()
#FOR NORMAL CELLS 1e3 spots and 0.3 quantile prob seems strongest
}
