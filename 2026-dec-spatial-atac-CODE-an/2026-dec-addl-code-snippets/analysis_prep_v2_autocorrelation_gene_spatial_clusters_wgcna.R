setwd("~/pseudocells_for_wgcna_varcher/")
library(tidyverse)
library(pheatmap)

#TODO: generate spatial plots
sampleId = "D_1110C"
spatial_coord<-read.csv(paste("~/2024-jun-copyscat-spatial/",sampleId,"/tissue_positions_list.csv",sep=""),header=FALSE)
colnames(spatial_coord)<-c("barcode","blank","x","y","xcoord","ycoord")

#cells = read.csv("~/2024-jul-spatial-atac-nmf-merge/15comps/basis.csv",row.names=1)
#colnames(cells) = str_c(colnames(cells),"_M")
#cellsb = read.csv("~/2024-jul-spatial-atac-nmf-merge/15comps/basis.csv",row.names=1)
#colnames(cellsb) = str_c(colnames(cellsb),"_G")
#cells = cbind(cells,cellsb)
#cells = cells %>% rename(Sample=Sample_M) %>% dplyr::select(-Sample_G)
colnames(cells)
all_samps = unique(cells$Sample)
for (samp in all_samps)
{
  for_image = rownames_to_column(cells %>% dplyr::filter(Sample == samp),var="barcode") %>% mutate(barcode=str_remove(str_remove(barcode,Sample),"_"))
  for_image = inner_join(spatial_coord,for_image,by="barcode")
  for_image = for_image %>% pivot_longer(starts_with("NMF"),names_to="component",values_to="value")
  comp_idents = unique(for_image$component)
  for_image = for_image %>% mutate(component=factor(component,levels=comp_idents))
  for_image = for_image %>% group_by(component) %>% mutate(value=value/max(value))
  library(ggplot2)
  pdf(sprintf("%s_nmf_combined.pdf",samp),width=10,height=8.5)
  print(ggplot(for_image,aes(xcoord,ycoord,color=value)) + geom_point() + scale_color_viridis_c(limits=c(0,1),name="scaled score") + theme_classic() +
    facet_wrap(~component))
  dev.off()
  #TODO: compute Moran's I for all coords for all samps
  #TODO: merge UCSF ATAC data
  #TODO: recompute RNA matrices including LNCRNA and non-coding RNA (check as I have done this previously)
}


load("~/2024-aug-15-voyager-obj.Rdata")
all_samps = unique(spatial_obj_3@colData$sample_id)
#cellularityDir = "~/2024-jun-copyscat-spatial/output_final_jun26/"
#REVISED AUG
cellularityDir = "~/2024-aug-copyscat-revise/aug26/"
max_cellularity = data.frame()
suffix = "chr7_cellularity.tsv"
#suffix = "chrom_counts.tsv"
file.exists(sprintf("%s%s_%s",cellularityDir,str_replace(samp,"D","D"),suffix))
for (samp in all_samps)
{
  if (file.exists(sprintf("%s%s_%s",cellularityDir,str_replace(samp,"D","D"),suffix)))
  {
    cellularity = read.delim(sprintf("%s%s_%s",cellularityDir,str_replace(samp,"D","D"),suffix))
    rownames(cellularity) = str_remove(rownames(cellularity),"[.]1")
    rownames(cellularity) = str_c(samp,rownames(cellularity),sep="_")
    max_cellularity = bind_rows(max_cellularity,cellularity)
  }
}
#archrize
rownames(max_cellularity) = str_remove(str_replace(str_replace(rownames(max_cellularity),"D_","D"),"_","#"),"-1")

features_to_bind = t(spatial_obj_3@assays@data$counts)
library(tidyverse)
idents_for_col= str_c(str_replace(colData(spatial_obj_3)$sample_id,"D_","D"),"#",str_remove(rownames(colData(spatial_obj_3)),"-[0-9]"))
rownames(features_to_bind) = idents_for_col
#add cellularity data to object
spatial_obj_3@colData
#how to add these specific cells
spatial_obj_3@colData
spatial_obj_3@colData
with_cellularity = left_join(rownames_to_column(data.frame(spatial_obj_3@colData),var="bc") %>% mutate(bc=str_remove(bc,"-[0-9]+")) %>% mutate(barcode=sprintf("%s#%s",str_replace(sample_id,"_",""),bc)),
          rownames_to_column(max_cellularity,var="barcode"),by=c("barcode"))
#check that rows are same - they are
nrow(with_cellularity)
nrow(spatial_obj_3@colData)
#spatial_obj_3@colData$cellularity_chr7q = with_cellularity$cellularity_chr7q
#spatial_obj_3@colData$archr_bc = with_cellularity$barcode
plotSpatialFeature(spatial_obj_3,"cellularity_chr7q")
#TODO NEXT: add amplifications as needed
#concat list of amps and add to object
saveRDS(spatial_obj_3,file="~/aug28_updated_spatial_object.rds")
#bind
library(Matrix)
comps_with_cellularity = inner_join(rownames_to_column(data.frame(as.matrix(features_to_bind)),var="barcode"),
           rownames_to_column(max_cellularity,var="barcode"))
comps_with_cellularity = column_to_rownames(comps_with_cellularity,var="barcode")
View(data.frame(cor(comps_with_cellularity)))
comps_cell_cor = data.frame(cor(comps_with_cellularity))
modules_cellularity = rownames_to_column(comps_cell_cor,var="module") %>% dplyr::select(module,cellularity_chr7q) %>% arrange(cellularity_chr7q)
modules_cellularity = modules_cellularity %>% mutate(module=factor(module,levels=unique(modules_cellularity$module)))
modules_cellularity = modules_cellularity %>% mutate(trend=cellularity_chr7q>0)
modules_cellularity = modules_cellularity %>% dplyr::filter(module!="cellularity_chr7q")
save(modules_cellularity)
pdf("modules_vs_cellularity.pdf",width=4,height=5)
ggplot(modules_cellularity,aes(x=module,y=cellularity_chr7q,color=trend)) + geom_point() + geom_segment(aes(x=module,xend=module,yend=cellularity_chr7q,y=0,color=trend)) + coord_flip() + theme_classic() + ylab("Correlation to cellularity (Pearson)") + 
  theme(legend.position="none")
dev.off()
#max_cellularity = 2^max_cellularity
plot(density(comps_with_cellularity$turquoise))
#establish cutoffs
library(AUCell)
source("~/2024-aug-revised-validation/aucell_function.R")
#as(features_to_bind,"aucMatrix")
features_to_bind = t(spatial_obj_3@assays@data$counts)
feature_correlations = cor(as.matrix(features_to_bind))
getFeatureCor = function(featMatrix,modName="salmon")
{
  tmp=rownames_to_column(data.frame(cor=featMatrix[modName,]),
                         var="component")
  tmp = tmp %>% arrange(cor) %>% mutate(isPos=cor>=0)
  tmp = tmp %>% mutate(component=factor(component,levels=tmp$component))  %>% slice_head(n=-1)
  
  return(tmp)
}
pdf("~/all_features_co_correlation_plot.pdf",width=4,height=5.5)
for (compName in rownames(feature_correlations))
{
  salmonPlot = getFeatureCor(feature_correlations,compName)
  print(ggplot(salmonPlot, aes(component,cor,color=isPos)) +
  geom_point() +  geom_segment(aes(x=component,xend=component,y=0,yend=cor,color=isPos)) +
  geom_abline(intercept = 0,slope=0,linetype=2) + coord_flip() +
  theme_classic() + ylab("Correlation (Pearson)") + ggtitle(compName) + xlab("") +
  theme(legend.position="none",text=element_text(color="black"))
  )
}
dev.off()

idents_for_col= str_c(str_replace(colData(spatial_obj_3)$sample_id,"D_","D"),"#",str_remove(rownames(colData(spatial_obj_3)),"-[0-9]"))
rownames(features_to_bind) = idents_for_col

mod_thresholds = data.frame()
pdf("~/autmp.pdf",width=4,height=3)
for (signame in colnames(features_to_bind))
{
  #signame = "brown"
  tmp = t(as.matrix(features_to_bind[,signame]))
  rownames(tmp) = signame
  auThresholds = .auc_assignmnetThreshold_v6(tmp)
  auThresholds$thresholds["Global_k1",][1]
  auThresholds$selected #biggest T
  mod_thresholds = bind_rows(mod_thresholds,data.frame(module=signame,Global_k1=auThresholds$thresholds["Global_k1",][1],selThreshold=auThresholds$selected))
}
dev.off()
#Global_k1 is good but can try that or L_k2
rownames(mod_thresholds)<-NULL
save(mod_thresholds,file="~/wgcna_sig_thresholds_aucell.Rdata")
mod_thresholds$Global_k1
#read translations
#modTrans$mod_semantics
#NOT BAD BUT INCREASE MAXIMA HERE
modMaxes = rownames_to_column(data.frame(comp_max = apply(features_to_bind,2,quantile,0.995)),var="module")
write.table(modMaxes,file="~/modMaxes_wgcna.tsv",row.names=F,col.names=T,quote=F,sep="\t")

binarized = sweep(features_to_bind,1,mod_thresholds$selThreshold,'/')
binarized = binarized>=1
binarized = apply(binarized,2,as.numeric)
colnames(binarized)<-modTrans$mod_semantics
colnames(binarized)<-colnames(features_to_bind)
#THIS SEEMS WONKY
#TRY AGAIN WITH NAMES
#TAKE MAX OF THE TWO
mod_thresholds = mod_thresholds %>% mutate(finalThresh =pmax(Global_k1,selThreshold))
binarized = sweep(t(spatial_obj_3@assays@data$counts),2,mod_thresholds$finalThresh,'-')
binarized = binarized>=0
binarized = apply(binarized,2,as.numeric)
#colnames(binarized)<-modTrans$mod_semantics
colnames(binarized)<-sprintf("SP_%s_bin",colnames(binarized))
pdf("~/binarized_renamed_programs.pdf",width=10,height=7)
pheatmap(binarized[1:10000,])
dev.off()
saveRDS(spatial_obj_3,file="~/aug28_updated_spatial_object.rds")

colData(spatial_obj_3)<- colData(spatial_obj_3)[,!(colnames(colData(spatial_obj_3)) %in% colnames(binarized))]
colData(spatial_obj_3) = cbind(colData(spatial_obj_3),binarized)
rownames(spatial_obj_3)
rownames(spatial_obj_3@elementMetadata)=NULL
spatial_obj_3@elementMetadata = spatial_obj_3@elementMetadata[,0]
#add module annotation names to object
modTrans = read.delim("~/pseudocells_for_wgcna_varcher/module_annotations_aug28.tsv")
spatial_obj_3@elementMetadata$annotation=modTrans$name
rownames(spatial_obj_3@elementMetadata)=modTrans$module
spatial_obj_3@elementMetadata
library(Voyager)
spatial_obj_3@colData
plotSpatialFeature(spatial_obj_3,"sample_id")
i=1
for (modName in colnames(binarized))
{
  print(modName)
  pdf(sprintf("~/binarized_features_%s_%s.pdf",modName,modTrans$name[i]),width=10,height=10)
  print(plotSpatialFeature(spatial_obj_3,modName))
  dev.off()
  i = i + 1
}
#saveRDS(spatial_obj_3,file="~/aug28_updated_spatial_object.rds")
#TODO: add amplifications

#.auc_assignmnetThreshold_v6(
#  aucRow=aucMatrix[gSetName,, drop=FALSE],
#  thrP=thrP,
#  smallestPopPercent=smallestPopPercent,
#  plotHist=plotHist,
#  densAdjust=densAdjust,
#  nBreaks=nBreaks)
#thresholds <- AUCell_exploreThresholds(features_to_bind, plotHist=TRUE)
#thresholds$geneSet1$aucThr

View(comps_with_cellularity %>% mutate(chr7p = chr7p>2.1) %>% group_by(chr7p) %>% summarise_if(is.numeric,list(mean)))
pheatmap(data.frame(cor(comps_with_cellularity %>% dplyr::select(chr7p,chr7q,!starts_with('chr')))))
#nmf correlation by cell
setCors = cor(cells %>% dplyr::select(-Sample))
pdf("motif_cluster_correlation.pdf",width=4.5,height=3.5)
pheatmap(setCors,clustering_method = "ward.D")
dev.off()
#baseline barcodes
barcode_baseline=read.delim("bc50",header=F)
head(barcode_baseline)

tail(spatial_coord)
spatial_coord$barcode
spatial_coord2$barcode
library(Voyager)
library(SpatialFeatureExperiment)
library(SingleCellExperiment)
library(tibble)
library(scran)
library(Matrix)
#iterate samples for autocorrelation
#step 1: generate consensus object of all objects
spatial_obj_3 = NULL
samp="D_0103N"
all_samps = Sys.glob("*_tauc_values.tsv")
all_samps = str_remove(all_samps,"_tauc_values[.]tsv")
for (samp in all_samps)
{
  #coords
  spatial_coord=read.csv(sprintf("~/2024-jul-spatial-atac-nmf-merge/coords/%s_tissue_positions_list.csv",samp),header=F)
  #SPATIAL STUFF
  colnames(spatial_coord)<-c("barcode","blank","x","y","xcoord","ycoord")
  spatial_scores=read.delim(sprintf("%s_tauc_values.tsv",samp))
#samp="D1110N"
  for_image = rownames_to_column(spatial_scores,var="barcode") %>% mutate(barcode=str_remove(str_remove(str_remove(barcode,samp),"[#]"),"-[0-9]+"))
  #for_image = for_image %>% dplyr::filter(Sample == samp)
  #for_image2 = inner_join(spatial_coord,for_image,by="barcode")
  #for_image2 = column_to_rownames(for_image2,var="barcode")
  #for_matrix2=for_image2 %>% dplyr::select(-Sample,-blank,-x,-y,-xcoord,-ycoord)
  for_image = full_join(spatial_coord,for_image %>% mutate(in_tissue=T),by="barcode")
  for_image[is.na(for_image)]=0
  for_image = for_image %>% dplyr::filter(in_tissue==T)
  for_image = for_image %>% mutate(in_tissue=(blank==1))
  #print(nrow(for_image))
  if (nrow(for_image)>700)
  {
  for_matrix=column_to_rownames(for_image %>% dplyr::select(-blank,-x,-y,-xcoord,-ycoord,-in_tissue),var="barcode")
  tmp = SpatialFeatureExperiment(sample_id = samp, assays = list(counts=Matrix(t(for_matrix),sparse = TRUE)),colData=for_image %>% dplyr::select(x,y,in_tissue),spatialCoordsNames=c("x","y"),rowData = colnames(for_matrix),spotDiameter=0.85) 
  if (is.null(spatial_obj_3))
  {
     spatial_obj_3 = tmp
  }
  else
  {
    spatial_obj_3 = cbind(spatial_obj_3,tmp)
  }
  }
}
#Matrix(t(for_matrix),sparse = TRUE)

#CLUSTER CORRELATIOn
load("~/2024-aug-15-voyager-obj.Rdata")
#save(spatial_obj_3,file="~/2024-aug-15-voyager-obj.Rdata")
module_cor_per_spot = cor(t(data.frame(spatial_obj_3@assays@data$counts)))
View(module_cor_per_spot)
pdf("~/per_spot_module_correlations.pdf",width=10,height=10)
pheatmap(module_cor_per_spot,clustering_method="mcquitty")
?hclust
dev.off()
#with imputed zeros#for_image2
#spatial_coord %>% dplyr::select(-blank,-xcoord,-ycoord)
?SpatialFeatureExperiment
library(sf)
library(Voyager)
library(SpatialExperiment)
#define active coordinates
#colCoords = df2sf(for_image2 %>% dplyr::select(x,y),geometryType="POINT",spatialCoordsNames = c("x","y"))
#remove empty pixels
#adapted from https://www.dshkol.com/post/spatially-constrained-clustering-and-regionalization/
spatial_obj_3 <- spatial_obj_3[,colData(spatial_obj_3)$in_tissue]
spatial_obj_3 <- removeEmptySpace(spatial_obj_3)
#do not adjust size factors here
spatial_obj_3 <- logNormCounts(spatial_obj_3,size.factors=rep(1,length(colnames(spatial_obj_3))))
g1 <- findSpatialNeighbors(spatial_obj_3)
#can we manually compute spatially weighted clusters
for (sampName in unique(spatial_obj_3$sample_id))
{
  print(sampName)
  #colData(spatial_obj_3)[colData(spatial_obj_3)$sample_id==sampName,]$clusterAssigns = allFiles$clusterAssigns[allFiles$Sample==sampName]
  #g1 <- findSpatialNeighbors(spatial_obj_3,sample_id = sampName)
  colGraph(spatial_obj_3, "tri2nb",sample_id =sampName) <- g1[[sampName]]
}
#saveRDS(spatial_obj_3,file="~/aug28_updated_spatial_object.rds")
#AUG 01: combine consensus clusters from motifs
files_to_process = Sys.glob("~/2024-jul-spatial-atac-nmf-merge/motif_megaclusters_aug01/*_motifnmf.tsv")
#SM4719_coords_with_spatial_cluster_motifnmf.tsv

#CROSS CORRELATION FOR MOTIFS
tail(f1)
allFiles=data.frame()
for (file1 in files_to_process)
{
  f1=read.delim(file1)
  allFiles = bind_rows(allFiles,cbind(f1,file=file1))
}
allFiles = allFiles %>% mutate(Sample=str_match(file,"[SMD_]+[0-9]+[NC]{0,1}"))
allFiles$clusterAssigns[allFiles$Sample=="SM4218"]
allFiles = allFiles %>% mutate(clusterAssigns = str_c(Sample,clusterAssigns,sep="_"))

colData(spatial_obj_3) = cbind(colData(spatial_obj_3),data.frame(clusterAssigns=1))
colData(spatial_obj_3) = cbind(colData(spatial_obj_3),data.frame(shr=1))
#colData(spatial_obj_3)$shr = 1
colData(spatial_obj_3)$shr = factor(colData(spatial_obj_3)$shr,levels=as.character(seq(1,10,by=1)))
#load spatial graphs
library(concordexR)
library(bluster)
library(scran)
#TEST1
colData(spatial_obj_3)$clusterAssigns = coord_with_cluster$clusterAssigns

for (sampName in unique(spatial_obj_3$sample_id))
{
  print(sampName)
  #colData(spatial_obj_3)[colData(spatial_obj_3)$sample_id==sampName,]$clusterAssigns = allFiles$clusterAssigns[allFiles$Sample==sampName]
  #g1 <- findSpatialNeighbors(spatial_obj_3,sample_id = sampName)
  colGraph(spatial_obj_3, "tri2nb",sample_id =sampName) <- g1[[sampName]]
}
colData(spatial_obj_3)$initClust=factor(colData(spatial_obj_3)$initClust)
colData(spatial_obj_3)$shr=0
for (sampName in unique(spatial_obj_3$sample_id))
{
  trim = spatial_obj_3[,colData(spatial_obj_3)$sample_id==sampName]
  nbc <- calculateConcordex(trim,colData(trim)$initClust,n_neighbors=25,BLUSPARAM=KmeansParam(4),use.spatial = T)
  colData(trim)[["shr"]] <- attr(nbc,"shrs")
  #print(colData(trim)[["shr"]])
  colData(spatial_obj_3)[colData(spatial_obj_3)$sample_id==sampName,]$shr = as.numeric(colData(trim)[["shr"]])
  #colData(spatial_obj_3)$shr = colData(trim)[["shr"]]
}
colData(spatial_obj_3)$shr=factor(colData(spatial_obj_3)$shr)
pdf("concordex_motif_clusters_vwgcna.pdf",width=10,height=10)
plotSpatialFeature(spatial_obj_3,features="shr")
plotSpatialFeature(spatial_obj_3,features="initClust")
plotSpatialFeature(spatial_obj_3,features=c("salmon"))
dev.off()
data_for_export=data.frame(colData(spatial_obj_3))
save(data_for_export,file="merged_all_spatial_with_clust_and_shr.Rdata")
data.frame(t(spatial_obj_3@assays@data$counts))
ccdx_clusters_km5 = data.frame(Sample=colData(spatial_obj_3)$sample_id,ccdx_cluster=colData(spatial_obj_3)$shr,barcode=rownames(colData(spatial_obj_3)))
ccdx_clusters_km5 = cbind.data.frame(ccdx_clusters_km5,data.frame(t(spatial_obj_3@assays@data$counts)))
write.table(ccdx_clusters_km5,file="ccdx_clusters_motif_km5.tsv",row.names=F,col.names=T,sep="\t")

#add consensus
colData(spatial_obj_3)$consensusClust = factor(ccdx_cluster_with_consensus$cluster_group)
pdf("2024-aug-02-cluster-consensus-concordex")
plotSpatialFeature(spatial_obj_3,features="consensusClust")
dev.off()
#OK NEXT
colData(spatial_obj_3)
trim = spatial_obj_3[,colData(spatial_obj_3)$sample_id=="SM4250"]
nbc <- calculateConcordex(trim,colData(trim)$clusterAssigns,n_neighbors=15,BLUSPARAM=KmeansParam(5),use.spatial = T)
?calculateConcordex
colData(trim)[["shr"]] <- attr(nbc,"shrs")
plotSpatialFeature(trim,features="shr")
plotSpatialFeature(trim,features="clusterAssigns")
write.table(file="concordex_temporary_nmf_4_30nn.tsv",spatial_obj_3@colData)
plotSpatialFeature(spatial_obj_3,features="shr")

g1[["SM4218"]]$neighbours
g1[["SM4218"]]$weights
#can you plot neighbour graph
plot(g1[["SM4218"]]$neighbours,coords=coords1)
#neighbourhood graph looks ok
library(spdep)
#leverage skater for spatial clusters
?nbcosts
sampIdTemp = "D1110N"
#https://geodacenter.github.io/tutorials/spatial_cluster/skater.html
sampIdTemp = "SM4218"
tmp1 = as.matrix(spatial_obj_3@assays@data$counts)[,which(colSums(as.matrix(spatial_obj_3@assays@data$counts))>0.5)]
quickClusts = quickCluster(tmp1,min.size=1, d= NA,method="igraph",use.ranks=F)
colData(spatial_obj_3)$initClust[which(colSums(as.matrix(spatial_obj_3@assays@data$counts))>0.5)] = quickClusts
colData(spatial_obj_3)$initClust[is.na(colData(spatial_obj_3)$initClust)]=1
plotSpatialFeature(spatial_obj_3,features="initClust")

for (sampIdTemp in unique(spatial_obj_3$sample_id))
{
  test1_object_matrix=spatial_obj_3@assays@data$logcounts[,spatial_obj_3$sample_id==sampIdTemp]
  coords1 = spatialCoords(spatial_obj_3)[spatial_obj_3$sample_id==sampIdTemp,]
  
  #costs <- nbcosts(g1[[sampIdTemp]]$neighbours, data = t(data.frame(test1_object_matrix)))
  costs <- nbcosts(g1$neighbours, data = t(data.frame(test1_object_matrix)))
  #ct_w <- nb2listw(g1[[sampIdTemp]]$neighbours,costs,style="B")
  ct_w <- nb2listw(g1$neighbours,costs,style="B")
  ct_mst <- mstree(ct_w)
  ?mstree
  #plot(ct_mst,coords1)
  clus10 <- skater(edges = ct_mst[,1:2], data = t(data.frame(test1_object_matrix)), ncuts = 2) #ncuts adjusts # of clusters
  #reintegrate into SpatialExperiment object
  clus10$edges.groups[[5]]$node
  coord_with_cluster = cbind(coords1,data.frame(clusterAssigns=0))
  clus10$groups
  #for (i in 1:length(clus10$edges.groups))
  #{
  #  print(clus10$edges.groups[[i]]$node)
  #  coord_with_cluster$clusterAssigns[clus10$edges.groups[[i]]$node] = i
  #}
  coord_with_cluster$clusterAssigns = clus10$groups
  pdf(sprintf("~/%s_spatial_clusters_gene_wgcna.pdf",sampIdTemp),width=5,height=5)
  print(ggplot(coord_with_cluster %>% mutate(clusterAssigns=factor(clusterAssigns)),aes(x,y,color=clusterAssigns)) + geom_point() + scale_y_reverse())
  dev.off()
  #clus10$edges.groups[[i]]$
  coord_with_nmf = cbind(coord_with_cluster,data.frame(t(data.frame(test1_object_matrix))))
  write.table(coord_with_nmf,file=sprintf("%s_coords_with_spatial_cluster_mergedgene15.tsv",sampIdTemp),quote=F,sep="\t",col.names=T,row.names=T)
  #for_hm <- column_to_rownames(coord_with_nmf %>% group_by(clusterAssigns) %>% summarise(across(starts_with("NMF"),list(mean))) ,
  #                             var="clusterAssigns")
  #pheatmap(for_hm,scale="column",clustering_method = "ward.D")
  #tmpc <- coord_with_nmf %>% group_by(clusterAssigns) %>% summarise(across(starts_with("NMF"),list(mean))) %>%
  #  pivot_longer(starts_with("NMF"),names_to="component",values_to="avg") %>% mutate(clusterAssigns=factor(clusterAssigns))
  
  tmpc2 <- coord_with_nmf %>% group_by(clusterAssigns) %>% # %>% dplyr::select(-x,-y) %>%
    pivot_longer(4:(ncol(coord_with_nmf)),names_to="component",values_to="avg") %>% mutate(clusterAssigns=factor(clusterAssigns))
  #ggplot(tmpc,aes(clusterAssigns,y=avg,fill=component)) + geom_col(position=position_dodge())
  pdf(sprintf("~/%s_spatial_clusters_n_boxplots_gene_new.pdf",sampIdTemp),width=9,height=6.5)
  print(ggplot(tmpc2,aes(x=component,y=avg,fill=component)) + geom_boxplot() + facet_wrap(~clusterAssigns))
  dev.off()
}

ggplot(coord_with_nmf %>% mutate(clusterAssigns=factor(clusterAssigns)),aes(x,y,color=NMF2)) + geom_point()
length(clus10$edges.groups)
#so basically integrate these into spobj
#run through all samps
spatial_obj_3$sample_id=="SM4218"
for (sampName in unique(spatial_obj_3$sample_id))
{
  print(sampName)
  #g1 <- findSpatialNeighbors(spatial_obj_3,sample_id = sampName)
  colGraph(spatial_obj_3, "tri2nb",sample_id =sampName) <- g1[[sampName]]
}
target_features = rownames(spatial_obj_3@assays@data$counts)
spatial_obj_3 <- runMoransI(spatial_obj_3, features = colnames(target_features), BPPARAM = MulticoreParam(2))
#geary.mc
localResults(spatial_obj_3)
rowData(spatial_obj_3)
write.table(file="~/all_samples_moran_I_geary_global_per_component_wgcna.tsv",data.frame(rowData(spatial_obj_3)),
            row.names=T,col.names=T,quote=F,sep="\t")
#backup
saveRDS(spatial_obj_3,file="~/big_voyager_with_morans.rds")
spatial_obj_3<-runUnivariate(spatial_obj_3,features=colnames(for_matrix),type = "geary")
plotRowDataHistogram(spatial_obj_3, sprintf("moran_%s",samp))
rowData(spatial_obj_3)
global_geary_per_component=data.frame(rowData(spatial_obj_3))
global_geary_by_sample=rownames_to_column(data.frame(t(global_geary_per_component %>% dplyr::select(starts_with("geary")))),
                                          var="sample")
#TODO: develop divergent color scale with appropriate center @ 1 for Geary score
pdf("global_geary_c_per_sample_heatmap_motifs.pdf",width=6,height=5)
pheatmap(t(global_geary_per_component %>% dplyr::select(starts_with("geary"))),clustering_method = "ward.D")
dev.off()
write.table(file="all_samples_moran_I_global_per_component_motif.tsv",data.frame(rowData(spatial_obj_3)),
            row.names=T,col.names=T,quote=F,sep="\t")
global_moran_per_component=data.frame(rowData(spatial_obj_3))
global_moran_by_sample=rownames_to_column(data.frame(t(global_moran_per_component %>% dplyr::select(starts_with("moran")))),
                   var="sample")
global_moran_by_sample <- global_moran_by_sample %>% mutate(sample=str_remove(sample,"moran_"))
global_moran_by_sample_long <- global_moran_by_sample %>% pivot_longer(starts_with("NMF"),names_to="component",values_to="moranI")
global_moran_by_sample_long <- global_moran_by_sample_long %>% mutate(component=factor(component,levels=unique(global_moran_by_sample_long$component)))
pdf("global_moran_per_component_motifs.pdf",width=5,height=3)
ggplot(global_moran_by_sample_long,aes(component,moranI)) + geom_boxplot() + theme_classic() +
  theme(axis.text.x = element_text(angle=90,hjust=1,vjust=0.5)) + xlab("")
dev.off()
ggplot(global_moran_by_sample_long,aes(component,moranI)) + geom_point()
pdf("global_moran_i_per_sample_heatmap_wgcna.pdf",width=6,height=5)
pheatmap(t(global_moran_per_component %>% dplyr::select(starts_with("moran"))),clustering_method = "ward.D")
dev.off()

spatial_obj_3 <- runUnivariate(spatial_obj_3, type = "localmoran", features = target_features,
                                     colGraphName = "tri2nb", swap_rownames = "symbol",name = "moranI")
#correlogram for plotting features together
#spatial_obj_3 <- runUnivariate(spatial_obj_3,type="sp.correlogram",c("blue","salmon"),colGraphName = "tri2nb",order=10)
#spatial_obj_3 <- runUnivariate(spatial_obj_3,type="variogram",colnames(for_matrix),model="Ste")
#plotVariogram(spatial_obj_3,c("blue","salmon","sienna3","floralwhite"),name="variogram")
#cluster variances of components to assess scale of organization
clusts <- clusterVariograms(spatial_obj_3, target_features, BLUSPARAM = HclustParam())
plotCorrelogram(spatial_obj_3,target_features)
plotVariogram(spatial_obj_3, target_features, color_by = clusts, group = "feature", use_lty = FALSE,
              show_np = FALSE)
#ranges of spatial autocorrelation
#clusts |> 
#  group_by(cluster) |> 
##  slice_head(n = 1) |> 
#  pull(feature)
#plotSpatialFeature(spatial_obj_3,features=c("blue","greenyellow","floralwhite"))
#check what swap_rownames does
for (targetCol in rownames(spatial_obj_3))
{
  pdf(sprintf("sall_samps_wgcna_moran_i_%s.pdf",targetCol),width=10,height=10)
  print(plotLocalResult(spatial_obj_3, "moranI", features = targetCol, 
                        colGeometryName = "spotPoly",divergent = TRUE,
                        diverge_center = 0, 
                        color = "black", #swap_rownames = "symbol",
                        linewidth = 0.1))
  dev.off()
}

for (sampName in unique(spatial_obj_3$sample_id))
{
  pdf(sprintf("all_motif_nmf_moran_i_%s.pdf",sampName),width=2.5,height=2.5)
  for (spatialFeat in rownames(spatial_obj_3))
  {
  print(plotLocalResult(spatial_obj_3, "moranI", features = spatialFeat, 
                        sample_id = sampName,
                        colGeometryName = "spotPoly",divergent = TRUE,
                        diverge_center = 0, 
                        color = "black", #swap_rownames = "symbol",
                        linewidth = 0.1))
  }
  dev.off()
}
dev.off()
#raw data for saving
localResults(spatial_obj_3)[[1]]

?SpatialFeatureExperiment
#reducedDim shows localC_perm
#?removeEmptySpace
??removeEmptySpace
#TO ADD
## Only keep spots on tissue
#sfe <- sfe[, colData(sfe)$in_tissue]
# Move the coordinates of the tissue
#sfe <- removeEmptySpace(sfe)
colnames(spatial_obj_voyager)

spatial_obj_voyager <- logNormCounts(spatial_obj_voyager)
#TODO: quality control bad spots
g1 <- findSpatialNeighbors(spatial_obj_voyager)
#DO I NEED ROW OR COLUMN NEIGHBOURS
?findSpatialNeighbors
spatialGraphs(spatial_obj_voyager,MARGIN=2L,sample_id=samp) <- list(tri2nb = g1)
#colGraph(spatial_obj_voyager,sample_id = "D1110N") <- list(tri2nb = g1)
#g1_b <- findSpatialNeighbors(spatial_obj_voyager,style="B")
#colGraph(spatial_obj_voyager) <- list(tri2nb=g1,tri2nb_b=g1_b)
colGraph(spatial_obj_voyager, "tri2nb") <- g1
?colGraph(spatial_obj_voyager)
#spatialGraph(spatial_obj_voyager,"tri2nb_b",MARGIN=2L)
library(BiocParallel)
listSFEMethods(variate = "uni", scope = "global")
listSFEMethods(variate = "multi", scope = "local")
#this is global autocorrelation (Moran I) for all components
#can compute across all samples and plot into a value
spatial_obj_voyager <- runMoransI(spatial_obj_voyager, features = colnames(for_matrix), BPPARAM = MulticoreParam(2))
plotRowDataHistogram(spatial_obj_voyager, sprintf("moran_%s",samp))
rowData(sfe_tissue)
#sfe_tissue <- (spatial_obj_voyager, features = colnames(for_matrix), BPPARAM = MulticoreParam(2))

spatial_obj_voyager <- runMultivariate(spatial_obj_voyager, type="localC_perm_multi", BPPARAM = MulticoreParam(2))
#sfe_tissue <- colDataUnivariate(sfe_tissue,features=c("NMF1","NMF2","NMF3"),type="geary")
spatial_obj_voyager <- runUnivariate(spatial_obj_voyager, type = "localmoran", features = colnames(for_matrix),
                            colGraphName = "tri2nb", swap_rownames = "symbol",name = "moranI")
names(reducedDim(spatial_obj_voyager, "localC_perm_multi"))
colFeatureData(sfe_tissue)
#global moran I for components
rowData(spatial_obj_voyager)
#locresult
localResults(spatial_obj_voyager)
localResults(spatial_obj_voyager)[[1]]
colData(spatial_obj_voyager)
plotLocalResult(spatial_obj_voyager, "localC_perm_multi", c(1),
                colGeometryName = "spotPoly",
                #swap_rownames = "symbol", color = "black",
                linewidth = 0.1)
#fixie
pdf("all_samps_nmf_moran_i.pdf",width=5,height=5)
for (targetCol in rownames(spatial_obj_3))
{
    print(plotLocalResult(spatial_obj_3, "moranI", features = targetCol, 
                colGeometryName = "spotPoly",divergent = TRUE,
                diverge_center = 0, 
                 color = "black", #swap_rownames = "symbol",
                linewidth = 0.1))
}
dev.off()
plotSpatialFeature(spatial_obj_3,features="NMF2_M",swap_rownames="symbol",color="black",linewidth=0.2)
#?plotLocalResult
#plotSpatialFeature(sfe_tissue, features = "NMF2",
#                   swap_rownames = "symbol",color = "black",
#                   linewidth = 0.3)

