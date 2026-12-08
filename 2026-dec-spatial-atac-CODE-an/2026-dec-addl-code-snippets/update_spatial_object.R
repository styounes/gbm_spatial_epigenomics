library(Matrix)
library(tidyverse)
library(Voyager)
library(SpatialFeatureExperiment)
library(SingleCellExperiment)
library(tibble)
library(scran)
library(bluster)
library(Matrix)
setwd("~/pseudocells_for_wgcna_varcher/")
#UPDATE TAUC VALUES
spatial_obj_3 = NULL
samp="D_0103N"
all_samps = Sys.glob("*_tauc_values.tsv")
all_samps = str_remove(all_samps,"_tauc_values[.]tsv")
#remove SM4719
all_samps = all_samps[!(all_samps=="SM4719")]
#TODO OCT 20 check whether this truncates tissues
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
#GENERATE INITIAL CLEANUP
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
plot(colGraph(spatial_obj_3,sample_id="D_1027C"),coords=data.frame(spatial_obj_3@int_colData$spatialCoords[spatial_obj_3$sample_id=="D_1027C",]))


##ADD CELLULARITY METRIX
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
spatial_obj_3@colData$cellularity_chr7q = with_cellularity$cellularity_chr7q
spatial_obj_3@colData$archr_bc = with_cellularity$barcode

##ADD AMPLIFICATIONS
#cellularityDir = "~/2024-jun-copyscat-spatial/output_final_jun26/"
cellularityDir = "/Users/ananikolic/2024-aug-copyscat-revise/aug26/"
suffix = "segment_list_by_logratio.tsv"
max_cellularity = data.frame()
#suffix = "chr7_cellularity.tsv"
#suffix = "chrom_counts.tsv"
samp="D_1110C"
samp="SM4548"
for (samp in unique(allAmps$sample))
{
  cellularity = read.delim(sprintf("%s%s_%s",cellularityDir,str_replace(samp,"D","D"),suffix))
  cellularity = cellularity %>% dplyr::select(contains(allAmps$amps[allAmps$sample==samp]))
  cellularity = cellularity %>% mutate(Sample=samp)
  rownames(cellularity) = str_remove(rownames(cellularity),"[.]1")
  rownames(cellularity) = str_c(samp,rownames(cellularity),sep="_")
  #check if annotated if not add anno
  #if (str_detect(rownames(cellularity)[1],"^[AGCT]"))
  #{
  #add annotation
  #  rownames(cellularity) = str_c(str_replace(samp,"D_","D"),"_",rownames(cellularity))
  #}
  max_cellularity = bind_rows(max_cellularity,cellularity)
}
#combine cols for EGFR
colnames(max_cellularity)[str_detect(colnames(max_cellularity),"chr7p")]
#remove edge case
max_cellularity[is.na(max_cellularity)]<-2
egfrMax = rowMax(as.matrix(max_cellularity %>% dplyr::select(contains(colnames(max_cellularity)[str_detect(colnames(max_cellularity),"chr7p")][1:3]))))
max_cellularity = max_cellularity %>% dplyr::select(-contains(colnames(max_cellularity)[str_detect(colnames(max_cellularity),"chr7p")])) %>% mutate(egfr=egfrMax)
#max_cellularity = 2^max_cellularity
max_cellularity = rownames_to_column(max_cellularity,var="barcode") %>% mutate(Sample = str_match(barcode,"[SMD_]+[0-9NC]+"))
max_cellularity = max_cellularity %>% dplyr::rename(pdgfr=chr4q_52000000_67000000,mdm2=chr12q_56000000_75000000)
max_cellularity = max_cellularity %>% mutate(barcode=str_replace(str_remove(barcode,"-[0-9]$"),"D_","D"))
max_cellularity = max_cellularity %>% mutate(barcode=str_replace(barcode,"_","#"))
colnames(colData(spatial_obj_3))
#add this code to the big spatial object
colnames(colData(spatial_obj_3))
#colData(spatial_obj_3) = colData(spatial_obj_3)[,1:49]
#which(!is.na(amplification_stats$egfr))
amplification_stats = left_join(data.frame(colData(spatial_obj_3)),max_cellularity_amp,by=c("archr_bc"="barcode"))
colData(spatial_obj_3) = cbind(colData(spatial_obj_3),amplification_stats %>% dplyr::select(colnames(max_cellularity_amp)[3:ncol(max_cellularity_amp)]))
#plotSpatialFeature(spatial_obj_3,features="white",sample_id = "SM4548")
#saveRDS(spatial_obj_3,file="~/oct20_updated_spatial_object_amps.rds")
spatial_obj_3 = readRDS("~/oct20_updated_spatial_object_amps.rds")

#DEC 16 analyses
#generate averages of each module for each sample
library(Matrix)
#link modules and annotation
spot_annotations_all = read.csv("~/2024-nov-svg/spot_annotation_spatial.csv")
sig_scores_for_anno = rownames_to_column(cbind.data.frame(t(as.matrix(spatial_obj_3@assays@data$counts)),sample_id=spatial_obj_3$sample_id),var="X") %>% 
  mutate(X=str_remove(str_remove(X,"^[^#]+#"),"-[0-9]+$")) %>% mutate(X=sprintf("%s#%s",sample_id,X))
sig_annotation = inner_join(sig_scores_for_anno,spot_annotations_all)
colnames(sig_annotation) = str_replace(colnames(sig_annotation),pattern = "X186",replacement = "SP")
pdf("~/modules_spatial_annotation.pdf",width=3.0,height=2.5)
for (module in colnames(sig_annotation)[2:ncol(sig_annotation)])
{
  print(ggplot(sig_annotation %>% dplyr::select(.data[[module]],spot_annotation) %>% group_by(spot_annotation),aes(spot_annotation,.data[[module]],fill=spot_annotation)) + geom_violin(scale="width") + theme_classic() +
        theme(legend.position="none",axis.text.x=element_text(angle=90,hjust=1,vjust=0.5)) +
          scale_fill_brewer(palette="Set2") + xlab("")
  )
}
dev.off()
ggplot(sig_annotation %>% group_by(spot_annotation),aes(spot_annotation,SP_greenyellow)) + geom_violin(scale="width")
ggplot(sig_annotation %>% group_by(spot_annotation),aes(spot_annotation,X186_red)) + geom_violin(scale="width")
ggplot(sig_annotation %>% group_by(spot_annotation),aes(spot_annotation,X186_darkred)) + geom_violin(scale="width")
ggplot(sig_annotation %>% group_by(spot_annotation),aes(spot_annotation,X186_antiquewhite4)) + geom_violin(scale="width")
ggplot(sig_annotation %>% group_by(spot_annotation),aes(spot_annotation,X186_lightsteelblue1)) + geom_violin(scale="width")
ggplot(sig_annotation %>% group_by(spot_annotation),aes(spot_annotation,X186_midnightblue)) + geom_violin(scale="width")

as.matrix(spatial_obj_3@assays@data$counts)[1:5,1:5]
#link modules and identity
sampIds=model.matrix(~0+factor(spatial_obj_3$sample_id))
colnames(sampIds)=str_remove(colnames(sampIds),"factor[(]spatial_obj_3[$]sample_id[)]")
sum_module_by_sample = spatial_obj_3@assays@data$counts %*% sampIds
mean_module_by_sample = sweep(sum_module_by_sample,2,colSums(sampIds),"/")
rownames(mean_module_by_sample) = str_replace(rownames(mean_module_by_sample),"X186","SP")
library(RColorBrewer)
colorRamp = colorRampPalette(rev(brewer.pal(n=8,name="Purples")))
pheatmap(mean_module_by_sample,clustering_method = "ward.D",color = colorRamp(100))

#light mode
pdf("~/2024-dec-16-average-module-by-sample.pdf",width=6,height=6)
colorRamp = colorRampPalette(brewer.pal(n=9,name="RdPu"))
pheatmap(mean_module_by_sample,clustering_method = "ward.D",color = colorRamp(100),breaks=c(seq(0,0.5,by=0.5/100)),fontsize = 8)
dev.off()
pheatmap(mean_module_by_sample,clustering_method = "ward.D",fontsize = 8,scale="row")
colorRamp2 = colorRampPalette(rev(brewer.pal(n=9,name="RdBu")))
pdf("~/2024-dec-16-average-module-by-sample-scaled.pdf",width=6,height=6)
pheatmap(mean_module_by_sample,clustering_method = "ward.D",fontsize = 8,scale="row",color=colorRamp2(100))
dev.off()
#scale and describe 4 main clusters
scaled_mat = base::scale(as.matrix(t(mean_module_by_sample)))
mod_samp_distances = stats::dist(scaled_mat,method="euclidean")
mod_samp_clusters = hclust(mod_samp_distances,method="ward.D")
plot(as.dendrogram(mod_samp_clusters))
mod_clustident = cutree(mod_samp_clusters,k=4)
annocol_colors = list(mod_cluster = brewer.pal(n=4,name="Pastel1"))
names(annocol_colors[[1]])<-levels(factor(mod_clustident))
pdf("~/2024-dec-21-average-module-by-sample-scaled-categories-labels.pdf",width=5.5,height=5.5)
pheatmap(mean_module_by_sample,clustering_method = "ward.D",cluster_cols = mod_samp_clusters,fontsize = 8,scale="row",color=colorRamp2(100),annotation_col = data.frame(mod_cluster=factor(mod_clustident)),annotation_colors = annocol_colors)
dev.off()
pdf("~/2024-dec-16-average-module-by-sample-scaled-categories.pdf",width=6,height=6)
pheatmap(mean_module_by_sample,clustering_method = "ward.D",fontsize = 8,scale="row",color=colorRamp2(100))
dev.off()


#,color = colorRamp(100),breaks=c(seq(0,0.5,by=0.5/100))

#aveRDS(spatial_obj_3,file="~/aug28_updated_spatial_object.rds")
#spatial_obj_3 = readRDS("~/aug28_updated_spatial_object.rds")
#oct20 updated has amps
colData(spatial_obj_3)
plotSpatialFeature(spatial_obj_3,"pdgfr")
#no truncation - this is great

#TODO: correlate / crosscorrelate to cellularity, and module scores
cellularity_and_amps = data.frame(colData(spatial_obj_3)) %>% dplyr::select(sample_id,cellularity_chr7q,egfr,pdgfr,mdm2)
egfr_copynumber = cellularity_and_amps %>% group_by(sample_id) %>% summarise(egfr=mean(egfr,na.rm=T)) %>% dplyr::filter(!is.nan(egfr))
egfrs = data.frame()
for (samp in egfr_copynumber$sample_id)
{
  print(cellularity_and_amps %>% dplyr::filter(sample_id==samp) %>% dplyr::select(-sample_id,-pdgfr,-mdm2))
  correlation_cellularity_amps = cor(cellularity_and_amps %>% dplyr::filter(sample_id==samp) %>% dplyr::select(-sample_id,-pdgfr,-mdm2),use = "complete.obs")
  tmp=cellularity_and_amps %>% dplyr::filter(sample_id==samp) %>% dplyr::select(-sample_id,-pdgfr,-mdm2)
  cortests_amps = cor.test(tmp$cellularity_chr7q,tmp$egfr,use = "complete.obs")
  #print(correlation_cellularity_amps)
  print(cortests_amps)
  cortests_amps$p.value
  print(data.frame(correlation_cellularity_amps)[1,])
  egfrs = bind_rows(egfrs,cbind(data.frame(correlation_cellularity_amps)[1,],data.frame(sample=samp,pval=cortests_amps$p.value)))
}
pdf("~/egfr_cellularity_pvals.pdf",width=3,height=3)
ggplot(data.frame(egfrs) %>% dplyr::select(-cellularity_chr7q) %>% mutate(amp="egfr"),aes(amp,egfr,fill=amp)) + geom_boxplot() + theme_classic() + scale_x_discrete() + scale_y_continuous(expand=c(0,0)) + 
  theme(axis.text = element_text(size=10,color="black"),legend.position="none") + scale_fill_brewer(palette = "Accent") + 
  xlab("Amplification") + ylab("Correlation to cellularity (Pearson)")

ggplot(data.frame(egfrs) %>% dplyr::select(-cellularity_chr7q) %>% mutate(amp="egfr",pval = -1 * log(pval,base=10)),aes(pval,egfr,fill=amp)) + geom_point() + theme_classic() + scale_x_continuous() + scale_y_continuous() + 
  theme(axis.text = element_text(size=10,color="black"),legend.position="none") + scale_fill_brewer(palette = "Accent") + 
  xlab("-log10 (P value)") + ylab("EGFR-cellularity correlation (Pearson)")
dev.off()

correlation_cellularity_amps = cor(cellularity_and_amps %>% dplyr::select(-sample_id),use = "complete.obs")
#would like to have this by sample for egfr
ggplot(rownames_to_column(data.frame(correlation_cellularity_amps) %>% dplyr::select(cellularity_chr7q),var="amp") %>% filter(amp!="mdm2" & amp!= "cellularity_chr7q"),aes(amp,cellularity_chr7q,fill=amp)) + geom_col() + theme_classic() + scale_x_discrete(expand=c(0,0)) + scale_y_continuous(expand=c(0,0)) + 
  theme(axis.text = element_text(size=10,color="black"),legend.position="none") + scale_fill_brewer(palette = "Accent") + 
  xlab("Amplification") + ylab("Correlation to cellularity (Pearson)")
#this isn't super clean -- 
#THIS NOT BEING STRONG IS GOOD THOUGH - it supports that these are independent processes
pdf("~/all_cellularity_overview_oct21.pdf",width=10,height=10)
plotSpatialFeature(spatial_obj_3,"cellularity_chr7q")
dev.off()

#correlate modules and amplifications
amps_and_modules = cbind(data.frame(t(as.matrix(spatial_obj_3@assays@data$counts))),
      amplification_stats %>% dplyr::select(colnames(max_cellularity_amp)[3:ncol(max_cellularity_amp)]))
correlation_modules_amps = cor(amps_and_modules %>% dplyr::select(-Sample),use = "complete.obs") #%>% dplyr::select(-sample_id)
#these are cool - just need to visualize properly
#the EGFR and PDGFR programs are more cortically based, while the mdm2 program seems more WM based
#EGFR program is associated with developmental states
pdf("~/amplification_to_module_correlations_all.pdf",width=4,height=8)
egfr_module_cors = rownames_to_column(data.frame(egfr_cor = correlation_modules_amps["egfr",]),var="module") %>% arrange((egfr_cor)) %>% mutate(module=str_replace(module,"X186","SP")) %>% dplyr::filter(str_detect(module,"SP"))
egfr_module_cors$module = factor(egfr_module_cors$module,levels=egfr_module_cors$module )
ggplot(egfr_module_cors,aes(module,egfr_cor)) + geom_col() + coord_flip() + theme_classic()
correlation_modules_amps["pdgfr",]
pdgfr_module_cors = rownames_to_column(data.frame(pdgfr_cor = correlation_modules_amps["pdgfr",]),var="module") %>% arrange((pdgfr_cor))  %>% mutate(module=str_replace(module,"X186","SP")) %>% dplyr::filter(str_detect(module,"SP"))
pdgfr_module_cors$module = factor(pdgfr_module_cors$module,levels=pdgfr_module_cors$module )
ggplot(pdgfr_module_cors,aes(module,pdgfr_cor)) + geom_col() + coord_flip() + theme_classic()

mdm2_module_cors = rownames_to_column(data.frame(mdm2_cor = correlation_modules_amps["mdm2",]),var="module") %>% arrange((mdm2_cor))  %>% mutate(module=str_replace(module,"X186","SP")) %>% dplyr::filter(str_detect(module,"SP"))
mdm2_module_cors$module = factor(mdm2_module_cors$module,levels=mdm2_module_cors$module )
ggplot(mdm2_module_cors,aes(module,mdm2_cor)) + geom_col() + coord_flip() + theme_classic()
dev.off()

#top 10
pdf("~/amplification_to_module_correlations_top10.pdf",width=3.5,height=2.75)
egfr_module_cors = rownames_to_column(data.frame(egfr_cor = correlation_modules_amps["egfr",]),var="module") %>% arrange((egfr_cor)) %>% mutate(module=str_replace(module,"X186","SP")) %>% dplyr::filter(str_detect(module,"SP"))
egfr_module_cors$module = factor(egfr_module_cors$module,levels=egfr_module_cors$module )
ggplot(tail(egfr_module_cors,n=10),aes(module,egfr_cor,fill="ok")) + geom_col() + coord_flip() + theme_classic() + 
  ylab("Correlation (Pearson)") +
  scale_fill_brewer() + xlab("") +
  theme(axis.text = element_text(size=10,color="black"),legend.position="none") + ggtitle("EGFR")
#correlation_modules_amps["pdgfr",]
pdgfr_module_cors = rownames_to_column(data.frame(pdgfr_cor = correlation_modules_amps["pdgfr",]),var="module") %>% arrange((pdgfr_cor))  %>% mutate(module=str_replace(module,"X186","SP")) %>% dplyr::filter(str_detect(module,"SP"))
pdgfr_module_cors$module = factor(pdgfr_module_cors$module,levels=pdgfr_module_cors$module )
ggplot(tail(pdgfr_module_cors,n=10),aes(module,pdgfr_cor,fill="ok")) + geom_col() + coord_flip() + theme_classic() +
ylab("Correlation (Pearson)") +
  scale_fill_brewer() + xlab("") +
  theme(axis.text = element_text(size=10,color="black"),legend.position="none") + ggtitle("PDGFRA")
mdm2_module_cors = rownames_to_column(data.frame(mdm2_cor = correlation_modules_amps["mdm2",]),var="module") %>% arrange((mdm2_cor))  %>% mutate(module=str_replace(module,"X186","SP")) %>% dplyr::filter(str_detect(module,"SP"))
mdm2_module_cors$module = factor(mdm2_module_cors$module,levels=mdm2_module_cors$module )
ggplot(tail(mdm2_module_cors,n=10),aes(module,mdm2_cor,fill="ok")) + geom_col() + coord_flip() + theme_classic() +
ylab("Correlation (Pearson)") +
  scale_fill_brewer() + xlab("") +
  theme(axis.text = element_text(size=10,color="black"),legend.position="none") + ggtitle("MDM2")

dev.off()
#UPDATE MORAN I AND AUTOCORRELATION METRICS
target_features = rownames(spatial_obj_3@assays@data$counts)
#enable parallel processing here
library(BiocParallel)
spatial_obj_3 <- runMoransI(spatial_obj_3, features = colnames(target_features), BPPARAM = MulticoreParam(2))
#test other versions of moran I
global_moran_per_component=data.frame(rowData(spatial_obj_3))
global_moran_by_sample=rownames_to_column(data.frame(t(global_moran_per_component %>% dplyr::select(contains("Moran.I.statistic")))),
                                          var="sample")
colnames(global_moran_by_sample) = str_replace(colnames(global_moran_by_sample),"X186_","SP_")
global_moran_by_sample <- global_moran_by_sample %>% mutate(sample=str_remove(sample,"moranItest_Moran[^_]+_"))
global_moran_heatmap = column_to_rownames(global_moran_by_sample,var="sample")
colnames(global_moran_heatmap) = str_replace(colnames(global_moran_heatmap),"X186_","SP_")
#max(global_moran_heatmap)
#pheatmap(column_to_rownames(global_moran_by_sample,var="sample"),breaks = c(seq(-1*max(global_moran_heatmap),0,length.out=50),seq(0.00001,max(global_moran_heatmap),length.out=50)))
pdf("~/2024-oct-24-global-autocorrelation_metrics.pdf",width=8,height=6.5)
pheatmap(column_to_rownames(global_moran_by_sample,var="sample"),breaks = c(seq(min(global_moran_heatmap),0,length.out=50),seq(0.00001,max(global_moran_heatmap),length.out=50)),
         clustering_method = "ward.D")
dev.off()
#OTHER MI
seq(min(global_moran_heatmap),0,length.out=50),seq(0.00001,max(global_moran_heatmap),length.out=50)
#THIS IS GOOD IT HAS P VALUES
spatial_obj_3 <- runUnivariate(spatial_obj_3, type = "moran.test", features = target_features,
                               colGraphName = "tri2nb",name = "moranItest")
data.frame(rowData(spatial_obj_3))
pval_cols = str_match(colnames(rowData(spatial_obj_3)),"moranItest_p.value[^:]+")
pval_cols = pval_cols[!is.na(pval_cols)]
pvals_moran_i = data.frame(rowData(spatial_obj_3))[pval_cols]

#"I.statistic"
moran_cols = str_match(colnames(rowData(spatial_obj_3)),"moranItest_Moran.I.statistic_[^:]+")
moran_cols = moran_cols[!is.na(moran_cols)]
all_moran_i = data.frame(rowData(spatial_obj_3))[moran_cols]
#PLOT SOME PRETTY STUFF
library(RColorBrewer)
divergentPalette = brewer.pal(5,name="RdBu")
unique(test1$Sample)
ampsToPlot
#
module_moran_i_percell = data.frame(localResults(spatial_obj_3)[["moranI"]])
rownames(module_moran_i_percell) = sprintf("%s#%s",spatial_obj_3@colData$sample_id,rownames(module_moran_i_percell))
rownames(module_moran_i_percell) = str_remove(str_remove(rownames(module_moran_i_percell),"_"),"-[0-9]+$")

module_moran_i_percell = rownames_to_column(module_moran_i_percell,var="barcode") %>% mutate(Sample=str_match(barcode,"^[^#]+"))
module_moran_i_percell %>% dplyr::filter(Sample=="SM4548")
all_morans_for_plot = bind_cols(module_moran_i_percell,data.frame(spatial_obj_3@int_colData$spatialCoords))

#all_morans_for_plot = rownames_to_column(data.frame(t(all_moran_i)),var="Sample") %>% mutate(Sample=str_remove(Sample,"^moranItest_Moran[^_]+_"))
#rename columns
colnames(all_morans_for_plot) = str_replace(colnames(all_morans_for_plot),"X186","SP")
modulesToPlot = colnames(all_morans_for_plot)
#clean up mod names
modulesToPlot = unique(str_remove(modulesToPlot,"[.][^:]+$"))
#remove coords
modulesToPlot = modulesToPlot[2:(length(modulesToPlot)-3)]

for (samp in unique(all_morans_for_plot$Sample))
{
  pdf(sprintf("~/2024-oct-autocorrelations_per_plot_modules_%s.pdf",samp),width=4,height=3.5)
  for (mod in modulesToPlot)
  {
    print(ggplot(all_morans_for_plot %>% dplyr::filter(Sample==samp),aes(x,y,color=.data[[str_c(mod,".Ii")]])) + geom_point(shape=15,size=1.1) + scale_color_gradient2(midpoint=0,low=divergentPalette[5],mid=divergentPalette[3],high=divergentPalette[1],name="Moran I") +
            theme_classic() + scale_y_reverse(expand=c(0.01,0.01)) + scale_x_continuous(expand=c(0.01,0.01)) +
            theme(axis.text.x = element_blank(),axis.text.y = element_blank()) + xlab("") + ylab("") + coord_fixed() + ggtitle(str_c(samp,mod,sep=" ")) )
  }
  dev.off()
}

rowMeans(all_moran_i)
#View(pvals_moran_i)
moran_i_pvals = data.frame(meanPval=rowMeans(pvals_moran_i))
#View(moran_i_pvals)
save(moran_i_pvals,file="~/aug29_moran_pval.Rdata")
mods_for_graph = rownames_to_column(moran_i_pvals %>% mutate(meanPval = -log(meanPval,base = 10)) %>% dplyr::arrange(desc(meanPval)),
                   var="module")
mods_for_graph = mods_for_graph %>% mutate(module=str_replace(module,"X186_","SP_"))
pdf("~/2024-oct-18-moran-i-pvals.pdf",width=4,height=7)
ggplot(mods_for_graph %>% mutate(module=factor(module,levels=rev(mods_for_graph$module))),aes(module,meanPval)) + geom_col() +
  coord_flip() + ylab("-log10(P value) Moran I") + theme_classic() + scale_y_continuous(expand=c(0,0)) + geom_abline(intercept=3,slope=0,linetype=2) + xlab("")
dev.off()
#run individual Moran I
spatial_obj_3 <- runUnivariate(spatial_obj_3, type = "localmoran", features = target_features,
                               colGraphName = "tri2nb", swap_rownames = "symbol",name = "moranI")
?runUnivariate
#GENERATE local moran I plots
#access for local Moran I
#e.g. localResults(spatial_obj_3)[["moranI"]]$blue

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
#saveRDS(spatial_obj_3,file="~/oct07_updated_spatial_object.rds")
readRDS("~/oct07_updated_spatial_object.rds")

spatial_obj_3@colData
all_cols_with_cellularity = cbind(t(spatial_obj_3@assays@data$counts),cellularity=spatial_obj_3$cellularity_chr7q)
colnames(all_cols_with_cellularity) = str_replace(colnames(all_cols_with_cellularity),"X186_","SP_")
all_cols_w_cellularity_trim = all_cols_with_cellularity[which(!is.na(all_cols_with_cellularity[,"cellularity"])),] # [,"cellularity"])),"cellularity"]<-0
cor_matrix=cor(as.matrix(all_cols_w_cellularity_trim))
pdf("~/2024-oct-07-comp-correlations.pdf",width=8,height=8)
pheatmap(cor_matrix,clustering_method = "ward.D")
dev.off()

cellularity_comps = data.frame(cor_w_cellularity=cor_matrix[,"cellularity"])
cellularity_comps = rownames_to_column(cellularity_comps,var="module") %>% filter(module!="cellularity")
cellularity_comps = cellularity_comps %>% arrange(cor_w_cellularity)
cellularity_comps$module = factor(cellularity_comps$module,levels=cellularity_comps$module)
cellularity_comps = cellularity_comps %>% mutate(isCor = cor_w_cellularity > 0)
pdf("~/2024-oct-revised-mods-cellularity-cor.pdf",width=3.5,height=5)
ggplot(cellularity_comps,aes(module,cor_w_cellularity,fill=isCor)) + geom_abline(slope=0)+ geom_col() + coord_flip() + theme_classic() + 
  ylab("Correlation (Pearson)") + xlab("") + theme(legend.position="none") + scale_fill_brewer(palette="PuRd",type = "div",direction=1)
dev.off()

#calculate maxes for plots
modMaxes = rownames_to_column(data.frame(comp_max = apply(features_to_bind,2,quantile,0.995)),var="module")
write.table(modMaxes,file="~/modMaxes_wgcna_oct07.tsv",row.names=F,col.names=T,quote=F,sep="\t")

##CALCULATE THRESHOLDS
library(AUCell)
library(ggplot2)
library(pheatmap)
library(tidyverse)
source("~/2024-aug-revised-validation/aucell_function.R")
#as(features_to_bind,"aucMatrix")
features_to_bind = t(as.matrix(spatial_obj_3@assays@data$counts))
colnames(features_to_bind) = str_replace(colnames(features_to_bind),"X186_","SP_")
feature_correlations = cor(as.matrix(features_to_bind))
pdf("~/2024-oct-24-module-heatmap.pdf",width=9,height=9)
pheatmap(feature_correlations,clustering_method = "ward.D2")
dev.off()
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

#BINARIZE VALUES
binarized = sweep(features_to_bind,1,mod_thresholds$selThreshold,'/')
binarized = binarized>=1
binarized = apply(binarized,2,as.numeric)
colnames(binarized)<-modTrans$mod_semantics
rownames(binarized)<-rownames(features_to_bind)
#todo: clean column names
mod_thresholds = mod_thresholds %>% mutate(finalThresh =pmax(Global_k1,selThreshold))
binarized = sweep(t(spatial_obj_3@assays@data$counts),2,mod_thresholds$finalThresh,'-')
binarized = binarized>=0
binarized = apply(binarized,2,as.numeric)
#colnames(binarized)<-modTrans$mod_semantics
colnames(binarized)<-sprintf("SP_%s_bin",colnames(binarized))
rownames(binarized)<-rownames(features_to_bind)

colData(spatial_obj_3)<- colData(spatial_obj_3)[,!(colnames(colData(spatial_obj_3)) %in% colnames(binarized))]
colData(spatial_obj_3) = cbind(colData(spatial_obj_3),binarized)
rownames(spatial_obj_3)

for (colName in colnames(binarized))
{
  pdf(sprintf("~/2024-oct-08-%s-binarized.pdf",colName),width=9,height=9)
  print(plotSpatialFeature(spatial_obj_3,colName))
  dev.off()
}


#CLUSTER VARIOGRAM ANALYSES
spatial_obj_3 <- runUnivariate(spatial_obj_3,type="variogram",colnames(for_matrix),model="Ste")
clusts <- clusterVariograms(spatial_obj_3, target_features, BLUSPARAM = HclustParam())
plotVariogram(spatial_obj_3, target_features, color_by = clusts, group = "sample_id", use_lty = FALSE,
              show_np = FALSE)
?plotVariogram
#plotCorrelogram(spatial_obj_3,target_features)

#CORRELATION BETWEEN TWO FEATURES
spatial_obj_3 <- runUnivariate(spatial_obj_3,type="sp.correlogram",c("blue","salmon"),colGraphName = "tri2nb",order=10)
plotCorrelogram(spatial_obj_3,target_features)

##RUN MORAN I FOR AMPLIFICATIONS
cnv_features = c("egfr","mdm2","pdgfra")
colData(spatial_obj_3)[50:ncol(colData(spatial_obj_3))]
#saveRDS(spatial_obj_3,file="~/aug28_updated_spatial_object.rds")
colData(spatial_obj_3)[50:ncol(colData(spatial_obj_3))]
#RUN STUFF
#str(spatial_obj_3@assays)
#append(spatial_obj_3@assays@data,list(cnvs=SimpleList(colData(spatial_obj_3)[50:ncol(colData(spatial_obj_3))])))
#str(spatial_obj_3@assays@data$counts)
#colData(spatial_obj_3)[50:ncol(colData(spatial_obj_3))]
#remove NAs

#spatial_obj_3@assays@data = append(spatial_obj_3@assays@data,list(cnvs=SimpleList(as(as.matrix(colData(spatial_obj_3)[50:ncol(colData(spatial_obj_3))]),"dgCMatrix"))))
#spatial_obj_3@assays@data[[3]]
#spatial_obj_3@assays@data<-spatial_obj_3@assays@data[1:2]
#localResults(spatial_obj_3)[["moranI"]]

#colData(spatial_obj_3)["egfr"][is.na(colData(spatial_obj_3)["egfr"]),]<-2
spatial_obj_3 <- runUnivariate(spatial_obj_3, type = "localmoran", features = cnv_features,
                               colGraphName = "tri2nb",name = "moranI") # swap_rownames = "symbol"
rowData(spatial_obj_3)["moran_SM4250"]
#get P values
plotLocalResult(spatial_obj_3, "moranI", features = "egfr", 
                      colGeometryName = "spotPoly",divergent = TRUE,
                      diverge_center = 0, 
                      color = "black", #swap_rownames = "symbol",
                      linewidth = 0.1)

#CALCULATE THESE SEPARATELY AND INSERT THEM

#OPTIONAL
#global_moran_by_sample_long <- global_moran_by_sample %>% pivot_longer(starts_with("NMF"),names_to="component",values_to="moranI")
#global_moran_by_sample_long <- global_moran_by_sample_long %>% mutate(component=factor(component,levels=unique(global_moran_by_sample_long$component)))

feature = "SP_salmon_bin"
#rownames(tmp1) = colnames(test1_object_matrix)
#test1_object_matrix[is.nan(test1_object_matrix)]=0
sampIdTemp="SM4218"
library(spdep)
library(sf)
#GENERATE FUNCTION FOR NEAREST NEIGHBOUR DETECTION (1st and 2nd order etc)
#TODO: make better non-exhastive version for nonEdges version
FindNearestNeighbour <- function(inputSpatialObject,feature,sampIdTemp,positive=1,edgeOnly=T)
{
  coords1 = spatialCoords(inputSpatialObject)[inputSpatialObject$sample_id==sampIdTemp,]
  
  g1 <- spatialGraphs(inputSpatialObject,MARGIN=2L,sample_id=sampIdTemp)$tri2nb
  #g1 = g1[[sampIdTemp]]
  #costs <- nbcosts(g1$neighbours, data = t(data.frame(test1_object_matrix)))
  tmp1 = data.frame(feat=colData(inputSpatialObject)[which(colData(inputSpatialObject)$sample_id==sampIdTemp),feature])
  rownames(tmp1)<-rownames(colData(inputSpatialObject)[which(colData(inputSpatialObject)$sample_id==sampIdTemp),])
  costs <- nbcosts(g1$neighbours, data = tmp1)
  
  ct_w <- nb2listw(g1$neighbours,costs,style="B")
  ct_mst <- mstree(ct_w) #make minimum spanning tree
  
  plot(ct_mst,coords1)
  #clus10 <- skater(edges = ct_mst[,1:2], data = t(data.frame(test1_object_matrix)), ncuts = 8) #ncuts adjusts # of clusters
  #clus10 <- skater(edges = ct_mst[,1:2], data = tmp1, ncuts = 2,method="minkowski") #ncuts adjusts # of clusters
  #simple kmeans seeems to segregate it well
  #now expand these points by 1 - i.e. find neighbours for each node 2 that are NOT 2
  ct_mst
  #cluster 2 is high autocorrelation cluster
  
  normalCluster = 0
  ampCluster = positive
  #check normal cluster
  starting_nodes = which(tmp1>=ampCluster)
  
  #USE NEIGHBOUR GRAPH TRAVERSE
  getNeighbours <- function(starting_nodes,nbgraph,dataObj,threshold)
  {
    neighbour1 = c()
    for (i in starting_nodes)
    {
      neigh12 = nbgraph$neighbours[[i]] # g1$neighbours[[i]]
      i2 = 1
      #NOT GREAT
      for (k in unlist(dataObj)[neigh12]) #unlist(tmp1["feat"]))
      {
        if (k<threshold | (!edgeOnly)) #ampCluster)
        {
          neighbour1 = append(neighbour1,neigh12[i2])
        }
        i2 = i2+1
      }
    }
    neighbour1 = unique(neighbour1)
    neighbour1 = neighbour1[!(neighbour1 %in% starting_nodes)]
    return(neighbour1)
  }
  neighbour1 = getNeighbours(starting_nodes,g1,tmp1["feat"],ampCluster)
  tmp1$edges = 0
  tmp1$edges[starting_nodes] = 1
  tmp1$edges[neighbour1]=2
  if (edgeOnly==F)
  {
    tmp1$edges1=0
    tmp1$edges1[neighbour1]=1
  }
  neighbour2 = getNeighbours(neighbour1[!is.na(neighbour1)],g1,tmp1["feat"],ampCluster)
  if (edgeOnly==T)
  {
    tmp1$edges[neighbour2[which(tmp1$edges[neighbour2]==0)]]=3
    #tmp1$edges[neighbour2]=3
  }
  else
  {
    tmp1$edges[neighbour2[which(tmp1$edges[neighbour2]==0)]]=3
    tmp1$edges2=0
    tmp1$edges2[neighbour2]=2
  }
  neighbour3 = getNeighbours(neighbour2[!is.na(neighbour2)],g1,tmp1["feat"],ampCluster)
  #neighbour3[which(tmp1$edges[neighbour3]==0)]
  if (edgeOnly==T)
  {
    tmp1$edges[neighbour3[which(tmp1$edges[neighbour3]==0)]]=4
  }
  else
  {
    tmp1$edges[neighbour3[which(tmp1$edges[neighbour3]==0)]]=4
    tmp1$edges3 = 0
    tmp1$edges3[neighbour3]=3
  }
  
  #reintegrate into SpatialExperiment object
  #clus10$edges.groups[[5]]$node
  spatial_c = spatialCoords(inputSpatialObject)[colData(inputSpatialObject)$sample_id==sampIdTemp,]
  coord_with_cluster = cbind(spatial_c,data.frame(tmp1))
  print(ggplot(coord_with_cluster %>% mutate(edges=factor(edges)),aes(x,y,color=edges)) + geom_point() + scale_color_viridis_d(direction = -1))
  #THIS WORKS - WRAPPER INTO FUNCTION AND ADD EXTRA STUFF
  return(tmp1)
}
FindNearestNeighbour(spatial_obj_3,"cluster_6",sampIdTemp="SM4688",positive=1,edgeOnly=F)
blue_neighb = FindNearestNeighbour(spatial_obj_3,"SP_salmon_bin","SM4218",edgeOnly=T)
rownames(blue_neighb)
#View(bind_cols(blue_neighb,data.frame(colData(spatial_obj_3)[rownames(blue_neighb),])) %>% group_by(edges) %>% summarise_if(is.numeric,list(mean),remove.na=T))

comparators = bind_cols(blue_neighb,data.frame(colData(spatial_obj_3)[rownames(blue_neighb),])) %>% group_by(edges) %>% summarise_if(is.numeric,list(mean),remove.na=T)
pheatmap(column_to_rownames(comparators %>% dplyr::select(edges,starts_with("SP_")),var="edges"),cluster_rows = F,cluster_cols = F)
data.frame(t(spatial_obj_3@assays@data$counts[,rownames(blue_neighb)]))
comparators = left_join(rownames_to_column(blue_neighb,var="bc"),
                        rownames_to_column(data.frame(t(spatial_obj_3@assays@data$counts[,rownames(blue_neighb)])),var="bc"),
                        by="bc")
comparators = comparators  %>% group_by(edges) %>% summarise_if(is.numeric,list(mean),remove.na=T)
pheatmap(column_to_rownames(comparators,var="edges") %>% dplyr::select(-feat),cluster_rows = F,cluster_cols = F,scale="column")

