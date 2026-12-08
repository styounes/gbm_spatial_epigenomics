library(tidyverse)
#2025-jul-spatial-atac-coords-annotated
anno_lists = Sys.glob("~/2025-jul-spatial-atac-coords-annotated/*csv")
#anno_lists = anno_lists[10:(length(anno_lists)-1)]
anno_lists = anno_lists[4:(length(anno_lists)-1)]
mixList = NULL

for (samp in anno_lists)
{
  anno_samp = read.csv(samp)
  anno_samp = anno_samp %>% dplyr::select(X,barcode,in_tissue,array_row,array_col,row,col,label,class)
  sampName = str_match(samp,"[DSM_]+[0-9]+[NC]{0,1}")
  #test log
  if (file.exists(sprintf("~/2025-aug-copyscat-spatial/%s_chrom_counts.tsv",sampName)))
  {
  #cnvs = read.delim(sprintf("~/2025-jul-copyscat-redo/values/%s_chrom_counts.tsv",sampName))
  cnvs = read.delim(sprintf("~/2025-aug-copyscat-spatial/%s_chrom_counts.tsv",sampName))
  #cnvs = read.delim(sprintf("~/2025-aug-copyscat-spatial/%s_copy_segments.tsv",sampName))
  #cnvs_target = cnvs %>% rename(.data[[topChr7q]])
  #find max chr7q and chr7p ranges
  sampWithCnv = inner_join(rownames_to_column(cnvs %>% dplyr::select(chr7p,chr7q,chr10p,chr10q,chr3p),var="barcode"),
           anno_samp %>% mutate(barcode=sprintf("%s-1",barcode))) %>% dplyr::mutate(Sample=sampName)
  if (!is.null(mixList))
  {
    mixList = rbind.data.frame(mixList,sampWithCnv)
    next()
  }
  mixList = sampWithCnv
  }
}
library(ggpubr)
classes = unique(mixList$class)

comparisons <- split(t(sapply(classes[classes != "Inflammatory cells"],c,"Inflammatory cells")),seq(1,length(classes)-1))
?split
list(comparisons)
min(mixList$chr7q)
cellularitySpots = mixList %>% dplyr::filter(Sample!="SM4218" & Sample !="SM4719") %>% mutate(tumorSpot = chr7q>2.4 | chr7p > 2.4 | chr10p < 1.2 | chr10q<1.2) %>% dplyr::group_by(Sample,tumorSpot) %>% dplyr::summarise(count=n()) %>%
  dplyr::group_by(Sample) %>% mutate(count/sum(count)) %>% dplyr::filter(tumorSpot==TRUE)
cellularitySpots = rbind(mixList %>% dplyr::filter(Sample=="SM4218") %>% mutate(tumorSpot=chr3p>3.0) %>% dplyr::group_by(Sample,tumorSpot) %>% dplyr::summarise(count=n()) %>%
                           dplyr::group_by(Sample) %>% mutate(count/sum(count)) %>% dplyr::filter(tumorSpot==TRUE),
                         cellularitySpots)
cellularitySpots <- cellularitySpots %>% dplyr::rename(cellularity=`count/sum(count)`)
cellularitySpots <- cellularitySpots %>% arrange(Sample)

View(mixList %>% dplyr::filter(Sample!="SM4218" & Sample !="SM4719") %>% mutate(tumorSpot = chr7q>2.4 | chr7p > 2.4 | chr10p < 1.2 | chr10q<1.2) %>% dplyr::group_by(Sample,tumorSpot) %>% dplyr::summarise(count=n()) %>%
  dplyr::group_by(Sample) %>% mutate(count/sum(count)) %>% dplyr::filter(tumorSpot==TRUE))
tumourCellularityStat = bind_rows(mixList %>% dplyr::filter(Sample!="SM4218" & Sample !="SM4719") %>% mutate(tumorSpot = chr7q>2.4 | chr7p > 2.4 | chr10p < 1.2 | chr10q<1.2),
                                  mixList %>% dplyr::filter(Sample=="SM4218") %>% mutate(tumorSpot=chr3p>3.0) )
tumourCellularityStatPlot = tumourCellularityStat %>% dplyr::group_by(Sample,tumorSpot) %>% dplyr::summarise(cellularity=n()) %>%
  dplyr::group_by(Sample) %>% mutate(cellularity=cellularity/sum(cellularity))
#cute graph
tumourCellularityStatPlot$tumorSpot = factor(tumourCellularityStatPlot$tumorSpot)
levels(tumourCellularityStatPlot$tumorSpot)<-c("Non-tumour","Tumour")
#save source data (oct 2026)
write.csv(tumourCellularityStatPlot,file="~/exfig1g_source_data.csv",quote=F)
pdf("~/2025-aug-10-spatial-tumor-cellularity.pdf",width=5.5,height=2.0)
ggplot(tumourCellularityStatPlot %>% mutate(cellularity = cellularity*100),aes(x=Sample,y=cellularity,fill=tumorSpot)) + geom_bar(position="fill",stat="identity") +
  scale_y_continuous(expand=c(0,0)) + xlab("") + ylab("Proportion tumour") + 
  scale_fill_viridis_d(name="Cell type",option="F",begin = 1,end=0) +
#  scale_fill_brewer(name="Cell type",palette="Accent") +
  theme_classic() +
  theme(text=element_text(size=12,color="black"),
        axis.text = element_text(color="black"),
        axis.text.x = element_text(hjust=1,vjust=0.5,angle=90))
dev.off()
saveRDS(tumourCellularityStat,file="~/2025-aug-10-tumor-cellularity-by-spot.Rds")
meanVals = mixList %>% dplyr::group_by(class) %>% dplyr::summarise(val = mean(chr7q))
mixList %>% dplyr::group_by(class) %>% dplyr::summarise(val = median(chr7q))
meanVals = meanVals %>% arrange(desc(val))
#saveRDS(file="~/2025-aug-09-cellularity-per-sample.Rds",cellularitySpots)
#STAT BY ANNOTATION CLASS

tumourCellularityByClass = tumourCellularityStat %>% dplyr::filter(in_tissue==1,class!="No class")  %>% dplyr::group_by(class,tumorSpot) %>% dplyr::summarise(cellularity=n()) %>%
  dplyr::group_by(class) %>% mutate(cellularity=cellularity/sum(cellularity))
tumourCellularityByClass$tumorSpot = factor(tumourCellularityByClass$tumorSpot)
levels(tumourCellularityByClass$tumorSpot)<-c("Non-tumour","Tumour")

pdf("~/2025-aug-10-tumor-cellularity-class.pdf",width=4.5,height=2.5)
ggplot(tumourCellularityByClass,
       aes(class,cellularity,fill=tumorSpot)) + geom_bar(position="fill",stat="identity") +
  scale_y_continuous(expand=c(0,0)) + xlab("") + ylab("Proportion tumour") + 
  scale_fill_viridis_d(name="Cell type",option="F",begin = 1,end=0) +
  #  scale_fill_brewer(name="Cell type",palette="Accent") +
  theme_classic() +
  theme(text=element_text(size=12,color="black"),
        axis.text = element_text(color="black"),
        axis.text.x = element_text(hjust=1,vjust=0.5,angle=90))
dev.off()
t.test(class ~ tumorSpot,tumourCellularityStat)
cellularity_pvals = pairwise.prop.test(t(as.matrix(tumorCellularityBySpot)),p.adjust.method="BH")
library(pheatmap)
library(ComplexHeatmap)
pdf("~/2025-aug-10-logpval-cellularity-class.pdf",width=4.5,height=3.5)
Heatmap(-1*log(as.matrix(cellularity_pvals$p.value),base=10),
        heatmap_legend_param = list(title = "-log10 P value\n(FDR-corrected)", at = seq(0, 100,by=10)),
        col = circlize::colorRamp2(c(0, 100, 50), c("blue", "white", "#9993FF")))
dev.off()
?Heatmap
?pairwise.prop.test
tumorCellularityStatsRaw = tumourCellularityStat %>% dplyr::filter(in_tissue==1,class!="No class")  %>% dplyr::group_by(class,tumorSpot) %>% dplyr::summarise(cellularity=n()) 
tumorCellularityBySpot = column_to_rownames(tumorCellularityStatsRaw %>% pivot_wider(names_from=class,values_from = cellularity),var="tumorSpot")
a = chisq.test(tumorCellularityBySpot)
a

wilcox.test(cellularity ~ class, tumorCellularityStatsRaw %>% dplyr::filter(tumorSpot==TRUE))
?chisq.test

meanVals$class
mixList$class<-factor(mixList$class,levels=meanVals$class)
pdf("~/2025-jul-spatial-atac-coords-annotated/cnv_to_annotation_aug09_wcoxon.pdf",width=4.5,height=3.5)
ggplot(mixList %>% dplyr::filter(in_tissue==1,class!="No class"),aes(class,chr7q,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Inflammatory cells",label = "p.signif")
ggplot(mixList %>% dplyr::filter(in_tissue==1,class!="No class"),aes(class,chr7p,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
stat_compare_means(ref.group = "Inflammatory cells",label = "p.signif")
dev.off()
pdf("~/2025-jul-spatial-atac-coords-annotated/cnv_to_annotation_chr10_aug09_wcoxon.pdf",width=4.5,height=3.5)
ggplot(mixList %>% dplyr::filter(in_tissue==1,class!="No class"),aes(class,chr10p,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Inflammatory cells",label = "p.signif")

ggplot(mixList %>% dplyr::filter(in_tissue==1,class!="No class"),aes(class,chr10q,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Inflammatory cells",label = "p.signif")
dev.off()

ggplot(mixList %>% dplyr::filter(in_tissue==1),aes(Sample,chr7q)) + geom_boxplot() + scale_y_continuous(limits=c(0,4))
ggplot(mixList %>% dplyr::filter(in_tissue==1),aes(Sample,chr7p)) + geom_boxplot() + scale_y_continuous(limits=c(0,4))

mixList %>% dplyr::filter(in_tissue==1) %>% mutate(isTumour = chr7q>2.3) %>% group_by(Sample) %>% summarise(tumorSpots=sum(isTumour)/n())

#V2; annotate spatial coords with cell2loc data
sm4250_segs = read.delim("~/2025-aug-copyscat-spatial/SM4546_copy_segments.tsv")
allSummaries = colMeans(sm4250_segs)
View(sm4250_segs)
rev(order(allSummaries[str_detect(names(allSummaries),pattern="^chr7q")]))[2]
topChr7q = names(which.max(allSummaries[str_detect(names(allSummaries),pattern="^chr7q")])) #pick up top chr7q and chr7p levels
topChr7p = names(which.max(allSummaries[str_detect(names(allSummaries),pattern="^chr7p")])) #pick up top chr7q and chr7p levels
names(allSummaries)
#load anno coords alone
anno_lists = Sys.glob("~/2025-jul-spatial-atac-coords-annotated/*csv")
anno_lists = anno_lists[10:(length(anno_lists)-1)]
mixList = NULL

for (samp in anno_lists)
{
  anno_samp = read.csv(samp)
  anno_samp = anno_samp %>% dplyr::select(X,barcode,in_tissue,array_row,array_col,row,col,label,class)
  sampName = str_match(samp,"[DSM_]+[0-9]+[NC]{0,1}")
  #test log
  anno_samp = anno_samp %>% mutate(barcode=sprintf("%s#%s-1",sampName,barcode)) %>% dplyr::mutate(Sample=sampName)
  if (!is.null(mixList))
  {
    mixList = rbind.data.frame(mixList,anno_samp)
    next()
  }
  mixList = anno_samp
}
library(ggplot2)
library(ggpubr)
all_coords_barcodes = read.csv("~/2025-jul-cell2loc/2025-jul-31-cell2loc_models_by_cell.csv")
score_celltype_by_anno = inner_join(mixList,all_coords_barcodes %>% dplyr::rename(barcode=X))

unique(score_celltype_by_anno$class)
colnames(score_celltype_by_anno)
ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,Tcell,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Inflammatory cells",label = "p.signif")
pdf("~/2025-jul-31-cell2loc_myeloid_t_cell.pdf",width=5.5,height=3.5)
ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,Tcell,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Cortex",label = "p.signif")

ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,myeloid,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Cortex",label = "p.signif")
dev.off()

ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,neuron,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Cortex",label = "p.signif")

ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,oligo,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Cortex",label = "p.signif")

ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,tumor,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Cortex",label = "p.signif")


#cell annotation by fragment count
ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,nFrags,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,100000)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + ylab("ATAC fragments by spot annotaiton")
  stat_compare_means(ref.group = "Cortex",label = "p.signif")
#interestingly enough not that different
  

##ROUND 3: add cluster information from bayesspace and spatial domain info
library(ggplot2)
library(ggpubr)
#load bayesspace information
#saveRDS(allClustsAllSamps,file="~/2025-aug-bayesspace/all_samples_clusters_and_domains_with_coords.Rds")
allClustsAllSamps <- readRDS("~/2025-aug-bayesspace/all_samples_clusters_and_domains_with_coords.Rds")
all_coords_barcodes = read.csv("~/2025-jul-cell2loc/2025-jul-31-cell2loc_models_by_cell.csv")
score_celltype_by_anno_cnv = inner_join(mixList %>% mutate(barcode=sprintf("%s#%s",Sample,barcode)),
                                        all_coords_barcodes %>% dplyr::rename(barcode=X))
score_celltype_with_anno_and_bayesspace_cnv = inner_join(score_celltype_by_anno_cnv,allClustsAllSamps %>% mutate(barcode=sprintf("%s-1",barcode)), by="barcode")
View(score_celltype_with_anno_and_bayesspace_cnv %>% group_by(sample,cluster) %>% summarise(meanchr7=median(chr7q)))
ggplot(score_celltype_with_anno_and_bayesspace_cnv %>% filter(sample=="SM4275"),aes(x=x,y=y,color=chr7q)) + geom_point()
score_celltype_by_anno = inner_join(mixList %>% dplyr::mutate(barcode=sprintf("%s#%s",Sample,barcode)),all_coords_barcodes %>% dplyr::rename(barcode=X))
#add bayesspace annotations
score_celltype_with_anno_and_bayesspace = inner_join(score_celltype_by_anno,allClustsAllSamps %>% mutate(barcode=sprintf("%s-1",barcode)), by="barcode")
celltype_scores_per_cluster = score_celltype_with_anno_and_bayesspace %>% dplyr::group_by(sample, cluster) %>% dplyr::summarise(Tcell=mean(Tcell),astro=mean(astro),myeloid=mean(myeloid),neuron=mean(neuron),oligo=mean(oligo),other1=mean(other1),tumor=mean(tumor))
celltype_scores_per_sample = score_celltype_with_anno_and_bayesspace %>% dplyr::group_by(sample) %>% dplyr::summarise(Tcell=mean(Tcell),astro=mean(astro),myeloid=mean(myeloid),neuron=mean(neuron),oligo=mean(oligo),other1=mean(other1),tumor=mean(tumor))
View(score_celltype_with_anno_and_bayesspace %>% group_by(sample, cluster) %>% summarise(Tcell=mean(Tcell),astro=mean(astro),myeloid=mean(myeloid),neuron=mean(neuron),oligo=mean(oligo),other1=mean(other1),tumor=mean(tumor)))
View(celltype_scores_per_sample)
unique(score_celltype_by_anno$class)
colnames(score_celltype_by_anno)
ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,Tcell,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Inflammatory cells",label = "p.signif")
pdf("~/2025-jul-31-cell2loc_myeloid_t_cell.pdf",width=5.5,height=3.5)
ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,Tcell,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Cortex",label = "p.signif")

ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,myeloid,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Cortex",label = "p.signif")
dev.off()

ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,neuron,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Cortex",label = "p.signif")

ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,oligo,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Cortex",label = "p.signif")

ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,tumor,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,4)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + 
  stat_compare_means(ref.group = "Cortex",label = "p.signif")


#cell annotation by fragment count
ggplot(score_celltype_by_anno %>% dplyr::filter(in_tissue==1),aes(class,nFrags,fill=class)) + geom_boxplot() + scale_y_continuous(limits=c(0,100000)) + scale_fill_brewer(palette="Dark2") + 
  theme_classic() + theme(legend.position="none", axis.text.x = element_text(angle=90,vjust=0.5,hjust=1,color="black",size=10),
                          axis.text.y = element_text(size=10,color="black"),plot.background = element_blank()) + xlab("") + ylab("ATAC fragments by spot annotaiton")
stat_compare_means(ref.group = "Cortex",label = "p.signif")
#interestingly enough not that different

#ANNOTATE COORDINATES WITH SPATIAL INFO AND PROGRAM INFO
library(tidyverse)
cell2loc_model = read.csv("~/2025-jul-cell2loc/2025-aug-02-cell2loc_models_by_cell_newsubsets_tss.csv")

cell2loc_matrix = column_to_rownames(cell2loc_model %>% dplyr::select(ac,astro,int,mes,mes_npc,myeloid,neuron,npc,oligo,opc,t_cell,tumor_epi,X),var="X")
                   
#IDEA: use SNF to add all datasets together
allDists = dist(cell2loc_matrix)
library(fastcluster)
cellClusts = hclust(allDists,method="ward.D")
#saveRDS(cellClusts,"~/2025-aug-05-cell2loc_nb.Rds")
allCellClusts =cutree(cellClusts,k=15)
plot(as.dendrogram(cellClusts))
#apply matrix math to get cluster averages
model.m = model.matrix(~0 + factor(allCellClusts))
composition_clusters = t(as.matrix(cell2loc_matrix)) %*% model.m
meanScore = sweep(composition_clusters,2,colSums(model.m),"/")

library(pheatmap)
pheatmap(meanScore,scale="row",clustering_method="ward.D")
#neighbourhood by sample
neighourhood_by_cell = rownames_to_column(data.frame(neighbourhood_type = allCellClusts),var="barcode") %>% mutate(sample=str_match(barcode,"^[^#]+"))
#wrap below into a table for comparisons
View(neighourhood_by_cell %>% dplyr::group_by(neighbourhood_type,sample) %>% dplyr::summarise(count=n()) %>% arrange(sample,neighbourhood_type))
#correlation to find spatial neighbourhoods

neighbourhood_matrix = neighourhood_by_cell %>% dplyr::group_by(neighbourhood_type,sample) %>% dplyr::summarise(count=n()) %>% arrange(sample,neighbourhood_type) %>%
  dplyr::group_by(sample) %>% mutate(count=count/sum(count)) %>% 
  pivot_wider(names_from=neighbourhood_type,names_prefix="N",values_from = count,values_fill = 0)

neighbourhood_matrix

neighbourhood_mat_long = neighourhood_by_cell %>% dplyr::group_by(neighbourhood_type,sample) %>% dplyr::summarise(count=n()) %>% arrange(sample,neighbourhood_type) %>%
  dplyr::group_by(sample) %>% mutate(count=count/sum(count))
ggplot(neighbourhood_mat_long %>% mutate(neighbourhood_type=factor(neighbourhood_type)),aes(x=sample,fill=neighbourhood_type,y=count)) + geom_col() +
  theme_classic() + theme(axis.text.x=element_text(angle=90,hjust=1,vjust=0.5))

# + facet_wrap(~sample)

#LOOKS GOOD -- need to optimize cluster number and give things names

#amps and correlation
amps_list = read.delim("~/2025-aug-copyscat-spatial/all_amp_information_collatedR.tsv",row.names = 1)
allClustsAllSamps <- readRDS("~/2025-aug-bayesspace/all_samples_clusters_and_domains_with_coords.Rds")
clusts_and_amp_numbers<-left_join(allClustsAllSamps %>% mutate(barcode=sprintf("%s-1",barcode)),
          amps_list)
sampList = unlist(unique(clusts_and_amp_numbers %>% dplyr::filter(egfr>0) %>% dplyr::select(sample)))
View(clusts_and_amp_numbers %>% dplyr::filter(egfr>0) %>% dplyr::group_by(sample,cluster) %>% 
  dplyr::summarise(signal=mean(egfr)))
#anova per sample
sampList = unlist(unique(clusts_and_amp_numbers %>% dplyr::filter(egfr>0) %>% dplyr::select(sample)))
sampListPdgfra = unlist(unique(clusts_and_amp_numbers %>% dplyr::filter(pdgfra>0) %>% dplyr::select(sample)))
sampListMdm = unlist(unique(clusts_and_amp_numbers %>% dplyr::filter(mdm2_cdk4>0) %>% dplyr::select(sample)))

sampTest$cluster = factor(sampTest$cluster)
#https://statsandr.com/blog/anova-in-r/
oneway.test(egfr ~ cluster,sampTest,var.equal=FALSE)
anova_res <- aov(egfr ~ cluster,sampTest)
summary(anova_res)
library(multcomp)

# Tukey HSD test:
post_test <- glht(anova_res,
                  linfct = mcp(cluster = "Tukey")
)

#ggplot(sampTest,aes(x=cluster,y=egfr,color=cluster)) + geom_boxplot() + stat_compare_means(method="wilcox.test",label="p.format",
#                                                                                           comparisons = list(c("1","2"),
##                                                                                                              c("2","3"),
#                                                                                                              c("2","7")))
pdf("~/2025-aug-10-egfr-by-spatial-cluster-amp.pdf",width=3,height=3)
for (curAmpSamp in sampList)
{
  sampTest = clusts_and_amp_numbers %>% dplyr::filter(egfr>0) %>% dplyr::group_by(sample,cluster) %>% dplyr::filter(sample==curAmpSamp)
  sampTest$cluster = factor(sampTest$cluster)
  topEnd = 1.5*unlist(quantile(sampTest$egfr,0.999))
  print(ggplot(sampTest,aes(x=cluster,y=egfr,color=cluster)) + geom_boxplot() + stat_compare_means(method="anova",method.args = list(var.equal=FALSE)) + ggtitle(unique(sampTest$sample)) + scale_y_continuous(limits=c(0,topEnd))+ 
  theme_classic() + theme(text=element_text(size=12,color="black"),legend.position="none"))
}
dev.off()
pdf("~/2025-aug-10-mdmcdk-by-spatial-cluster-amp.pdf",width=3,height=3)
for (curAmpSamp in sampListMdm)
{
  sampTest = clusts_and_amp_numbers %>% dplyr::filter(mdm2_cdk4>0) %>% dplyr::group_by(sample,cluster) %>% dplyr::filter(sample==curAmpSamp)
  sampTest$cluster = factor(sampTest$cluster)
  topEnd = 1.5*unlist(quantile(sampTest$mdm2_cdk4,0.999))
  print(ggplot(sampTest,aes(x=cluster,y=mdm2_cdk4,color=cluster)) + geom_boxplot() + stat_compare_means(method="anova",method.args = list(var.equal=FALSE)) + ggtitle(unique(sampTest$sample)) + scale_y_continuous(limits=c(0,topEnd))+ 
          theme_classic() + theme(text=element_text(size=12,color="black"),legend.position="none"))
}
dev.off()
pdf("~/2025-aug-10-pdgfra-by-spatial-cluster-amp.pdf",width=3,height=3)
for (curAmpSamp in sampListPdgfra)
{
  sampTest = clusts_and_amp_numbers %>% dplyr::filter(pdgfra>0) %>% dplyr::group_by(sample,cluster) %>% dplyr::filter(sample==curAmpSamp)
  sampTest$cluster = factor(sampTest$cluster)
  topEnd = 1.5*unlist(quantile(sampTest$pdgfra,0.999))
  print(ggplot(sampTest,aes(x=cluster,y=pdgfra,color=cluster)) + geom_boxplot() + stat_compare_means(method="anova",method.args = list(var.equal=FALSE)) + ggtitle(unique(sampTest$sample)) + scale_y_continuous(limits=c(0,topEnd))+ 
          theme_classic() + theme(text=element_text(size=12,color="black"),legend.position="none"))
}
dev.off()
#ggplot(sampTest,aes(x=cluster,y=mdm2_cdk4,color=cluster)) + geom_boxplot() + stat_compare_means(method="anova") + ggtitle(unique(sampTest$sample))

summary(post_test)
plot(post_test)
#this is really strong, as it supports that EGFR amp is a significant driver of clustering

cell2loc_model = read.csv("~/2025-jul-cell2loc/2025-aug-02-cell2loc_models_by_cell_newsubsets_tss.csv")

amps_and_cell2loc = inner_join(cell2loc_model %>% dplyr::rename(barcode=X),amps_list,by="barcode")
#TODO: export per-pixel plots as shown in Fig 3
ggplot(amps_and_cell2loc %>% dplyr::filter(egfr>0),aes(x=egfr,y=mes)) + geom_point()
ggplot(amps_and_cell2loc %>% dplyr::filter(egfr>0),aes(x=egfr,y=ac)) + geom_point()
ggplot(amps_and_cell2loc %>% dplyr::filter(egfr>0),aes(x=egfr,y=mes)) + geom_hex(bins=75) + scale_fill_viridis_c(limits=c(0,150),oob = scales::squish)
ggplot(amps_and_cell2loc %>% dplyr::filter(egfr>0),aes(x=egfr,y=neuron)) + geom_hex(bins=75) + scale_fill_viridis_c(limits=c(0,150),oob = scales::squish)
ggplot(amps_and_cell2loc %>% dplyr::filter(egfr>0),aes(x=egfr,y=oligo)) + geom_hex(bins=75) + scale_fill_viridis_c(limits=c(0,150),oob = scales::squish)
ggplot(amps_and_cell2loc %>% dplyr::filter(egfr>0),aes(x=egfr,y=opc)) + geom_hex(bins=75) + scale_fill_viridis_c(limits=c(0,150),oob = scales::squish)
ggplot(amps_and_cell2loc %>% dplyr::filter(egfr>0),aes(x=egfr,y=astro)) + geom_hex(bins=75) + scale_fill_viridis_c(limits=c(0,150),oob = scales::squish)
ggplot(amps_and_cell2loc %>% dplyr::filter(egfr>0),aes(x=egfr,y=myeloid)) + geom_hex(bins=75) + scale_fill_viridis_c(limits=c(0,150),oob = scales::squish)

celltype_correlations = cell2loc_model %>% select(ac,astro,int,mes,mes_npc,myeloid,neuron,npc,oligo,opc,t_cell,tumor_epi)
pdf("~/2025-aug-05-celltype-cors.pdf",width=5.5,height=5.5)
pheatmap(cor(celltype_correlations))
dev.off()
egfr_correlates = amps_and_cell2loc %>% dplyr::filter(egfr>0) %>% select(ac,astro,int,mes,mes_npc,myeloid,neuron,npc,oligo,opc,t_cell,tumor_epi,egfr)
mdm_correlates = amps_and_cell2loc %>% dplyr::filter(mdm2_cdk4>0) %>% select(ac,astro,int,mes,mes_npc,myeloid,neuron,npc,oligo,opc,t_cell,tumor_epi,mdm2_cdk4)
pdgfra_correlates = amps_and_cell2loc %>% dplyr::filter(pdgfra>0) %>% select(ac,astro,int,mes,mes_npc,myeloid,neuron,npc,oligo,opc,t_cell,tumor_epi,pdgfra)
mdm4_correlates = amps_and_cell2loc %>% dplyr::filter(mdm4>0) %>% select(ac,astro,int,mes,mes_npc,myeloid,neuron,npc,oligo,opc,t_cell,tumor_epi,mdm4)
cor(mdm4_correlates)['mdm4',]
pheatmap(cor(mdm4_correlates))
amp_correlates_to_celltype = data.frame(egfr_cor=cor(egfr_correlates)['egfr',],mdm_cor=cor(mdm_correlates)['mdm2_cdk4',],pdgfr_cor=cor(pdgfra_correlates)['pdgfra',],
                                        mdm4_cor=cor(mdm4_correlates)['mdm4',])
amp_correlates_to_celltype[1:(nrow(amp_correlates_to_celltype)-1),]
colnames(amp_correlates_to_celltype) <- c("EGFRamp","MDM2+CDK4amp","PDGFRAamp","MDM4amp")

pdf("~/2025-aug-05-amp-celltype-cors.pdf",width=3.5,height=4.5)
pheatmap(amp_correlates_to_celltype[1:(nrow(amp_correlates_to_celltype)-1),],clustering_method = "ward.D")
dev.off()

#generate neighbourhood plots
amps_and_cell2loc

