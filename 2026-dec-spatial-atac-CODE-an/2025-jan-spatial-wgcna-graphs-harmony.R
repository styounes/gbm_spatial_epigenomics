#MAKE SPATIAL GRAPHS
coordDir = "~/2025-jul-spatial-atac-coords-annotated/"
#gene_global_v2_translation.tsv
moduleNameTranslations = read.delim("~/2025-jan-redo-wgcna-spatial/gene_global_v2_translation.tsv")
#tss_data = Sys.glob("~/2025-jan-redo-wgcna-spatial/tss_data/*.tsv")
#globally normalized
tss_data = Sys.glob("~/2025-mar-harmony-wgcna/global2/*gh.tsv")
sampNames = str_match(tss_data,"[DSM_]+[0-9]{4,}[NC]{0,1}")
curSamp = "SM4218"
allRows = data.frame()
i = 1
for (i in 1:length(sampNames))
{
  curSamp = sampNames[i]
  spatial_coord<-read.csv(sprintf("%s%s_tissue_positions_list.csv",coordDir,curSamp),header=FALSE)
  colnames(spatial_coord)<-c("barcode","blank","x","y","xcoord","ycoord")
  spatial_coord = spatial_coord %>% dplyr::filter(blank==1)
  sampValues = read.delim(tss_data[i])
  spatial_with_eigen = inner_join(spatial_coord %>% mutate(barcode=sprintf("%s#%s-1",curSamp,barcode)),
                                rownames_to_column(data.frame(sampValues),var="barcode")) # %>% mutate(barcode=str_remove(str_remove(barcode,"^[^#]+#"),"-[0-9]+$")))
  spatial_with_eigen = cbind(spatial_with_eigen,sample=curSamp)
  allRows = bind_rows(allRows,spatial_with_eigen)
}
modMaxes = apply(allRows %>% dplyr::select(-barcode,-blank,-x,-y,-xcoord,-ycoord,-sample),2,quantile,0.995)
#module renaming action
#moduleNameTranslations$annotation[moduleNameTranslations$cluster_color==mod]
for (samp in sampNames)
{
pdf(sprintf("~/%s_newmods_hg.pdf",samp),width=3,height=3)
for (mod in names(modMaxes))
{
  #rename module
  print(ggplot(allRows %>% dplyr::filter(sample==samp),aes(x=x,y=y,color=.data[[mod]])) + geom_point(shape=15,size=1.1) + scale_color_viridis_c(option="B",name="", limits=c(0,1.05*modMaxes[mod])) +
          theme_classic() + scale_y_reverse(expand=c(0.01,0.01)) + scale_x_continuous(expand=c(0.01,0.01)) +
          theme(axis.text.x = element_blank(),axis.text.y = element_blank(),
                axis.ticks = element_blank(), axis.line = element_blank()) + xlab("") + ylab("") + coord_fixed() + ggtitle(mod)) #+ ggtitle(moduleNameTranslations$annotation[moduleNameTranslations$cluster_color==mod]))
  #limits=c(0,1.1))
}
dev.off()
}
moduleNameTranslations$annotation[moduleNameTranslations$cluster_color==mod]
modNameNew = moduleNameTranslations$annotation
names(modNameNew) = moduleNameTranslations$cluster_color
for_correlation = allRows %>% dplyr::select(-barcode,-blank,-x,-y,-xcoord,-ycoord,-sample)
colnames(for_correlation) = modNameNew[colnames(for_correlation)]
module_correlations = cor(for_correlation)
clusters = hclust(dist(module_correlations),method="ward.D")
cluster_groups = factor(cutree(clusters,k=5))
pdf("~/new_rnamod_all_feb2.pdf",width=10,height=10)
cluster_anno = data.frame(cluster=cluster_groups)
rownames(cluster_anno) = names(cluster_groups)
pheatmap(module_correlations,clustering_method = "ward.D",cluster_rows=clusters,cluster_cols = clusters, ,annotation_col = data.frame(cluster=cluster_groups))

dev.off()

module_by_name = column_to_rownames(allRows %>% dplyr::select(-barcode,-blank,-x,-y,-xcoord,-ycoord) %>% group_by(sample) %>% dplyr::filter(sample!="SM4719") %>% summarise_if(is.numeric,list(median)),
                   var="sample")
colnames(module_by_name)<-modNameNew[colnames(module_by_name)]
#heatmap of all median values
pdf("~/new_rnamod_values_all_feb2.pdf",width=10,height=10)
pheatmap(module_by_name,scale="column",clustering_method="ward.D")
dev.off()
pdf("~/new_rnamod_values_unscaled_all_feb2.pdf",width=10,height=10)
pheatmap(module_by_name,scale="none",clustering_method="ward.D")
dev.off()
write.table(data.frame(cluster_groups),file="~/new_cgroups.tsv",sep="\t",row.names=T,col.names=T,quote=F)


load("~/hvgs.Rdata")
load("~/all_moran_top1000.Rdata")
infoData$X
hvgs


pheatmap(module_by_name,clustering_method="ward.D")
