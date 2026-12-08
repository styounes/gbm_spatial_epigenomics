## measureClusterDomainSize.R
## RECONSTRUCTED Oct 2026 -- original was wiped. Rebuilt from ~/2025-aug-motif-sigs-redo/.Rhistory
## (domain summaries, bar plots, representative cluster plots are verbatim from there) and the
## saved outputs.
##
## GetFeatureSpatialDomains() was a custom function whose code is lost. The version below
## (connected components of same-cluster tixels, spdep::dnearneigh with d2 = 1.5, which links
## the 8 surrounding tixels) reproduces the saved domainIds in
## all_samples_clusters_and_domains_with_coords.Rds exactly for 26/27 samples. For SM4275 the
## domains are the same and only the numbering of two singleton domains in cluster 2 is swapped.
## The original went through a dummy SpatialFeatureExperiment (see the commented lines in the
## loop); this version skips that and works on coordinates directly.
## The per-cluster plot style (*_spatial.cluster_domains.pdf) is approximate.

library(tidyverse)
library(spdep)
library(ggrastr)

outDir <- Sys.getenv("OUTDIR", "~/2025-aug-bayesspace") # where PDFs/Rds are written

GetFeatureSpatialDomains <- function(colDat, samp, feature = "spatial.cluster", d2 = 1.5, plot = TRUE)
{
  clusters = colDat[[feature]]
  domains = lapply(split(seq_len(nrow(colDat)), clusters), function(idx) {
    if (length(idx) == 1) return(data.frame(cell_index = idx, domainId = 1))
    nb = dnearneigh(as.matrix(colDat[idx, c("row","col")]), 0, d2)
    data.frame(cell_index = idx, domainId = n.comp.nb(nb)$comp.id)
  })
  connectedIndices = bind_rows(domains) %>% arrange(cell_index) %>%
    mutate(cluster = clusters[cell_index], row = colDat$row[cell_index], col = colDat$col[cell_index]) %>%
    dplyr::select(cell_index, cluster, domainId, row, col)
  if (plot)
  {
    #one page per cluster, domains coloured by ID on top of all tixels in grey
    pdf(file.path(outDir, sprintf("%s_%s_domains.pdf", samp, feature)), width = 3.5, height = 3.5)
    for (cl in levels(factor(clusters)))
    {
      print(ggplot(connectedIndices, aes(x = row, y = col)) +
              geom_point(aes(color = "gray"), size = 1) + scale_color_manual(values = c(gray = "gray85")) +
              geom_point(data = connectedIndices %>% dplyr::filter(cluster == cl), aes(fill = domainId),
                         shape = 21, color = NA, size = 1.6) +
              scale_fill_viridis_c(direction = -1, name = "Domain ID") +
              scale_y_reverse() + coord_fixed() + theme_void())
    }
    dev.off()
  }
  connectedIndices
}

#### 1. find spatial domains (connected same-cluster tixels) for every sample ####
recomputeDomains = FALSE
if (recomputeDomains)
{
  samples = str_remove(basename(Sys.glob("~/2025-aug-bayesspace/*_clusterX_assigns.Rds")), "_clusterX_assigns.Rds")
  allClustsAllSamps = NULL
  for (samp in samples)
  {
    #colData of the BayesSpace sce (row, col, spatial.cluster, ...)
    for_image = as.data.frame(readRDS(sprintf("~/2025-aug-bayesspace/%s_clusterX_assigns.Rds", samp))) %>%
      rownames_to_column(var = "barcode") %>% mutate(barcode = str_remove(barcode, "-1$"))
    for_image = for_image %>% mutate(in_tissue = Sample != "0")
    #original: dummy Voyager object
    #tmp = SpatialFeatureExperiment(sample_id = samp, assays = list(counts=Matrix(t(dummyMatrix),sparse = TRUE)),colData=for_image %>% dplyr::select(row,col,nFrags,spatial.cluster,in_tissue),spatialCoordsNames=c("row","col"),rowData = seq(1,10),spotDiameter=0.85)
    #g1 <- findSpatialNeighbors(tmp[,which(tmp$spatial.cluster=="4")],method="dnearneigh",sample = samp,style="W",dist_type="idw",nn_method='spdep',d2=1.5,zero.policy=TRUE)
    connectedIndices = GetFeatureSpatialDomains(for_image, samp, "spatial.cluster")
    allClustsAllSamps = bind_rows(allClustsAllSamps, cbind(connectedIndices, sample = samp, barcode = for_image$barcode))
  }
  saveRDS(allClustsAllSamps, file = file.path(outDir, "all_samples_clusters_and_domains_with_coords.Rds"))
}
allClustsAllSamps = readRDS("~/2025-aug-bayesspace/all_samples_clusters_and_domains_with_coords.Rds")

#### 2. domain number / size summaries ####
alLClusterDomains = allClustsAllSamps %>% dplyr::group_by(sample,cluster,domainId) %>% dplyr::summarise(size=n())
allDomainNumbers = alLClusterDomains %>% dplyr::group_by(sample) %>% dplyr::summarise(size=n())
allDomainNumbers = allDomainNumbers %>% dplyr::arrange(size)
allDomainNumbers$sample = factor(allDomainNumbers$sample,levels=allDomainNumbers$sample)
#larger spatial domains
allDomainSizesBig = alLClusterDomains %>% dplyr::filter(size>5) %>% dplyr::group_by(sample) %>% dplyr::summarise(size=mean(size))
allDomainSizesBig = allDomainSizesBig %>% dplyr::arrange(size)
allDomainSizesBig$sample = factor(allDomainSizesBig$sample,levels=allDomainSizesBig$sample)
allDomainNumbersBig = alLClusterDomains %>% dplyr::filter(size>5) %>% dplyr::group_by(sample) %>% dplyr::summarise(size=n())
#arrange by size
allDomainNumbersBig = allDomainNumbersBig %>% dplyr::arrange(size)
allDomainNumbersBig$sample = factor(allDomainNumbersBig$sample,levels=allDomainNumbersBig$sample)

#### 3. ranked bar plots (SM4719 excluded) ####
for (dims in list(c(5,3.5,""), c(4.5,2.0,"_tight")))
{
  pdf(file.path(outDir,sprintf("cluster_tixel_size_sample_ranked%s.pdf",dims[3])),width=as.numeric(dims[1]),height=as.numeric(dims[2]))
  print(ggplot(allDomainSizesBig %>% dplyr::filter(sample!="SM4719"),aes(x=sample,y=size)) + geom_col() +
    theme_classic() + xlab("") +
    theme(axis.text.x = element_text(angle=90,hjust=1,vjust=0.5)) + ylab("Mean spatial domain size (tixels)"))
  dev.off()

  pdf(file.path(outDir,sprintf("cluster_size_sample_ranked%s.pdf",dims[3])),width=as.numeric(dims[1]),height=as.numeric(dims[2]))
  print(ggplot(allDomainNumbersBig %>% dplyr::filter(sample!="SM4719"),aes(x=sample,y=size)) + geom_col() +
    theme_classic() + xlab("") +
    theme(axis.text.x = element_text(angle=90,hjust=1,vjust=0.5)) + ylab("Number of spatial domains > 5 tixels"))
  print(ggplot(allDomainNumbers %>% dplyr::filter(sample!="SM4719"),aes(x=sample,y=size)) + geom_col() +
    theme_classic() + xlab("") +
    theme(axis.text.x = element_text(angle=90,hjust=1,vjust=0.5)) + ylab("Number of spatial domains"))
  dev.off()
}

#### 4. representative cluster plots ####
pdf(file.path(outDir,"representative_clusterplots.pdf"),width=3.5,height=3)
p1<-ggplot(allClustsAllSamps %>% dplyr::filter(sample=="SM4275"),
           aes(x=row,y=col,color=cluster)) + geom_point(shape=15,size=1.20) +
  scale_y_reverse() + coord_fixed() +
  theme_classic() + xlab("") + ylab("") +
  scale_color_brewer(palette = "Accent") +
  theme(axis.line = element_blank(), axis.text=element_blank(),axis.ticks=element_blank()) +
  ggtitle("SM4275")
p2<-ggplot(allClustsAllSamps %>% dplyr::filter(sample=="SM4449"),
           aes(x=row,y=col,color=cluster)) + geom_point(shape=15,size=1.20) +
  scale_y_reverse() + coord_fixed() +
  theme_classic() + xlab("") + ylab("") +
  scale_color_brewer(palette = "Accent") +
  theme(axis.line = element_blank(), axis.text=element_blank(),axis.ticks=element_blank()) +
  ggtitle("SM4449")
print(rasterise(p1,dpi=300))
print(rasterise(p2,dpi=300))
dev.off()
