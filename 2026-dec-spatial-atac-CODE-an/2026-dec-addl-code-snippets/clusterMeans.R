## clusterMeans.R
## RECONSTRUCTED Oct 2026 -- original was wiped. Copied from ~/Research/analysis/scripts/R/domain_list.R
## (same date and same output names as cluster_means/genesByBayesClusts.Rds / peaksByCluster.Rds, 20 Aug 2025).
## Needs the ArchR project loaded as `proj`; not re-run during reconstruction. Note the code uses
## tmpData before it is defined (lines run out of order in the console) -- run the tmpData lines first.

domainLists<-readRDS("all_samples_clusters_and_domains_with_coords.Rds")

left_join(tmpData,domainLists |> mutate(barcode=sprintf("%s-1",barcode)))
tmpDataWithDomains = left_join(tmpData,domainLists |> mutate(barcode=sprintf("%s-1",barcode)))
tmpData = data.frame(proj@cellColData)
library(tibble)
tmpData = rownames_to_column(tmpData,var="barcode")
tmpDataWithDomains = tmpDataWithDomains |> mutate(cluster=sprintf("%s_%s",Sample,cluster))
proj@cellColData$clusterBayes = tmpDataWithDomains$cluster
peakData <- getMatrixFromProject(proj,useMatrix="PeakMatrix")
peakData@assays@data$PeakMatrix
modelMatr = model.matrix(~0 + factor(proj@cellColData$clusterBayes)
)
peaksByCluster <- peakData@assays@data$PeakMatrix %*% modelMatr
#TODO: add normalization

peaksByCluster <- sweep(peaksByCluster,2,colSums(modelMatr),"/")
fragsBySpot <- peakData$nFrags %*% modelMatr

#normalize by total fragments per cluster
peaksByClusterNorm <- sweep(peaksByCluster,2,fragsBySpot <- peakData$nFrags %*% modelMatr,"/")

#analysis of gene model matrices

modelMatr = model.matrix(~0 + factor(proj@cellColData$clusterBayes)
)
geneMat <- getMatrixFromProject(proj)

genesByCluster <- geneMat@assays@data$GeneScoreMatrix %*% modelMatr
genesByCluster <- sweep(genesByCluster,2,colSums(modelMatr),"/")
geneMat@elementMetadata
geneMat@elementMetadata$name
rownames(genesByCluster) <- geneMat@elementMetadata$name
genesByCluster
saveRDS(genesByCluster,file="genesByBayesClusts.Rds")
#similar analyses for gene matrix
