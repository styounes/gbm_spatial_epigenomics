library(CopyscAT)
library(Seurat)
library(Signac)
library(stringr)
library(GenomicRanges)
library(EnsDb.Hsapiens.v86)
library(future)
library(BiocParallel)
library(harmony)
library(clusterProfiler)
library(org.Hs.eg.db)

library(BSgenome.Hsapiens.UCSC.hg38)

plan("multicore", workers = 28)
options(future.globals.maxSize = 128 * 1024 ^ 3)
future.seed = TRUE

setwd("/media/styounes/SData/projects/spatial_gbm/data/snATAC/")

gbm.atac <- readRDS("gbm_signac_combined.RDS")

peaks.keep <- seqnames(granges(gbm.atac)) %in% standardChromosomes(granges(gbm.atac))
gbm.atac <- gbm.atac[as.vector(peaks.keep), ]
gbm.atac <- gbm.atac[ , gbm.atac$nCount_ATAC > 100]

annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevelsStyle(annotations) <- 'UCSC'
genome(annotations) <- "hg38"
Annotation(gbm.atac) <- annotations

gbm.atac <- NucleosomeSignal(gbm.atac)
gbm.atac <- TSSEnrichment(gbm.atac)
gbm.atac$pct_reads_in_peaks <- gbm.atac$peak_region_fragments / gbm.atac$passed_filters * 100
gbm.atac$blacklist_ratio <- FractionCountsInRegion(object = gbm.atac, assay = 'ATAC', regions = blacklist_hg38_unified)

DensityScatter(gbm.atac, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
VlnPlot(object = gbm.atac, features = c('nCount_ATAC', 'TSS.enrichment', 'blacklist_ratio', 'nucleosome_signal', 'pct_reads_in_peaks'), pt.size = 0.1, ncol = 5)
FragmentHistogram(gbm.atac)

gbm.atac <- subset(gbm.atac, subset = nCount_ATAC > 1000 & TSS.enrichment > 3 & blacklist_ratio < 0.01 & nucleosome_signal < 2 & pct_reads_in_peaks > 25)
x <- gbm.atac@assays$ATAC@counts
keep.peaks <- rowSums(x) > 0
gbm.atac <- gbm.atac[keep.peaks, ]

gbm.atac <- RunTFIDF(gbm.atac)
gbm.atac <- FindTopFeatures(gbm.atac, min.cutoff = 20)
gbm.atac <- RunSVD(gbm.atac)
gbm.atac <- RunUMAP(gbm.atac, dims = 2:50, reduction = 'lsi')
DepthCor(gbm.atac)
DimPlot(gbm.atac, group.by = "sample_id", pt.size = 2)

gbm.atac <- FindNeighbors(gbm.atac, reduction = 'lsi', dims = 2:30)
gbm.atac <- FindClusters(gbm.atac, verbose = TRUE, algorithm = 3)
DimPlot(gbm.atac, group.by = "seurat_clusters", pt.size = 2.5, label = TRUE)

gene.activities <- GeneActivity(gbm.atac)
gbm.atac[["RNA"]] <- CreateAssayObject(counts = gene.activities)
gbm.atac <- NormalizeData(object = gbm.atac, assay = 'RNA', normalization.method = 'LogNormalize', scale.factor = median(gbm.atac$nCount_RNA))
DefaultAssay(gbm.atac) <- "RNA"
FeaturePlot(gbm.atac, features = c("SOX10", "VEGFA"), pt.size = 2)
FeaturePlot(gbm.atac, features = "nCount_ATAC", pt.size = 2)

DefaultAssay(gbm.atac) <- "ATAC"
gbm.atac <- RunHarmony(object = gbm.atac, group.by.vars = 'sample_id', reduction.use = 'lsi', assay.use = 'peaks', project.dim = FALSE)
gbm.atac <- RunUMAP(gbm.atac, dims = 2:30, reduction = 'harmony')
DimPlot(gbm.atac, group.by = 'sample_id', pt.size = 2.5, label = TRUE)
DepthCor(gbm.atac, reduction = "harmony")
gbm.atac <- FindNeighbors(gbm.atac, reduction = 'harmony', dims = 2:30)
gbm.atac <- FindClusters(gbm.atac, verbose = TRUE, algorithm = 3, resolution = 0.4)
DimPlot(gbm.atac, group.by = "seurat_clusters", pt.size = 2.5, label = TRUE)

DefaultAssay(gbm.atac) <- "RNA"
Idents(gbm.atac) <- gbm.atac$seurat_clusters
all.markers <- FindAllMarkers(gbm.atac, only.pos = TRUE)
all.markers <- all.markers[all.markers$p_val_adj < 0.05, ]
sox10.clusters <- all.markers[all.markers$gene == "SOX10",]
vegfa.clusters <- all.markers[all.markers$gene == "VEGFA",]

c0.markers <- all.markers[all.markers$cluster == "3", ]

initialiseEnvironment(genomeFile="./copyscAT_reference/hg38_chrom_sizes.tsv",
                      cytobandFile="./copyscAT_reference/hg38_1e+06_cytoband_densities_granges.tsv",
                      cpgFile="./copyscAT_reference/hg38_1e+06_cpg_densities.tsv",
                      binSize=1e6,
                      minFrags=1e4,
                      cellSuffix=c("-1"),
                      lowerTrim=0.5,
                      upperTrim=0.8)

setwd("/media/styounes/SData/projects/spatial_gbm/analysis/copyscAT/")

run_copyscAT <- function(sample_id) {
    setOutputFile("/media/styounes/SData/projects/spatial_gbm/analysis/copyscAT/", paste("SM", sample_id, sep = ""))
    scData <- readInputTable(sprintf("%s_hg38_copyscAT_output.tsv", sample_id))
    scData_k_norm <- normalizeMatrixN(scData, dividingFactor = 1)
    scData_collapse <- collapseChrom3N(scData_k_norm, minimumChromValue = 1, tssEnrich = 1)
    scData_collapse <- filterCells(scData_collapse, minimumSegments = 10, minDensity = 0.1)
    graphCNVDistribution(scData_collapse, outputSuffix = "")
    summaryFunction<-cutAverage
    median_iqr <- computeCenters(scData_collapse)
    nmf_results<-identifyNonNeoplastic(scData_collapse,methodHclust="ward.D",cutHeight = 0.4)
    write.table(x=rownames_to_column(data.frame(nmf_results$cellAssigns),var="Barcode"),file=str_c(scCNVCaller$locPrefix,scCNVCaller$outPrefix,"_nmf_clusters.csv"),quote=FALSE,row.names = FALSE,sep=",")
    print(paste("Normal cluster is: ",nmf_results$clusterNormal))
    median_iqr <- computeCenters(scData_collapse %>% select(chrom,nmf_results$normalBarcodes),summaryFunction=summaryFunction)
    candidate_cnvs<-identifyCNVClusters(scData_collapse,median_iqr,useDummyCells = TRUE,propDummy=0.25,minMix=0.01,deltaMean = 0.03,deltaBIC2 = 0.25,bicMinimum = 0.1, subsetSize=800,fakeCellSD = 0.09, uncertaintyCutoff = 0.65,summaryFunction=summaryFunction,maxClust = 4,mergeCutoff = 3,IQRCutoff = 0.25,medianQuantileCutoff = -1,normalCells=nmf_results$normalBarcodes) 
    candidate_cnvs_clean<-clusterCNV(initialResultList = candidate_cnvs,medianIQR = candidate_cnvs[[3]],minDiff=1.0) #= 1.5)
    final_cnv_list<-annotateCNV4(candidate_cnvs_clean, saveOutput=TRUE,outputSuffix = "clean_cnv",sdCNV = 0.6,filterResults=TRUE,filterRange=0.4)
    smoothedCNVList<-smoothClusters(scDataSampClusters,inputCNVList = final_cnv_list[[3]],percentPositive = 0.4,removeEmpty = FALSE)
    return(smoothedCNVList)
}

sm4218.cnv <- run_copyscAT("4218")
sm4218.cnv$Barcode <- paste(sm4218.cnv$Barcode, "_1", sep = "")
sm4250.cnv <- run_copyscAT("4250")
sm4250.cnv$Barcode <- paste(sm4250.cnv$Barcode, "_2", sep = "")
sm4275.cnv <- run_copyscAT("4275")
sm4275.cnv$Barcode <- paste(sm4275.cnv$Barcode, "_3", sep = "")