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

setwd("/media/styounes/SData/projects/spatial_gbm/data/snATAC/spatial_gbm_snATAC_aggr/outs")

counts <- Read10X_h5(filename = "filtered_peak_bc_matrix.h5")
metadata <- read.csv(file = "singlecell.csv", header = TRUE, row.names = 1)
chrom_assay <- CreateChromatinAssay(counts = counts, sep = c(":", "-"), fragments = "fragments.tsv.gz", min.cells = 10, min.features = 200)
gbm.atac <- CreateSeuratObject(counts = chrom_assay, assay = "peaks", meta.data = metadata)

peaks.keep <- seqnames(granges(gbm.atac)) %in% standardChromosomes(granges(gbm.atac))
gbm.atac <- gbm.atac[as.vector(peaks.keep), ]

annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevelsStyle(annotations) <- 'UCSC'
genome(annotations) <- "hg38"
Annotation(gbm.atac) <- annotations

gbm.atac <- NucleosomeSignal(gbm.atac)
gbm.atac <- TSSEnrichment(gbm.atac)
gbm.atac$pct_reads_in_peaks <- gbm.atac$peak_region_fragments / gbm.atac$passed_filters * 100
gbm.atac$blacklist_ratio <- FractionCountsInRegion(object = gbm.atac, assay = 'peaks', regions = blacklist_hg38_unified)

DensityScatter(gbm.atac, x = 'nCount_peaks', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
VlnPlot(object = gbm.atac, features = c('nCount_peaks', 'TSS.enrichment', 'blacklist_ratio', 'nucleosome_signal', 'pct_reads_in_peaks'), pt.size = 0.1, ncol = 5)
FragmentHistogram(gbm.atac)

gbm.atac <- subset(gbm.atac, subset = nCount_peaks > 10000 & TSS.enrichment > 3 & blacklist_ratio < 0.01 & nucleosome_signal < 2 & pct_reads_in_peaks > 25)
x <- gbm.atac@assays$peaks@counts
keep.peaks <- rowSums(x) > 0
gbm.atac <- gbm.atac[keep.peaks, ]

cell.names <- colnames(gbm.atac)
sample_id <- character()
for(i in 1:ncol(gbm.atac)){
    if(str_detect(cell.names[i], "-1")){
        sample_id[i] <- "SM4218"
    } else if(str_detect(cell.names[i], "-2")) {
        sample_id[i] <- "SM4250"
    } else if(str_detect(cell.names[i], "-3")) {
        sample_id[i] <- "SM4275"
    }
}
gbm.atac$sample_id <- sample_id
gbm.atac <- RunTFIDF(gbm.atac)
gbm.atac <- FindTopFeatures(gbm.atac, min.cutoff = 20)
gbm.atac <- RunSVD(gbm.atac)

gbm.atac <- RunUMAP(gbm.atac, dims = 2:30, reduction = 'lsi')
DepthCor(gbm.atac)
DimPlot(gbm.atac, group.by = "sample_id", pt.size = 2)

gbm.atac <- RunHarmony(object = gbm.atac, group.by.vars = 'sample_id', reduction.use = 'lsi', assay.use = 'peaks', project.dim = FALSE)
gbm.atac <- RunUMAP(gbm.atac, dims = 2:30, reduction = 'harmony')
DimPlot(gbm.atac, group.by = "sample_id", pt.size = 3)
gbm.atac <- FindNeighbors(gbm.atac, reduction = 'harmony', dims = 2:30)
gbm.atac <- FindClusters(gbm.atac, verbose = TRUE, algorithm = 3, resolution = 0.3)
DimPlot(gbm.atac, group.by = "seurat_clusters", pt.size = 2.5, label = TRUE)

gene.activities <- GeneActivity(gbm.atac)
gbm.atac[["RNA"]] <- CreateAssayObject(counts = gene.activities)
gbm.atac <- NormalizeData(object = gbm.atac, assay = 'RNA', normalization.method = 'LogNormalize', scale.factor = median(gbm.atac$nCount_RNA))

DefaultAssay(gbm.atac) <- "RNA"
all.markers <- FindAllMarkers(gbm.atac, only.pos = TRUE)
all.markers <- all.markers[all.markers$p_val_adj < 0.05, ]

setwd("/media/styounes/SData/projects/spatial_gbm/data/snATAC/")
initialiseEnvironment(genomeFile="./copyscAT_reference/hg38_chrom_sizes.tsv", cytobandFile="./copyscAT_reference/hg38_1e+06_cytoband_densities_granges.tsv", cpgFile="./copyscAT_reference/hg38_1e+06_cpg_densities.tsv", binSize=1e6, minFrags=1e3, cellSuffix=c("-1", "-2", "-3"), lowerTrim=0.5, upperTrim=0.8)
setwd("/media/styounes/SData/projects/spatial_gbm/analysis/copyscAT/")

setOutputFile("/media/styounes/SData/projects/spatial_gbm/analysis/copyscAT/", "spatial_gbm")
scData <- readInputTable("aggr_copyscAT_output.tsv")
scData_k_norm <- normalizeMatrixN(scData, dividingFactor = 1)
scData_collapse <- collapseChrom3N(scData_k_norm, minimumChromValue = 1, tssEnrich = 1)
scData_collapse <- filterCells(scData_collapse, minimumSegments = 10, minDensity = 0.1)
graphCNVDistribution(scData_collapse, outputSuffix = "")
summaryFunction<-cutAverage
median_iqr <- computeCenters(scData_collapse)
candidate_cnvs<-identifyCNVClusters(scData_collapse,median_iqr,useDummyCells = TRUE,propDummy=0.25,minMix=0.01,deltaMean = 0.03,deltaBIC2 = 0.25,bicMinimum = 0.1, subsetSize=600,fakeCellSD = 0.08, uncertaintyCutoff = 0.55,summaryFunction=summaryFunction,maxClust = 4,mergeCutoff = 3,IQRCutoff= 0.2,medianQuantileCutoff = 0.4)
candidate_cnvs_clean<-clusterCNV(initialResultList = candidate_cnvs,medianIQR = candidate_cnvs[[3]],minDiff=1.5) #= 1.5)
final_cnv_list<-annotateCNV4(candidate_cnvs_clean, saveOutput=TRUE,outputSuffix = "clean_cnv",sdCNV = 0.5,filterResults=TRUE,filterRange=0.8)
smoothedCNVList<-smoothClusters(scDataSampClusters,inputCNVList = final_cnv_list[[3]],percentPositive = 0.4,removeEmpty = FALSE)

cnv.table <- final_cnv_list[[3]]
row.names(cnv.table) <- cnv.table$rowname
cnv.table <- cnv.table[sort(rownames(cnv.table)), 2:ncol(cnv.table)]
gbm.atac <- gbm.atac[, sort(colnames(gbm.atac))]

colnames(gbm.atac)
View(cnv.table)
summary(rownames(cnv.table) %in% colnames(gbm.atac))
cnv.table <- cnv.table[rownames(cnv.table) %in% colnames(gbm.atac), ]

gbm.atac <- gbm.atac[, colnames(gbm.atac) %in% rownames(cnv.table)]
gbm.atac <- AddMetaData(gbm.atac, cnv.table)
FeaturePlot(gbm.atac, features = c("chr10q", "chr7p"), pt.size = 2)
DimPlot(gbm.atac, pt.size = 2, label = TRUE)
FeaturePlot(gbm.atac, features = c("SOX10", "VEGFA", "EGFR"), pt.size = 2)
DimPlot(gbm.atac, group.by = "sample_id", pt.size = 2)

FeaturePlot(gbm.atac, features = "chr10q", pt.size = 3)

diff.features <- c("EGFR", "S100A16", "C1QA", "CD163", "AQP1", "SOX10", "ASCL1", "PDGFRA", "GFAP", "NTRK2", "IL4", "HES4", "CD3D", "IFNG", "IKZF3", "DSP", "ERG", "MOG", "MAG", "MOBP1")
DotPlot(gbm.atac, features = diff.features) + RotatedAxis()
celltypes <- c("Tumor - 1", "Microglia", "Tumor - 2", "Tumor - 3", "Tumor - 4", "Tumor - 5", "T-cells", "Vasculature", "Myelinating Oligodendrocytes")

seurat.clusters <- gbm.atac$seurat_clusters
celltype <- character()
for(i in 1:length(seurat.clusters)){
    if(seurat.clusters[i] == "1"){
        celltype[i] <- "Microglia"
    } else if(seurat.clusters[i] == "5") {
        celltype[i] <- "T-cell"
    } else if(seurat.clusters[i] == "7") {
        celltype[i] <- "Vasculature"
    }  else if(seurat.clusters[i] == "8") {
        celltype[i] <- "Myelinating oligodendrocyte"
    } else {
        celltype[i] <- "Glioblastoma"
    }
}

gbm.atac$celltype <- celltype

DimPlot(gbm.atac, group.by = "celltype", pt.size = 3, label = TRUE, label.size = 6)
FeaturePlot(gbm.atac, features = "SOX10", pt.size = 3)
FeaturePlot(gbm.atac, features = "VEGFA", pt.size = 3)

VlnPlot(gbm.atac, features = "VEGFA", pt.size = 2)
VlnPlot(gbm.atac, features = "SOX10", pt.size = 2)

library(JASPAR2020)
library(TFBSTools)
library(BSgenome.Mmusculus.UCSC.mm10)
library(patchwork)
DefaultAssay(gbm.atac) <- "peaks"

pfm <- getMatrixSet(x= JASPAR2020, opts = list(species = 9606, all_versions = FALSE))
gbm.atac <- AddMotifs(gbm.atac, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pfm)

da_peaks <- FindMarkers(gbm.atac, ident.1 = c("3", "4"), ident.2 = "2", only.pos = TRUE, latent.vars = "nCount_peaks")
top.da.peak <- rownames(da_peaks[da_peaks$p_val_adj < 0.05 & da_peaks$pct.1 > 0.2, ])
enriched.motifs <- FindMotifs(object = gbm.atac, features = top.da.peak)
MotifPlot(object = gbm.atac, motifs = head(rownames(enriched.motifs)))

da_peaks <- FindMarkers(gbm.atac, ident.1 = c("3", "4"), ident.2 = c("2", "0", "6"), only.pos = TRUE, latent.vars = "nCount_peaks")
top.da.peak <- rownames(da_peaks[da_peaks$p_val_adj < 0.05 & da_peaks$pct.1 > 0.2, ])
enriched.motifs <- FindMotifs(object = gbm.atac, features = top.da.peak)
MotifPlot(object = gbm.atac, motifs = head(rownames(enriched.motifs)))

library(EnhancedVolcano)
library(enrichR)
DefaultAssay(gbm.atac) <- "RNA"
da_genes <- FindMarkers(gbm.atac, ident.1 = c("3", "4"), ident.2 = "2", latent.vars = "nCount_peaks")

EnhancedVolcano(da_genes, lab = row.names(da_genes), x = "avg_log2FC", y = "p_val_adj", title = 'SOX10-positive vs VEGFA-positive', drawConnectors = TRUE, widthConnectors = 0.75, pCutoff = 0.005, labSize = 6, FCcutoff = 1.5)
DEenrichRPlot(gbm.atac, ident.1 = c("3", "4"), ident.2 = "2", max.genes = 200, enrich.database = "GO_Biological_Process_2023")
enrichr.genes <- DEenrichRPlot(gbm.atac, ident.1 = c("3", "4"), ident.2 = "2", max.genes = 200, enrich.database = "GO_Biological_Process_2023", return.gene.list = TRUE)
x <- as.data.frame(enrichr.genes)
x <- x[, c("pos.GO_Biological_Process_2023.Term", "pos.GO_Biological_Process_2023.Adjusted.P.value", "pos.GO_Biological_Process_2023.Genes")]
write.table(x, file = "positive_GO_terms_sox10vsvegfa.tsv", row.names = FALSE, quote = FALSE, sep = "\t")

x <- as.data.frame(enrichr.genes)
x <- x[, c("neg.GO_Biological_Process_2023.Term", "neg.GO_Biological_Process_2023.Adjusted.P.value", "neg.GO_Biological_Process_2023.Genes")]
write.table(x, file = "negative_GO_terms_sox10vsvegfa.tsv", row.names = FALSE, quote = FALSE, sep = "\t")


setwd("/media/styounes/SData/projects/spatial_gbm/data/snATAC/")
saveRDS(gbm.atac, "spatial_gbm_aggr_signac.RDS")

gbm.atac <- readRDS("spatial_gbm_aggr_signac.RDS")
