library(Seurat)
library(Signac)
library(dplyr)
library(stringr)
library(ggplot2)
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)
library(future)
library(BiocParallel)
library(harmony)

plan("multicore", workers = 28)
options(future.globals.maxSize = 128 * 1024 ^ 3)
future.seed = TRUE
macs2.path <- "/home/styounes/miniforge3/envs/macs2/bin/macs2"

setwd("/media/styounes/SData/projects/spatial_gbm/data/multiome/")

annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotation) <- paste0('chr', seqlevels(annotation))

sm4683.rna <- Read10X_h5("./SM4683/outs/filtered_feature_bc_matrix.h5")
sm4688.rna <- Read10X_h5("./SM4688/outs/filtered_feature_bc_matrix.h5")

sm4683.fragpath <- "./SM4683/outs/atac_fragments.tsv.gz"
sm4688.fragpath <- "./SM4688/outs/atac_fragments.tsv.gz"
peaks.sm4683 <- read.table(file = "./SM4683/outs/atac_peaks.bed", col.names = c("chr", "start", "end"))
peaks.sm4688 <- read.table(file = "./SM4688/outs/atac_peaks.bed", col.names = c("chr", "start", "end"))
gr.sm4683 <- makeGRangesFromDataFrame(peaks.sm4683)
gr.sm4688 <- makeGRangesFromDataFrame(peaks.sm4688)
combined.peaks <- reduce(x = c(gr.sm4683, gr.sm4688))
peakwidths <- width(combined.peaks)
combined.peaks <- combined.peaks[peakwidths  < 10000 & peakwidths > 20]
md.sm4683 <- read.csv("./SM4683/outs/per_barcode_metrics.csv", row.names = 1, header = TRUE)
md.sm4688 <- read.csv("./SM4688/outs/per_barcode_metrics.csv", row.names = 1, header = TRUE)
md.sm4683 <- md.sm4683[md.sm4683$is_cell == 1, ]
md.sm4688 <- md.sm4688[md.sm4688$is_cell == 1, ]
frags.sm4683 <- CreateFragmentObject(path = sm4683.fragpath, cells = rownames(md.sm4683))
frags.sm4688 <- CreateFragmentObject(path = sm4688.fragpath, cells = rownames(md.sm4688))
sm4683.counts <- FeatureMatrix(fragments = frags.sm4683, features = combined.peaks, cells = rownames(md.sm4683))
sm4688.counts <- FeatureMatrix(fragments = frags.sm4688, features = combined.peaks, cells = rownames(md.sm4688))
sm4683_chromassay <- CreateChromatinAssay(sm4683.counts, fragments = frags.sm4683, annotation = annotation)
sm4688_chromassay <- CreateChromatinAssay(sm4688.counts, fragments = frags.sm4688, annotation = annotation)

sm4683.seurat <- CreateSeuratObject(counts = sm4683.rna$'Gene Expression', assay = "RNA")
sm4683.seurat$sample_id <- "SM4683"
sm4688.seurat <- CreateSeuratObject(counts = sm4688.rna$'Gene Expression', assay = "RNA")
sm4688.seurat$sample_id <- "SM4688"

sm4683.seurat[["ATAC"]] <- sm4683_chromassay
sm4688.seurat[["ATAC"]] <- sm4688_chromassay

gbm.seurat <- merge(sm4683.seurat, sm4688.seurat)

DefaultAssay(gbm.seurat) <- "ATAC"
gbm.seurat <- NucleosomeSignal(gbm.seurat)
gbm.seurat <- TSSEnrichment(gbm.seurat)
gbm.seurat$blacklist_ratio <- FractionCountsInRegion(object = gbm.seurat, assay = 'ATAC', regions = blacklist_hg38_unified)

DensityScatter(gbm.seurat, x = 'nCount_ATAC', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
VlnPlot(object = gbm.seurat, features = c("nCount_RNA", "nCount_ATAC", "TSS.enrichment", "nucleosome_signal", "blacklist_ratio"), ncol = 5, pt.size = 1)
FragmentHistogram(gbm.seurat) + theme(text = element_text(size = 42))

gbm.seurat <- subset(gbm.seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & nCount_RNA < 5000 & nCount_ATAC > 5000 & TSS.enrichment > 3 & blacklist_ratio < 0.01 & nucleosome_signal < 2)
gbm.seurat <- FindTopFeatures(gbm.seurat, min.cutoff = 20)
gbm.seurat <- RunTFIDF(gbm.seurat)
gbm.seurat <- RunSVD(gbm.seurat)

gene.activities <- GeneActivity(gbm.seurat)
gbm.seurat[['GA']] <- CreateAssayObject(counts = gene.activities)
gbm.seurat <- NormalizeData(object = gbm.seurat, assay = 'GA', normalization.method = 'LogNormalize', scale.factor = median(gbm.seurat$nCount_GA))

DefaultAssay(gbm.seurat) <- "RNA"
gbm.seurat <- JoinLayers(gbm.seurat, assay = "RNA")
gbm.seurat <- NormalizeData(gbm.seurat)
gbm.seurat <- FindVariableFeatures(gbm.seurat, selection.method = "vst", nfeatures = 2000)
gbm.seurat <- ScaleData(gbm.seurat)
gbm.seurat <- RunPCA(gbm.seurat)

gbm.seurat <- FindMultiModalNeighbors(gbm.seurat, reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:40), modality.weight.name = "RNA.weight")
gbm.seurat <- RunUMAP(gbm.seurat, nn.name = "weighted.nn", assay = "RNA", verbose = TRUE)
DimPlot(gbm.seurat, group.by = "sample_id", pt.size = 3) + theme(text = element_text(size = 24))

gbm.seurat <- FindNeighbors(gbm.seurat, reduction = "pca", dims = 1:30)
gbm.seurat <- FindClusters(gbm.seurat, verbose = TRUE, resolution = 0.1)
DimPlot(gbm.seurat, group.by = "seurat_clusters", pt.size = 3, label = TRUE, label.size = 6, label.box = TRUE)

DefaultAssay(gbm.seurat) <- "RNA"
all.markers <- FindAllMarkers(gbm.seurat, only.pos = TRUE)
View(all.markers)
diff.features <- c("EGFR", "S100A16", "AQP1", "SOX10", "ASCL1", "PDGFRA", "GFAP", "NTRK2", "HES4", "IKZF3", "DSP", "ERG", "C1QA", "CD163", "IL4", "CD3D", "IFNG", "MOG", "MAG", "MOBP", "KCNA4", "GABRA1", "NEUROD6", "KCNV1")
DotPlot(gbm.seurat, features = diff.features, dot.scale = 8, cluster.idents = TRUE) + RotatedAxis() + theme(text = element_text(size = 24), axis.text = element_text(size = 20)) + ylab("Seurat Cluster")
malig.seurat <- gbm.seurat[, gbm.seurat$seurat_clusters %in% c("1", "2", "5")]

malig.seurat <- FindMultiModalNeighbors(malig.seurat, reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:40), modality.weight.name = "RNA.weight")
malig.seurat <- RunUMAP(malig.seurat, nn.name = "weighted.nn", assay = "RNA", verbose = TRUE)
malig.seurat <- FindNeighbors(malig.seurat, reduction = "pca", dims = 1:30)
malig.seurat <- FindClusters(malig.seurat, verbose = TRUE, resolution = 0.1, algorithm = 3)

DimPlot(malig.seurat, pt.size = 4, label = TRUE, label.size = 6, label.box = TRUE)

DefaultAssay(malig.seurat) <- "RNA"
ir.markers <- c("EFEMP1", "CHI3L1", "CD44", "S100B", "AQP1", "TTYH1")
dl.markers <- c("SOX10", "BCAN", "BCAS1", "INA", "NELL2", "DCX", "STMN2")
FeaturePlot(malig.seurat, features = ir.markers, pt.size = 2)
FeaturePlot(malig.seurat, features = dl.markers, pt.size = 1)
FeaturePlot(malig.seurat, features = "SOX10", pt.size = 3)
FeaturePlot(malig.seurat, features = "CD44", pt.size = 3)

malig.seurat <- AddModuleScore(malig.seurat, features = list(ir.markers), name = "InjuryResponse")
malig.seurat <- AddModuleScore(malig.seurat, features = list(dl.markers), name = "Developmental")

FeaturePlot(malig.seurat, pt.size = 3, features = "InjuryResponse1")
FeaturePlot(malig.seurat, pt.size = 3, features = "Developmental1")
VlnPlot(malig.seurat, features = "InjuryResponse1")
VlnPlot(malig.seurat, features = "Developmental1")

cell_type <- ifelse(malig.seurat$seurat_clusters %in% c("3", "4"), "Injury Response", "Developmental")
malig.seurat$cell.type <- cell_type
Idents(malig.seurat) <- malig.seurat$cell.type

sox10.ga <- malig.seurat[["GA"]]@data["SOX10", ]
sox10.positive <- sox10.ga > 0.5
malig.seurat$sox10.positive <- sox10.positive
Idents(malig.seurat) <- malig.seurat$sox10.positive
Idents(malig.seurat) <- factor(Idents(malig.seurat),
                           levels = c(TRUE, FALSE),
                           labels = c("SOX10-Positive", "SOX10-Negative"))

malig.seurat$VEGFA_status <- ifelse(malig.seurat[["RNA"]]$data["VEGFA", ] > 0, "VEGFA_positive", "VEGFA_negative")
Idents(malig.seurat) <- malig.seurat$VEGFA_status

ir.v.dl <- FindAllMarkers(malig.seurat, only.pos = TRUE)
View(ir.v.dl)

DefaultAssay(gbm.seurat) <- "ATAC"
CoveragePlot(gbm.seurat, region = "SOX10", features = "SOX10", expression.assay = "RNA")
CoveragePlot(gbm.seurat, region = "SOX10")

covplot <- CoveragePlot(malig.seurat, region = "BMP7", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 32))
geneplot <- AnnotationPlot(malig.seurat, region = "BMP7") + theme(text = element_text(size = 24), title = element_text(size = 42))
exprplot <- ExpressionPlot(malig.seurat, features = "BMP7", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 6), widths = c(10, 3))

covplot <- CoveragePlot(malig.seurat, region = "ANGPTL4", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 32))
geneplot <- AnnotationPlot(malig.seurat, region = "ANGPTL4") + theme(text = element_text(size = 24), title = element_text(size = 42))
exprplot <- ExpressionPlot(malig.seurat, features = "ANGPTL4", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 6), widths = c(10, 3))

goi <- "OLIG2"
covplot <- CoveragePlot(malig.seurat, region = goi, annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 32))
geneplot <- AnnotationPlot(malig.seurat, region = goi) + theme(text = element_text(size = 24), title = element_text(size = 42))
exprplot <- ExpressionPlot(malig.seurat, features = goi, assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 6), widths = c(10, 3))

saveRDS(gbm.seurat, "multiome.seurat.RDS")
saveRDS(malig.seurat, "multiome.malignant.seurat.RDS")

gbm.seurat <- readRDS("multiome.seurat.RDS")
malig.seurat <- readRDS("multiome.malignant.seurat.RDS")

setwd("/media/styounes/WData/Bioinformatics/dynamo_gbm/data/calgary_gbm/")
dyn.metadata <- read.csv("./gbm_dynamo/obs.csv")
dyn.obsm <- read.csv("./gbm_dynamo/obsm.csv")

dyn.metadata$CellID <- paste(word(dyn.metadata$CellID, start = 1, sep = "-"), "-1_", word(dyn.metadata$CellID, start = 2, sep = "-"), sep = "")
x <- gbm.seurat[, colnames(gbm.seurat) %in% dyn.metadata$CellID]
dyn.metadata <- dyn.metadata[dyn.metadata$CellID %in% colnames(gbm.seurat), ]

x$umap_ddhodge_potential <- dyn.metadata$umap_ddhodge_potential
x <- FindMultiModalNeighbors(x, reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:40), modality.weight.name = "RNA.weight")
x <- RunUMAP(x, nn.name = "weighted.nn", assay = "RNA", verbose = TRUE)
DimPlot(x, pt.size = 5)
FeaturePlot(x, features = "umap_ddhodge_potential", pt.size = 5)
FeaturePlot(x, features = "CD44", pt.size = 5)

x$umap_ddhodge_potential_group <- cut(x$umap_ddhodge_potential, 
                                      breaks = c(0, 3.125, 6.25, 9.375, 12.5), 
                                      labels = c("Early", "Mid-Early", "Mid-Late", "Late"),
                                      include.lowest = TRUE)

Idents(x) <- x$umap_ddhodge_potential_group

DefaultAssay(x) <- "ATAC"
goi <- "NES"
covplot <- CoveragePlot(x, region = "chr1-156650000-156680000", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 32))
geneplot <- AnnotationPlot(x, region = "chr1-156650000-156680000") + theme(text = element_text(size = 24), title = element_text(size = 42))
exprplot <- ExpressionPlot(x, features = goi, assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 6), widths = c(10, 3))

goi <- "ASCL1"
covplot <- CoveragePlot(x, region = "chr12-102955000-102965000", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 32))
geneplot <- AnnotationPlot(x, region = "chr12-102955000-102965000") + theme(text = element_text(size = 24), title = element_text(size = 42))
exprplot <- ExpressionPlot(x, features = goi, assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 6), widths = c(10, 3))

goi <- "FOS"
covplot <- CoveragePlot(x, region = "chr14-75278000-75283000", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 32))
geneplot <- AnnotationPlot(x, region = "chr14-75278000-75283000") + theme(text = element_text(size = 24), title = element_text(size = 42))
exprplot <- ExpressionPlot(x, features = goi, assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 6), widths = c(10, 3))

DefaultAssay(x) <- "GA"
VlnPlot(x, features = c("FOS", "ASCL1"))
diff.ga <- FindMarkers(x, ident.1 = c("Early", "Mid-Early"), ident.2 = c("Mid-Late", "Late"))

diff.ga["ASCL1",]
diff.ga["FOS",]
diff.ga["JUN",]

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/")
malig.signac <- readRDS("malignant.signac.RDS")
Idents(malig.signac) <- ifelse(Idents(malig.signac) == "SOX10-Positive", "OPC-like", "MES-like")
DefaultAssay(malig.signac) <- "RNA"

VlnPlot(malig.signac, features = c("FOS", "ASCL1"))

diff.ga <- FindMarkers(malig.signac, ident.1 = "OPC-like", ident.2 = "MES-like")
diff.ga["ASCL1",]
diff.ga["FOS",]
diff.ga["JUN",]

DefaultAssay(malig.signac) <- "ATAC"
CoveragePlot(malig.signac, region = "ASCL1", extend.upstream = 10000, extend.downstream = 10000)
CoveragePlot(malig.signac, region = "FOS", extend.upstream = 10000, extend.downstream = 10000)