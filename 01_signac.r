library(Seurat)
library(Signac)
library(stringr)
library(GenomicRanges)
library(EnsDb.Hsapiens.v86)

setwd("/media/styounes/SData/projects/spatial_gbm/data")

sm4664.seurat <- readRDS("./SM4664/SM4664_seurat.RDS")
sm4520.seurat <- readRDS("./SM4520/SM4520_seurat.RDS")
sm4486.seurat <- readRDS("./SM4486/SM4486_seurat.RDS")

sm4664.barcodes <- paste(colnames(sm4664.seurat), "1", sep = "-")
sm4520.barcodes <- paste(colnames(sm4520.seurat), "1", sep = "-")
sm4486.barcodes <- paste(colnames(sm4486.seurat), "1", sep = "-")

sm4664.frags <- CreateFragmentObject(path = "./SM4664/SM4664_fragments.tsv.gz", cells = sm4664.barcodes)
sm4520.frags <- CreateFragmentObject(path = "./SM4520/SM4520_fragments.tsv.gz", cells = sm4520.barcodes)
sm4486.frags <- CreateFragmentObject(path = "./SM4486/SM4486_fragments.tsv.gz", cells = sm4486.barcodes)

sm4664.peaks <- CallPeaks(sm4664.frags, macs2.path = "/home/styounes/miniforge3/envs/macs2/bin/macs2")
sm4520.peaks <- CallPeaks(sm4520.frags, macs2.path = "/home/styounes/miniforge3/envs/macs2/bin/macs2")
sm4486.peaks <- CallPeaks(sm4486.frags, macs2.path = "/home/styounes/miniforge3/envs/macs2/bin/macs2")

sm4664.counts <- FeatureMatrix(fragments = sm4664.frags, features = sm4664.peaks, cells = sm4664.barcodes)
sm4520.counts <- FeatureMatrix(fragments = sm4520.frags, features = sm4520.peaks, cells = sm4520.barcodes)
sm4486.counts <- FeatureMatrix(fragments = sm4486.frags, features = sm4486.peaks, cells = sm4486.barcodes)

sm4664.chromassay <- CreateChromatinAssay(counts = sm4664.counts, min.cells = 10, min.features = 100, fragments = "./SM4664/SM4664_fragments.tsv.gz")
sm4520.chromassay <- CreateChromatinAssay(counts = sm4520.counts, min.cells = 10, min.features = 100, fragments = "./SM4520/SM4520_fragments.tsv.gz")
sm4486.chromassay <- CreateChromatinAssay(counts = sm4486.counts, min.cells = 10, min.features = 100, fragments = "./SM4486/SM4486_fragments.tsv.gz")

sm4664.seurat <- CreateSeuratObject(counts = sm4664.chromassay, assay = "peaks")
sm4520.seurat <- CreateSeuratObject(counts = sm4520.chromassay, assay = "peaks")
sm4486.seurat <- CreateSeuratObject(counts = sm4486.chromassay, assay = "peaks")

nCount_fragments <- CountFragments("./SM4664/SM4664_fragments.tsv.gz", cells = sm4664.barcodes)
sm4664.seurat$nCount_fragments <- nCount_fragments$reads_count
nCount_fragments <- CountFragments("./SM4520/SM4520_fragments.tsv.gz", cells = sm4520.barcodes)
sm4520.seurat$nCount_fragments <- nCount_fragments$reads_count
nCount_fragments <- CountFragments("./SM4486/SM4486_fragments.tsv.gz", cells = sm4486.barcodes)
sm4486.seurat$nCount_fragments <- nCount_fragments$reads_count

sm4664.seurat <- FRiP(sm4664.seurat, assay = "peaks", total.fragments = "nCount_fragments", col.name = "fraction_reads_in_peaks")
sm4520.seurat <- FRiP(sm4520.seurat, assay = "peaks", total.fragments = "nCount_fragments", col.name = "fraction_reads_in_peaks")
sm4486.seurat <- FRiP(sm4486.seurat, assay = "peaks", total.fragments = "nCount_fragments", col.name = "fraction_reads_in_peaks")

peaks.keep <- seqnames(granges(sm4664.seurat)) %in% standardChromosomes(granges(sm4664.seurat))
sm4664.seurat <- sm4664.seurat[as.vector(peaks.keep), ]
peaks.keep <- seqnames(granges(sm4520.seurat)) %in% standardChromosomes(granges(sm4520.seurat))
sm4520.seurat <- sm4520.seurat[as.vector(peaks.keep), ]
peaks.keep <- seqnames(granges(sm4486.seurat)) %in% standardChromosomes(granges(sm4486.seurat))
sm4486.seurat <- sm4486.seurat[as.vector(peaks.keep), ]

sm4664.seurat$sample_id <- "SM4664"
sm4520.seurat$sample_id <- "SM4520"
sm4486.seurat$sample_id <- "SM4486"

barcodes <- read.table(paste("./SM4664/SM4664_spatial/tissue_positions_list.csv", sep = ""), sep = ",")
colnames(barcodes) <- c("barcode", "on_tissue", "tixel_row", "tixel_column", "y_coordinate", "x_coordinate")
row.names(barcodes) <- barcodes$barcode
barcodes <- barcodes[ , 2:6]
barcodes <- barcodes[sort(row.names(barcodes)), ]
sm4664.seurat <- sm4664.seurat[sort(row.names(sm4664.seurat)),]
sm4664.seurat$on_tissue <- as.logical(barcodes$on_tissue)
sm4664.seurat$spatial_coordinate_row <- barcodes$tixel_row
sm4664.seurat$spatial_coordinate_column <- barcodes$tixel_column
sm4664.seurat <- sm4664.seurat[, sm4664.seurat$on_tissue]

barcodes <- read.table(paste("./SM4520/SM4520_spatial/tissue_positions_list.csv", sep = ""), sep = ",")
colnames(barcodes) <- c("barcode", "on_tissue", "tixel_row", "tixel_column", "y_coordinate", "x_coordinate")
row.names(barcodes) <- barcodes$barcode
barcodes <- barcodes[ , 2:6]
barcodes <- barcodes[sort(row.names(barcodes)), ]
sm4520.seurat <- sm4520.seurat[sort(row.names(sm4520.seurat)),]
sm4520.seurat$on_tissue <- as.logical(barcodes$on_tissue)
sm4520.seurat$spatial_coordinate_row <- barcodes$tixel_row
sm4520.seurat$spatial_coordinate_column <- barcodes$tixel_column
sm4520.seurat <- sm4520.seurat[, sm4520.seurat$on_tissue]

barcodes <- read.table(paste("./SM4486/SM4486_spatial/tissue_positions_list.csv", sep = ""), sep = ",")
colnames(barcodes) <- c("barcode", "on_tissue", "tixel_row", "tixel_column", "y_coordinate", "x_coordinate")
row.names(barcodes) <- barcodes$barcode
barcodes <- barcodes[ , 2:6]
barcodes <- barcodes[sort(row.names(barcodes)), ]
sm4486.seurat <- sm4486.seurat[sort(row.names(sm4486.seurat)),]
sm4486.seurat$on_tissue <- as.logical(barcodes$on_tissue)
sm4486.seurat$spatial_coordinate_row <- barcodes$tixel_row
sm4486.seurat$spatial_coordinate_column <- barcodes$tixel_column
sm4486.seurat <- sm4486.seurat[, sm4486.seurat$on_tissue]

annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevelsStyle(annotations) <- 'UCSC'
genome(annotations) <- "hg38"
Annotation(sm4664.seurat) <- annotations
Annotation(sm4520.seurat) <- annotations
Annotation(sm4486.seurat) <- annotations

# compute nucleosome signal score per cell
sm4664.seurat <- NucleosomeSignal(object = sm4664.seurat)
sm4520.seurat <- NucleosomeSignal(object = sm4520.seurat)
sm4486.seurat <- NucleosomeSignal(object = sm4486.seurat)

# compute TSS enrichment score per cell
sm4664.seurat <- TSSEnrichment(object = sm4664.seurat)
sm4520.seurat <- TSSEnrichment(object = sm4520.seurat)
sm4486.seurat <- TSSEnrichment(object = sm4486.seurat)

# add blacklist ratio
sm4664.seurat$blacklist_ratio <- FractionCountsInRegion(object = sm4664.seurat, assay = 'peaks', regions = blacklist_hg38_unified)
sm4520.seurat$blacklist_ratio <- FractionCountsInRegion(object = sm4520.seurat, assay = 'peaks', regions = blacklist_hg38_unified)
sm4486.seurat$blacklist_ratio <- FractionCountsInRegion(object = sm4486.seurat, assay = 'peaks', regions = blacklist_hg38_unified)

sm4664.seurat <- RunTFIDF(sm4664.seurat)
sm4520.seurat <- RunTFIDF(sm4520.seurat)
sm4486.seurat <- RunTFIDF(sm4486.seurat)

sm4664.seurat <- FindTopFeatures(sm4664.seurat, min.cutoff = 'q0')
sm4520.seurat <- FindTopFeatures(sm4520.seurat, min.cutoff = 'q0')
sm4486.seurat <- FindTopFeatures(sm4486.seurat, min.cutoff = 'q0')

sm4664.seurat <- RunSVD(sm4664.seurat)
sm4520.seurat <- RunSVD(sm4520.seurat)
sm4486.seurat <- RunSVD(sm4486.seurat)

DepthCor(sm4664.seurat)
DepthCor(sm4520.seurat)
DepthCor(sm4486.seurat)

sm4664.seurat <- RunUMAP(object = sm4664.seurat, reduction = 'lsi', dims = 2:30)
sm4520.seurat <- RunUMAP(object = sm4520.seurat, reduction = 'lsi', dims = 2:30)
sm4486.seurat <- RunUMAP(object = sm4486.seurat, reduction = 'lsi', dims = 2:30)

sm4664.seurat <- FindNeighbors(object = sm4664.seurat, reduction = 'lsi', dims = 2:30)
sm4520.seurat <- FindNeighbors(object = sm4520.seurat, reduction = 'lsi', dims = 2:30)
sm4486.seurat <- FindNeighbors(object = sm4486.seurat, reduction = 'lsi', dims = 2:30)

sm4664.seurat <- FindClusters(object = sm4664.seurat, verbose = FALSE, algorithm = 3)
sm4520.seurat <- FindClusters(object = sm4520.seurat, verbose = FALSE, algorithm = 3)
sm4486.seurat <- FindClusters(object = sm4486.seurat, verbose = FALSE, algorithm = 3)

sm4664.seurat$cluster_str <- paste("cluster", sm4664.seurat$seurat_clusters, sep = "_")
sm4520.seurat$cluster_str <- paste("cluster", sm4520.seurat$seurat_clusters, sep = "_")
sm4486.seurat$cluster_str <- paste("cluster", sm4486.seurat$seurat_clusters, sep = "_")

SeuratDisk::SaveH5Seurat(sm4664.seurat, filename = "SM4664_ATAC.h5Seurat", verbose = TRUE, overwrite = TRUE)
SeuratDisk::SaveH5Seurat(sm4520.seurat, filename = "SM4520_ATAC.h5Seurat", verbose = TRUE, overwrite = TRUE)
SeuratDisk::SaveH5Seurat(sm4486.seurat, filename = "SM4486_ATAC.h5Seurat", verbose = TRUE, overwrite = TRUE)

SeuratDisk::Convert(source = "SM4664_ATAC.h5Seurat", dest = "h5ad", verbose = TRUE)
SeuratDisk::Convert(source = "SM4520_ATAC.h5Seurat", dest = "h5ad", verbose = TRUE)
SeuratDisk::Convert(source = "SM4486_ATAC.h5Seurat", dest = "h5ad", verbose = TRUE)