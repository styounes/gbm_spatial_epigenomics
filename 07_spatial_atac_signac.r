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

plan("multicore", workers = 28)
options(future.globals.maxSize = 128 * 1024 ^ 3)
macs2.path <- "/home/styounes/miniforge3/envs/macs2/bin/macs2"

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")

signac_read_fragments <- function(sample.name) {
    tissue_positions <- read.csv(sprintf("./%s/spatial/tissue_positions_list.csv", sample.name), header = FALSE)
    colnames(tissue_positions) <- c("barcode", "on_tissue", "tixel_row", "tixel_column", "y_coordinate", "x_coordinate")
    cell.barcodes <- paste(tissue_positions$barcode, "1", sep = "-")
    frags <- CreateFragmentObject(path = sprintf("./%s/%s_fragments.tsv.gz", sample.name, sample.name), cells = cell.barcodes)
    peaks <- CallPeaks(frags, macs2.path = macs2.path)
    return(peaks)
}

peaks.list <- list()
granges.list <- list()
sample_ids <- read.table("./samples.txt")
sample_ids <- sample_ids$V1
sample_ids <- sample_ids[!(sample_ids == "SM4719")]

for(sample in sample_ids){
    peaks.obj <- signac_read_fragments(sample)
    peaks.list <- c(peaks.list, list(peaks.obj))
    granges.obj <- makeGRangesFromDataFrame(peaks.obj)
    granges.list <- c(granges.list, list(granges.obj))
}
names(peaks.list) <- sample_ids

temp.granges <- GRanges()
for(i in 1:length(granges.list)){
    temp.granges <- c(temp.granges, granges.list[[i]])
}
combined.peaks <- reduce(x = temp.granges)
peakwidths <- width(combined.peaks)
combined.peaks <- combined.peaks[peakwidths  < 10000 & peakwidths > 20]
rm(temp.granges)

annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevelsStyle(annotations) <- 'UCSC'
genome(annotations) <- "hg38"

library(readxl)
sample_metadata <- as.data.frame(readxl::read_excel("/media/styounes/SData/projects/spatial_gbm/data/sample_metadata_clean.xlsx"))
rownames(sample_metadata) <- sample_metadata$Sample

counts.list <- list()
chromassay.list <- list()
signac.list <- list()
for(sample in sample_ids) {
    tissue_positions <- read.csv(sprintf("./%s/spatial_David/tissue_positions_list_annotated.csv", sample), header = TRUE)
    tissue_positions <- tissue_positions[, c("barcode", "in_tissue", "array_row", "array_col", "row", "col", "label", "class")]
    colnames(tissue_positions) <- c("barcode", "on_tissue", "tixel_row", "tixel_column", "y_coordinate", "x_coordinate", "label", "spot_annotation")
    rownames(tissue_positions) <- tissue_positions$barcode
    cell.barcodes <- paste(tissue_positions$barcode, "1", sep = "-")
    frags <- CreateFragmentObject(path = sprintf("./%s/%s_fragments.tsv.gz", sample, sample), cells = cell.barcodes)
    counts.obj <- FeatureMatrix(fragments = frags, features = combined.peaks, cells = cell.barcodes)
    counts.list <- c(counts.list, list(counts.obj))
    chromassay.obj <- CreateChromatinAssay(counts = counts.obj, min.cells = 10, min.features = 100, fragments = sprintf("./%s/%s_fragments.tsv.gz", sample, sample))
    signac.obj <- CreateSeuratObject(counts = chromassay.obj, assay = "peaks")
    nCount_fragments <- CountFragments(sprintf("./%s/%s_fragments.tsv.gz", sample, sample), cells = cell.barcodes)
    signac.obj$nCount_fragments <- nCount_fragments$reads_counts
    signac.obj <- FRiP(signac.obj, assay = "peaks", total.fragments = "nCount_fragments", col.name = "fraction_reads_in_peaks")
    peaks.keep <- seqnames(granges(signac.obj)) %in% standardChromosomes(granges(signac.obj))
    signac.obj <- signac.obj[as.vector(peaks.keep), ]
    signac.obj$sample_id <- sample
    tissue_positions <- tissue_positions[sort(row.names(tissue_positions)), ]
    signac.obj <- signac.obj[sort(row.names(signac.obj)),]
    signac.obj$on_tissue <- as.logical(tissue_positions$on_tissue)
    signac.obj$spatial_coordinate_row <- tissue_positions$tixel_row
    signac.obj$spatial_coordinate_column <- tissue_positions$tixel_column
    signac.obj$spot_annotation <- tissue_positions$spot_annotation
    signac.obj$age <- sample_metadata[sample, "Age"]
    signac.obj$sex <- sample_metadata[sample, "Sex"]
    signac.obj$histopathology <- sample_metadata[sample, "Histopathology"]
    signac.obj$occurence <- sample_metadata[sample, "Occurence"]
    signac.obj$path_p53 <- sample_metadata[sample, "path_p53"]
    signac.obj$path_TERT_specific <- sample_metadata[sample, "path_TERT_specific"]
    signac.obj$path_TERT <- sample_metadata[sample, "path_TERT"]
    signac.obj$path_MGMT_promoter <- sample_metadata[sample, "path_MGMT_promoter"]
    signac.obj <- signac.obj[, signac.obj$on_tissue]
    Annotation(signac.obj) <- annotations
    signac.list <- c(signac.list, list(signac.obj))
}

gbm.atac <- merge(x = signac.list[[1]], y = signac.list[2:28])
saveRDS(gbm.atac, file = "gbm_atac_complete.RDS")
