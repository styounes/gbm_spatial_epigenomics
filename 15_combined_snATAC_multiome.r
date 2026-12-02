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
macs2.path <- "/home/styounes/miniforge3/envs/macs2/bin/macs2"

setwd("/media/styounes/SData/projects/spatial_gbm/data/")

peaks.sm4218 <- read.table(file = "./snATAC/4218_hg38/outs/peaks.bed", col.names = c("chr", "start", "end"))
peaks.sm4250 <- read.table(file = "./snATAC/4250_hg38/outs/peaks.bed", col.names = c("chr", "start", "end"))
peaks.sm4275 <- read.table(file = "./snATAC/4275_hg38/outs/peaks.bed", col.names = c("chr", "start", "end"))
peaks.sm4683 <- read.table(file = "./multiome/SM4683/outs/atac_peaks.bed", col.names = c("chr", "start", "end"))
peaks.sm4688 <- read.table(file = "./multiome/SM4688/outs/atac_peaks.bed", col.names = c("chr", "start", "end"))

gr.sm4218 <- makeGRangesFromDataFrame(peaks.sm4218)
gr.sm4250 <- makeGRangesFromDataFrame(peaks.sm4250)
gr.sm4275 <- makeGRangesFromDataFrame(peaks.sm4275)
gr.sm4683 <- makeGRangesFromDataFrame(peaks.sm4683)
gr.sm4688 <- makeGRangesFromDataFrame(peaks.sm4688)

combined.peaks <- reduce(x = c(gr.sm4218, gr.sm4250, gr.sm4275, gr.sm4683, gr.sm4688))
peakwidths <- width(combined.peaks)
combined.peaks <- combined.peaks[peakwidths  < 10000 & peakwidths > 20]

md.sm4218 <- read.table(file = "./snATAC/4218_hg38/outs/singlecell.csv", stringsAsFactors = FALSE, sep = ",", header = TRUE, row.names = 1)[-1, ]
md.sm4218$barcode <- rownames(md.sm4218)
md.sm4218 <- md.sm4218[, c("is__cell_barcode", "total", "unmapped", "lowmapq", "duplicate", "chimeric", "mitochondrial", "passed_filters", "TSS_fragments", "peak_region_fragments", "peak_region_cutsites", "barcode")]
md.sm4250 <- read.table(file = "./snATAC/4250_hg38/outs/singlecell.csv", stringsAsFactors = FALSE, sep = ",", header = TRUE, row.names = 1)[-1, ]
md.sm4250$barcode <- rownames(md.sm4250)
md.sm4250 <- md.sm4250[, c("is__cell_barcode", "total", "unmapped", "lowmapq", "duplicate", "chimeric", "mitochondrial", "passed_filters", "TSS_fragments", "peak_region_fragments", "peak_region_cutsites", "barcode")]
md.sm4275 <- read.table(file = "./snATAC/4275_hg38/outs/singlecell.csv", stringsAsFactors = FALSE, sep = ",", header = TRUE, row.names = 1)[-1, ]
md.sm4275$barcode <- rownames(md.sm4275)
md.sm4275 <- md.sm4275[, c("is__cell_barcode", "total", "unmapped", "lowmapq", "duplicate", "chimeric", "mitochondrial", "passed_filters", "TSS_fragments", "peak_region_fragments", "peak_region_cutsites", "barcode")]

md.sm4683 <- read.table(file = "./multiome/SM4683/outs/per_barcode_metrics.csv", stringsAsFactors = FALSE, sep = ",", header = TRUE, row.names = 1)[-1, ]
md.sm4683 <- md.sm4683[, c(1, 3, 21:30)]
colnames(md.sm4683) <- c("barcode", "is__cell_barcode", "total", "unmapped", "lowmapq", "duplicate", "chimeric", "mitochondrial", "passed_filters", "TSS_fragments", "peak_region_fragments", "peak_region_cutsites")

md.sm4688 <- read.table(file = "./multiome/SM4688/outs/per_barcode_metrics.csv", stringsAsFactors = FALSE, sep = ",", header = TRUE, row.names = 1)[-1, ]
md.sm4688 <- md.sm4688[, c(1, 3, 21:30)]
colnames(md.sm4688) <- c("barcode", "is__cell_barcode", "total", "unmapped", "lowmapq", "duplicate", "chimeric", "mitochondrial", "passed_filters", "TSS_fragments", "peak_region_fragments", "peak_region_cutsites")

md.sm4218 <- md.sm4218[md.sm4218$is__cell_barcode == 1, ]
md.sm4250 <- md.sm4250[md.sm4250$is__cell_barcode == 1, ]
md.sm4275 <- md.sm4275[md.sm4275$is__cell_barcode == 1, ]
md.sm4683 <- md.sm4683[md.sm4683$is__cell_barcode == 1, ]
md.sm4688 <- md.sm4688[md.sm4688$is__cell_barcode == 1, ]

frags.sm4218 <- CreateFragmentObject(path = "./snATAC/4218_hg38/outs/fragments.tsv.gz", cells = md.sm4218$barcode)
frags.sm4250 <- CreateFragmentObject(path = "./snATAC/4250_hg38/outs/fragments.tsv.gz", cells = md.sm4250$barcode)
frags.sm4275 <- CreateFragmentObject(path = "./snATAC/4275_hg38/outs/fragments.tsv.gz", cells = md.sm4275$barcode)
frags.sm4683 <- CreateFragmentObject(path = "./multiome/SM4683/outs/atac_fragments.tsv.gz", cells = md.sm4683$barcode)
frags.sm4688 <- CreateFragmentObject(path = "./multiome/SM4688/outs/atac_fragments.tsv.gz", cells = md.sm4688$barcode)

sm4218.counts <- FeatureMatrix(fragments = frags.sm4218, features = combined.peaks, cells = md.sm4218$barcode)
sm4250.counts <- FeatureMatrix(fragments = frags.sm4250, features = combined.peaks, cells = md.sm4250$barcode)
sm4275.counts <- FeatureMatrix(fragments = frags.sm4275, features = combined.peaks, cells = md.sm4275$barcode)
sm4683.counts <- FeatureMatrix(fragments = frags.sm4683, features = combined.peaks, cells = md.sm4683$barcode)
sm4688.counts <- FeatureMatrix(fragments = frags.sm4688, features = combined.peaks, cells = md.sm4688$barcode)

sm4218.assay <- CreateChromatinAssay(sm4218.counts, fragments = frags.sm4218)
sm4250.assay <- CreateChromatinAssay(sm4250.counts, fragments = frags.sm4250)
sm4275.assay <- CreateChromatinAssay(sm4275.counts, fragments = frags.sm4275)
sm4683.assay <- CreateChromatinAssay(sm4683.counts, fragments = frags.sm4683)
sm4688.assay <- CreateChromatinAssay(sm4688.counts, fragments = frags.sm4688)

sm4218 <- CreateSeuratObject(sm4218.assay, assay = "ATAC", meta.data = md.sm4218)
sm4250 <- CreateSeuratObject(sm4250.assay, assay = "ATAC", meta.data = md.sm4250)
sm4275 <- CreateSeuratObject(sm4275.assay, assay = "ATAC", meta.data = md.sm4275)
sm4683 <- CreateSeuratObject(sm4683.assay, assay = "ATAC", meta.data = md.sm4683)
sm4688 <- CreateSeuratObject(sm4688.assay, assay = "ATAC", meta.data = md.sm4688)

sm4218$sample_id <- "SM4218"
sm4250$sample_id <- "SM4250"
sm4275$sample_id <- "SM4275"
sm4683$sample_id <- "SM4683"
sm4688$sample_id <- "SM4688"

gbm.atac <- merge(x = sm4218, y = list(sm4250, sm4275, sm4683, sm4688), add.cell.ids = c("SM4218", "SM4250", "SM4275", "SM4683", "SM4688"))
saveRDS(gbm.atac, file = "./combined_snATAC_multiome/combined_snATAC_multiome_signac.RDS")
