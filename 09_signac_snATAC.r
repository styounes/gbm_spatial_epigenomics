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

setwd("/media/styounes/SData/projects/spatial_gbm/data/snATAC/")
sm4250.peaks <- read.table(file = "./4250_hg38/outs/peaks.bed", col.names = c("chr", "start", "end"))
sm4218.peaks <- read.table(file = "./4218_hg38/outs/peaks.bed", col.names = c("chr", "start", "end"))
sm4275.peaks <- read.table(file = "./4275_hg38/outs/peaks.bed", col.names = c("chr", "start", "end"))
gr.4250 <- makeGRangesFromDataFrame(sm4250.peaks)
gr.4218 <- makeGRangesFromDataFrame(sm4218.peaks)
gr.4275 <- makeGRangesFromDataFrame(sm4275.peaks)
combined.peaks <- reduce(x = c(gr.4250, gr.4218, gr.4275))
peakwidths <- width(combined.peaks)
combined.peaks <- combined.peaks[peakwidths  < 10000 & peakwidths > 20]

sm4218.metadata <- read.csv(file = "./4218_hg38/outs/singlecell.csv", header = TRUE, row.names = 1)
sm4250.metadata <- read.csv(file = "./4250_hg38/outs/singlecell.csv", header = TRUE, row.names = 1)
sm4275.metadata <- read.csv(file = "./4275_hg38/outs/singlecell.csv", header = TRUE, row.names = 1)

sm4218.frags <- CreateFragmentObject(path = "./4218_hg38/outs/fragments.tsv.gz", cells = rownames(sm4218.metadata))
sm4250.frags <- CreateFragmentObject(path = "./4250_hg38/outs/fragments.tsv.gz", cells = rownames(sm4250.metadata))
sm4275.frags <- CreateFragmentObject(path = "./4275_hg38/outs/fragments.tsv.gz", cells = rownames(sm4275.metadata))

sm4218.counts <- FeatureMatrix(fragments = sm4218.frags, features = combined.peaks, cells = rownames(sm4218.metadata))
sm4250.counts <- FeatureMatrix(fragments = sm4250.frags, features = combined.peaks, cells = rownames(sm4250.metadata))
sm4275.counts <- FeatureMatrix(fragments = sm4275.frags, features = combined.peaks, cells = rownames(sm4275.metadata))

sm4218.chromassay <- CreateChromatinAssay(sm4218.counts, fragments = sm4218.frags)
sm4250.chromassay <- CreateChromatinAssay(sm4250.counts, fragments = sm4250.frags)
sm4275.chromassay <- CreateChromatinAssay(sm4275.counts, fragments = sm4275.frags)

sm4218.signac <- CreateSeuratObject(sm4218.chromassay, assay = "ATAC", meta.data = sm4218.metadata)
sm4250.signac <- CreateSeuratObject(sm4250.chromassay, assay = "ATAC", meta.data = sm4250.metadata)
sm4275.signac <- CreateSeuratObject(sm4275.chromassay, assay = "ATAC", meta.data = sm4275.metadata)

sm4218.signac$sample_id <- "SM4218"
sm4250.signac$sample_id <- "SM4250"
sm4275.signac$sample_id <- "SM4275"

gbm.atac <- merge(x = sm4218.signac, y = list(sm4250.signac, sm4275.signac))

saveRDS(gbm.atac, file = "gbm_signac_combined.RDS")