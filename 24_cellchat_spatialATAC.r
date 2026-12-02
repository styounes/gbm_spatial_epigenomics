library(Seurat)
library(stringr)
library(NMF)
library(CellChat)
library(dplyr)

setwd("/media/styounes/SData/projects/spatial_gbm/data/cellchatdb")
options(stringsAsFactors = FALSE)
interaction_input <- read.csv(file = 'interaction_input_CellChatDB.csv', row.names = 1)
complex_input <- read.csv(file = 'complex_input_CellChatDB.csv', row.names = 1)
cofactor_input <- read.csv(file = 'cofactor_input_CellChatDB.csv', row.names = 1)
geneInfo <- read.csv(file = 'geneInfo_input_CellChatDB.csv', row.names = 1)
CellChatDB <- list()
CellChatDB$interaction <- interaction_input
CellChatDB$complex <- complex_input
CellChatDB$cofactor <- cofactor_input
CellChatDB$geneInfo <- geneInfo

setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
complete.seurat <- readRDS("gbm_atac_filtered.RDS")

sox10_cutoff <- 0.5
vegfa_cutoff <- 0.5
complete.seurat$SOX10_positive <- FetchData(complete.seurat, vars = "SOX10") > sox10_cutoff
complete.seurat$VEGFA_positive <- FetchData(complete.seurat, vars = "VEGFA") > vegfa_cutoff
complete.seurat$Expression_Category <- with(
  complete.seurat@meta.data,
  ifelse(SOX10_positive & VEGFA_positive, "Positive for Both",
         ifelse(SOX10_positive & !VEGFA_positive, "SOX10 Positive",
                ifelse(!SOX10_positive & VEGFA_positive, "VEGFA Positive",
                       "Negative for Both")))
)
Idents(complete.seurat) <- complete.seurat$Expression_Category

samples <- unique(complete.seurat$sample_id)

setwd('/media/styounes/SData/projects/spatial_gbm/data/fragments')
spot.size <- 65
file.list <- samples
file.list <- paste(samples, "/spatial/", sep = "")
i <- 1

spatial.factors <- data.frame()
tissue.coordinates.complete <- data.frame()
for(sample in file.list) {
  setwd(sprintf("/media/styounes/SData/projects/spatial_gbm/data/fragments/%s", sample))
  scalefactor <- jsonlite::fromJSON(readLines("scalefactors_json.json"))
  conversion.factor <- spot.size/scalefactor$spot_diameter_fullres
  spatial.factors.w <- data.frame(ratio = conversion.factor, tol = spot.size / 2)
  spatial.factors <- rbind(spatial.factors, spatial.factors.w)
  tissue.coordinates <- read.csv("tissue_positions_list.csv", header = FALSE)
  row.names(tissue.coordinates) <- paste(tissue.coordinates$V1, "-1", "_", i, sep = "")
  tissue.coordinates <- tissue.coordinates[rownames(tissue.coordinates) %in% colnames(complete.seurat), 5:6]
  tissue.coordinates.complete <- rbind(tissue.coordinates.complete, tissue.coordinates)
  i <- i + 1
}
rownames(spatial.factors) <- samples
complete.seurat <- complete.seurat[,colnames(complete.seurat) %in% rownames(tissue.coordinates.complete)]

CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation")

data.input <- GetAssayData(complete.seurat, layer = "data", assay = "RNA")
meta <- data.frame(labels = Idents(complete.seurat), samples = complete.seurat$sample_id, row.names = names(Idents(complete.seurat)))
meta$samples <- factor(meta$samples)

spatial.locs <- bind_rows(lapply(Images(complete.seurat), function(x) GetTissueCoordinates(complete.seurat, image = x, scale = NULL)))
spatial.locs <- spatial.locs[, 1:2]

cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels", datatype = "spatial", coordinates = tissue.coordinates.complete, spatial.factors = spatial.factors)
cellchat@DB <- CellChatDB.use

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "truncatedMean", trim = 0.1, distance.use = FALSE, interaction.range = 250, scale.distance = NULL, contact.dependent = TRUE, contact.range = 100)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

setwd("/media/styounes/SData/projects/spatial_gbm/data/cellchat")
saveRDS(cellchat, "spatialATAC_combined.RDS")
