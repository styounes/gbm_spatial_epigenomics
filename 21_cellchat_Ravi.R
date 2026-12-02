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

setwd("/media/styounes/SData/projects/spatial_gbm/data/spatial_trancriptomic_Ravi")
complete.seurat <- readRDS("seurat_Ravi.RDS")

complete.seurat <- complete.seurat[, complete.seurat$sample_id != "UKF270_IDHMutant_T_ST"]
complete.seurat <- complete.seurat[, complete.seurat$sample_id != "UKF268_IDHMutant_T_ST"]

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

complete.seurat$sample <- word(complete.seurat$sample_id, start = 1, sep = "_")
samples <- unique(complete.seurat$sample)

setwd('/media/styounes/SData/projects/spatial_gbm/data/spatial_trancriptomic_Ravi/10XVisium')
spot.size <- 65
file.list <- list.files()
file.list <- file.list[startsWith(file.list, "#UK")]
file.list <- file.list[!str_detect(file.list, "IDH")]
file.list <- paste(file.list, "/outs/spatial/scalefactors_json.json", sep = "")
spatial.factors <- data.frame()
for(sample in file.list) {
  scalefactor <- jsonlite::fromJSON(sample)
  conversion.factor <- spot.size/scalefactor$spot_diameter_fullres
  spatial.factors.w <- data.frame(ratio = conversion.factor, tol = spot.size / 2)
  spatial.factors <- rbind(spatial.factors, spatial.factors.w)
}
rownames(spatial.factors) <- str_remove(word(file.list, start = 1, sep = "/"), "#")

CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation")

complete.seurat <- complete.seurat
data.input <- GetAssayData(complete.seurat, layer = "data", assay = "SCT")
meta <- data.frame(labels = Idents(complete.seurat), samples = complete.seurat$sample_id, row.names = names(Idents(complete.seurat)))
meta$samples <- factor(meta$samples)

spatial.locs <- bind_rows(lapply(Images(complete.seurat), function(x) GetTissueCoordinates(complete.seurat, image = x, scale = NULL)))
spatial.locs <- spatial.locs[, 1:2]

cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels", datatype = "spatial", coordinates = spatial.locs, spatial.factors = spatial.factors)
cellchat@DB <- CellChatDB.use

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "truncatedMean", trim = 0.1, distance.use = FALSE, interaction.range = 250, scale.distance = NULL, contact.dependent = TRUE, contact.range = 100)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

setwd("/media/styounes/SData/projects/spatial_gbm/data/cellchat")
saveRDS(cellchat, "Ravi_spatialrna_combined.RDS")