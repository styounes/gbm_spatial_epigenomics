library(Seurat)
library(Signac)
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

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/")
gbm.atac <- readRDS(file = "combined_snATAC_multiome_signac_analyzed.RDS")

sox10.ga <- gbm.atac[["RNA"]]@data["SOX10", ]
sox10.positive <- sox10.ga > 0.5
cell_state <- character()
cell_type <- gbm.atac$celltype
for(i in 1:length(cell_type)){
    if(cell_type[i] == "Glioblastoma"){
        cell_state[i] <- ifelse(sox10.positive[i], "OPC-like", "MES-like")
    } else if(cell_type[i] == "Myelinating oligodendrocyte"){
        cell_state[i] <- "Oligodendrocyte"
    } else if(cell_type[i] == "Vasculature"){
        cell_state[i] <- "Endothelium"  
    } else {
        cell_state[i] <- cell_type[i]
    }
}

Idents(gbm.atac) <- cell_state
gbm.atac <- RunUMAP(gbm.atac, dims = 2:30, reduction = 'harmony')

gbm.atac$samples <- factor(gbm.atac$sample_id)
cellchat <- createCellChat(object = gbm.atac, group.by = "ident", assay = "RNA")

CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling", key = "annotation")
cellchat@DB <- CellChatDB.use
cellchat <- subsetData(cellchat)

cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean")

cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

setwd("/media/styounes/SData/projects/spatial_gbm/data/cellchat/")
saveRDS(cellchat, "cellchat_snATAC_all_cells.rds")
###################

setwd("/media/styounes/SData/projects/spatial_gbm/data/cellchat/")
cellchat <- readRDS("cellchat_snATAC_all_cells.rds")
cell.order <- c( "OPC-like", "MES-like", "Neuron", "Oligodendrocyte", "Microglia", "Endothelium", "T-cell")
cellchat <- updateClusterLabels(cellchat, new.order = cell.order)

color.map <- c( "#F8766D", "#00BFC4", "#3794D0", "#6EBF52", "#E1536C", "#B23F97", "#F29403")
names(color.map) <- c( "OPC-like", "MES-like", "Neuron", "Oligodendrocyte", "Microglia", "Endothelium", "T-cell")

netVisual_heatmap(cellchat, measure = "count", color.heatmap = "Blues", color.use = color.map, font.size = 14, font.size.title = 18)

groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions", vertex.label.cex = 1.25)
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength", color.use = color.map, vertex.label.cex = 1.25)

mat <- cellchat@net$weight
par(mfrow = c(3,3), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i], vertex.label.cex = 1.5, color.use = color.map)
}

cellchat@netP$pathways
pathways.show <- c("BMP")
par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, cell.order = cell.order, arrow.size = 1, vertex.size.max = 8)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 12, font.size.title = 42)
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = "SM4520", layout = "spatial", edge.width.max = 2, vertex.size.max = 1, alpha.image = 0.2, vertex.label.cex = 0, color.use = color.map, pt.title = 42)
netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Blues", color.use = color.map, font.size = 24, font.size.title = 32)

plotGeneExpression(cellchat, signaling = "WNT", type = "violin")

pathways.show <- c("AMF")
par(mfrow=c(1,1), cex = 2)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, arrow.size = 1)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 32, font.size.title = 42)
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = "UKF259_T_ST", layout = "spatial", edge.width.max = 2, vertex.size.max = 1, alpha.image = 0.4, vertex.label.cex = 0, color.use = color.map)
netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Blues", color.use = color.map, font.size = 14, font.size.title = 18)

pathways.show <- c("ANGPTL")
par(mfrow=c(1,1), cex = 2)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, arrow.size = 1)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 32, font.size.title = 42)

pathways.show <- c("PDGF")
par(mfrow=c(1,1), cex = 2)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, arrow.size = 1)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 32, font.size.title = 42)
pairLR.pdgf <- extractEnrichedLR(cellchat, signaling = pathways.show, geneLR.return = FALSE)
lr.show <- pairLR.pdgf[3,]
par(mfrow=c(1,1), cex = 2)
netVisual_individual(cellchat, signaling = pathways.show, pairLR.use = lr.show, layout = "circle", color.use = color.map)

pathways.show <- c("EGF")
par(mfrow=c(1,1), cex = 2)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, arrow.size = 1)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 32, font.size.title = 42)

pathways.show <- c("MIF")
par(mfrow=c(1,1), cex = 2)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, arrow.size = 1)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 32, font.size.title = 42)

pathways.show <- c("FGF")
par(mfrow=c(1,1), cex = 2)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, arrow.size = 1)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 14, font.size.title = 42)

par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = "UKF259_T_ST", layout = "spatial", edge.width.max = 2, vertex.size.max = 1, alpha.image = 0.2, vertex.label.cex = 0, color.use = color.map)

pathways.show <- c("BMP", "ANGPTL")
par(mfrow=c(1,2))
netVisual_aggregate(cellchat, signaling = pathways.show[[1]], layout = "circle", color.use = color.map, arrow.size = 1, vertex.size.max = 12, vertex.label.cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show[[2]], layout = "circle", color.use = color.map, arrow.size = 1, vertex.size.max = 12, vertex.label.cex = 1.5)

pathways.show <- c("HH")
par(mfrow=c(1,2))
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, cell.order = cell.order, arrow.size = 1, vertex.size.max = 8)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show)
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = "SM4520", layout = "spatial", edge.width.max = 2, vertex.size.max = 1, alpha.image = 0.2, vertex.label.cex = 0, color.use = color.map, pt.title = 42)
netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Blues", color.use = color.map, font.size = 14, font.size.title = 18)

pathways.show <- c("ANGPT")
par(mfrow=c(1,2))
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, cell.order = cell.order, arrow.size = 1, vertex.size.max = 8)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 12, font.size.title = 42)
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = "SM4520", layout = "spatial", edge.width.max = 2, vertex.size.max = 1, alpha.image = 0.2, vertex.label.cex = 0, color.use = color.map, pt.title = 42)
netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Blues", color.use = color.map, font.size = 14, font.size.title = 18)


pathways.show <- c("VEGF")
par(mfrow=c(1,2))
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, cell.order = cell.order, arrow.size = 1, vertex.size.max = 8)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 12, font.size.title = 42)
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = "SM4520", layout = "spatial", edge.width.max = 2, vertex.size.max = 1, alpha.image = 0.2, vertex.label.cex = 0, color.use = color.map, pt.title = 42)
netVisual_heatmap(cellchat, signaling = pathways.show[[1]], color.heatmap = "Blues", color.use = color.map, font.size = 14, font.size.title = 18)

pathways.show <- c("BMP", "HH", "WNT", "MIF")
par(mfrow=c(2,2))
netVisual_aggregate(cellchat, signaling = pathways.show[[1]], layout = "circle", color.use = color.map, arrow.size = 1, vertex.size.max = 12, vertex.label.cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show[[2]], layout = "circle", color.use = color.map, arrow.size = 1, vertex.size.max = 12, vertex.label.cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show[[3]], layout = "circle", color.use = color.map, arrow.size = 1, vertex.size.max = 12, vertex.label.cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show[[4]], layout = "circle", color.use = color.map, arrow.size = 1, vertex.size.max = 12, vertex.label.cex = 1.5)


pathways.show <- c("ANGPT", "ANGPTL", "SEMA3", "TGFb")
par(mfrow=c(2,2))
netVisual_aggregate(cellchat, signaling = pathways.show[[1]], layout = "circle", color.use = color.map, arrow.size = 1)
netVisual_aggregate(cellchat, signaling = pathways.show[[2]], layout = "circle", color.use = color.map, arrow.size = 1)
netVisual_aggregate(cellchat, signaling = pathways.show[[3]], layout = "circle", color.use = color.map, arrow.size = 1)
netVisual_aggregate(cellchat, signaling = pathways.show[[4]], layout = "circle", color.use = color.map, arrow.size = 1)

pathways.show <- c("TGFb", "ACTIVIN", "SEMA3", "ACTIVIN")
par(mfrow=c(1,2))
netVisual_aggregate(cellchat, signaling = pathways.show[[1]], layout = "circle", color.use = color.map, arrow.size = 1, vertex.size.max = 12, vertex.label.cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show[[2]], layout = "circle", color.use = color.map, arrow.size = 1, vertex.size.max = 12, vertex.label.cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show[[3]], layout = "circle", color.use = color.map, arrow.size = 1, vertex.size.max = 12, vertex.label.cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show[[4]], layout = "circle", color.use = color.map, arrow.size = 1, vertex.size.max = 12, vertex.label.cex = 1.5)


pathways.show <- "ADM"
netVisual_aggregate(cellchat, signaling = "ADM", layout = "circle", color.use = color.map, arrow.size = 1, vertex.size.max = 12, vertex.label.cex = 1.5)
netAnalysis_contribution(cellchat, signaling = pathways.show[[4]], font.size = 12, font.size.title = 42)

cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
netAnalysis_signalingRole_heatmap(cellchat, pattern = "all")

pathways.show <- c("BMP", "WNT", "PDGF", "HH", "MIF", "TGFb", "ANGPTL", "ANGPT")
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", signaling = pathways.show, width = 10, height = 16, font.size = 24, font.size.title = 12, color.heatmap = "RdPu")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", signaling = pathways.show, width = 10, height = 16, font.size = 24, font.size.title = 12, color.heatmap = "RdPu")
ht1 + ht2

netAnalysis_contribution(cellchat, signaling = "WNT") + theme(elem)

signaling.pathway <- "BMP"
cellchat_contribution <- netAnalysis_contribution(cellchat, signaling = signaling.pathway, return.data = TRUE)
contribution_data <- cellchat_contribution$LR.contribution
top_contributors <- contribution_data[order(contribution_data$contribution, decreasing = TRUE), ][1:5, ]
ggplot(top_contributors, aes(x = reorder(name, contribution), y = contribution)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  labs(title = paste("Top Contributors to", signaling.pathway, "Signaling Pathway"),
       y = "Relative Contribution") +
  theme_minimal() +
  theme(text = element_text(size = 56), plot.title = element_text(size = 48, hjust = 1), axis.title.y = element_blank())

signaling.pathway <- "PDGF"
cellchat_contribution <- netAnalysis_contribution(cellchat, signaling = signaling.pathway, return.data = TRUE)
contribution_data <- cellchat_contribution$LR.contribution
top_contributors <- contribution_data[order(contribution_data$contribution, decreasing = TRUE), ][1:4, ]
ggplot(top_contributors, aes(x = reorder(name, contribution), y = contribution)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  labs(title = paste("Top Contributors to", signaling.pathway, "Signaling Pathway"),
       y = "Relative Contribution") +
  theme_minimal() +
  theme(text = element_text(size = 56), plot.title = element_text(size = 48, hjust = 1.5), axis.text.x = element_blank(), axis.title.y = element_blank())


netAnalysis_contribution(cellchat, signaling = "MIF", font.size = 56)
