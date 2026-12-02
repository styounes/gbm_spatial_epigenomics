library(CellChat)
library(stringr)
library(NMF)
library(dplyr)

setwd("/media/styounes/SData/projects/spatial_gbm/data/cellchat")
cellchat <- readRDS("Ravi_spatialrna_combined.RDS")

cell.order <- c( "Positive for Both", "SOX10 Positive", "VEGFA Positive", "Negative for Both")

cellchat <- updateClusterLabels(cellchat, new.order = cell.order)

color.map <- c( "#984EA3", "#E41A1C", "#377EB8", "#4DAF4A")
names(color.map) <- c( "Positive for Both", "SOX10 Positive", "VEGFA Positive", "Negative for Both")

netVisual_heatmap(cellchat, measure = "count", color.heatmap = "Blues", color.use = color.map, font.size = 14, font.size.title = 18)

groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions", color.use = color.map, vertex.label.cex = 1.25)
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength", color.use = color.map, vertex.label.cex = 1.25)

mat <- cellchat@net$weight
par(mfrow = c(2,2), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i], vertex.label.cex = 1.5, color.use = color.map)
}

cellchat@netP$pathways
pathways.show <- c("BMP")
par(mfrow=c(1,1), cex = 2)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, arrow.size = 1)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 32, font.size.title = 42)
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = "UKF260_T_ST", layout = "spatial", edge.width.max = 2, vertex.size.max = 1, alpha.image = 0.2, vertex.label.cex = 0, color.use = color.map, pt.title = 42)

pathways.show <- c("AMF")
par(mfrow=c(1,1), cex = 2)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, arrow.size = 1)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 32, font.size.title = 42)
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = "UKF259_T_ST", layout = "spatial", edge.width.max = 2, vertex.size.max = 1, alpha.image = 0.4, vertex.label.cex = 0, color.use = color.map)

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
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 32, font.size.title = 42)
netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Blues", color.use = color.map, font.size = 14, font.size.title = 18)

par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling = pathways.show, sample.use = "UKF259_T_ST", layout = "spatial", edge.width.max = 2, vertex.size.max = 1, alpha.image = 0.2, vertex.label.cex = 0, color.use = color.map)

pathways.show <- c("ncWNT")
par(mfrow=c(1,1), cex = 2)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "circle", color.use = color.map, arrow.size = 1)
par(mfrow=c(1,1), cex = 1.5)
netVisual_aggregate(cellchat, signaling = pathways.show, layout = "chord", color.use = color.map)
par(mfrow=c(1,1))
netAnalysis_contribution(cellchat, signaling = pathways.show, font.size = 32, font.size.title = 42)
netVisual_heatmap(cellchat, signaling = pathways.show, color.heatmap = "Blues", color.use = color.map, font.size = 14, font.size.title = 18)

netAnalysis_signalingRole_heatmap(cellchat, pattern = "all", width = 6, height = 16, font.size = 12, font.size.title = 12, color.heatmap = "RdPu")
pathways.show <- c("BMP", "WNT", "PDGF", "HH", "MIF", "TGFb", "ANGPTL", "ANGPT")
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", width = 6, height = 16, font.size = 12, font.size.title = 12, color.heatmap = "RdPu")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", width = 6, height = 16, font.size = 12, font.size.title = 12, color.heatmap = "RdPu")
ht1 + ht2

