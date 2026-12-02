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
malig.signac <- gbm.atac[, gbm.atac$celltype == "Glioblastoma"]
malig.signac <- RunUMAP(malig.signac, dims = 2:30, reduction = 'harmony')

sox10_cutoff <- 0.5
vegfa_cutoff <- 0.5
malig.signac$SOX10_positive <- FetchData(malig.signac, vars = "SOX10") > sox10_cutoff
malig.signac$VEGFA_positive <- FetchData(malig.signac, vars = "VEGFA") > vegfa_cutoff
malig.signac$Expression_Category <- with(
  malig.signac@meta.data,
  ifelse(SOX10_positive & VEGFA_positive, "Positive for Both",
         ifelse(SOX10_positive & !VEGFA_positive, "SOX10 Positive",
                ifelse(!SOX10_positive & VEGFA_positive, "VEGFA Positive",
                       "Negative for Both"))))
Idents(malig.signac) <- malig.signac$Expression_Category

sox10.ga <- malig.signac[["RNA"]]@data["SOX10", ]
sox10.positive <- sox10.ga > 0.5
malig.signac$sox10.positive <- sox10.positive
Idents(malig.signac) <- malig.signac$sox10.positive
Idents(malig.signac) <- factor(Idents(malig.signac),
                           levels = c(TRUE, FALSE),
                           labels = c("SOX10-Positive", "SOX10-Negative"))

malig.signac$samples <- factor(malig.signac$sample_id)
cellchat <- createCellChat(object = malig.signac, group.by = "ident", assay = "RNA")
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
saveRDS(cellchat, "cellchat_snATAC_sox10_dichotomy.rds")
###################

setwd("/media/styounes/SData/projects/spatial_gbm/data/cellchat/")
cellchat <- readRDS("cellchat_snATAC.rds")
cell.order <- c( "Positive for Both", "SOX10 Positive", "VEGFA Positive", "Negative for Both")

cellchat <- updateClusterLabels(cellchat, new.order = cell.order)

color.map <- c( "#984EA3", "#E41A1C", "#377EB8", "#4DAF4A")
names(color.map) <- c( "Positive for Both", "SOX10 Positive", "VEGFA Positive", "Negative for Both")

setwd("/media/styounes/SData/projects/spatial_gbm/data/cellchat/")
cellchat <- readRDS("cellchat_snATAC_sox10_dichotomy.rds")


color.map <- c("#E41A1C", "#377EB8")
names(color.map) <- c("SOX10-Positive", "SOX10-Negative")

netVisual_heatmap(cellchat, measure = "count", color.heatmap = "Blues", color.use = color.map, font.size = 14, font.size.title = 18)

groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions", vertex.label.cex = 1.25)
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
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing", signaling = pathways.show, width = 4.5, height = 16, font.size = 24, font.size.title = 12, color.heatmap = "RdPu")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming", signaling = pathways.show, width = 4.5, height = 16, font.size = 24, font.size.title = 12, color.heatmap = "RdPu")
ht1 + ht2

netAnalysis_contribution(cellchat, signaling = "WNT") + theme(elem)


signaling.pathway <- "BMP"
cellchat_contribution <- netAnalysis_contribution(cellchat, signaling = signaling.pathway, return.data = TRUE)
contribution_data <- cellchat_contribution$LR.contribution
top_contributors <- contribution_data[order(contribution_data$contribution, decreasing = TRUE), ][1:5, ]

setwd("/media/styounes/AData/gdrive/spatial_gbm/source_data")
write.csv(top_contributors, file = "e9a_contributors.csv", row.names = FALSE, quote = FALSE)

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
