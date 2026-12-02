library(Signac)
library(Seurat)
library(stringr)
library(ggplot2)
library(cicero)
library(SingleCellExperiment)
library(GenomicRanges)

setwd("/media/styounes/SData/projects/spatial_gbm/data/combined_snATAC_multiome/")
malig.signac <- readRDS("malignant.signac.RDS")
DefaultAssay(malig.signac) <- "ATAC"

gbm.cds <- as.CellDataSet(malig.signac)
gbm.cicero <- make_cicero_cds(gbm.cds, reduced_coordinates = reducedDimS(gbm.cds))
chrom.sizes <- read.table("/media/styounes/SData/projects/spatial_gbm/reference/hg38.chrom.sizes", sep = "\t", header = FALSE)

genome.df <- data.frame("chr" = chrom.sizes$V1, "length" = chrom.sizes$V2)

conns <- run_cicero(gbm.cicero, genomic_coords = genome.df, sample_num = 100)
ccans <- generate_ccans(conns)

links <- ConnectionsToLinks(conns = conns, ccans = ccans)
Links(malig.signac) <- links

saveRDS(malig.signac, "malignant.signac.RDS")
malig.signac <- readRDS("malignant.signac.RDS")

Idents(malig.signac) <- ifelse(Idents(malig.signac) == "SOX10-Positive", "OPC-like", "MES-like")

covplot <- CoveragePlot(malig.signac, region = "BMP7", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "BMP7") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "BMP7", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "ANGPTL4", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "ANGPTL4") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "ANGPTL4", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "WNT7B", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "WNT7B") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "WNT7B", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "PDGFA", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "PDGFA") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "PDGFA", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "SHH", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "SHH") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "SHH", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "TGFB2", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "TGFB2") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "TGFB2", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "BMPR2", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "BMPR2") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "BMPR2", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "CDH11", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "CDH11") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "CDH11", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "FZD1", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "FZD1") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "FZD1", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "PDGFRA", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "PDGFRA") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "PDGFRA", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 2), widths = c(10, 3))

covplot <- CoveragePlot(malig.signac, region = "PTCH1", annotation = FALSE, peaks = FALSE, links = FALSE) + theme(text = element_text(size = 50), axis.title.y = element_text(size = 32))
geneplot <- AnnotationPlot(malig.signac, region = "PTCH1") + theme(text = element_text(size = 24), title = element_text(size = 32))
exprplot <- ExpressionPlot(malig.signac, features = "PTCH1", assay = "RNA")
CombineTracks(plotlist = list(covplot, geneplot), expression.plot = exprplot, heights = c(10, 2), widths = c(10, 3))

DefaultAssay(malig.signac) <- "RNA"
sox10vsOther <- FindMarkers(malig.signac, ident.1 = "SOX10-Positive", ident.2 = "SOX10-Negative", min.pct = -Inf, logfc.threshold = -Inf, min.cells.feature = 1, min.cells.group = 1)
sox10vsOther$gene <- rownames(sox10vsOther)

bmp.receptors <- c("BMP2", "BMP4", "BMP7", "BMP8A", "BMP8B", "GDF6", "BMPR1A", "BMPR1B", "BMPR2", "ACVR1", "ACVR2A", "ACVR2B")
sox10vsOther["BMPR1B", ]
bmp.table <- sox10vsOther[bmp.receptors, ]

sox10vsOther["SDC4", ]
View(sox10vsOther[bmp.receptors, ])
write.csv(bmp.table, "bmp.signaling.table.csv", row.names = FALSE, quote = FALSE)