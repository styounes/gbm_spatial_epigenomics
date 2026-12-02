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
library(EnhancedVolcano)

plan("multicore", workers = 28)
options(future.globals.maxSize = 100 * 1024 ^ 3)
future.seed = 42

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

# convert to genomic ranges
sm4664.granges <- makeGRangesFromDataFrame(sm4664.peaks)
sm4520.granges <- makeGRangesFromDataFrame(sm4520.peaks)
sm4486.granges <- makeGRangesFromDataFrame(sm4486.peaks)

# Create a unified set of peaks to quantify in each dataset
combined.peaks <- reduce(x = c(sm4664.granges, sm4520.granges, sm4486.granges))

# Filter out bad peaks based on length
peakwidths <- width(combined.peaks)
combined.peaks <- combined.peaks[peakwidths  < 10000 & peakwidths > 20]

sm4664.counts <- FeatureMatrix(fragments = sm4664.frags, features = combined.peaks, cells = sm4664.barcodes)
sm4520.counts <- FeatureMatrix(fragments = sm4520.frags, features = combined.peaks, cells = sm4520.barcodes)
sm4486.counts <- FeatureMatrix(fragments = sm4486.frags, features = combined.peaks, cells = sm4486.barcodes)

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

gbm.atac <- merge(sm4664.seurat, y = list(sm4520.seurat, sm4486.seurat))
gbm.atac <- RenameCells(gbm.atac, new.names = str_remove(colnames(gbm.atac), "-1"))

cluster.table <- read.table("nichecompass_clusters.csv", header = TRUE, sep = ",")
cluster.table <- cluster.table[, c(2, 3)]
gbm.atac <- gbm.atac[, cluster.table$barcode]
row.names(cluster.table) <- cluster.table$barcode
cluster.table <- cluster.table[colnames(gbm.atac), ]
gbm.atac$niche <- cluster.table$nichecompass_cluster

# compute nucleosome signal score per cell
gbm.atac <- NucleosomeSignal(object = gbm.atac)

# compute TSS enrichment score per cell
gbm.atac <- TSSEnrichment(object = gbm.atac)

# add blacklist ratio
gbm.atac$blacklist_ratio <- FractionCountsInRegion(object = gbm.atac, assay = 'peaks', regions = blacklist_hg38_unified)

gbm.atac <- FRiP(gbm.atac, assay = "peaks", total.fragments = "nCount_fragments", col.name = "fraction_reads_in_peaks")
DensityScatter(gbm.atac, x = 'nCount_peaks', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
VlnPlot(object = gbm.atac, features = c('nCount_peaks', 'TSS.enrichment', 'blacklist_ratio', 'nucleosome_signal', "fraction_reads_in_peaks"), pt.size = 0.1, ncol = 5)

gbm.atac <- RunTFIDF(gbm.atac)
gbm.atac <- FindTopFeatures(gbm.atac, min.cutoff = 'q0')
gbm.atac <- RunSVD(gbm.atac)
gbm.atac <- RunUMAP(object = gbm.atac, reduction = 'lsi', dims = 2:30)
Idents(gbm.atac) <- gbm.atac$niche

DimPlot(object = gbm.atac, label = TRUE, pt.size = 3, group.by = "sample_id")
DimPlot(object = gbm.atac, label = TRUE, pt.size = 3)

gbm.atac <- RunHarmony(object = gbm.atac, group.by.vars = 'sample_id', reduction.use = 'lsi', assay.use = 'peaks', project.dim = FALSE)
gbm.atac <- RunUMAP(gbm.atac, dims = 2:30, reduction = 'harmony')
DimPlot(gbm.atac, group.by = 'sample_id', pt.size = 3)
DimPlot(object = gbm.atac, label = TRUE, pt.size = 3)
gene.activities <- GeneActivity(gbm.atac)

da_peaks <- FindMarkers(object = gbm.atac, ident.1 = c("3", "7"), ident.2 = "0")

da_peaks <- da_peaks[da_peaks$p_val_adj < 0.05, ]
open_inner <- rownames(da_peaks[da_peaks$avg_log2FC > 0, ])
open_outer <- rownames(da_peaks[da_peaks$avg_log2FC < 0, ])
closest_genes_inner <- ClosestFeature(gbm.atac, regions = open_inner)
closest_genes_outer <- ClosestFeature(gbm.atac, regions = open_outer)

cd4naive_ego <- enrichGO(gene = closest_genes_outer$gene_id,
                keyType = "ENSEMBL",
                OrgDb = org.Hs.eg.db,
                ont = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05,
                qvalueCutoff = 0.05,
                readable = TRUE)

barplot(cd4naive_ego,showCategory = 20)
LookupGeneCoords(gbm.atac, "CD4")

CoveragePlot(gbm.atac, region = "GPI", group.by = "niche", extend.upstream = 1000, extend.downstream = 1000, title.size = 300)

cell_counts <- as.data.frame(gbm.atac@meta.data) %>%
  group_by(niche) %>%
  summarise(n_cells = n())

print(cell_counts)

gbm.atac[["RNA"]] <- CreateAssayObject(counts = gene.activities)
gbm.atac <- NormalizeData(gbm.atac, assay = "RNA", normalization.method = "LogNormalize", scale.factor = median(gbm.atac$nCount_RNA))
library(TFBSTools)
library(patchwork)
library(JASPAR2020)
library(BSgenome.Hsapiens.UCSC.hg38)
pfm <- getMatrixSet(x= JASPAR2020, opts = list(species = 9606, all_versions = FALSE))
gbm.atac <- AddMotifs(gbm.atac, genome = BSgenome.Hsapiens.UCSC.hg38, pfm = pfm)

####################Analysis#########################
gbm.atac <- readRDS("nichecompass_spatial_atac_signac_object.RDS")
DefaultAssay(gbm.atac) <- "RNA"

all.markers <- FindAllMarkers(gbm.atac, only.pos = TRUE)
all.markers <- all.markers[all.markers$p_val_adj < 0.05,]


inner.outer.ga <- FindMarkers(object = gbm.atac, ident.1 = c("3", "7"), ident.2 = "0")
EnhancedVolcano(inner.outer.ga, lab = row.names(inner.outer.ga), x = "avg_log2FC", y = "p_val_adj", title = "Clusters 3 and 7 (Inner Nest) vs Cluster 0 (Outer Nest)", subtitle = "Gene Activity Scores",
                caption = bquote(~Log[2]~ "fold change cutoff, 0.5; p-value cutoff, 10e-10"), drawConnectors = TRUE, widthConnectors = 0.75, FCcutoff = 0.5, pCutoff = 10e-10, , max.overlaps = 20, selectLab = c(row.names(inner.outer.ga)[1:30], "SOX10"),
                boxedLabels = TRUE, labSize = 9, axisLabSize = 32, titleLabSize = 36, subtitleLabSize = 32, legendLabSize = 24, pointSize = 4)

inner.outer.ga.sorted <- inner.outer.ga[order(inner.outer.ga$avg_log2FC, decreasing = TRUE), ]

lab_italics <- paste0("italic('", rownames(inner.outer.ga.sorted), "')")
selectedLab_italic <- c(row.names(inner.outer.ga.sorted)[1:50], row.names(inner.outer.ga.sorted)[14938:14988], "SOX10")
selectedLab_italic <- paste0("italic('", selectedLab_italic, "')")

EnhancedVolcano(inner.outer.ga.sorted, lab = lab_italics, x = "avg_log2FC", y = "p_val_adj", title = "Clusters 3 and 7 (Inner Nest) vs Cluster 0 (Outer Nest)", subtitle = "Gene Activity Scores", selectLab = selectedLab_italic, parseLabels = TRUE,
                FCcutoff = 0.5, boxedLabels = TRUE, labSize = 9, axisLabSize = 32, titleLabSize = 36, subtitleLabSize = 32, legendLabSize = 24, pointSize = 4, drawConnectors = TRUE, widthConnectors = 0.25, max.overlaps = 20)


EnhancedVolcano(inner.outer.ga.sorted, lab = lab_italics, x = "avg_log2FC", y = "p_val_adj", title = "Clusters 3 and 7 (Inner Nest) vs Cluster 0 (Outer Nest)", subtitle = "Gene Activity Scores", selectLab = selectedLab_italic, parseLabels = TRUE,
                FCcutoff = 0.5, boxedLabels = TRUE, labSize = 9, axisLabSize = 32, titleLabSize = 36, subtitleLabSize = 32, legendLabSize = 24, pointSize = 4, drawConnectors = TRUE, widthConnectors = 0.25, max.overlaps = 0)


inner.outer.ga <- FindMarkers(object = gbm.atac, ident.1 = c("3", "7"), ident.2 = "0", min.pct = 0, logfc.threshold = 0)
inner.outer.ga <- inner.outer.ga[inner.outer.ga$p_val_adj < 0.05, ]

inner.outer.ga$gene <- row.names(inner.outer.ga)
inner.outer.ga <- inner.outer.ga[order(inner.outer.ga$avg_log2FC, decreasing = TRUE), ]
setwd("/media/styounes/SData/MEGA/")
write.table(inner.outer.ga, file = "inner.outer.ga.all.csv", quote = FALSE, sep = ",", row.names = FALSE)

inner.outer.ga <- inner.outer.ga[inner.outer.ga$p_val_adj < 0.05, ]
ga_inner <- rownames(inner.outer.ga[inner.outer.ga$avg_log2FC > 0, ])
ga_outer <- rownames(inner.outer.ga[inner.outer.ga$avg_log2FC < 0, ])

library(enrichR)
library(ggplot2)
dbs <- c("GO_Molecular_Function_2023", "GO_Cellular_Component_2023", "GO_Biological_Process_2023")

inner.enrichr <- enrichr(ga_inner[1:100], dbs)
plotEnrich(inner.enrichr[[1]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Inner Nests - GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))
plotEnrich(inner.enrichr[[2]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Inner Nests - GO Cellular Component", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.8))
plotEnrich(inner.enrichr[[3]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Inner Nests - GO Biological Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))

plotEnrich(le.enrichr[[1]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Leading edge - GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))


outer.enrichr <- enrichr(ga_outer[1:100], dbs)
plotEnrich(outer.enrichr[[1]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Outer Nests - GO Molecular Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))
plotEnrich(outer.enrichr[[2]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Outer Nests - GO Cellular Component", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))
plotEnrich(outer.enrichr[[3]], showTerms = 5, numChar = 30, y = "Count", orderBy = "P.value", title = "Outer Nests - GO Biological Function", xlab = "") + theme(text = element_text(size = 50), legend.text = element_text(size = 24), plot.title = element_text(hjust = 0.9))

c1.enrichr <- enrichr(c1.ga$gene[1:100], dbs)
plotEnrich(c1.enrichr[[1]], showTerms = 20, numChar = 50, y = "Count", orderBy = "P.value", title = "Cluster 1 - GO Molecular Function") + theme(text = element_text(size = 18))
plotEnrich(c1.enrichr[[2]], showTerms = 20, numChar = 50, y = "Count", orderBy = "P.value", title = "Cluster 1 - GO Cellular Component") + theme(text = element_text(size = 18))
plotEnrich(c1.enrichr[[3]], showTerms = 20, numChar = 50, y = "Count", orderBy = "P.value", title = "Cluster 1 - GO Biological Function") + theme(text = element_text(size = 18))

c2.enrichr <- enrichr(c2.ga$gene[1:100], dbs)
plotEnrich(c2.enrichr[[1]], showTerms = 20, numChar = 50, y = "Count", orderBy = "P.value", title = "Cluster 2 - GO Molecular Function") + theme(text = element_text(size = 18))
plotEnrich(c2.enrichr[[2]], showTerms = 20, numChar = 50, y = "Count", orderBy = "P.value", title = "Cluster 2 - GO Cellular Component Function") + theme(text = element_text(size = 18))
plotEnrich(c2.enrichr[[3]], showTerms = 20, numChar = 50, y = "Count", orderBy = "P.value", title = "Cluster 2 - GO Biological Function") + theme(text = element_text(size = 18))
# Assuming inner.outer.ga is already loaded in your environment and structured correctly

# Load the EnhancedVolcano package
library(EnhancedVolcano)

# Create a color vector for points
col_vector <- rep("grey", nrow(inner.outer.ga))  # Default color for all points
col_vector[rownames(inner.outer.ga) == "SOX10"] <- "red"  # Color for SOX10
col_vector[rownames(inner.outer.ga) == "VEGFA"] <- "blue"  # Color for VEGFA
names(col_vector) <- row.names(inner.outer.ga)

# Create the volcano plot using inner.outer.ga
EnhancedVolcano(inner.outer.ga,
                     lab = rownames(inner.outer.ga),  # Gene symbols as labels
                     x = "avg_log2FC",  # Replace with the correct column name for log2FC
                     y = "p_val_adj",    # Adjusted p-values
                     pCutoff = 10e-10,   # Adjust this cutoff as needed
                     FCcutoff = 0.5,     # Fold change cutoff# Set y-axis limits
                     selectLab = c("SOX10", "VEGFA"),
                     pointSize = ifelse(rownames(inner.outer.ga) %in% c("SOX10", "VEGFA"), 5, 2),  # Size for SOX10 and VEGFA
                     labSize = 5.0,      # Size of labels
                     title = "Clusters 3 and 7 (Inner Nest) vs Cluster 0 (Outer Nest)",  # Title
                     subtitle = "Chosen marker genes highlighted",  # Subtitle
                     caption = bquote(~Log[2]~ "fold change cutoff, 0.5; p-value cutoff, 10e-10"),  # Caption
                     legendPosition = "right",  # Legend position
                     legendLabSize = 14,         # Legend label size
                     colCustom = col_vector,     # Custom colors for points
                     colAlpha = 0.9,             # Transparency
                     drawConnectors = TRUE,      # Draw connectors
                     hline = c(10e-10),          # Horizontal line cutoff
                     widthConnectors = 0.75,
                     boxedLabels = TRUE) + theme(legend.position = "none")     # Width of connectors

inner.outer.ga$gene <- row.names(inner.outer.ga)
inner.outer.ga <- inner.outer.ga[inner.outer.ga$p_val_adj < 0.05, ]

ga_inner <- rownames(inner.outer.ga[inner.outer.ga$avg_log2FC > 0, ])
ga_outer <- rownames(inner.outer.ga[inner.outer.ga$avg_log2FC < 0, ])

ggVennDiagram(list(ga_inner, rownames(inner.up)), category.names = c("ATAC_inner", "RNA_inner"), label_size = 18) + 
    theme(text = element_text(size = 20)) +
    labs(title = "Inner Nest", subtitle = "Differential peaks and genes overlap") +
    scale_x_continuous(expand = expansion(mult = .2))

cd4naive_ego <- enrichGO(gene = closest_genes_outer$gene_id, keyType = "ENSEMBL", OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
barplot(cd4naive_ego,showCategory = 20)

ga_rna_inner <- intersect(ga_inner, rownames(inner.up))


FeaturePlot(gbm.atac, features = c("inner.niche","VEGFA", "MOBP", "MBP"), pt.size = 2)
DimPlot(gbm.atac, pt.size = 3)
inner.niche <- gbm.atac$niche == "3" | gbm.atac$niche == "7"
gbm.atac$inner.niche <- inner.niche
DimPlot(gbm.atac, group.by = "inner.niche", pt.size = 3)
VlnPlot(gbm.atac, features = c("MOBP", "MBP", "VEGFA"))


DefaultAssay(gbm.atac) <- "peaks"
inner.signature <- closest_genes_inner[closest_genes_inner$gene_name %in% common.inner, ]

inner.motifs <- FindMotifs(gbm.atac, features = open_inner)
View(inner.motifs)
MotifPlot(object = gbm.atac, motifs = head(rownames(inner.motifs))) +
  ggtitle(label = "Inner Nest", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())

outer.motifs <- FindMotifs(gbm.atac, features = open_outer)
View(outer.motifs)
MotifPlot(object = gbm.atac, motifs = head(rownames(outer.motifs))) +
  ggtitle(label = "Outer Nest", subtitle = "Transcription factor motif enrichment") +
  theme(text = element_text(size = 54, face = "bold"),
        plot.title = element_text(size = 50, face = "plain"),  # Increase and center title
        plot.subtitle = element_text(size = 32, face = "plain"),
        axis.text = element_text(size = 20, face = "plain"),
        axis.title.y = element_blank())

gbm.atac <- RunChromVAR(gbm.atac, BSgenome.Hsapiens.UCSC.hg38)
DefaultAssay(gbm.atac) <- "chromvar"

FeaturePlot(gbm.atac, features = "MA0162.4", pt.size = 2)

tixel.row <- integer()
tixel.column <- integer()
cell.barcode <- colnames(gbm.atac)
seurat.metadata <- gbm.seurat@meta.data
for(i in 1:length(cell.barcode)){
  tixel.row[i] <- seurat.metadata[cell.barcode[i], "spatial_coordinate_row"]
  tixel.column[i] <- seurat.metadata[cell.barcode[i], "spatial_coordinate_column"]
}

gbm.seurat@reductions[["umap"]]@cell.embeddings[,1:2]
spatial.coordinates <- matrix(row = tixel.row, column = tixel.column)
rownames(spatial.coordinates) <- cell.barcode
colnames(spatial.coordinates) <- c("spatial_1", "spatial_2")
spatial.coordinates <- as.matrix(spatial.coordinates)
gbm.atac@reductions[["spatial"]] <- CreateDimReducObject(embeddings = spatial.coordinates, key = "spatial", assay = DefaultAssay(gbm.atac))

DefaultAssay(gbm.atac) <- "RNA"
inner.geneactivity <- FindMarkers(gbm.atac, ident.1 = c("3", "7"), ident.2 = "0", only.pos = TRUE)
inner.geneactivity <- inner.geneactivity[inner.geneactivity$p_val_adj < 0.05, ]

cd4naive_ego <- enrichGO(gene = closest_genes_outer$gene_id, keyType = "ENSEMBL", OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
barplot(cd4naive_ego,showCategory = 20)

outer.geneactivity <- FindMarkers(gbm.atac, ident.1 = "0", ident.2 = c("3", "7"), only.pos = TRUE)
outer.geneactivity <- outer.geneactivity[outer.geneactivity$p_val_adj < 0.05, ]

ggVennDiagram(list(closest_genes_inner$gene_name, rownames(inner.up), rownames(inner.geneactivity)), category.names = c("ATAC_outer", "RNA_outer", "Gene_Activity_outer"), label_size = 18) + 
    theme(text = element_text(size = 20)) +
    labs(title = "Inner Nest", subtitle = "Differential peaks and genes overlap") +
    scale_x_continuous(expand = expansion(mult = .2))

ggVennDiagram(list(closest_genes_outer$gene_name, rownames(outer.up), rownames(outer.geneactivity)), category.names = c("ATAC_outer", "RNA_outer", "Gene_Activity_outer"), label_size = 18) + 
    theme(text = element_text(size = 20)) +
    labs(title = "Outer Nest", subtitle = "Differential peaks and genes overlap") +
    scale_x_continuous(expand = expansion(mult = .2))

outer.markers <- Reduce(intersect, list(closest_genes_outer$gene_name, rownames(outer.up), rownames(outer.geneactivity)))
inner.markers <- Reduce(intersect, list(closest_genes_inner$gene_name, rownames(inner.up), rownames(inner.geneactivity)))

inner.markers <- intersect(rownames(inner.geneactivity), rownames(inner.up))

FeaturePlot(gbm.atac, features = c("VEGFA", "EGFR"), pt.size = 2)
FeaturePlot(gbm.atac, features = c("SOX10", "MOBP"), pt.size = 2)

inner.outer <- character()
for(i in 1:length(gbm.atac$niche)){
  if(gbm.atac$niche[i] == "3"){
    inner.outer[i] <- "inner"
  } else if(gbm.atac$niche[i] == "7") {
    inner.outer[i] <- "inner"
  } else if(gbm.atac$niche[i] == "0") {
    inner.outer[i] <- "outer"
  } else {
    inner.outer[i] <- "other"
  }
}

gbm.atac$inner.outer <- inner.outer
DimPlot(gbm.atac, group.by = "inner.outer", pt.size = 3)
Idents(gbm.atac) <- gbm.atac$inner.outer
VlnPlot(gbm.atac, features = c("VEGFA", "EGFR"))
VlnPlot(gbm.atac, features = c("SOX10", "MTAP", "UNC5C"))

write.table(outer.markers, file = "outer.markers.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(inner.markers, file = "inner.markers.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)
