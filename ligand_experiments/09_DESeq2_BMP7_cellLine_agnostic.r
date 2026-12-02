library(DESeq2)
library(tximport)
library(GenomicFeatures)
library(rtracklayer)
library(ashr)
library(ggplot2)
library(ggpubr)
library(EnhancedVolcano)
library(ComplexHeatmap)
library(pheatmap)
library(viridis)
library(RColorBrewer)
library(clusterProfiler)
library(enrichplot)

setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/")

gtf_data <- rtracklayer::import("/media/styounes/WData/reference/hg38/GENCODE/gencode.v49.annotation.gtf")
gtf_df <- as.data.frame(gtf_data)

# Filter for transcript rows and select transcript_id and gene_name
tx2gene <- gtf_df[gtf_df$type == "transcript", c("transcript_id", "gene_name")]

# Optional: Clean up large GTF objects from R memory
rm(gtf_data, gtf_df); gc()

# Verify mapping table (Column 1: Transcript ID, Column 2: Gene Name)
print(head(tx2gene))

# 1. Define sample names exactly matching your directory names
sample_names <- c("GSC16_BMP7-1", "GSC16_BMP7-2", "GSC16_Control-1", "GSC16_Control-2", "GSC3_BMP7-1", "GSC3_BMP7-2", "GSC3_Control-1", "GSC3_Control-2")

# 2. Point to the individual quant.sf files inside ./salmon_quant
files <- file.path("./salmon_quant", paste0(sample_names, "_quant"), "quant.sf")
names(files) <- sample_names

# Quick sanity check: ensures R can actually find your files
if(!all(file.exists(files))) stop("Stop! One or more quant.sf file paths are incorrect.")

# 1. Extract CellLine (everything before the underscore)
cell_lines <- sub("_.*", "", sample_names)

# 2. Extract Treatment (everything between the underscore and the dash)
# First, strip everything before the underscore, then strip the dash and number
treatments <- sub("-.*", "", sub(".*_", "", sample_names))

# 3. Create the Experimental Design Matrix safely
colData <- data.frame(
  SampleID = sample_names,
  CellLine = factor(cell_lines),
  Treatment = factor(treatments),
  row.names = sample_names
)

# Crucial for accuracy: explicitly set 'Control' as your baseline/reference level
colData$Treatment <- relevel(colData$Treatment, ref = "Control")
colData$Group <- factor(paste0(colData$CellLine, "_", colData$Treatment))

# If your GTF file used transcript versions (e.g., ENST00000123456.1) 
# but Salmon stripped them (or vice versa), toggle ignoreTxVersion to TRUE.
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, ignoreTxVersion = FALSE)
goi <- c("SOX10", "OLIG2", "OLIG1", "ASCL1", "BCAN", "CD24", "CD44", "VIM", "GFAP", "AQP4", "FOS")

# Initialize the DESeqDataSet object
dds <- DESeqDataSetFromTximport(txi, colData = colData, design = ~CellLine + Treatment)
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]
dds <- DESeq(dds)
resultsNames(dds)

vsd <- vst(dds, blind = TRUE)
pcaData <- plotPCA(vsd, intgroup = c("CellLine", "Treatment"), returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
p <- ggplot(pcaData, aes(x = PC1, y = PC2, color = Treatment, shape = CellLine)) +
  geom_point(size = 10, alpha = 0.8) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  scale_color_brewer(palette = "Set1") + 
  theme_minimal(base_size = 12) +
  theme(panel.grid.major = element_line(color = "gray90"),
        panel.grid.minor = element_blank(),
        text = element_text(size = 28)) +
  labs(title = "Principal Component Analysis (PCA)",
       subtitle = "Top 500 most variable genes")

setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/analysis/bmp7_alone_cellline_agnostic/")
pdf(file = "PCA.pdf", width = 12, height = 9)
print(p)
dev.off()

comparisons <- list("BMP7_vs_Control" = c("BMP7", "Control"))

#####Z-score#####
# 1. Define your genes of interest
goi <- c("SOX10", "OLIG2", "OLIG1", "ASCL1", "CD24", "CD44", "VIM", "GFAP", "AQP4", "FOS")

# 2. Safety Check: Verify which genes actually exist in your filtered dds object
missing_genes <- setdiff(goi, rownames(dds))
if(length(missing_genes) > 0) {
  warning("The following genes were filtered out or not found: ", paste(missing_genes, collapse=", "))
}
goi_present <- intersect(goi, rownames(dds))

# 3. Extract the VST normalized expression matrix 
# (If you haven't run vst yet: vsd <- vst(dds, blind = FALSE))
vst_matrix <- assay(vsd)

# 4. Subset the matrix for your target genes
goi_matrix <- vst_matrix[goi_present, ]

# 5. Compute row-wise Z-scores
# We transpose to make genes columns, scale them, and transpose back
z_matrix <- t(scale(t(goi_matrix)))

# Print the numerical matrix to your console to check the raw numbers
print(z_matrix)

# 1. Create a metadata data frame for sample tracking
anno_col <- data.frame(
  CellLine = dds$CellLine,
  Treatment = dds$Treatment,
  row.names = colnames(dds)
)

# 2. Define custom colors for your metadata factors
anno_colors <- list(
  CellLine = c(GSC16 = "purple", GSC3 = "orange"),
  Treatment = c(Control = "grey70", BMP7 = "royalblue", TGFB = "firebrick2")
)

# 3. Generate the Heatmap
# Positive Z-scores (above average) will appear red; negative (below average) will appear blue.
pheatmap(
  z_matrix, fontsize = 16,
  annotation_col = anno_col,
  annotation_colors = anno_colors,
  cluster_rows = TRUE,          # Automatically clusters similar acting genes
  cluster_cols = TRUE,          # Automatically clusters similar acting samples
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
  border_color = "gray95",
  main = "Gene Expression Z-scores"
)

pheatmap(
  goi_matrix, fontsize = 16,
  annotation_col = anno_col,
  annotation_colors = anno_colors,
  cluster_rows = TRUE,          # Automatically clusters similar acting genes
  cluster_cols = TRUE,          # Automatically clusters similar acting samples
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
  border_color = "gray95",
  main = "TPM Expression"
)

#####GSEA#####
gbm_gmt <- read.gmt("/media/styounes/SData/projects/spatial_gbm/analysis/gsea_gmt/combined_gbm_celltype.gmt")

gbm_gmt <- gbm_gmt[gbm_gmt$term %in% c("Dirks_Developmental", "Dirks_Injury_Response"),]
setwd("/media/styounes/SData/projects/spatial_gbm/data/ligand_experiments/analysis/bmp7_alone_cellline_agnostic_dirks/")

for (comp_name in names(comparisons)) {
  
  message(paste("=========================================="))
  message(paste("Processing comparison:", comp_name))
  message(paste("=========================================="))
  
  # Extract specific contrast states
  contrast_v <- c("Treatment", comparisons[[comp_name]][1], comparisons[[comp_name]][2])
  
  # Standard DESeq results & Shrunk LFC
  res_raw <- results(dds, contrast = contrast_v)
  res_shrunk <- lfcShrink(dds, contrast = contrast_v, res = res_raw, type = "ashr")
  
  # Save the raw data frame to environment dynamically
  assign(paste0("res_", comp_name), res_shrunk)
  
  # Generate the EnhancedVolcano Plots
  plot_title <- gsub("_", " ", comp_name)
  
  p <- EnhancedVolcano(res_shrunk, lab = rownames(res_shrunk), x = 'log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1.0, labSize = 5,
                       title = plot_title, subtitle = "RNAseq (n = 2 per condition)", widthConnectors = 0.75, boxedLabels = TRUE, titleLabSize = 18,
                       subtitleLabSize = 16, legendLabSize = 16, axisLabSize = 16, pointSize = 3, legendPosition = 'top', drawConnectors = TRUE)

  p_goi <- EnhancedVolcano(res_shrunk, lab = rownames(res_shrunk), x = 'log2FoldChange', y = 'padj', pCutoff = 0.05, FCcutoff = 1.0, labSize = 5,
                           title = plot_title, subtitle = "RNAseq (n = 2 per condition) with genes of interest highlighted", widthConnectors = 0.75, boxedLabels = TRUE, titleLabSize = 18,
                           subtitleLabSize = 16, legendLabSize = 16, axisLabSize = 16, pointSize = 3, legendPosition = 'top', drawConnectors = TRUE, selectLab = goi)

  # Save Volcano Plots
  ggsave(file.path(paste0("Volcano_", comp_name, ".pdf")), plot = p, width = 9, height = 7, dpi = 300)
  ggsave(file.path(paste0("Volcano_GOI_", comp_name, ".pdf")), plot = p_goi, width = 9, height = 7, dpi = 300)
  
  # -------------------------------------------------------------------
  # ##### GSEA BLOCK #####
  # -------------------------------------------------------------------
  message(paste("Running GSEA for:", comp_name))
  
  # 1. Prepare the ranked gene list (ordered by shrunk log2FoldChange descending)
  gene_list <- res_shrunk$log2FoldChange
  names(gene_list) <- rownames(res_shrunk)
  gene_list <- na.omit(gene_list)
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  # 2. Run GSEA using clusterProfiler
  gsea_res <- GSEA(
    geneList      = gene_list,
    TERM2GENE     = gbm_gmt,
    pvalueCutoff  = 1.0,         
    pAdjustMethod = "BH",
    eps           = 0,
    maxGSSize     = 10000,
    nPermSimple = 1000
  )
  
  # 3. Save GSEA numerical results table
  gsea_df <- as.data.frame(gsea_res)
  write.csv(gsea_df, file = paste0("GSEA_results_", comp_name, ".csv"), row.names = FALSE)
  message(paste("Saved GSEA Data:", paste0("GSEA_results_", comp_name, ".csv")))
  
  # 4. Generate and save plots if terms successfully matched
  if (nrow(gsea_df) > 0) {
    
    # --- MODIFICATION: Create an asterisk label column for significant terms ---
    gsea_df$Signif_Label <- ifelse(gsea_df$p.adjust < 0.05, "*", "")
    
    p_gsea <- ggplot(gsea_df, aes(x = reorder(ID, NES), y = NES, fill = p.adjust)) +
      geom_col(color = "black", width = 0.7) +
      # --- MODIFICATION: Add the asterisks text layer ---
      geom_text(
        aes(
          label = Signif_Label, 
          # If NES is positive, push label right (-hjust); if negative, push left (+hjust)
          hjust = ifelse(NES >= 0, -0.3, 1.3) 
        ),
        vjust = 0.75,         # Centers the asterisk vertically relative to the bar height
        size = 6,             # Adjust font size of the asterisk
        fontface = "bold"
      ) +
      coord_flip() +
      scale_fill_gradient(low = "firebrick3", high = "grey80", name = "Adjusted P-Value") + 
      theme_minimal(base_size = 14) +
      theme(
        panel.grid.major.y = element_blank(),
        axis.text.y = element_text(face = "bold"),
        plot.title = element_text(face = "bold"),
        legend.position = "right"
      ) +
      labs(
        title = paste("GSEA Enrichment -", gsub("_", " ", comp_name)),
        subtitle = "Positive NES = Enriched in Upregulated Genes\nNegative NES = Enriched in Downregulated Genes\n(* indicates p-value < 0.05)",
        x = "GBM Terms",
        y = "Normalized Enrichment Score (NES)"
      )
    
    ggsave(paste0("GSEA_NES_", comp_name, ".pdf"), plot = p_gsea, width = 8, height = 5, dpi = 300)
    message(paste("Saved GSEA NES Barplot:", paste0("GSEA_NES_", comp_name, ".pdf")))
    
    # Generate Classic GSEA Plots for Significant Terms
    sig_terms <- gsea_df$ID[gsea_df$p.adjust < 0.05]
    
    if (length(sig_terms) > 0) {
      message(paste("Found", length(sig_terms), "significant term(s). Generating classic GSEA plots..."))
      
      for (term_id in sig_terms) {
        safe_term_name <- gsub("[^[:alnum:]\\-_]", "_", term_id)
        
        p_classic <- enrichplot::gseaplot2(
          gsea_res, 
          geneSetID = term_id, 
          title = term_id, 
          pvalue_table = TRUE 
        )
        
        classic_filename <- paste0("GSEA_Classic_", comp_name, "_", safe_term_name, ".pdf")
        ggsave(classic_filename, plot = p_classic, width = 4, height = 3, dpi = 300)
        message(paste("Saved Classic Plot:", classic_filename))
      }
    } else {
      message("No terms met the p-value < 0.05 threshold for classic plotting.")
    }
    
  } else {
    warning(paste("No terms met the filtering criteria for", comp_name))
  }
}

for (comp_name in names(comparisons)) {
  
  message(paste("=========================================="))
  message(paste("Processing comparison:", comp_name))
  message(paste("=========================================="))
  
  # Extract specific contrast states
  contrast_v <- c("Treatment", comparisons[[comp_name]][1], comparisons[[comp_name]][2])
  
  # Standard DESeq results & Shrunk LFC
  res_raw <- results(dds, contrast = contrast_v)
  res_shrunk <- lfcShrink(dds, contrast = contrast_v, res = res_raw, type = "ashr")
  
  # Save the raw data frame to environment dynamically
  assign(paste0("res_", comp_name), res_shrunk)
  
  # -------------------------------------------------------------------
  # ##### GSEA BLOCK #####
  # -------------------------------------------------------------------
  message(paste("Running GSEA for:", comp_name))
  
  gene_list <- res_raw$stat
  names(gene_list) <- rownames(res_raw)
  gene_list <- na.omit(gene_list)
  gene_list <- sort(gene_list, decreasing = TRUE)
  
  # 2. Run GSEA using clusterProfiler
  gsea_res <- GSEA(
    geneList      = gene_list,
    TERM2GENE     = gbm_gmt,
    pvalueCutoff  = 1.0,         
    pAdjustMethod = "BH",
    eps           = 0,
    maxGSSize     = 10000,
    nPermSimple   = 10000000
  )
  
  # 3. Save GSEA numerical results table
  gsea_df <- as.data.frame(gsea_res)
  write.csv(gsea_df, file = paste0("GSEA_results_", comp_name, ".csv"), row.names = FALSE)
  message(paste("Saved GSEA Data:", paste0("GSEA_results_", comp_name, ".csv")))
  
  # 4. Generate and save plots if terms successfully matched
  if (nrow(gsea_df) > 0) {
    
    # --- Create an asterisk label column for significant terms ---
    gsea_df$Signif_Label <- ifelse(gsea_df$p.adjust < 0.05, "*", "")
    
    p_gsea <- ggplot(gsea_df, aes(x = reorder(ID, NES), y = NES, fill = p.adjust)) +
      geom_col(color = "black", width = 0.7) +
      # --- Add the asterisks text layer ---
      geom_text(
        aes(
          label = Signif_Label, 
          # If NES is positive, push label right (-hjust); if negative, push left (+hjust)
          hjust = ifelse(NES >= 0, -0.3, 1.3) 
        ),
        vjust = 0.75,         # Centers the asterisk vertically relative to the bar height
        size = 6,             # Adjust font size of the asterisk
        fontface = "bold"
      ) +
      coord_flip() +
      scale_fill_gradient(low = "firebrick3", high = "grey80", name = "Adjusted P-Value") + 
      theme_minimal(base_size = 14) +
      theme(
        panel.grid.major.y = element_blank(),
        axis.text.y = element_text(face = "bold"),
        plot.title = element_text(face = "bold"),
        legend.position = "right"
      ) +
      labs(
        title = paste("GSEA Enrichment -", gsub("_", " ", comp_name)),
        subtitle = "Positive NES = Enriched in Upregulated Genes\nNegative NES = Enriched in Downregulated Genes\n(* indicates p-value < 0.05)",
        x = "GBM Terms",
        y = "Normalized Enrichment Score (NES)"
      )
    
    ggsave(paste0("GSEA_NES_", comp_name, ".pdf"), plot = p_gsea, width = 8, height = 5, dpi = 300)
    message(paste("Saved GSEA NES Barplot:", paste0("GSEA_NES_", comp_name, ".pdf")))
    
    # Generate Classic GSEA Plots for Significant Terms
    sig_terms <- gsea_df$ID[gsea_df$p.adjust < 0.05]
    
    if (length(sig_terms) > 0) {
      message(paste("Found", length(sig_terms), "significant term(s). Generating classic GSEA plots..."))
      
      for (term_id in sig_terms) {
        safe_term_name <- gsub("[^[:alnum:]\\-_]", "_", term_id)
        
        p_classic <- enrichplot::gseaplot2(
          gsea_res, 
          geneSetID = term_id, 
          title = term_id, 
          pvalue_table = TRUE 
        )
        
        classic_filename <- paste0("GSEA_Classic_", comp_name, "_", safe_term_name, ".pdf")
        ggsave(classic_filename, plot = p_classic, width = 9, height = 7, dpi = 300)
        message(paste("Saved Classic Plot:", classic_filename))
      }
    } else {
      message("No terms met the p-value < 0.05 threshold for classic plotting.")
    }
    
  } else {
    warning(paste("No terms met the filtering criteria for", comp_name))
  }
}
