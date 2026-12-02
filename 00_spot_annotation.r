library(Seurat)
library(stringr)

setwd("/media/styounes/SData/projects/spatial_gbm/data")

sm4664 <- readRDS("./SM4664/SM4664_spatial_motif.RData")
sm4520 <- readRDS("./SM4520/SM4520_spatial_motif.RData")
sm4486 <- readRDS("./SM4486/SM4486_spatial_motif.RData")

tissue_annotation_position <- function(sample_name, sample_rds){
    rds_metadata <- sample_rds@meta.data
    rds_metadata <- rds_metadata[sort(rds_metadata$barcode), ]
    tissue_position <- read.table(paste("./", sample_name, "/", sample_name, "_spatial/tissue_positions_list.csv", sep = ""), sep = ",")
    colnames(tissue_position) <- c("barcode", "on_tissue", "tixel_row", "tixel_column", "y_coordinate", "x_coordinate")
    row.names(tissue_position) <- tissue_position$barcode
    tissue_position <- tissue_position[sort(tissue_position$barcode), ]
    tissue_position <- tissue_position[tissue_position$barcode %in% colnames(sample_rds), ]
    tissue_position$spot_annotation <- rds_metadata$Annotation
    if(sample_name == "SM4664"){
        tissue_position$barcode <- paste(tissue_position$barcode, "1", sep = "_")
    } else if(sample_name == "SM4520"){
        tissue_position$barcode <- paste(tissue_position$barcode, "2", sep = "_")
    } else if(sample_name == "SM4486"){
        tissue_position$barcode <- paste(tissue_position$barcode, "3", sep = "_")
    }
    row.names(tissue_position) <- tissue_position$barcode
    write.table(tissue_position, file = paste("./", sample_name, "/", sample_name, "_spot_annotation.csv", sep = ""), row.names = FALSE, quote = FALSE, sep = ",")
    return(tissue_position)
}

sm4664_tp <- tissue_annotation_position("SM4664", sm4664)
sm4520_tp <- tissue_annotation_position("SM4520", sm4520)
sm4486_tp <- tissue_annotation_position("SM4486", sm4486)

combined <- rbind(sm4664_tp, sm4520_tp, sm4486_tp)
write.table(combined, "combined_spot_annotation.csv", row.names = FALSE, quote = FALSE, sep = ",")
