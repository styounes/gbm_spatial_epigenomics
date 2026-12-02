setwd("/media/styounes/WData/Bioinformatics/reference/genehancer")

genehancer <- read.table("20221101_02.02_geneHancer_separated.sorted.bed", sep = "\t")
colnames(genehancer) <- c("chr", "start", "end", "type", "id", "score.1", "gene", "score.2")
genehancer$score.1 <- NULL
genehancer$score.2 <- NULL

ct.geneformeme <- str_split_1(celltumor.enrichr[[3]][1, "Genes"], pattern = ";")
ct.geneformeme <- c(ct.geneformeme, str_split_1(celltumor.enrichr[[3]][6, "Genes"], pattern = ";"))

ct.genehancer <- genehancer[genehancer$gene %in% ct.geneformeme, ]

setwd("/media/styounes/SData/MEGA/spatial_gbm/motif_enrichment/")
write.table(ct.genehancer, "ct.genehancer.bed", sep = "\t", row.names = FALSE, quote = FALSE, col.names = FALSE)
