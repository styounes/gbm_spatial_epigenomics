library(stringr)
library(tidyr)
library(dplyr)

make_gmt <- function(file_name, gmt_list) {
    sink(file_name)
    for (term_name in names(gmt_list)) {
  # Get the genes for this specific term
        genes <- gmt_list[[term_name]]
  
  # Write: Term [TAB] Description [TAB] Gene1 [TAB] Gene2...
        cat(term_name, "na", paste(genes, collapse = "\t"), sep = "\t")
        cat("\n") # New line for the next term
    }
    sink()
}

setwd("/media/styounes/SData/projects/spatial_gbm/analysis/gsea_gmt")
devel <- read.table("Dirks_Pugh_Developmental.txt")
ir <- read.table("Dirks_Pugh_InjuryResponse.txt")
dirks_gmt <- list(Developmental = devel$V1, Injury_Response = ir$V1)
make_gmt("dirks_pugh.gmt", dirks_gmt)

diaz_scrna <- read.csv("diaz_scRNA_mes_pn.csv")
diaz_scrna <- diaz_scrna[diaz_scrna$p_val_adj < 0.05,]
proneural <- diaz_scrna[diaz_scrna$avg_logFC..MES.PN. < 0,"Gene"]
mesenchymal <- diaz_scrna[diaz_scrna$avg_logFC..MES.PN. > 0, "Gene"]
diaz_gmt <- list(Proneural = proneural, Mesenchymal = mesenchymal)
make_gmt("diaz.gmt", diaz_gmt)

neftel_gmt <- read.gmt("neftel_cellstate.gmt")
neftel_list <- split(neftel_gmt$gene, neftel_gmt$term)

comb_gmt <- list(Dirks_Developmental = devel$V1,
                Dirks_Injury_Response = ir$V1,
                Diaz_Proneural = proneural,
                Diaz_Mesenchymal = mesenchymal,
                Neftel_OPC = neftel_list$OPC,
                Neftel_NPC1 = neftel_list$NPC1,
                Neftel_NPC2 = neftel_list$NPC2,
                Neftel_AC = neftel_list$AC,
                Neftel_MES1 = neftel_list$MES1,
                Neftel_MES2 = neftel_list$MES2)
make_gmt("combined_gbm_celltype.gmt", comb_gmt)
