## measureClusterDomainSizeAnnotated.R  (Sept 2025 version)
## RECONSTRUCTED Oct 2026 -- original was wiped. Rebuilt from:
##   - the output PDFs (domain_size_by_number_anno*.pdf, 24 Sep 2025): axis titles,
##     colours, font sizes, line widths and label positions were read out of the PDFs
##   - class_annotations_summary.Rds (saved 24 Sep 2025, == mixList below)
##   - ~/Research/analysis/scripts/R/2025-jul-30-spatial-coord-annos-chrom-counts.R (annotation loop)
##   - ~/2025-aug-motif-sigs-redo/.Rhistory (domain size / number summaries)
## Running this reproduces the point positions, R and p exactly; label placement differs
## slightly because ggrepel is random.
##
## Plot: per sample, x = number of spatial domains > 5 tixels, y = mean size of those
## domains, coloured by the dominant histological annotation of the section.

library(tidyverse)
library(ggrepel)
library(ggpubr)

outDir <- Sys.getenv("OUTDIR", "~/2025-aug-bayesspace") # where PDFs/Rds are written

#### 1. annotation per spot (same loop as 2025-jul-30-spatial-coord-annos-chrom-counts.R) ####
rebuildAnnotations = FALSE
if (rebuildAnnotations) {
  anno_lists = Sys.glob("~/2025-jul-spatial-atac-coords-annotated/*csv")
  anno_lists = anno_lists[4:(length(anno_lists)-1)] # drops D_0103C, D_0103N, D_1027C and SM4719
  mixList = NULL
  for (samp in anno_lists)
  {
    anno_samp = read.csv(samp)
    anno_samp = anno_samp %>% dplyr::select(X,barcode,in_tissue,array_row,array_col,row,col,label,class)
    sampName = str_match(samp,"[DSM_]+[0-9]+[NC]{0,1}")
    if (file.exists(sprintf("~/2025-aug-copyscat-spatial/%s_chrom_counts.tsv",sampName)))
    {
      cnvs = read.delim(sprintf("~/2025-aug-copyscat-spatial/%s_chrom_counts.tsv",sampName))
      sampWithCnv = inner_join(rownames_to_column(cnvs %>% dplyr::select(chr7p,chr7q,chr10p,chr10q,chr3p),var="barcode"),
                               anno_samp %>% mutate(barcode=sprintf("%s-1",barcode))) %>% dplyr::mutate(Sample=sampName)
      if (!is.null(mixList))
      {
        mixList = rbind.data.frame(mixList,sampWithCnv)
        next()
      }
      mixList = sampWithCnv
    }
  }
  saveRDS(mixList,file="~/2025-aug-bayesspace/class_annotations_summary.Rds")
}
mixList = readRDS("~/2025-aug-bayesspace/class_annotations_summary.Rds")

#### 2. dominant annotation per sample ####
classTop = mixList %>% dplyr::group_by(Sample,class) %>% dplyr::summarise(count=n()) %>%
  dplyr::slice_max(count,n=1,with_ties=FALSE)

# manual corrections (D_ samples have no annotation -> "Unknown"; others re-called by eye)
# NOTE: reconstructed from the point colours in domain_size_by_number_anno.pdf (Sep 2025)
classTop$class[classTop$Sample=="D_1102N"] = "Infiltrating tumour"
classTop$class[classTop$Sample=="D_1110C"] = "Cellular tumour"
classTop$class[classTop$Sample=="D_1110N"] = "Infiltrating tumour"
classTop$class[classTop$Sample=="SM4546"] = "Infiltrating tumour"
# samples not in the annotation summary, added by hand (count is a placeholder)
classTop = bind_rows(classTop,
                     tibble(Sample="D_1031C",class="Infiltrating tumour",count=500),
                     tibble(Sample="D_0103C",class="Infiltrating tumour",count=500), # no BayesSpace data; not plotted
                     tibble(Sample="D_0103N",class="Infiltrating tumour",count=500),
                     tibble(Sample="D_1027C",class="Infiltrating tumour",count=500),
                     tibble(Sample="D_1027N",class="Infiltrating tumour",count=500))
#saveRDS(classTop,file="~/2025-aug-bayesspace/class_annotations_top.Rds") # NB: overwritten by the feb2026 script

#### 3. domain sizes (from measureClusterDomainSize.R) ####
allClustsAllSamps = readRDS("~/2025-aug-bayesspace/all_samples_clusters_and_domains_with_coords.Rds")
alLClusterDomains = allClustsAllSamps %>% dplyr::group_by(sample,cluster,domainId) %>% dplyr::summarise(size=n())
#number of larger spatial domains, arranged by number
allDomainNumbersBig = alLClusterDomains %>% dplyr::filter(size>5) %>% dplyr::group_by(sample) %>% dplyr::summarise(number=n()) %>%
  dplyr::arrange(number)
#mean size of larger spatial domains
allDomainSizesBig = alLClusterDomains %>% dplyr::filter(size>5) %>% dplyr::group_by(sample) %>% dplyr::summarise(size=mean(size))

# inner_join drops SM4719 (no annotation) and D_0103C (no domains)
domainsAnno = allDomainNumbersBig %>% inner_join(allDomainSizesBig,by="sample") %>%
  inner_join(classTop %>% ungroup() %>% dplyr::select(sample=Sample,class) %>% mutate(sample=as.vector(sample)),by="sample")

#### 4. plots (5 x 4 in) ####
basePlot = ggplot(domainsAnno,aes(x=number,y=size,label=sample)) +
  geom_point(aes(color=class)) +
  geom_text_repel(aes(color=class),size=2.8,max.overlaps=Inf) +
  scale_color_viridis_d(option="B",end=0.7,name="Annotation") +
  theme_classic() + theme(axis.text=element_text(size=10,color="black")) +
  xlab("Total number of domains") + ylab("Domain size (tixels)")

pdf(file.path(outDir,"domain_size_by_number_anno.pdf"),width=5,height=4)
print(basePlot)
dev.off()

pdf(file.path(outDir,"domain_size_by_number_anno_trendline_r.pdf"),width=5,height=4)
print(basePlot + geom_smooth(method="lm",se=FALSE,color="black",linewidth=0.7) +
        stat_cor(label.x=35,label.y=175))
dev.off()

pdf(file.path(outDir,"domain_size_by_number_anno_trendline.pdf"),width=5,height=4)
print(basePlot + geom_smooth(method="lm",se=FALSE,color="black",linewidth=0.7) +
        stat_cor(aes(label=paste(after_stat(rr.label),after_stat(p.label),sep="~`,`~")),label.x=35,label.y=175))
dev.off()
