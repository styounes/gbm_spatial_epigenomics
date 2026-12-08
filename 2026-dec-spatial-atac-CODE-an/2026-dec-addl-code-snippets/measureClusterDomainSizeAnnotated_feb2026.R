## measureClusterDomainSizeAnnotated_feb2026.R
## RECONSTRUCTED Oct 2026 -- original was wiped. Same as measureClusterDomainSizeAnnotated.R
## (Sep 2025), but with revised annotation calls ("Cortex" -> "Leading edge", plus several
## samples re-called). The table built here is identical to the saved class_annotations_top.Rds
## (24 Feb 2026), including row order, and the point positions/colours match the
## *_feb2026.pdf outputs exactly. Only the ggrepel label placement differs (it is random).

library(tidyverse)
library(ggrepel)
library(ggpubr)

outDir <- Sys.getenv("OUTDIR", "~/2025-aug-bayesspace") # where PDFs/Rds are written

#### 1. dominant annotation per sample ####
# class_annotations_summary.Rds is built by the loop in measureClusterDomainSizeAnnotated.R
mixList = readRDS("~/2025-aug-bayesspace/class_annotations_summary.Rds")
classTop = mixList %>% dplyr::group_by(Sample,class) %>% dplyr::summarise(count=n()) %>%
  dplyr::slice_max(count,n=1,with_ties=FALSE)

# manual corrections, feb 2026
classTop$class[classTop$Sample=="D_1102N"] = "Leading edge"
classTop$class[classTop$Sample=="D_1110C"] = "Cellular tumour"
classTop$class[classTop$Sample=="D_1110N"] = "Infiltrating tumour"
classTop$class[classTop$Sample=="SM4250"] = "Leading edge"
classTop$class[classTop$Sample=="SM4546"] = "Infiltrating tumour"
classTop$class[classTop$Sample=="SM4683"] = "Leading edge"
classTop$class[classTop$Sample=="SM4688"] = "Leading edge"
classTop$class[classTop$Sample=="SM4702"] = "Infiltrating tumour"
# samples not in the annotation summary, added by hand (count is a placeholder)
classTop = bind_rows(classTop,
                     tibble(Sample="D_1031C",class="Infiltrating tumour",count=500),
                     tibble(Sample="D_0103C",class="Infiltrating tumour",count=500), # no BayesSpace data; not plotted
                     tibble(Sample="D_0103N",class="Cellular tumour",count=500),
                     tibble(Sample="D_1027C",class="Leading edge",count=500),
                     tibble(Sample="D_1027N",class="Infiltrating tumour",count=500))
saveRDS(classTop,file=file.path(outDir,"class_annotations_top.Rds"))

#### 2. domain sizes (from measureClusterDomainSize.R) ####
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

#### 3. plots (5 x 4 in) ####
basePlot = ggplot(domainsAnno,aes(x=number,y=size,label=sample)) +
  geom_point(aes(color=class)) +
  scale_color_viridis_d(option="B",end=0.7,name="Annotation") +
  theme_classic() + theme(axis.text=element_text(size=10,color="black")) +
  xlab("Total number of domains") + ylab("Domain size (tixels)")
sampleLabels = geom_text_repel(aes(color=class),size=2.8,max.overlaps=Inf)
trend = geom_smooth(method="lm",se=FALSE,color="black",linewidth=0.7)

pdf(file.path(outDir,"domain_size_by_number_anno_feb2026.pdf"),width=5,height=4)
print(basePlot + sampleLabels)
dev.off()

pdf(file.path(outDir,"domain_size_by_number_anno_trendline_feb2026.pdf"),width=5,height=4)
print(basePlot + sampleLabels + trend +
        stat_cor(aes(label=paste(after_stat(rr.label),after_stat(p.label),sep="~`,`~")),label.x=35,label.y=175))
dev.off()

pdf(file.path(outDir,"domain_size_by_number_anno_trendline_r_feb2026.pdf"),width=5,height=4)
print(basePlot + sampleLabels + trend + stat_cor(label.x=35,label.y=175))
dev.off()

pdf(file.path(outDir,"domain_size_by_number_anno_trendline_r_feb2026_nonames.pdf"),width=5,height=4)
print(basePlot + trend + stat_cor(label.x=35,label.y=175))
dev.off()
