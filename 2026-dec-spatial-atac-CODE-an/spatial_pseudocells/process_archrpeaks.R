library(ArchR)
addArchRGenome("hg38")
library(BSgenome.Hsapiens.UCSC.hg38)
#generate arrow files
setwd("/work/nikolic_lab/ana/2024-dec-spatial-all")
#proj <- ArchRProject(
#ArrowFiles = ArrowFiles,
#outputDirectory = "ucsf_samples",
#copyArrows = TRUE #This is recommended so that you maintain an unaltered copy for later usage.
#)
#loadArchRProject("ucsf_samples")
#prelim quality screen
#saveArchRProject(proj)
proj = loadArchRProject("arrow_samples_v")
#this is how to generate consensus peaks -- note that this can take a LONG time even on the cluster
proj <- addGroupCoverages(proj)
saveArchRProject(proj)
#addReproduciblePeakSet
proj <- addReproduciblePeakSet(
  ArchRProj = proj,
  #groupBy = "Clusters2",
  peakMethod = "macs2",
  method = "p"
)
proj <- addPeakMatrix(proj,logFile="~/asdf.tmp")
saveArchRProject(proj)

