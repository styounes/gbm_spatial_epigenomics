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
#recluster with high weights
peakScoreMatrix=getMatrixFromProject(proj,useMatrix="PeakMatrix")
peakList = getPeakSet(proj)
save(peakList,file="consensusPeakSet.Rdata")
#rename
proj <- addClusters(
  input = proj,
  reducedDims = "IterativeLSI",
  method = "Seurat",
  name = "Clusters",
  resolution = 50,  #overcluster to shit - not bad, may go higher than this
  force=T,
  maxClusters=700
)

modelClusts = model.matrix(~ 0 + factor(proj$Clusters))
#colSums(modelClusts)
inputMat = peakScoreMatrix@assays@data$PeakMatrix
#normalize peak matrix
inputMat = sweep(inputMat,2,colSums(inputMat),'/')
print(colSums(inputMat))
print(inputMat[1:10,1:10])
pseudocells = inputMat %*% modelClusts
pseudocells = sweep(pseudocells,2,colSums(modelClusts),'/')
save(pseudocells,file="all_peak_pseudocells.Rdata")

