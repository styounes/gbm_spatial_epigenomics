library(ArchR)
addArchRGenome("hg38")
#generate arrow files
setwd("/work/nikolic_lab/ana/spatial_pseudocells_peaks")
#inputFragmentFiles = Sys.glob("*/*/outs/fragments.tsv.gz")
arrowFiles = Sys.glob("/work/gallo_lab/sam/GBM_Spatial/Spatial/Analysis/Scripts_AtlasXomics/ArchRInitial_Annotation_Yale/*.arrow")
#fish out sample names
library(stringr)
sampleNames = str_match(arrowFiles,"[SMD]+[-_]{0,1}[0-9]+[CN_]{0,2}")
#cleanup names
#sampleNames = str_replace_all(str_replace(sampleNames,"SF-","P"),"-","_")
print(sampleNames)
#sampleNames = c("SM4275")
for (curSamp in sampleNames)
{
print(curSamp)
proj <- ArchRProject(
ArrowFiles = sprintf("/work/gallo_lab/sam/GBM_Spatial/Spatial/Analysis/Scripts_AtlasXomics/ArchRInitial_Annotation_Yale/%s.arrow",curSamp),
outputDirectory = "arrow_samples",
copyArrows = T #This is recommended so that you maintain an unaltered copy for later usage.
)
#loadArchRProject("ucsf_samples")
#prelim quality screen
#saveArchRProject(proj)
TSSE <- 1.5
nUniqueFrags <- 5000
tokeep<-rownames(proj@cellColData)[(proj@cellColData$TSSEnrichment>TSSE & proj@cellColData$nFrags >= nUniqueFrags)]
if (length(tokeep)>100)
{

proj<-proj[tokeep]
#saveArchRProject(proj)


print("loaded")
proj <- addIterativeLSI(
  ArchRProj = proj,
  useMatrix = "TileMatrix",
  name = "IterativeLSI",
  iterations = 2,
  clusterParams = list( #See Seurat::FindClusters
    resolution = c(5),
    n.start = 10
  ),
  varFeatures = 25000,
  dimsToUse = 1:30
)
proj <- addClusters(
  input = proj,
  reducedDims = "IterativeLSI",
  method = "Seurat",
  name = "Clusters",
  resolution = 5
)
load("../2024-dec-spatial-all/consensusPeakSet.Rdata")
#peakList object
peakThreshold=10
peakList = peakList[which(peakList$score>peakThreshold)]
proj = addPeakSet(proj,peakSet = peakList)
#add peak list
proj = addPeakMatrix(proj,ceiling=100)
#calculate motifs
library(chromVARmotifs)

if("Motif" %ni% names(proj@peakAnnotation)){
  proj <- addMotifAnnotations(ArchRProj = proj, motifSet = "cisbp", name = "Motif")
}
proj <- addBgdPeaks(proj)
proj <- addDeviationsMatrix(
  ArchRProj = proj,
  peakAnnotation = "Motif",
  force = TRUE
)
#SAVE MATRIX OBJECT
#archrMotifscore = getMatrixFromProject(proj,useMatrix="MotifMatrix")
#motifMatrixZ = 2^archrMotifscore@assays@data$z
#motifMatrixDevs = 2^archrMotifscore@assays@data$deviations

geneSetsforWgcna = getMatrixFromProject(proj,useMatrix = "MotifMatrix")
print(geneSetsforWgcna)
print(geneSetsforWgcna@assays@data)
print(geneSetsforWgcna@assays)
print(geneSetsforWgcna@assays@data$deviations)
print(geneSetsforWgcna@elementMetadata$name)
#rownames(geneSetsforWgcna) = geneSetsforWgcna@elementMetadata$name
#rownames(geneSetsforWgcna) = geneSetsforWgcna@elementMetadata$name
rownames(geneSetsforWgcna@assays@data$deviations) = geneSetsforWgcna@elementMetadata$name
rownames(geneSetsforWgcna@assays@data$z) = geneSetsforWgcna@elementMetadata$name
#option: trim for quality here
trimMatrix = geneSetsforWgcna@assays@data$deviations
#print(trimMatrix[1:10,1:10])
#normalize matrix
#trimMatrix = sweep(trimMatrix,2,colSums(trimMatrix),'/')
#print(trimMatrix[1:10,1:10])
#trimMatrix = geneSetsforWgcna@assays@data$GeneScoreMatrix[which(!bad_genes),]
if (length(proj$cellNames)>100)
{
#?CreateSeuratObject
#cur_obj@assays[["RNA"]]<-CreateAssayObject(geneScoreObj@assays@data$GeneScoreMatrix,name="RNA",key="rna_")
maxClusters = 40 #max pseudocells per sample
curResolution = 5
#keep going down
while (length(levels(proj$Clusters))>maxClusters)
{
proj <- ArchR::addClusters(proj,reducedDims = "IterativeLSI",dimsToUse = 1:30,maxClusters = 35,resolution=curResolution,force=T)
curResolution = 0.75 * curResolution
}
#if too many clusters rerun with 3
inputMat = trimMatrix
print(inputMat[1:10,1:10])
print(trimMatrix[1:10,1:10])
modelClusts = model.matrix(~ 0 + factor(proj$Clusters))
colSums(modelClusts)
pseudocells = inputMat %*% modelClusts
pseudocells = sweep(pseudocells,2,colSums(modelClusts),'/')
save(pseudocells,file=sprintf("%s_pseudocells_motif.Rdata",curSamp))
}

}

}
