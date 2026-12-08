library(ArchR)
addArchRGenome("hg38")
#generate arrow files
setwd("/work/nikolic_lab/ana/2024-dec-spatial-all")
#fish out sample names
library(stringr)
#generate arrow files
#ArrowFiles = Sys.glob("../spatial_pseudocells/arrow_samples/ArrowFiles/*.arrow")
proj = loadArchRProject("arrow_samples_v")

print("loaded")
proj <- addIterativeLSI(
  ArchRProj = proj,
  useMatrix = "TileMatrix",
  name = "IterativeLSI",
  iterations = 2,
  clusterParams = list( #See Seurat::FindClusters
    resolution = c(0.2),
    sampleCells = 3000,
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
  resolution = 0.8
)

proj <- addUMAP(
  ArchRProj = proj,
  reducedDims = "IterativeLSI",
  name = "UMAP",
  nNeighbors = 30,
  minDist = 0.5,
  metric = "cosine"
)
saveArchRProject(proj)
#~/miniconda3/envs/signac/bin/macs2
pdf("test.pdf",width=5,height=5)
plotEmbedding(proj,colorBy="cellColData",name="Sample")
dev.off()

#options to export score matrix if needed for other packages
geneScoreMatrix=getMatrixFromProject(proj)
#rename
rownames(geneScoreMatrix@assays@data$GeneScoreMatrix)<-geneScoreMatrix@elementMetadata$name
rownames(geneScoreMatrix)<-geneScoreMatrix@elementMetadata$name
save(file="consensusGeneScore.Rdata",geneScoreMatrix)

#export UMAP
consensusUmap =  proj@embeddings@listData$UMAP@listData$df
save(file="consensusUMAP.Rdata",consensusUmap) #,proj@embeddings@listData$UMAP@listData$df)

#generate peaklists
