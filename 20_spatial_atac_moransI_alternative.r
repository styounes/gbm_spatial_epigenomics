gbm.subset <- gbm.atac[, gbm.atac$sample_id == "SM4664"]

assay_data <- as.matrix(gbm.subset[["RNA"]]@data)
spatial_coords <- Embeddings(gbm.subset, "spatial")
spe <- SpatialFeatureExperiment(assays = list(counts = assay_data), colData = DataFrame(gbm.subset@meta.data),  rowData = DataFrame(gbm.subset[["RNA"]]@counts), spatialCoords = spatial_coords)
sfe_tissue <- runMoransI(spe, features = "SOX10")
