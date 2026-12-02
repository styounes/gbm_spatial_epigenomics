# Load necessary libraries
library(Seurat)
library(ggplot2)
library(dplyr)
library(viridis)
library(sp)
library(pracma)  # For calculating vector averages

# Define a function to compute the vectors toward the nearest neighbor with higher expression
compute_vectors <- function(seurat_obj, gene_set, resolution = 0.1) {
  # Extract spatial coordinates and gene expression data
  spatial_coords <- seurat_obj@reductions$spatial@cell.embeddings
  gene_expression <- FetchData(seurat_obj, vars = gene_set)
  colnames(gene_expression) <- "V1"
  
  # Initialize an empty list to store vectors for each spot
  vectors_list <- list()
  
  # Loop through each spot (cell)
  for (i in 1:nrow(spatial_coords)) {
    # Get current spot's coordinates and gene expression value
    current_coords <- spatial_coords[i, ]
    current_expression <- gene_expression[i, ]
    
    # Calculate distances from the current spot to all other spots
    distances <- sqrt(rowSums((spatial_coords - current_coords)^2))
    
    # Identify the nearest neighbor with a higher gene expression score
    higher_expression_spots <- which(gene_expression$V1 > current_expression)
    if (length(higher_expression_spots) > 0) {
      nearest_neighbor <- higher_expression_spots[which.min(distances[higher_expression_spots])]
      
      # Calculate the vector direction pointing towards the neighbor
      neighbor_coords <- spatial_coords[nearest_neighbor, ]
      vector_direction <- neighbor_coords - current_coords
      vector_direction <- vector_direction / sqrt(sum(vector_direction^2))  # Normalize vector
      
      # Store the vector
      vectors_list[[i]] <- c(current_coords, vector_direction)
    } else {
      # If no neighbor with higher expression, use a zero vector
      vectors_list[[i]] <- c(current_coords, c(0, 0))
    }
  }
  
  return(vectors_list)
}

# Define a function to plot the vectors on top of the spatial coordinates
plot_vectors_on_spatial <- function(seurat_obj, vectors_list) {
  # Extract spatial coordinates and create a data frame
  spatial_coords <- as.data.frame(seurat_obj@reductions$spatial@cell.embeddings)
  spatial_coords$vector_x <- sapply(vectors_list, function(x) x[3])
  spatial_coords$vector_y <- sapply(vectors_list, function(x) x[4])
  spatial_coords$V1 <- sapply(vectors_list, function(x) x[1])
  spatial_coords$V2 <- sapply(vectors_list, function(x) x[2])
  
  # Create the plot
  ggplot(spatial_coords, aes(x = V1, y = V2)) +
    geom_point(aes(color = V1), alpha = 0.6) +  # Plot cells
    geom_segment(aes(xend = V1 + vector_x, yend = V2 + vector_y), 
                 arrow = arrow(length = unit(0.1, "inches")), 
                 color = "blue", size = 0.5) +  # Plot vectors
    theme_minimal() +
    labs(title = "Spatial Plot with Vectors to Nearest Neighbor")
}

# Define a function to compute the averaged vector for each neighborhood (streamline)
compute_streamline <- function(seurat_obj, vectors_list, neighborhood_radius = 10) {
  # Extract spatial coordinates
  spatial_coords <- as.data.frame(seurat_obj@reductions$spatial@cell.embeddings)
  
  # Create a grid for the streamlines
  grid_points <- spatial_coords
  
  # Initialize a list for averaged vectors in the neighborhood
  neighborhood_vectors <- list()
  
  # Loop through each grid point
  for (i in 1:nrow(grid_points)) {
    # Identify neighboring spots within a specified radius
    distances <- sqrt(rowSums((spatial_coords[i, ] - grid_points[i, ])^2))
    neighbors <- which(distances <= neighborhood_radius)
    
    # Average the vectors of the neighbors
    if (length(neighbors) > 0) {
      # Bind the vectors of neighbors into a matrix
      neighbor_vectors <- do.call(rbind, vectors_list[neighbors])
      
      # If there's more than one neighbor, compute the average vector
      if (nrow(neighbor_vectors) > 1) {
        avg_vector <- colMeans(neighbor_vectors[, 3:4])
      } else {
        # If there's only one neighbor, take its vector as the average
        avg_vector <- neighbor_vectors[1, 3:4]
      }
      
      # Store the neighborhood average vector
      neighborhood_vectors[[i]] <- c(grid_points[i, ], avg_vector)
    }
  }
  
  return(neighborhood_vectors)
}
# Example usage:
setwd("/media/styounes/SData/projects/spatial_gbm/data/fragments")
gbm.atac <- readRDS("gbm_atac_filtered.RDS")

# Assuming you have a Seurat object with spatial embeddings and gene expression data
seurat_obj <- gbm.atac[, gbm.atac$sample_id == "SM4486"]
DefaultAssay(seurat_obj) <- "RNA"

# Define the gene program (can be a single gene or a set of genes)
gene_set <- c("SOX10")  # Replace with your gene set

# Step 1: Compute vectors for each spot
vectors <- compute_vectors(seurat_obj, gene_set)

# Step 2: Plot vectors on top of spatial coordinates
plot_vectors_on_spatial(seurat_obj, vectors)

# Step 3: Compute streamline vectors for neighborhood averaging
streamlines <- compute_streamline(seurat_obj, vectors)

# Step 4: Plot streamlines (optional, you can customize this plot further)
# Plot streamlines based on the averaged vectors
streamline.data.frame <- as.data.frame(do.call(rbind, streamlines))
colnames(streamline.data.frame) <- c("V1", "V2", "V3", "V4")
streamline.data.frame$V1 <- as.numeric(streamline.data.frame$V1)
streamline.data.frame$V2 <- as.numeric(streamline.data.frame$V2)
streamline.data.frame$V3 <- as.numeric(streamline.data.frame$V3)
streamline.data.frame$V4 <- as.numeric(streamline.data.frame$V4)

ggplot(streamline.data.frame, aes(x = V1, y = V2)) +
  geom_point(aes(color = V2), alpha = 0.6) +
  geom_segment(aes(xend = V1 + V3, yend = V2 + V4), 
               arrow = arrow(length = unit(0.1, "inches")), 
               color = "red", size = 0.5) +
  theme_minimal() +
  labs(title = "Streamline Plot of Averaged Vectors")
