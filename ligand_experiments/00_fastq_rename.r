setwd("/media/styounes/WData/spatial_gbm/data/ligand_experiments/renamed_fastq")
# 1. Create the mapping data frame with "Control" and underscores instead of spaces
mapping <- data.frame(
  admera_id = c(
    "24107R-21-01", "24107R-21-02", "24107R-21-03", "24107R-21-04",
    "24107R-21-05", "24107R-21-06", "24107R-21-07", "24107R-21-08",
    "24107R-21-09", "24107R-21-10", "24107R-21-11", "24107R-21-12"
  ),
  sample_id = c(
    "GSC3_Control-1",   "GSC3_Control-2",   "GSC3_BMP7-1",  "GSC3_BMP7-2",
    "GSC3_TGFB-1",      "GSC3_TGFB-2",      "GSC16_Control-1", "GSC16_Control-2",
    "GSC16_BMP7-1",     "GSC16_BMP7-2",     "GSC16_TGFB-1", "GSC16_TGFB-2"
  ),
  stringsAsFactors = FALSE
)

# 2. Gather all target fastq.gz files in your current working directory
files <- list.files(pattern = "^24107R-21-.*\\.fastq\\.gz$")

if (length(files) == 0) {
  stop("No matching FASTQ files found. Check your working directory with getwd().")
}

# 3. Loop through files, parse details, and rename
cat("--- STARTING FILE PROCESSING (DRY RUN) ---\n")
for (f in files) {
  # Regex pattern to capture: 1) Admera ID, 2) Read Direction (R1 or R2)
  pattern <- "^([24107R0-9-]+)_S\\d+_L\\d+_(R[12])_\\d+\\.fastq\\.gz$"
  
  if (grepl(pattern, f)) {
    # Extract matches
    admera_id <- sub(pattern, "\\1", f)
    read_dir  <- sub(pattern, "\\2", f)
    
    # Look up the new clean sample ID
    new_base <- mapping$sample_id[mapping$admera_id == admera_id]
    
    if (length(new_base) > 0) {
      # Build the clean filename
      new_filename <- paste0(new_base, "_", read_dir, ".fastq.gz")
      
      # Print output log
      cat(sprintf("Found:  %s\nTarget: %s\n\n", f, new_filename))
      
      # --- EXECUTION ---
      # To actually perform the file rename, uncomment the line directly below:
      file.rename(f, new_filename)
    }
  }
}
cat("--- PROCESSING COMPLETE ---\n")