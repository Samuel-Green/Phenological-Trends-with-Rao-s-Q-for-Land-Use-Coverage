############################################################################ ###
# Elliot Samuel Shayle - University of Marburg - 24/11/2026                    #
# 06.4_Knepp_PPI_PERMANOVAs.R                                                  #
# Standalone script to run 3-way PERMANOVA on 2019-2024 Knepp PPI indices      #
############################################################################ ###

library(vegan)
library(parallel)
library(here) # Ensures dynamic, drive-agnostic pathing

message(paste0(Sys.time(), ": Initialising Knepp Estate PPI PERMANOVA environment..."))

### 1. Drive-Agnostic Path Definitions ####

if (dir.exists(here::here("Data", "Processed Data"))) {
  ProcessedData <- here::here("Data", "Processed Data")
} else {
  ProcessedData <- here::here("Data", "Processed_Data")
}

if (dir.exists(file.path(ProcessedData, "Knepp Estate"))) {
  Knepp_Processed <- file.path(ProcessedData, "Knepp Estate")
} else {
  Knepp_Processed <- file.path(ProcessedData, "Knepp_Estate")
}

if (dir.exists(here::here("Results \U1F4C8\U1F4C9"))) {
  Results <- here::here("Results \U1F4C8\U1F4C9")
} else {
  Results <- here::here("Results")
}

if (dir.exists(file.path(Results, "Knepp Estate")) || !dir.exists(file.path(Results, "Knepp_Estate"))) {
  Knepp_Results <- file.path(Results, "Knepp Estate")
} else {
  Knepp_Results <- file.path(Results, "Knepp_Estate")
}
dir.create(Knepp_Results, showWarnings = FALSE, recursive = TRUE)

# STRICT HARD CAP: Respects SLURM_CPUS_PER_TASK if on MaRC3a, otherwise caps at 8 cores
# so the 17,500 x 17,500 distance matrix never breaches the Keller Computer's 128 GB RAM ceiling!
slurm_cpus      <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA))
permanova.cores <- if (!is.na(slurm_cpus)) min(12, slurm_cpus) else 8
message("Allocated ", permanova.cores, " CPU cores for adonis2 permutation processing.")

### 2. Load the Filtered, Stratified PPI Dataframe ####

subset.Knepp_PPI_Indices_Comparison_DF <- readRDS(
  file.path(Knepp_Processed, "Knepp_PPI_Comparison_DF_Filtered.rds")
)

message("Loaded filtered PPI dataframe with ", nrow(subset.Knepp_PPI_Indices_Comparison_DF), " rows.")
print(table(subset.Knepp_PPI_Indices_Comparison_DF$Veg_GroundTruth))

if (nrow(subset.Knepp_PPI_Indices_Comparison_DF) > 20000) {
  stop("Dataframe exceeds 20,000 rows! Check the stratified subsampling step to prevent OOM crashes.")
}

### 3. Conduct a series of PERMANOVAs ####

Knepp_PERMANOVA_Dir <- file.path(Knepp_Results, "PERMANOVAs")
dir.create(Knepp_PERMANOVA_Dir, showWarnings = FALSE, recursive = TRUE)

# Explicit PSOCK cluster prevents mclapply Copy-On-Write SIGPIPE crashes on Linux
perm_cluster <- makeCluster(permanova.cores)

message(paste0(Sys.time(), ": Starting SG-Filtered Knepp PPI raster PERMANOVAs..."))

# 1. SG-Filtered Shannon's H (PPI)

message(paste0(Sys.time(), ": [1/3] Running PERMANOVA_Knepp_PPI_ShannonsH_SG..."))
PERMANOVA_Knepp_PPI_ShannonsH_SG <- adonis2(
  subset.Knepp_PPI_Indices_Comparison_DF$`ShannonH SG (PPI)` ~ subset.Knepp_PPI_Indices_Comparison_DF$Veg_GroundTruth,
  permutations = 999,
  parallel     = perm_cluster
)
saveRDS(PERMANOVA_Knepp_PPI_ShannonsH_SG, file.path(Knepp_PERMANOVA_Dir, "PERMANOVA_Knepp_PPI_ShannonsH_SG.rds"))
message(paste0(Sys.time(), ": [1/3] Completed and saved PERMANOVA_Knepp_PPI_ShannonsH_SG.rds"))
gc()

# 2. SG-Filtered Classic Rao's Q (PPI)

message(paste0(Sys.time(), ": [2/3] Running PERMANOVA_Knepp_PPI_RaosQ_Classic_SG..."))
PERMANOVA_Knepp_PPI_RaosQ_Classic_SG <- adonis2(
  subset.Knepp_PPI_Indices_Comparison_DF$`RaosQ Classic SG (PPI)` ~ subset.Knepp_PPI_Indices_Comparison_DF$Veg_GroundTruth,
  permutations = 999,
  parallel     = perm_cluster
)
saveRDS(PERMANOVA_Knepp_PPI_RaosQ_Classic_SG, file.path(Knepp_PERMANOVA_Dir, "PERMANOVA_Knepp_PPI_RaosQ_Classic_SG.rds"))
message(paste0(Sys.time(), ": [2/3] Completed and saved PERMANOVA_Knepp_PPI_RaosQ_Classic_SG.rds"))
gc()

# 3. SG-Filtered TWDTW Rao's Q (PPI)

message(paste0(Sys.time(), ": [3/3] Running PERMANOVA_Knepp_PPI_RaosQ_TWDTW_SG..."))
PERMANOVA_Knepp_PPI_RaosQ_TWDTW_SG <- adonis2(
  subset.Knepp_PPI_Indices_Comparison_DF$`RaosQ TWDTW SG (PPI)` ~ subset.Knepp_PPI_Indices_Comparison_DF$Veg_GroundTruth,
  permutations = 999,
  parallel     = perm_cluster
)
saveRDS(PERMANOVA_Knepp_PPI_RaosQ_TWDTW_SG, file.path(Knepp_PERMANOVA_Dir, "PERMANOVA_Knepp_PPI_RaosQ_TWDTW_SG.rds"))
message(paste0(Sys.time(), ": [3/3] Completed and saved PERMANOVA_Knepp_PPI_RaosQ_TWDTW_SG.rds"))

# Shut down the socket cluster cleanly and release RAM
stopCluster(perm_cluster)
gc()

### 4. Compile and export final PERMANOVA Summary Table ####

message(paste0(Sys.time(), ": Compiling Knepp PPI PERMANOVA results..."))

Knepp_PPI_PERMANOVA_Results <- data.frame(
  Pipeline = c("SG Filtered", "SG Filtered", "SG Filtered"),
  Index    = c("Shannon H", "Classic Rao Q", "TWDTW Rao Q"),
  R2       = c(
    PERMANOVA_Knepp_PPI_ShannonsH_SG$R2[1],
    PERMANOVA_Knepp_PPI_RaosQ_Classic_SG$R2[1],
    PERMANOVA_Knepp_PPI_RaosQ_TWDTW_SG$R2[1]
  ),
  F        = c(
    PERMANOVA_Knepp_PPI_ShannonsH_SG$F[1],
    PERMANOVA_Knepp_PPI_RaosQ_Classic_SG$F[1],
    PERMANOVA_Knepp_PPI_RaosQ_TWDTW_SG$F[1]
  ),
  p_value  = c(
    PERMANOVA_Knepp_PPI_ShannonsH_SG$`Pr(>F)`[1],
    PERMANOVA_Knepp_PPI_RaosQ_Classic_SG$`Pr(>F)`[1],
    PERMANOVA_Knepp_PPI_RaosQ_TWDTW_SG$`Pr(>F)`[1]
  )
)

write.csv(
  Knepp_PPI_PERMANOVA_Results,
  file      = file.path(Knepp_Results, "Knepp_PPI_PERMANOVA_Summary.csv"),
  row.names = FALSE
)
saveRDS(
  Knepp_PPI_PERMANOVA_Results,
  file = file.path(Knepp_Results, "Knepp_PERMANOVA_Summary_PPI.rds")
)

print(Knepp_PPI_PERMANOVA_Results)
message("Knepp Estate 2019-2024 PPI analysis complete!") # End of script ####