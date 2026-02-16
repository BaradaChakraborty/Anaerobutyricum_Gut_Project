#' @title Load Karlsson 2013 Diabetes Dataset
#' @description Retreives standardized metagenomic data for Metabolic Sickness analysis
#' @author Barada Chakraborty
#' @date 2026-02-15

library(curatedMetagenomicData)
library(phyloseq)
library(dplyr)


karlsson_data <- curatedMetagenomicData(
  "KarlssonFH_2013.relative_abundance", 
  dryrun = FALSE, 
  counts = FALSE
)


ps_karlsson <- karlsson_data[[1]] |> 
  makePhyloseqFromTreeSummarizedExperiment(abund_values = "relative_abundance")


sample_data(ps_karlsson) |> 
  head()


saveRDS(ps_karlsson, "data_raw/karlsson_2013_phyloseq.rds")

message("Data loaded successfully! Ready for diversity analysis.")
library(mia)
library(phyloseq)

# --- CONVERT TO PHYLOSEQ ---
# We use 'assay.type' (the correct argument) instead of 'abund_values'
# Note: This assumes 'karlsson_data' is already loaded in your environment.

ps_karlsson <- makePhyloseqFromTreeSummarizedExperiment(
  karlsson_data[[1]], 
  assay.type = "relative_abundance"
)

# Check if it worked (you should see a phyloseq object summary)
print(ps_karlsson)

# --- SAVE THE DATA ---
# Ensure the folder exists so we don't get a 'directory not found' error
if(!dir.exists("data_raw")) dir.create("data_raw")

saveRDS(ps_karlsson, "data_raw/karlsson_2013_phyloseq.rds")

message("SUCCESS: Data converted and saved! Now you can run your analysis script.")

library(phyloseq)
library(SummarizedExperiment) # This lets us extract the data manually

# 1. Get the data object
tse_input <- karlsson_data[[1]]

# --- MANUAL BUILD (Bypassing the conversion error) ---

# Step A: Extract the "relative_abundance" table directly
# (We grab the matrix of numbers)
otu_mat <- assay(tse_input, "relative_abundance")

# Step B: Extract Taxonomy and Metadata
tax_mat <- as.matrix(rowData(tse_input))
meta_df <- as.data.frame(colData(tse_input))

# Step C: Stitch them together using the standard phyloseq command
ps_karlsson <- phyloseq(
  otu_table(otu_mat, taxa_are_rows = TRUE),
  tax_table(tax_mat),
  sample_data(meta_df)
)

# --- VERIFY AND SAVE ---
print("Success! Created ps_karlsson manually:")
print(ps_karlsson)

# Save it so you don't have to do this again
if(!dir.exists("data_raw")) dir.create("data_raw")
saveRDS(ps_karlsson, "data_raw/karlsson_2013_phyloseq.rds")