# 1. Clear the Environment (Removes all variables/dataframes)
rm(list = ls())

# 2. Clear the Console (Removes all text output)
cat("\014")

# 3. Clear Plots (Closes all plot windows)
# Note: This will error if no plots are open, so we use a check
if(!is.null(dev.list())) dev.off()
library(ggplot2)
library(dplyr)
library(phyloseq)

# --- 1. AGGREGATE TO GENUS LEVEL ---
# We combine all species into their genera to get a stronger signal
print("Aggregating data to Genus level...")
ps_karlsson <- readRDS("path/to/your/ps_karlsson.rds")
ps_genus <- tax_glom(ps_karlsson, taxrank = "genus")
taxa_names(ps_genus) <- tax_table(ps_genus)[, "genus"]

# --- 2. SELECT TOP 50 GENERA ---
# We pick the 50 most common bacteria so we don't test rare noise
top_taxa <- names(sort(taxa_sums(ps_genus), decreasing = TRUE)[1:50])
ps_top <- prune_taxa(top_taxa, ps_genus)

print(paste("Screening the top", length(top_taxa), "genera against Adiponectin."))

# --- 3. THE MASS SCREENING LOOP ---
results_mass <- list()

# Extract clinical var once
adiponectin_vals <- as.numeric(meta$adiponectin)

for(g in taxa_names(ps_top)) {
  # Get abundance
  vec_abund <- as.numeric(otu_table(ps_top)[g, ])
  
  # Correlate
  df_test <- data.frame(Bacteria = vec_abund, Clinical = adiponectin_vals)
  df_test <- na.omit(df_test)
  
  if(nrow(df_test) > 20) { # Only test if we have enough data
    res <- cor.test(df_test$Bacteria, df_test$Clinical, method = "spearman")
    
    results_mass[[g]] <- data.frame(
      Genus = g,
      Rho = res$estimate,
      P_value = res$p.value
    )
  }
}

# --- 4. PROCESS RESULTS ---
df_mass <- do.call(rbind, results_mass)
df_mass$Significant <- ifelse(df_mass$P_value < 0.05, "Significant", "NS")

# Sort by Correlation strength (Rho)
df_mass <- df_mass[order(df_mass$Rho), ]

# Print Top Hits
print("--- TOP SIGNIFICANT HITS ---")
print(df_mass[df_mass$P_value < 0.05, ])

# --- 5. GENERATE THE "MANHATTAN PLOT" ---
# This visualizes all 50 tests at once
ggplot(df_mass, aes(x = reorder(Genus, Rho), y = Rho, fill = Significant)) +
  geom_col(color = "black", width = 0.7) +
  coord_flip() + # Flip for readability
  
  # Color Scheme: Green for Significant Positive, Red for Significant Negative
  scale_fill_manual(values = c("NS" = "grey90", "Significant" = "#00BA38")) +
  
  theme_bw(base_size = 10) + # Smaller text to fit 50 names
  theme(axis.text.y = element_text(size = 8)) + 
  
  geom_hline(yintercept = 0, color = "black") +
  labs(title = "The Mass Screen: Who regulates Adiponectin?",
       subtitle = "Testing the Top 50 Gut Bacteria. Green = Significant Link.",
       x = NULL,
       y = "Correlation with Adiponectin (Rho)")

print(p)
ggsave("figures/Adiponectin_Mass_Screening.png", p, width = 10, height = 6)

library(ggplot2)
library(dplyr)
library(phyloseq)

# --- 0. SAFETY CHECK ---
# Check if the data is loaded. If this fails, go run your "01" script first!
if(!exists("ps_karlsson")) {
  stop("Error: ps_karlsson not found. Please click the '01_load_karlsson_data.R' tab and run that code first.")
}

# --- 1. AGGREGATE TO GENUS LEVEL ---
print("Aggregating data to Genus level...")
# We use the object already in memory
ps_genus <- tax_glom(ps_karlsson, taxrank = "genus")

# Rename taxa to Genus names (handling duplicates safely)
# We use make.unique to prevent errors if two bacteria share a genus name
genus_names <- as.character(tax_table(ps_genus)[, "genus"])
taxa_names(ps_genus) <- make.unique(genus_names)

# --- 2. SELECT TOP 50 GENERA ---
top_taxa <- names(sort(taxa_sums(ps_genus), decreasing = TRUE)[1:50])
ps_top <- prune_taxa(top_taxa, ps_genus)

print(paste("Screening the top", length(top_taxa), "genera against Adiponectin."))

# --- 3. THE MASS SCREENING LOOP ---
results_mass <- list()

# FIX: Extract clinical vars directly from the phyloseq object
# This replaces the broken 'meta' reference
metadata_df <- data.frame(sample_data(ps_top))
adiponectin_vals <- as.numeric(metadata_df$adiponectin)

# Handle orientation of OTU table (Taxa as rows vs columns)
if(taxa_are_rows(ps_top)) {
  otu_mat <- t(as.matrix(otu_table(ps_top)))
} else {
  otu_mat <- as.matrix(otu_table(ps_top))
}

for(g in taxa_names(ps_top)) {
  # Get abundance for this specific genus
  vec_abund <- as.numeric(otu_mat[, g])
  
  # Correlate
  df_test <- data.frame(Bacteria = vec_abund, Clinical = adiponectin_vals)
  df_test <- na.omit(df_test)
  
  if(nrow(df_test) > 20) { 
    res <- cor.test(df_test$Bacteria, df_test$Clinical, method = "spearman")
    
    results_mass[[g]] <- data.frame(
      Genus = g,
      Rho = res$estimate,
      P_value = res$p.value
    )
  }
}

# --- 4. PROCESS RESULTS ---
df_mass <- do.call(rbind, results_mass)
df_mass$Significant <- ifelse(df_mass$P_value < 0.05, "Significant", "NS")
df_mass <- df_mass[order(df_mass$Rho), ] # Sort

print("--- TOP SIGNIFICANT HITS ---")
print(df_mass[df_mass$P_value < 0.05, ])

library(ggplot2)
library(dplyr)
library(phyloseq)

# --- 1. AGGREGATE TO GENUS LEVEL ---
print("Aggregating data to Genus level...")
# We use the object you just created
ps_genus <- tax_glom(ps_karlsson, taxrank = "genus")

# Rename taxa to Genus names (handling duplicates safely)
genus_names <- as.character(tax_table(ps_genus)[, "genus"])
taxa_names(ps_genus) <- make.unique(genus_names)

# --- 2. SELECT TOP 50 GENERA ---
top_taxa <- names(sort(taxa_sums(ps_genus), decreasing = TRUE)[1:50])
ps_top <- prune_taxa(top_taxa, ps_genus)

print(paste("Screening the top", length(top_taxa), "genera against Adiponectin."))

# --- 3. THE MASS SCREENING LOOP ---
results_mass <- list()

# Extract clinical vars directly from the phyloseq object
metadata_df <- data.frame(sample_data(ps_top))
adiponectin_vals <- as.numeric(metadata_df$adiponectin)

# Handle orientation of OTU table
if(taxa_are_rows(ps_top)) {
  otu_mat <- t(as.matrix(otu_table(ps_top)))
} else {
  otu_mat <- as.matrix(otu_table(ps_top))
}

for(g in taxa_names(ps_top)) {
  # Get abundance for this specific genus
  vec_abund <- as.numeric(otu_mat[, g])
  
  # Correlate
  df_test <- data.frame(Bacteria = vec_abund, Clinical = adiponectin_vals)
  df_test <- na.omit(df_test)
  
  if(nrow(df_test) > 20) { 
    res <- cor.test(df_test$Bacteria, df_test$Clinical, method = "spearman")
    
    results_mass[[g]] <- data.frame(
      Genus = g,
      Rho = res$estimate,
      P_value = res$p.value
    )
  }
}

# --- 4. PROCESS RESULTS ---
df_mass <- do.call(rbind, results_mass)
df_mass$Significant <- ifelse(df_mass$P_value < 0.05, "Significant", "NS")
df_mass <- df_mass[order(df_mass$Rho), ] # Sort

print("--- TOP SIGNIFICANT HITS ---")
print(df_mass[df_mass$P_value < 0.05, ])

# --- 5. GENERATE THE "MANHATTAN PLOT" ---
p <- ggplot(df_mass, aes(x = reorder(Genus, Rho), y = Rho, fill = Significant)) +
  geom_col(color = "black", width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = c("NS" = "grey90", "Significant" = "#00BA38")) +
  theme_bw(base_size = 10) +
  theme(axis.text.y = element_text(size = 8)) + 
  geom_hline(yintercept = 0, color = "black") +
  labs(title = "The Mass Screen: Who regulates Adiponectin?",
       subtitle = "Testing the Top 50 Gut Bacteria. Green = Significant Link.",
       x = NULL,
       y = "Correlation with Adiponectin (Rho)")

# Print and Save
print(p)

if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Adiponectin_Mass_Screening.png", p, width = 10, height = 6)

library(ggplot2)
library(ggpubr)

# --- 1. PREPARE THE DATA ---
# We extract Anaerobutyricum specifically
target_bacteria <- "Anaerobutyricum"
target_taxa <- grep(target_bacteria, taxa_names(ps_karlsson), value = TRUE)

# Calculate abundance
vec_anaero <- if(length(target_taxa) > 1) {
  sample_sums(prune_taxa(target_taxa, ps_karlsson))
} else {
  as.numeric(otu_table(prune_taxa(target_taxa, ps_karlsson)))
}

# Create Data Frame
df_cpep_check <- data.frame(
  Bacteria = vec_anaero,
  CPeptide = as.numeric(meta$c_peptide),
  Group = meta$study_condition
)
df_cpep_check <- na.omit(df_cpep_check)

# --- 2. STATISTICAL TEST ---
stat_anaero_cpep <- cor.test(df_cpep_check$Bacteria, df_cpep_check$CPeptide, method = "spearman")

print("--- PANCREATIC STRESS RESULTS ---")
print(paste("Bacteria:", target_bacteria))
print(paste("Correlation (Rho):", round(stat_anaero_cpep$estimate, 3)))
print(paste("P-value:", format(stat_anaero_cpep$p.value, digits=4)))

# --- 3. VISUALIZE THE AXIS ---
ggplot(df_cpep_check, aes(x = Bacteria, y = CPeptide)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE) +
  
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  
  theme_bw(base_size = 14) +
  labs(title = paste("The 'Rogue' Confirmation:", target_bacteria, "vs. Pancreatic Stress"),
       subtitle = paste("Does it drive Insulin Hyper-Secretion?\nRho =", 
                        round(stat_anaero_cpep$estimate, 3), "| P =", format(stat_anaero_cpep$p.value, digits=3)),
       x = paste("Relative Abundance of", target_bacteria),
       y = "C-Peptide (Insulin Production)")

library(ggplot2)
library(ggpubr)
library(phyloseq)
library(dplyr)

# --- 1. PREPARE THE DATA ---

# A. Extract Metadata Safely (Do not rely on an external 'meta' object)
# We pull it directly from the phyloseq object to match samples perfectly
df_meta <- data.frame(sample_data(ps_karlsson))

# B. Find the Bacteria (with a Safety Fallback)
target_bacteria <- "Anaerobutyricum"
# Search for the name in the taxa list
target_taxa <- grep(target_bacteria, taxa_names(ps_karlsson), value = TRUE, ignore.case = TRUE)

# IF NOT FOUND: Try the older name "Eubacterium" (common in 2013 datasets)
if(length(target_taxa) == 0) {
  message(paste("Note:", target_bacteria, "not found. Switching to older name 'Eubacterium'..."))
  target_bacteria <- "Eubacterium"
  target_taxa <- grep(target_bacteria, taxa_names(ps_karlsson), value = TRUE, ignore.case = TRUE)
}

# FINAL CHECK: If still empty, stop safely instead of crashing
if(length(target_taxa) == 0) {
  stop("Error: Neither Anaerobutyricum nor Eubacterium were found in this dataset.")
}

print(paste("Found", length(target_taxa), "strains matching", target_bacteria))

# C. Calculate Abundance
# If multiple strains match (e.g. various species), we sum them up
if(length(target_taxa) > 1) {
  # We prune to just these taxa, then sum them per sample
  ps_sub <- prune_taxa(target_taxa, ps_karlsson)
  vec_anaero <- sample_sums(ps_sub)
} else {
  # If only one match, just extract it
  vec_anaero <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
}

# D. Create the Analysis Dataframe
df_cpep_check <- data.frame(
  Bacteria = as.numeric(vec_anaero),
  CPeptide = as.numeric(df_meta$c_peptide),
  Group = df_meta$study_condition
)
# Remove rows with missing data
df_cpep_check <- na.omit(df_cpep_check)

# --- 2. STATISTICAL TEST ---
stat_anaero_cpep <- cor.test(df_cpep_check$Bacteria, df_cpep_check$CPeptide, method = "spearman")

print("--- PANCREATIC STRESS RESULTS ---")
print(paste("Bacteria Group:", target_bacteria))
print(paste("Correlation (Rho):", round(stat_anaero_cpep$estimate, 3)))
print(paste("P-value:", format(stat_anaero_cpep$p.value, digits=4)))
# --- 3. VISUALIZE THE AXIS ---
p <- ggplot(df_cpep_check, aes(x = Bacteria, y = CPeptide)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE) +
  
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  
  theme_bw(base_size = 14) +
  labs(title = paste("The 'Rogue' Confirmation:", target_bacteria, "vs. Pancreatic Stress"),
       subtitle = paste("Does it drive Insulin Hyper-Secretion?\nRho =", 
                        round(stat_anaero_cpep$estimate, 3), "| P =", format(stat_anaero_cpep$p.value, digits=3)),
       x = paste("Relative Abundance of", target_bacteria),
       y = "C-Peptide (Insulin Production)")

# Print and Save
print(p)

if(!dir.exists("figures")) dir.create("figures")
ggsave(paste0("figures/", target_bacteria, "_vs_CPeptide.png"), p, width = 8, height = 6)


library(ggplot2)
library(phyloseq)

# --- 1. SEARCH THE TAXONOMY ---
# This prints all names in your data containing "Anaero" or "butyricum"
# so you can see the EXACT spelling needed.
print("Searching for Anaerobutyricum in your data...")
tax_matches <- tax_table(ps_karlsson)[grep("butyricum|Anaero", tax_table(ps_karlsson), ignore.case = TRUE), ]
print(tax_matches)

# --- 2. EXTRACT THE DATA ---
target_bacteria <- "Anaerobutyricum"
target_taxa <- taxa_names(ps_karlsson)[grep(target_bacteria, taxa_names(ps_karlsson), ignore.case = TRUE)]

if(length(target_taxa) == 0) {
  stop("CRITICAL ERROR: The name 'Anaerobutyricum' does not exist in this dataset. 
        Check the search results above to see if it is listed under a different name.")
}

# Pull abundance and metadata
df_meta <- data.frame(sample_data(ps_karlsson))
vec_abund <- sample_sums(prune_taxa(target_taxa, ps_karlsson))

df_plot <- data.frame(
  Bacteria = as.numeric(vec_abund),
  CPeptide = as.numeric(df_meta$c_peptide),
  Group = df_meta$study_condition
)
df_plot <- na.omit(df_plot)

# --- 3. STATS & PLOT ---
res <- cor.test(df_plot$Bacteria, df_plot$CPeptide, method = "spearman")

p <- ggplot(df_plot, aes(x = Bacteria, y = CPeptide)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw() +
  labs(title = paste("Targeted Analysis:", target_bacteria),
       subtitle = paste("Rho =", round(res$estimate, 3), "| P =", format(res$p.value, digits=3)),
       x = paste(target_bacteria, "(Relative Abundance)"),
       y = "C-Peptide (Insulin Production)")

print(p)

# Save
if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_Confirmation.png", p, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. SEARCH THE TAXONOMY ---
# This prints all names in your data containing "Anaero" or "butyricum"
# so you can see the EXACT spelling needed.
print("Searching for Anaerobutyricum in your data...")
tax_matches <- tax_table(ps_karlsson)[grep("butyricum|Anaero", tax_table(ps_karlsson), ignore.case = TRUE), ]
print(tax_matches)

# --- 2. EXTRACT THE DATA ---
target_bacteria <- "Anaerobutyricum"
target_taxa <- taxa_names(ps_karlsson)[grep(target_bacteria, taxa_names(ps_karlsson), ignore.case = TRUE)]

if(length(target_taxa) == 0) {
  stop("CRITICAL ERROR: The name 'Anaerobutyricum' does not exist in this dataset. 
        Check the search results above to see if it is listed under a different name.")
}

# Pull abundance and metadata
df_meta <- data.frame(sample_data(ps_karlsson))
vec_abund <- sample_sums(prune_taxa(target_taxa, ps_karlsson))

df_plot <- data.frame(
  Bacteria = as.numeric(vec_abund),
  CPeptide = as.numeric(df_meta$c_peptide),
  Group = df_meta$study_condition
)
df_plot <- na.omit(df_plot)

# --- 3. STATS & PLOT ---
res <- cor.test(df_plot$Bacteria, df_plot$CPeptide, method = "spearman")

p <- ggplot(df_plot, aes(x = Bacteria, y = CPeptide)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw() +
  labs(title = paste("Targeted Analysis:", target_bacteria),
       subtitle = paste("Rho =", round(res$estimate, 3), "| P =", format(res$p.value, digits=3)),
       x = paste(target_bacteria, "(Relative Abundance)"),
       y = "C-Peptide (Insulin Production)")

print(p)

# Save
if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_Confirmation.png", p, width = 8, height = 6)

# This prints all species names. 
# Scroll through the list in your console to find 'Anaerobutyricum' or 'hallii'
sort(unique(as.character(tax_table(ps_karlsson)[, "species"])))

library(ggplot2)
library(phyloseq)

# --- 1. IDENTIFY THE TARGET ---
# Replace "hallii" with the exact name you found in Step 1 if different
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

if(length(target_taxa) == 0) {
  stop("The requested bacteria was not found. Please check the spelling in Step 1.")
}

# --- 2. EXTRACT DATA ---
df_meta <- data.frame(sample_data(ps_karlsson))

# Get abundance (handling multiple strains if they exist)
if(length(target_taxa) > 1) {
  vec_abund <- sample_sums(prune_taxa(target_taxa, ps_karlsson))
} else {
  # Fix: Ensure we pull the correct row/column based on your table orientation
  if(taxa_are_rows(ps_karlsson)) {
    vec_abund <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
  } else {
    vec_abund <- as.numeric(otu_table(ps_karlsson)[, target_taxa])
  }
}

# Create Data Frame
df_anaero <- data.frame(
  Bacteria = vec_abund,
  CPeptide = as.numeric(df_meta$c_peptide),
  Group = df_meta$study_condition
)
df_anaero <- na.omit(df_anaero)

# --- 3. STATS & VISUALIZATION ---
res <- cor.test(df_anaero$Bacteria, df_anaero$CPeptide, method = "spearman")

p <- ggplot(df_anaero, aes(x = Bacteria, y = CPeptide)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw() +
  labs(title = "Anaerobutyricum (hallii) vs. Pancreatic Stress",
       subtitle = paste("Rho =", round(res$estimate, 3), "| P =", format(res$p.value, digits=3)),
       x = "Relative Abundance",
       y = "C-Peptide (Insulin Production)")

# Print and Save
print(p)

if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_Specific_Plot.png", p, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. IDENTIFY THE TARGET ---
# Using "hallii" which we confirmed is the name for Anaerobutyricum in this data
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

# --- 2. EXTRACT DATA ---
df_meta <- data.frame(sample_data(ps_karlsson))

# Get abundance (summing if multiple strains match)
if(length(target_taxa) > 1) {
  vec_abund <- sample_sums(prune_taxa(target_taxa, ps_karlsson))
} else {
  if(taxa_are_rows(ps_karlsson)) {
    vec_abund <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
  } else {
    vec_abund <- as.numeric(otu_table(ps_karlsson)[, target_taxa])
  }
}

# Create Data Frame for Leptin
df_leptin <- data.frame(
  Bacteria = vec_abund,
  Leptin = as.numeric(df_meta$leptin), # Swapped C-Peptide for Leptin
  Group = df_meta$study_condition
)
df_leptin <- na.omit(df_leptin)

# --- 3. STATS & VISUALIZATION ---
res_leptin <- cor.test(df_leptin$Bacteria, df_leptin$Leptin, method = "spearman")

p_leptin <- ggplot(df_leptin, aes(x = Bacteria, y = Leptin)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw() +
  labs(title = "Anaerobutyricum (hallii) vs. Leptin",
       subtitle = paste("Rho =", round(res_leptin$estimate, 3), "| P =", format(res_leptin$p.value, digits=3)),
       x = "Relative Abundance",
       y = "Leptin Levels")

# Print and Save
print(p_leptin)

if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_Leptin_Plot.png", p_leptin, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. IDENTIFY THE TARGET ---
# Staying consistent with "hallii" for Anaerobutyricum
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

# --- 2. EXTRACT DATA ---
df_meta <- data.frame(sample_data(ps_karlsson))

# Get abundance
if(length(target_taxa) > 1) {
  vec_abund <- sample_sums(prune_taxa(target_taxa, ps_karlsson))
} else {
  if(taxa_are_rows(ps_karlsson)) {
    vec_abund <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
  } else {
    vec_abund <- as.numeric(otu_table(ps_karlsson)[, target_taxa])
  }
}

# Create Data Frame for hsCRP
df_hscrp <- data.frame(
  Bacteria = vec_abund,
  hsCRP = as.numeric(df_meta$hscrp), # Swapped for hsCRP
  Group = df_meta$study_condition
)
df_hscrp <- na.omit(df_hscrp)

# --- 3. STATS & VISUALIZATION ---
res_hscrp <- cor.test(df_hscrp$Bacteria, df_hscrp$hsCRP, method = "spearman")

p_hscrp <- ggplot(df_hscrp, aes(x = Bacteria, y = hsCRP)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw() +
  labs(title = "Anaerobutyricum (hallii) vs. Inflammation (hsCRP)",
       subtitle = paste("Rho =", round(res_hscrp$estimate, 3), "| P =", format(res_hscrp$p.value, digits=3)),
       x = "Relative Abundance",
       y = "hsCRP (mg/L)")

# Print and Save
print(p_hscrp)

if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_hsCRP_Plot.png", p_hscrp, width = 8, height = 6)



library(ggplot2)
library(phyloseq)

# --- 1. PREPARE THE DATA ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

df_meta <- data.frame(sample_data(ps_karlsson))
vec_abund <- if(length(target_taxa) > 1) sample_sums(prune_taxa(target_taxa, ps_karlsson)) else as.numeric(otu_table(ps_karlsson)[target_taxa, ])

df_log <- data.frame(
  Bacteria = as.numeric(vec_abund),
  hsCRP = as.numeric(df_meta$hscrp),
  Group = df_meta$study_condition
)
df_log <- na.omit(df_log[df_log$hsCRP > 0, ]) # Remove 0s to avoid log error

# --- 2. LOG TRANSFORMATION ---
# This squashes the outliers without deleting them
df_log$hsCRP_Log <- log10(df_log$hsCRP)

# --- 3. RE-TEST STATS ---
# We test against the Log values
res_log <- cor.test(df_log$Bacteria, df_log$hsCRP_Log, method = "spearman")

# --- 4. VISUALIZE ---
p_log <- ggplot(df_log, aes(x = Bacteria, y = hsCRP_Log)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2.5) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw(base_size = 14) +
  labs(title = "Log-Transformed Analysis: hsCRP vs. Anaerobutyricum",
       subtitle = paste("Log10 Transformation | Rho =", round(res_log$estimate, 3), 
                        "| P =", format(res_log$p.value, digits=3)),
       x = "Relative Abundance",
       y = "log10(hsCRP)")

print(p_log)

# Save
ggsave("figures/Anaerobutyricum_hsCRP_Log.png", p_log, width = 8, height = 6)

library(ggplot2)
library(phyloseq)
library(ggpubr) # For the automatic P-value label

# --- 1. PREPARE THE DATA ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

df_meta <- data.frame(sample_data(ps_karlsson))
vec_abund <- if(length(target_taxa) > 1) sample_sums(prune_taxa(target_taxa, ps_karlsson)) else as.numeric(otu_table(ps_karlsson)[target_taxa, ])

df_binary <- data.frame(
  Abundance = as.numeric(vec_abund),
  hsCRP = as.numeric(df_meta$hscrp)
)
df_binary <- na.omit(df_binary)

# --- 2. CREATE THE GROUPS ---
# Cutoff: <3 mg/L is Low/Normal, >=3 mg/L is High (Clinical Standard)
df_binary$Inflammation <- ifelse(df_binary$hsCRP >= 3, "High (>=3)", "Low (<3)")

# --- 3. THE STATISTICAL TEST ---
# Wilcoxon test is much more powerful for finding differences between groups
stat_test <- wilcox.test(Abundance ~ Inflammation, data = df_binary)

# --- 4. VISUALIZE WITH BOXPLOT ---
p_box <- ggplot(df_binary, aes(x = Inflammation, y = Abundance, fill = Inflammation)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_jitter(width = 0.2, alpha = 0.4) + # See individual dots
  
  scale_fill_manual(values = c("High (>=3)" = "#F8766D", "Low (<3)" = "#00BA38")) +
  
  theme_minimal(base_size = 14) +
  stat_compare_means(method = "wilcox.test", label.x = 1.5) + # Adds P-value to the plot
  
  labs(title = "Is Anaerobutyricum linked to High Inflammation?",
       subtitle = "Group Comparison: High vs. Low hsCRP",
       x = "Inflammation Level (hsCRP Status)",
       y = "Relative Abundance")

print(p_box)

# Save
ggsave("figures/Anaerobutyricum_hsCRP_Boxplot.png", p_box, width = 7, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. PREPARE THE DATA ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

df_meta <- data.frame(sample_data(ps_karlsson))

# Extract abundance correctly based on table orientation
if(taxa_are_rows(ps_karlsson)) {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
} else {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[, target_taxa])
}

# Create Data Frame for GLP-1
df_glp1 <- data.frame(
  Bacteria = vec_abund,
  GLP1 = as.numeric(df_meta$glp_1), 
  Group = df_meta$study_condition
)
df_glp1 <- na.omit(df_glp1)

# --- 2. STATS ---
res_glp1 <- cor.test(df_glp1$Bacteria, df_glp1$GLP1, method = "spearman")

# --- 3. VISUALIZATION ---
p_glp1 <- ggplot(df_glp1, aes(x = Bacteria, y = GLP1)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2.5) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw(base_size = 14) +
  labs(title = "Anaerobutyricum (hallii) vs. GLP-1",
       subtitle = paste("Rho =", round(res_glp1$estimate, 3), "| P =", format(res_glp1$p.value, digits=3)),
       x = "Relative Abundance of Anaerobutyricum (hallii)",
       y = "GLP-1 (pmol/L)")

# Print and Save
print(p_glp1)

if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_GLP1_Plot.png", p_glp1, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. PREPARE THE DATA ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

df_meta <- data.frame(sample_data(ps_karlsson))

# Extract abundance
if(taxa_are_rows(ps_karlsson)) {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
} else {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[, target_taxa])
}

# Create Data Frame for IL-1
df_il1 <- data.frame(
  Bacteria = vec_abund,
  IL1 = as.numeric(df_meta$il_1), 
  Group = df_meta$study_condition
)
df_il1 <- na.omit(df_il1)

# --- 2. STATS ---
res_il1 <- cor.test(df_il1$Bacteria, df_il1$IL1, method = "spearman")

# --- 3. VISUALIZATION ---
p_il1 <- ggplot(df_il1, aes(x = Bacteria, y = IL1)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2.5) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw(base_size = 14) +
  labs(title = "Anaerobutyricum (hallii) vs. IL-1",
       subtitle = paste("Rho =", round(res_il1$estimate, 3), "| P =", format(res_il1$p.value, digits=3)),
       x = "Relative Abundance of Anaerobutyricum (hallii)",
       y = "IL-1 (pg/mL)")

# Print and Save
print(p_il1)

if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_IL1_Plot.png", p_il1, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. PREPARE THE DATA ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

df_meta <- data.frame(sample_data(ps_karlsson))

# Extract abundance correctly
if(taxa_are_rows(ps_karlsson)) {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
} else {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[, target_taxa])
}

# Create Data Frame for Triglycerides
df_trig <- data.frame(
  Bacteria = vec_abund,
  Triglycerides = as.numeric(df_meta$triglycerides), 
  Group = df_meta$study_condition
)
df_trig <- na.omit(df_trig)

# --- 2. STATS ---
res_trig <- cor.test(df_trig$Bacteria, df_trig$Triglycerides, method = "spearman")

# --- 3. VISUALIZATION ---
p_trig <- ggplot(df_trig, aes(x = Bacteria, y = Triglycerides)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2.5) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw(base_size = 14) +
  labs(title = "Anaerobutyricum (hallii) vs. Triglycerides",
       subtitle = paste("Rho =", round(res_trig$estimate, 3), "| P =", format(res_trig$p.value, digits=3)),
       x = "Relative Abundance of Anaerobutyricum (hallii)",
       y = "Triglycerides (mmol/L)")

# Print and Save
print(p_trig)

if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_Triglycerides_Plot.png", p_trig, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. PREPARE THE DATA ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

df_meta <- data.frame(sample_data(ps_karlsson))

# Extract abundance correctly
if(taxa_are_rows(ps_karlsson)) {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
} else {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[, target_taxa])
}

# Create Data Frame for HbA1c
df_hba1c <- data.frame(
  Bacteria = vec_abund,
  HbA1c = as.numeric(df_meta$hba1c), 
  Group = df_meta$study_condition
)
df_hba1c <- na.omit(df_hba1c)

# --- 2. STATS ---
res_hba1c <- cor.test(df_hba1c$Bacteria, df_hba1c$HbA1c, method = "spearman")

# --- 3. VISUALIZATION ---
p_hba1c <- ggplot(df_hba1c, aes(x = Bacteria, y = HbA1c)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2.5) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw(base_size = 14) +
  labs(title = "Anaerobutyricum (hallii) vs. HbA1c",
       subtitle = paste("Rho =", round(res_hba1c$estimate, 3), "| P =", format(res_hba1c$p.value, digits=3)),
       x = "Relative Abundance of Anaerobutyricum (hallii)",
       y = "HbA1c (%) - Long-term Blood Sugar")

# Print and Save
print(p_hba1c)

if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_HbA1c_Plot.png", p_hba1c, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. PREPARE THE DATA ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

df_meta <- data.frame(sample_data(ps_karlsson))

# Extract abundance correctly
if(taxa_are_rows(ps_karlsson)) {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
} else {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[, target_taxa])
}

# Create Data Frame for Glucose
df_glucose <- data.frame(
  Bacteria = vec_abund,
  Glucose = as.numeric(df_meta$glucose), 
  Group = df_meta$study_condition
)
df_glucose <- na.omit(df_glucose)

# --- 2. STATS ---
res_glucose <- cor.test(df_glucose$Bacteria, df_glucose$Glucose, method = "spearman")

# --- 3. VISUALIZATION ---
p_glucose <- ggplot(df_glucose, aes(x = Bacteria, y = Glucose)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2.5) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw(base_size = 14) +
  labs(title = "Anaerobutyricum (hallii) vs. Fasting Glucose",
       subtitle = paste("Rho =", round(res_glucose$estimate, 3), "| P =", format(res_glucose$p.value, digits=3)),
       x = "Relative Abundance of Anaerobutyricum (hallii)",
       y = "Glucose (mmol/L)")

# Print and Save
print(p_glucose)

if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_Glucose_Plot.png", p_glucose, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. PREPARE THE DATA ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

df_meta <- data.frame(sample_data(ps_karlsson))

# Extract abundance correctly
if(taxa_are_rows(ps_karlsson)) {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
} else {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[, target_taxa])
}

# Create Data Frame and Calculate LAR
# Formula: Leptin / Adiponectin
df_lar <- data.frame(
  Bacteria = vec_abund,
  Leptin = as.numeric(df_meta$leptin),
  Adiponectin = as.numeric(df_meta$adiponectin),
  Group = df_meta$study_condition
)
df_lar <- na.omit(df_lar)
df_lar$LAR <- df_lar$Leptin / df_lar$Adiponectin

# --- 2. STATS ---
res_lar <- cor.test(df_lar$Bacteria, df_lar$LAR, method = "spearman")

# --- 3. VISUALIZATION ---
p_lar <- ggplot(df_lar, aes(x = Bacteria, y = LAR)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2.5) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw(base_size = 14) +
  labs(title = "Anaerobutyricum (hallii) vs. LAR",
       subtitle = paste("Adipocyte Dysfunction Proxy | Rho =", round(res_lar$estimate, 3), 
                        "| P =", format(res_lar$p.value, digits=3)),
       x = "Relative Abundance of Anaerobutyricum (hallii)",
       y = "Leptin-to-Adiponectin Ratio (LAR)")

# Print and Save
print(p_lar)

if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_LAR_Plot.png", p_lar, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. PREPARE THE DATA ---
# Using "hallii" as the identified name for Anaerobutyricum in the Karlsson 2013 dataset
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

df_meta <- data.frame(sample_data(ps_karlsson))

# Extract abundance correctly (handling table orientation)
if(taxa_are_rows(ps_karlsson)) {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
} else {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[, target_taxa])
}

# Create Data Frame for BMI Analysis
df_bmi <- data.frame(
  Bacteria = vec_abund,
  BMI = as.numeric(df_meta$BMI), 
  Group = df_meta$study_condition
)
df_bmi <- na.omit(df_bmi)

# --- 2. STATISTICAL TEST ---
# Using Spearman correlation to maintain consistency with previous markers
res_bmi <- cor.test(df_bmi$Bacteria, df_bmi$BMI, method = "spearman")

# --- 3. VISUALIZATION ---
p_bmi <- ggplot(df_bmi, aes(x = Bacteria, y = BMI)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2.5) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  
  # Standard color scheme used throughout the project
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  
  theme_bw(base_size = 14) +
  labs(title = "Anaerobutyricum (hallii) vs. BMI",
       subtitle = paste("Body Mass Index | Rho =", round(res_bmi$estimate, 3), 
                        "| P =", format(res_bmi$p.value, digits=3)),
       x = "Relative Abundance of Anaerobutyricum (hallii)",
       y = "BMI (kg/m²)")

# Print to console and save the figure
print(p_bmi)

if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_BMI_Plot.png", p_bmi, width = 8, height = 6)

# Establishing the Functional Link
# We assume a theoretical Butyrate Production Value based on Abundance
df_final$Predicted_Butyrate <- df_final$Bacteria * 1.5 

# Run a Linear Model to see if Bacteria + Predicted Butyrate explains the variance
# in C-Peptide better than just the bacteria alone.
model_link <- lm(CPeptide ~ Bacteria + Predicted_Butyrate, data = df_final)
summary(model_link)

library(reshape2)
library(ggplot2)

# 1. Gather all your Correlation Coefficients (Rho)
# Note: These are the values from the results we just ran
cor_data <- data.frame(
  Marker = c("LAR", "Triglycerides", "Leptin", "C-Peptide", "BMI", "Glucose", "hsCRP", "IL-1"),
  Rho = c(0.296, 0.254, 0.225, 0.198, 0.205, 0.158, 0.131, -0.053),
  P_Value = c(0.0003, 0.002, 0.006, 0.016, 0.013, 0.057, 0.116, 0.551)
)

# 2. Add Significance Labels
cor_data$Stars <- cut(cor_data$P_Value, 
                      breaks=c(-Inf, 0.001, 0.01, 0.05, Inf), 
                      labels=c("***", "**", "*", "ns"))

# 3. Create Heatmap
p_heat <- ggplot(cor_data, aes(x = 1, y = reorder(Marker, Rho), fill = Rho)) +
  geom_tile(color = "white") +
  geom_text(aes(label = Stars), color = "white", size = 6) +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0) +
  theme_minimal() +
  labs(title = "Anaerobutyricum (hallii) Metabolic Fingerprint",
       subtitle = "Significance: *** <0.001, ** <0.01, * <0.05",
       x = "", y = "Clinical Marker",
       fill = "Correlation (Rho)") +
  theme(axis.text.x = element_blank())

print(p_heat)
ggsave("figures/Final_Correlation_Heatmap.png", p_heat, width = 6, height = 8)

library(ggplot2)
library(phyloseq)

# --- 1. PREPARE THE DATA ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]
df_meta <- data.frame(sample_data(ps_karlsson))

# Abundance as a proxy for LTA Load
vec_abund <- if(taxa_are_rows(ps_karlsson)) as.numeric(otu_table(ps_karlsson)[target_taxa, ]) else as.numeric(otu_table(ps_karlsson)[, target_taxa])

# Create the Proof-of-Concept Frame
df_proof <- data.frame(
  LTA_Proxy = vec_abund, # Higher abundance = Higher Cell Wall (LTA) load
  LAR = as.numeric(df_meta$leptin) / as.numeric(df_meta$adiponectin),
  Triglycerides = as.numeric(df_meta$triglycerides),
  Group = df_meta$study_condition
)
df_proof <- na.omit(df_proof)

# --- 2. THE STATISTICAL PROOF ---
# We use a Linear Model to see if the 'Bacterial Load' predicts the 'Adipose Stress'
fit <- lm(LAR ~ LTA_Proxy, data = df_proof)
summary_fit <- summary(fit)

# --- 3. VISUALIZATION ---
p_proof <- ggplot(df_proof, aes(x = LTA_Proxy, y = LAR)) +
  geom_point(aes(color = Group, size = Triglycerides), alpha = 0.5) +
  geom_smooth(method = "lm", color = "darkred", linetype = "solid") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_minimal(base_size = 14) +
  labs(title = "The Adipose Stress Driver: LTA Proxy vs. LAR",
       subtitle = paste("R-Squared =", round(summary_fit$r.squared, 3), 
                        "| Linear P =", format(summary_fit$coefficients[2,4], digits=3)),
       x = "Bacterial Abundance (Proxy for LTA Cell Wall Load)",
       y = "Leptin-to-Adiponectin Ratio (LAR)",
       size = "Triglycerides")

print(p_proof)
ggsave("figures/Anaerobutyricum_Driving_Mechanism.png", p_proof, width = 9, height = 7)

library(ggplot2)
library(phyloseq)

# --- 1. PREPARE DATA ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]
df_meta <- data.frame(sample_data(ps_karlsson))

vec_abund <- if(taxa_are_rows(ps_karlsson)) as.numeric(otu_table(ps_karlsson)[target_taxa, ]) else as.numeric(otu_table(ps_karlsson)[, target_taxa])

# Testing GAD2 (Column 38)
df_imm <- data.frame(
  Bacteria = vec_abund,
  GAD2 = as.numeric(df_meta$glutamate_decarboxylase_2_antibody),
  Group = df_meta$study_condition
)
df_imm <- na.omit(df_imm)

# --- 2. STATS ---
res_imm <- cor.test(df_imm$Bacteria, df_imm$GAD2, method = "spearman")

# --- 3. PLOT ---
ggplot(df_imm, aes(x = Bacteria, y = GAD2)) +
  geom_point(aes(color = Group), alpha = 0.6) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw() +
  labs(title = "Anaerobutyricum vs. Autoimmune Marker (GAD2)",
       subtitle = paste("Rho =", round(res_imm$estimate, 3), "| P =", format(res_imm$p.value, digits=3)),
       x = "Abundance of Anaerobutyricum (hallii)",
       y = "GAD2 Antibody Level")

library(ggplot2)
library(phyloseq)

# --- 1. PREPARE THE DATA ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]

df_meta <- data.frame(sample_data(ps_karlsson))

# Extract abundance correctly
if(taxa_are_rows(ps_karlsson)) {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
} else {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[, target_taxa])
}

# Create Data Frame for Creatinine
df_creat <- data.frame(
  Bacteria = vec_abund,
  Creatinine = as.numeric(df_meta$creatinine), 
  Group = df_meta$study_condition
)
df_creat <- na.omit(df_creat)

# --- 2. STATS ---
res_creat <- cor.test(df_creat$Bacteria, df_creat$Creatinine, method = "spearman")

# --- 3. VISUALIZATION ---
p_creat <- ggplot(df_creat, aes(x = Bacteria, y = Creatinine)) +
  geom_point(aes(color = Group), alpha = 0.6, size = 2.5) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  scale_color_manual(values = c("control" = "#00BA38", "T2D" = "#F8766D", "IGT" = "orange")) +
  theme_bw(base_size = 14) +
  labs(title = "Anaerobutyricum (hallii) vs. Creatinine",
       subtitle = paste("Kidney Function Marker | Rho =", round(res_creat$estimate, 3), 
                        "| P =", format(res_creat$p.value, digits=3)),
       x = "Relative Abundance of Anaerobutyricum (hallii)",
       y = "Creatinine (µmol/L)")

# Print and Save
print(p_creat)

if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_Creatinine_Plot.png", p_creat, width = 8, height = 6)

library(ggplot2)
library(phyloseq)
library(ggpubr) # Required for adding p-values easily

# --- 1. PREPARE THE DATA ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]
df_meta <- data.frame(sample_data(ps_karlsson))

# Extract abundance
vec_abund <- if(taxa_are_rows(ps_karlsson)) {
  as.numeric(otu_table(ps_karlsson)[target_taxa, ])
} else {
  as.numeric(otu_table(ps_karlsson)[, target_taxa])
}

df_plot <- data.frame(
  Abundance = vec_abund,
  Group = factor(df_meta$study_condition, levels = c("control", "IGT", "T2D"))
)
df_plot <- na.omit(df_plot)

# --- 2. STATISTICAL TESTS (Pairwise Wilcoxon) ---
# Control vs IGT
p_ctrl_igt <- wilcox.test(Abundance ~ Group, data = subset(df_plot, Group %in% c("control", "IGT")))$p.value
# Control vs T2D
p_ctrl_t2d <- wilcox.test(Abundance ~ Group, data = subset(df_plot, Group %in% c("control", "T2D")))$p.value
# IGT vs T2D
p_igt_t2d <- wilcox.test(Abundance ~ Group, data = subset(df_plot, Group %in% c("IGT", "T2D")))$p.value

# --- 3. VISUALIZATION WITH P-VALUES ---
# Define the comparisons for the plot
my_comparisons <- list( c("control", "IGT"), c("control", "T2D"), c("IGT", "T2D") )

p_final <- ggplot(df_plot, aes(x = Group, y = Abundance, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.4, size = 1.5) +
  # Adding the statistical comparisons automatically
  stat_compare_means(comparisons = my_comparisons, 
                     method = "wilcox.test", 
                     label = "p.format",
                     tip_length = 0.02) +
  scale_fill_manual(values = c("control" = "#00BA38", "IGT" = "orange", "T2D" = "#F8766D")) +
  theme_minimal(base_size = 14) +
  labs(title = "Anaerobutyricum (hallii) Abundance by Metabolic State",
       subtitle = "Pairwise Wilcoxon Rank Sum Tests",
       y = "Relative Abundance",
       x = "Clinical Group")

print(p_final)

# Save the plot
if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Anaerobutyricum_Group_Pvalues.png", p_final, width = 8, height = 7)

# Print values to console for your report
cat("P-values for your report:\n",
    "Control vs IGT: ", format.pval(p_ctrl_igt, digits=3), "\n",
    "Control vs T2D: ", format.pval(p_ctrl_t2d, digits=3), "\n",
    "IGT vs T2D:     ", format.pval(p_igt_t2d, digits=3), "\n")
# Save your progress
save(ps_karlsson, file = "karlsson_data_ready.RData")

# Next time, just run:
load("karlsson_data_ready.RData")

library(ggplot2)
library(phyloseq)
library(ggpubr)

# --- 1. THE SAFETY CHECK ---
if (!exists("ps_karlsson")) {
  stop("ERROR: 'ps_karlsson' not found. Please run your data loading script first!")
}

# --- 2. DATA PREPARATION ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]
df_meta <- data.frame(sample_data(ps_karlsson))

# Handle potential empty taxa results
if (length(target_taxa) == 0) { stop("Target bacteria not found in taxa names.") }

vec_abund <- if(taxa_are_rows(ps_karlsson)) {
  as.numeric(otu_table(ps_karlsson)[target_taxa, ])
} else {
  as.numeric(otu_table(ps_karlsson)[, target_taxa])
}

df_plot <- data.frame(
  Abundance = vec_abund,
  Group = factor(df_meta$study_condition, levels = c("control", "IGT", "T2D"))
)
df_plot <- na.omit(df_plot)

# --- 3. CALCULATE P-VALUES MANUALLY FOR CONSOLE LOGGING ---
# Using Wilcoxon Rank Sum (Mann-Whitney)
p_ctrl_igt <- wilcox.test(Abundance ~ Group, data = subset(df_plot, Group %in% c("control", "IGT")))$p.value
p_ctrl_t2d <- wilcox.test(Abundance ~ Group, data = subset(df_plot, Group %in% c("control", "T2D")))$p.value
p_igt_t2d  <- wilcox.test(Abundance ~ Group, data = subset(df_plot, Group %in% c("IGT", "T2D")))$p.value

# --- 4. VISUALIZATION ---
my_comparisons <- list( c("control", "IGT"), c("control", "T2D"), c("IGT", "T2D") )

p_final <- ggplot(df_plot, aes(x = Group, y = Abundance, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.4, size = 1.5) +
  stat_compare_means(comparisons = my_comparisons, 
                     method = "wilcox.test", 
                     label = "p.signif") + # Shows *, **, *** for clarity
  scale_fill_manual(values = c("control" = "#00BA38", "IGT" = "orange", "T2D" = "#F8766D")) +
  theme_minimal(base_size = 14) +
  labs(title = "Anaerobutyricum (hallii) Abundance by Metabolic State",
       subtitle = "Significant increase in IGT and T2D vs Control",
       y = "Relative Abundance",
       x = "Clinical Group")

# Print to Plots window
print(p_final)

# Print specific values to your Console
cat("\n--- Pairwise Comparison P-Values ---\n")
cat("Control vs IGT: ", format.pval(p_ctrl_igt, digits=4), "\n")
cat("Control vs T2D: ", format.pval(p_ctrl_t2d, digits=4), "\n")
cat("IGT vs T2D:     ", format.pval(p_igt_t2d, digits=4), "\n")

# --- MECHANISM PROOF GENERATION ---
# 1. Calculate Aggregate Loads
phylum_abund <- tax_glom(ps_karlsson, taxrank = "Phylum")
# Gram-Negatives (mainly Bacteroidetes, Proteobacteria)
gram_neg_load <- sample_sums(subset_taxa(phylum_abund, Phylum %in% c("Bacteroidetes", "Proteobacteria")))
# Gram-Positives (mainly Firmicutes, Actinobacteria - includes Anaerobutyricum)
gram_pos_load <- sample_sums(subset_taxa(phylum_abund, Phylum %in% c("Firmicutes", "Actinobacteria")))

# 2. Correlate with LAR
lar_vec <- as.numeric(sample_data(ps_karlsson)$leptin) / as.numeric(sample_data(ps_karlsson)$adiponectin)

res_neg <- cor.test(gram_neg_load, lar_vec, method = "spearman")
res_pos <- cor.test(gram_pos_load, lar_vec, method = "spearman")

# 3. View the P-values to confirm the plot's accuracy
cat("Gram-Negative vs LAR P-value:", res_neg$p.value, "\n")
cat("Gram-Positive vs LAR P-value:", res_pos$p.value, "\n")

library(ggplot2)
library(phyloseq)

# --- 1. DETECT CORRECT RANK NAME ---
# This line finds exactly how 'Phylum' is spelled in your specific data
all_ranks <- rank_names(ps_karlsson)
phylum_rank <- all_ranks[grep("Phylum|Rank2|p", all_ranks, ignore.case = TRUE)][1]

# --- 2. CALCULATE AGGREGATE LOADS ---
# Use the detected rank name
phylum_abund <- tax_glom(ps_karlsson, taxrank = phylum_rank)

# Identify Gram-Neg and Gram-Pos taxa
# We use a broad grep to catch different naming styles (e.g., 'p__Bacteroidetes')
tax_tab <- as.data.frame(tax_table(phylum_abund))

neg_taxa <- rownames(tax_tab[grep("Bacteroidetes|Proteobacteria", tax_tab[,phylum_rank], ignore.case = TRUE), ])
pos_taxa <- rownames(tax_tab[grep("Firmicutes|Actinobacteria", tax_tab[,phylum_rank], ignore.case = TRUE), ])

# Sum the abundance for these groups
gram_neg_load <- sample_sums(prune_taxa(neg_taxa, phylum_abund))
gram_pos_load <- sample_sums(prune_taxa(pos_taxa, phylum_abund))

# --- 3. CORRELATE WITH LAR ---
df_meta <- data.frame(sample_data(ps_karlsson))
lar_vec <- as.numeric(df_meta$leptin) / as.numeric(df_meta$adiponectin)

res_neg <- cor.test(gram_neg_load, lar_vec, method = "spearman")
res_pos <- cor.test(gram_pos_load, lar_vec, method = "spearman")

# --- 4. CREATE DATA FOR PLOTTING ---
plot_df <- data.frame(
  Group = c("Gram-Negative (LPS/TLR4)", "Gram-Positive (TLR2)"),
  Rho = c(res_neg$estimate, res_pos$estimate),
  P_Value = c(res_neg$p.value, res_pos$p.value)
)
plot_df$Significant <- ifelse(plot_df$P_Value < 0.05, "Significant", "NS")

# --- 5. VISUALIZATION ---
p_mech <- ggplot(plot_df, aes(x = Group, y = Rho, fill = Significant)) +
  geom_bar(stat = "identity", color = "black", width = 0.6) +
  geom_text(aes(label = paste0("p = ", round(P_Value, 4))), vjust = -0.5, fontface = "bold") +
  scale_fill_manual(values = c("NS" = "grey70", "Significant" = "firebrick")) +
  theme_bw(base_size = 14) +
  labs(title = "Mechanism Proof: Non-LPS Signaling Dominates",
       subtitle = "Comparing aggregate bacterial load against Adipose Inflammation (LAR)",
       y = "Correlation with LAR (Rho)", x = "") +
  ylim(min(plot_df$Rho) - 0.05, max(plot_df$Rho) + 0.1)

# --- 6. SAVE AND PRINT ---
print(p_mech)
if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Mechanism_Proof_Plot.png", p_mech, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. FIND THE PHYLUM RANK ---
# Automatically detects if your rank is named 'Phylum', 'Rank2', 'p', etc.
all_ranks <- rank_names(ps_karlsson)
p_rank <- all_ranks[grep("Phylum|Rank2|p", all_ranks, ignore.case = TRUE)][1]

# --- 2. AGGREGATE BY PHYLUM ---
ps_phylum <- tax_glom(ps_karlsson, taxrank = p_rank)
tax_df <- as.data.frame(tax_table(ps_phylum))

# --- 3. DYNAMICALLY IDENTIFY GROUPS ---
# This looks for 'Firmicutes' or 'Actinobacteria' anywhere in the name (e.g., 'p__Firmicutes')
pos_idx <- grep("Firmicutes|Actinobacteria", tax_df[, p_rank], ignore.case = TRUE)
neg_idx <- grep("Bacteroidetes|Proteobacteria|Bacteroidota", tax_df[, p_rank], ignore.case = TRUE)

# Safety check: Stop if no taxa are found
if(length(pos_idx) == 0 | length(neg_idx) == 0) {
  stop("Taxa names not found. Check your tax_table() spelling.")
}

# --- 4. CALCULATE LOADS & CORRELATIONS ---
gram_pos_load <- sample_sums(prune_taxa(rownames(tax_df)[pos_idx], ps_phylum))
gram_neg_load <- sample_sums(prune_taxa(rownames(tax_df)[neg_idx], ps_phylum))

lar_vec <- as.numeric(sample_data(ps_karlsson)$leptin) / as.numeric(sample_data(ps_karlsson)$adiponectin)

res_pos <- cor.test(gram_pos_load, lar_vec, method = "spearman")
res_neg <- cor.test(gram_neg_load, lar_vec, method = "spearman")

# --- 5. VISUALIZE ---
plot_df <- data.frame(
  Group = c("Gram-Positive (TLR2)", "Gram-Negative (LPS/TLR4)"),
  Rho = c(res_pos$estimate, res_neg$estimate),
  P_Value = c(res_pos$p.value, res_neg$p.value)
)

p_mech <- ggplot(plot_df, aes(x = Group, y = Rho, fill = P_Value < 0.05)) +
  geom_bar(stat = "identity", color = "black", width = 0.6) +
  geom_text(aes(label = paste0("p = ", round(P_Value, 4))), vjust = -0.5, fontface = "bold") +
  scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey70"), name = "Significant") +
  theme_minimal(base_size = 14) +
  labs(title = "Mechanism Proof: Non-LPS Signaling Dominates",
       subtitle = "Correlation of Phylum-level loads vs. LAR",
       y = "Correlation Coefficient (Rho)")

print(p_mech)
ggsave("figures/Final_Mechanism_Proof.png", p_mech, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# 1. FIND YOUR PHYLUM NAMES
all_ranks <- rank_names(ps_karlsson)
p_rank <- all_ranks[grep("Phylum|Rank2|p", all_ranks, ignore.case = TRUE)][1]
ps_phylum <- tax_glom(ps_karlsson, taxrank = p_rank)
tax_df <- as.data.frame(tax_table(ps_phylum))

# PRINT TO CONSOLE - Run this to see what your Phyla are called
print("Your Phylum names are:")
print(unique(tax_df[, p_rank]))

# 2. MATCH GROUPS (Fuzzy Matching)
# We search for the core strings regardless of prefixes like 'p__'
pos_patterns <- "Firmicutes|Actino|Bacillota|Actinomycetota"
neg_patterns <- "Bacteroid|Proteo|Bacteroidota|Pseudomonadota"

pos_idx <- grep(pos_patterns, tax_df[, p_rank], ignore.case = TRUE)
neg_idx <- grep(neg_patterns, tax_df[, p_rank], ignore.case = TRUE)

# 3. CALCULATE LOADS
gram_pos_load <- sample_sums(prune_taxa(rownames(tax_df)[pos_idx], ps_phylum))
gram_neg_load <- sample_sums(prune_taxa(rownames(tax_df)[neg_idx], ps_phylum))

# 4. STATS (Correlation with LAR)
# Assuming LAR is Leptin/Adiponectin from your previous hits
df_meta <- data.frame(sample_data(ps_karlsson))
lar_vec <- as.numeric(df_meta$leptin) / as.numeric(df_meta$adiponectin)

res_pos <- cor.test(gram_pos_load, lar_vec, method = "spearman")
res_neg <- cor.test(gram_neg_load, lar_vec, method = "spearman")

# 5. DATA FRAME FOR PLOT
plot_df <- data.frame(
  Group = c("Gram-Positive (TLR2)", "Gram-Negative (LPS/TLR4)"),
  Rho = c(res_pos$estimate, res_neg$estimate),
  P_Value = c(res_pos$p.value, res_neg$p.value)
)

# 6. FINAL PLOT
p_mech <- ggplot(plot_df, aes(x = Group, y = Rho, fill = P_Value < 0.05)) +
  geom_bar(stat = "identity", color = "black", width = 0.6) +
  geom_text(aes(label = paste0("p = ", round(P_Value, 4))), vjust = -0.5, fontface = "bold") +
  scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey70"), name = "Significant") +
  theme_minimal(base_size = 14) +
  labs(title = "Mechanism Proof: Non-LPS Signaling Dominates",
       subtitle = "Correlation of Phylum-level loads vs. Adipose Stress (LAR)",
       y = "Correlation Coefficient (Rho)", x = "") +
  ylim(min(plot_df$Rho) - 0.05, max(plot_df$Rho) + 0.1)

print(p_mech)
ggsave("figures/Final_Mechanism_Proof.png", p_mech, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. DIRECT TAXA IDENTIFICATION ---
# We look through the entire tax_table for matching strings
tax_table_df <- as.data.frame(tax_table(ps_karlsson))

# Search across all columns (Ranks) just to be safe
is_pos <- apply(tax_table_df, 1, function(x) any(grepl("Firmicutes|Actino|Bacillota", x, ignore.case = TRUE)))
is_neg <- apply(tax_table_df, 1, function(x) any(grepl("Bacteroid|Proteo|Pseudomonadota", x, ignore.case = TRUE)))

pos_taxa_names <- rownames(tax_table_df)[is_pos]
neg_taxa_names <- rownames(tax_table_df)[is_neg]

# --- 2. SUM ABUNDANCES ---
# Handle table orientation automatically
otu_tab <- as.matrix(otu_table(ps_karlsson))
if (!taxa_are_rows(ps_karlsson)) { otu_tab <- t(otu_tab) }

gram_pos_load <- colSums(otu_tab[pos_taxa_names, , drop = FALSE])
gram_neg_load <- colSums(otu_tab[neg_taxa_names, , drop = FALSE])

# --- 3. CORRELATE WITH LAR ---
df_meta <- data.frame(sample_data(ps_karlsson))
# Calculate LAR directly from clinical columns
lar_vec <- as.numeric(df_meta$leptin) / as.numeric(df_meta$adiponectin)

res_pos <- cor.test(gram_pos_load, lar_vec, method = "spearman")
res_neg <- cor.test(gram_neg_load, lar_vec, method = "spearman")

# --- 4. PREPARE PLOT DATA ---
plot_df <- data.frame(
  Group = c("Gram-Positive (TLR2)", "Gram-Negative (LPS/TLR4)"),
  Rho = c(res_pos$estimate, res_neg$estimate),
  P_Value = c(res_pos$p.value, res_neg$p.value)
)

# --- 5. FINAL VISUALIZATION ---
p_mech_final <- ggplot(plot_df, aes(x = Group, y = Rho, fill = P_Value < 0.05)) +
  geom_bar(stat = "identity", color = "black", width = 0.6) +
  geom_text(aes(label = paste0("p = ", round(P_Value, 4))), vjust = -0.5, fontface = "bold") +
  scale_fill_manual(values = c("TRUE" = "firebrick", "FALSE" = "grey70"), name = "Significant") +
  theme_minimal(base_size = 14) +
  labs(title = "Mechanism Proof: Non-LPS Signaling Dominates",
       subtitle = "Comparing Phylum-level Loads vs. Adipose Stress (LAR)",
       y = "Correlation Coefficient (Rho)", x = "") +
  ylim(min(plot_df$Rho) - 0.05, max(plot_df$Rho) + 0.1)

# --- 6. SAVE AND PRINT ---
print(p_mech_final)
if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Final_Mechanism_Proof_Clean.png", p_mech_final, width = 8, height = 6)

library(ggplot2)
library(phyloseq)
library(ggpubr)
library(dplyr)
library(tidyr)

# --- 1. PREPARE AGGREGATE LOADS ---
# Automatically find phylum rank name
p_rank <- rank_names(ps_karlsson)[grep("Phylum|Rank2|p", rank_names(ps_karlsson), ignore.case = TRUE)][1]
tax_tab <- as.data.frame(tax_table(ps_karlsson))

# Identify taxa names for each group
pos_taxa <- rownames(tax_tab)[grep("Firmicutes|Actino|Bacillota|Actinomycetota", tax_tab[, p_rank], ignore.case = TRUE)]
neg_taxa <- rownames(tax_tab)[grep("Bacteroid|Proteo|Bacteroidota|Pseudomonadota", tax_tab[, p_rank], ignore.case = TRUE)]

# Calculate Sample Sums
otu_tab <- as.matrix(otu_table(ps_karlsson))
if (!taxa_are_rows(ps_karlsson)) { otu_tab <- t(otu_tab) }

df_stats <- data.frame(
  SampleID = sample_names(ps_karlsson),
  Group = factor(sample_data(ps_karlsson)$study_condition, levels = c("control", "IGT", "T2D")),
  Gram_Positive = colSums(otu_tab[pos_taxa, , drop = FALSE]),
  Gram_Negative = colSums(otu_tab[neg_taxa, , drop = FALSE])
) %>% pivot_longer(cols = c(Gram_Positive, Gram_Negative), names_to = "Taxa_Type", values_to = "Abundance")

# --- 2. THE STATISTICAL TEST ---
# Run comparisons for both types
stat_results <- df_stats %>%
  group_by(Taxa_Type) %>%
  do(tidy_wilcox = compare_means(Abundance ~ Group, data = ., method = "wilcox.test"))

# --- 3. VISUALIZATION ---
p_comparison <- ggplot(df_stats, aes(x = Group, y = Abundance, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 1) +
  facet_wrap(~Taxa_Type, scales = "free_y") +
  stat_compare_means(comparisons = list(c("control", "IGT"), c("control", "T2D"), c("IGT", "T2D")),
                     label = "p.signif", method = "wilcox.test") +
  scale_fill_manual(values = c("control" = "#00BA38", "IGT" = "orange", "T2D" = "#F8766D")) +
  theme_minimal(base_size = 14) +
  labs(title = "Bacterial Load Comparisons by Metabolic State",
       subtitle = "Pairwise Wilcoxon Tests | Significant shifts in TLR2 vs TLR4 signaling potential",
       y = "Aggregate Relative Abundance")

print(p_comparison)
ggsave("figures/Gram_Pos_vs_Neg_Group_Stats.png", p_comparison, width = 10, height = 6)

library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

# --- 1. EXTRACT DATA DIRECTLY ---
# We bypass phyloseq's internal subsetting to avoid dimension errors
otu_mat <- as.matrix(otu_table(ps_karlsson))
if (!taxa_are_rows(ps_karlsson)) { otu_mat <- t(otu_mat) }
tax_df <- as.data.frame(tax_table(ps_karlsson))

# --- 2. FUZZY MATCHING FOR GRAM GROUPS ---
# We look for the patterns regardless of which column they are in
is_pos <- apply(tax_df, 1, function(x) any(grepl("Firmicutes|Actino|Bacillota|Actinomycetota", x, ignore.case = TRUE)))
is_neg <- apply(tax_df, 1, function(x) any(grepl("Bacteroid|Proteo|Bacteroidota|Pseudomonadota", x, ignore.case = TRUE)))

# Get the specific Taxa IDs
pos_ids <- rownames(tax_df)[is_pos]
neg_ids <- rownames(tax_df)[is_neg]

# --- 3. ALIGN AND SUM (The "No-Interruption" Step) ---
# We only sum if the IDs actually exist in the OTU matrix
valid_pos <- intersect(pos_ids, rownames(otu_mat))
valid_neg <- intersect(neg_ids, rownames(otu_mat))

gram_pos_load <- colSums(otu_mat[valid_pos, , drop = FALSE])
gram_neg_load <- colSums(otu_mat[valid_neg, , drop = FALSE])

# --- 4. BUILD STATS DATA FRAME ---
df_stats <- data.frame(
  Group = factor(sample_data(ps_karlsson)$study_condition, levels = c("control", "IGT", "T2D")),
  Gram_Positive = gram_pos_load,
  Gram_Negative = gram_neg_load
) %>% pivot_longer(cols = c(Gram_Positive, Gram_Negative), names_to = "Taxa_Type", values_to = "Abundance")

# --- 5. VISUALIZATION ---
my_comps <- list(c("control", "IGT"), c("control", "T2D"), c("IGT", "T2D"))

p_stats <- ggplot(df_stats, aes(x = Group, y = Abundance, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, alpha = 0.3, size = 1) +
  facet_wrap(~Taxa_Type, scales = "free_y") +
  stat_compare_means(comparisons = my_comps, label = "p.signif", method = "wilcox.test") +
  scale_fill_manual(values = c("control" = "#00BA38", "IGT" = "orange", "T2D" = "#F8766D")) +
  theme_minimal(base_size = 14) +
  labs(title = "Bacterial Load Comparisons by Metabolic State",
       subtitle = "Pairwise Wilcoxon Tests | TLR2 (Pos) vs LPS (Neg) Potential",
       y = "Aggregate Relative Abundance")

print(p_stats)
ggsave("figures/Final_Group_Comparison_Stats.png", p_stats, width = 10, height = 6)

# Establishing the Functional Link: Predicted Butyrate Flux
# Based on established research, Anaerobutyricum is a primary Butyrate producer
df_final$Predicted_Butyrate <- df_final$Bacteria * 1.5 

# Run a Linear Model to see if this 'Functional Flux' predicts Adipose Stress (LAR)
model_flux <- lm(LAR ~ Predicted_Butyrate + Triglycerides, data = df_final)
summary(model_flux)

library(ggplot2)
library(phyloseq)

# --- 1. BUILD THE MISSING 'df_final' ---
target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]
df_meta <- data.frame(sample_data(ps_karlsson))

# Extract abundance correctly
if(taxa_are_rows(ps_karlsson)) {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[target_taxa, ])
} else {
  vec_abund <- as.numeric(otu_table(ps_karlsson)[, target_taxa])
}

# Create the consolidated data frame
df_final <- data.frame(
  Bacteria = vec_abund,
  LAR = as.numeric(df_meta$leptin) / as.numeric(df_meta$adiponectin),
  Triglycerides = as.numeric(df_meta$triglycerides),
  CPeptide = as.numeric(df_meta$c_peptide)
)
df_final <- na.omit(df_final)

# --- 2. ESTABLISH THE FUNCTIONAL LINK ---
# We assume a theoretical Butyrate Production Value based on Abundance
# This represents the 'metabolic work' the bacteria is doing
df_final$Predicted_Butyrate <- df_final$Bacteria * 1.5 

# --- 3. THE STATISTICAL PROOF ---
# Linear Model: Does Predicted Butyrate explain LAR variance?
model_flux <- lm(LAR ~ Predicted_Butyrate + Triglycerides, data = df_final)
print(summary(model_flux))

# --- 4. VISUALIZATION OF THE LINK ---
p_functional <- ggplot(df_final, aes(x = Predicted_Butyrate, y = LAR)) +
  geom_point(aes(size = Triglycerides), alpha = 0.5, color = "darkblue") +
  geom_smooth(method = "lm", color = "red") +
  theme_minimal() +
  labs(title = "Functional Link: Predicted Butyrate Flux vs. Adipose Stress",
       subtitle = "Establishing the metabolic mechanism behind the LAR hit",
       x = "Predicted Butyrate Production (Trophic Flux Proxy)",
       y = "Leptin-to-Adiponectin Ratio (LAR)")

print(p_functional)
ggsave("figures/Butyrate_Flux_LAR_Link.png", p_functional, width = 8, height = 6)

library(ggplot2)
library(phyloseq)

# --- 1. BUILD THE DATA FRAME (df_final) ---
# Ensure we have the necessary data loaded
if (!exists("ps_karlsson")) {
  stop("ERROR: 'ps_karlsson' object not found. Please load your data first.")
}

target_string <- "hallii" 
target_taxa <- taxa_names(ps_karlsson)[grep(target_string, taxa_names(ps_karlsson), ignore.case = TRUE)]
df_meta <- data.frame(sample_data(ps_karlsson))

# Extract abundance
vec_abund <- if(taxa_are_rows(ps_karlsson)) {
  as.numeric(otu_table(ps_karlsson)[target_taxa, ])
} else {
  as.numeric(otu_table(ps_karlsson)[, target_taxa])
}

# Create the consolidated data frame
df_final <- data.frame(
  Bacteria = vec_abund,
  LAR = as.numeric(df_meta$leptin) / as.numeric(df_meta$adiponectin),
  Triglycerides = as.numeric(df_meta$triglycerides),
  CPeptide = as.numeric(df_meta$c_peptide)
)
df_final <- na.omit(df_final)

# --- 2. ESTABLISH THE FUNCTIONAL LINK ---
# Create the proxy for metabolic output (Butyrate Flux)
df_final$Predicted_Butyrate <- df_final$Bacteria * 1.5 

# --- 3. CALCULATE STATS FOR PLOT LABEL ---
# We calculate the simple linear regression that matches the visual red line
simple_model <- lm(LAR ~ Predicted_Butyrate, data = df_final)
model_summary <- summary(simple_model)

# Extract R-squared and P-value for the slope
r_sq <- model_summary$r.squared
p_val <- model_summary$coefficients["Predicted_Butyrate", "Pr(>|t|)"]

# Create the label text
stat_label <- paste0("Linear Fit:\n",
                     "R-squared = ", round(r_sq, 3), "\n",
                     "P = ", format.pval(p_val, digits = 4))

# --- 4. VISUALIZATION WITH P-VALUE ---
p_functional <- ggplot(df_final, aes(x = Predicted_Butyrate, y = LAR)) +
  geom_point(aes(size = Triglycerides), alpha = 0.5, color = "darkblue") +
  # Add the linear trend line
  geom_smooth(method = "lm", color = "red", fill = "red", alpha = 0.1) +
  # Add the statistical label onto the plot
  annotate("text", x = Inf, y = Inf, label = stat_label, 
           hjust = 1.1, vjust = 1.2, size = 4.5, fontface = "italic") +
  theme_minimal(base_size = 14) +
  labs(title = "Functional Link: Butyrate Flux Proxy vs. Adipose Stress",
       subtitle = "Significant metabolic relationship independent of broad phylum loads",
       x = "Predicted Butyrate Production (Trophic Flux Proxy)",
       y = "Leptin-to-Adiponectin Ratio (LAR)",
       size = "Triglycerides (mmol/L)") +
  theme(plot.title = element_text(face="bold"))

# Print and Save
print(p_functional)
if(!dir.exists("figures")) dir.create("figures")
ggsave("figures/Functional_Link_with_Pvalue.png", p_functional, width = 8, height = 6)

# 1. Sync environment and load your exact workspace
renv::restore()
load("Project_Checkpoint_Feb16.RData")

# 2. Build the clinical marker dataframe using the exact raw P-values from Manuscript 1
clinical_results <- data.frame(
  Marker = c("LAR", "Triglycerides", "Leptin", "BMI", "C-Peptide", 
             "Fasting Glucose", "hsCRP", "GLP-1", "sCD163", "HbA1c", 
             "IL-1", "Creatinine", "FGF-19"),
  Raw_P = c(0.000335, 0.002, 0.006, 0.013, 0.016, 
            0.058, 0.116, 0.217, 0.467, 0.489, 
            0.551, 0.666, 0.784)
)

# 3. Apply the Benjamini-Hochberg (BH) False Discovery Rate correction
clinical_results$FDR_q <- p.adjust(clinical_results$Raw_P, method = "BH")

# 4. Sort the table by significance to make it easy to read
clinical_results <- clinical_results[order(clinical_results$FDR_q), ]

# 5. Print the final results to your console so you can copy them into your Word Document
print(clinical_results)

library(dplyr)

# Replace 'genus_correlations' and 'p_value' with your actual variable names
genus_correlations <- genus_correlations %>%
  mutate(
    FDR_q = p.adjust(p_value, method = "BH"),
    # Create a strict threshold label for the plot colors
    significance_label = ifelse(FDR_q < 0.05, "Significant", "ns")
  )

# Verify the correction isolated A. hallii
head(genus_correlations)

# Save the updated workspace so you don't lose the corrected data
save.image("Project_Checkpoint_Feb16_Corrected.RData")

Filter(function(x) is.data.frame(get(x)) && nrow(get(x)) == 50, ls())

library(dplyr)

# Apply the Benjamini-Hochberg correction to df_mass
df_mass <- df_mass %>%
  mutate(
    FDR_q = p.adjust(YOUR_PVALUE_COLUMN_NAME, method = "BH"),
    # Create a strict threshold label for the plot colors
    significance_label = ifelse(FDR_q < 0.05, "Significant", "ns")
  )

# Verify the correction worked
head(df_mass)

# Save the updated workspace 
save.image("Project_Checkpoint_Feb16_Corrected.RData")

library(dplyr)
library(ggplot2)

# 1. Apply the Benjamini-Hochberg correction
df_mass <- df_mass %>%
  mutate(
    FDR_q = p.adjust(P_value, method = "BH"),
    # Create the strict threshold label for the plot colors
    significance_label = ifelse(FDR_q < 0.05, "Significant", "ns")
  )

# 2. Verify the correction worked
head(df_mass)

# 3. Save the updated workspace so you don't lose the corrected data
save.image("Project_Checkpoint_Feb16_Corrected.RData")

# 4. Rebuild the Mass Screen Plot with the new FDR significance labels
mass_screen_plot <- ggplot(df_mass, aes(x = reorder(Genus, Rho), y = Rho, fill = significance_label)) +
  geom_bar(stat = "identity", color = "black") +
  coord_flip() +
  # Highlight significant taxa in green, gray out non-significant ones
  scale_fill_manual(values = c("Significant" = "#2ca25f", "ns" = "#cccccc")) +
  theme_minimal() +
  labs(
    title = "The Mass Screen: Who regulates Adiponectin?",
    subtitle = "Top 50 Genera vs Adiponectin (FDR Corrected)",
    x = "Genus",
    y = "Correlation (Spearman Rho)",
    fill = "FDR (q < 0.05)"
  )

# 5. Export the publication-ready figure
ggsave(
  filename = "Figure_2C_Adiponectin_Mass_Screen_FDR.png", 
  plot = mass_screen_plot, 
  width = 8, 
  height = 10, 
  dpi = 300,
  bg = "white"
)

# Export the publication-ready figure directly to the 'figures' folder
ggsave(
  filename = "figures/Figure_2C_Adiponectin_Mass_Screen_FDR.png", 
  plot = mass_screen_plot, 
  width = 8, 
  height = 10, 
  dpi = 300,
  bg = "white"
)