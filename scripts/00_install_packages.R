dir.create("data_raw")    
dir.create("scripts")    
dir.create("results")    
dir.create("figures")
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("dada2", "phyloseq", "microbiome"))

renv::snapshot()

renv::snapshot() 

# Install the package that contains the Karlsson dataset
BiocManager::install("curatedMetagenomicData")

renv::snapshot()
