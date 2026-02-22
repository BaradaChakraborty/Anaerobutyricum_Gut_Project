Anaerobutyricum hallii Acts as a Metabolically Uncoupled Modulator of Adipose Tissue Stress in Early-Stage Type 2 Diabetes
Author: Barada Chakraborty
Environment: R (v4.4.1), phyloseq, renv
Status: Active Manuscript / Thesis Draft

Project Overview
This repository contains the computational pipeline and statistical models for a secondary functional metagenomic and clinical analysis of the Karlsson et al. (2013) cohort (n = 145).

The study challenges the generalized Metabolic Endotoxemia dogma (Gram-negative LPS) in early-stage metabolic syndrome. Instead, it identifies the Gram-positive, butyrate-producing commensal Anaerobutyricum hallii (formerly Eubacterium hallii) as a highly specific pre-glycemic biomarker and functional effector of adipose tissue dysregulation.

Key Hypotheses Tested:
The Metabolic Sentinel Hypothesis: A. hallii expands in response to host lipid overflow during the prodromal dysmetabolic phase, prior to terminal glycemic failure (HbA1c).

The LTA vs. LPS Driver: Early metabolic inflammation is driven by Gram-positive community expansion (LTA/TLR2 signaling) rather than classical Gram-negative endotoxemia.

The Butyrate Paradox: High metabolic flux from A. hallii acts as an Uncoupled Modulator, failing to stimulate protective incretin pathways (GLP-1) while simultaneously exacerbating adipose tissue stress.

Key Findings
Rejected the LPS Dogma: Aggregate Gram-negative load showed no statistical correlation with adipose tissue stress (P = 0.394).

Adipose Dual-Hit: A. hallii expansion tightly correlates with circulating Triglycerides (P = 0.002), simultaneously tracking with inflammatory Leptin (P = 0.006) and suppressing insulin-sensitizing Adiponectin.

Pre-Glycemic Specificity: The microbial shift is strictly linked to early-stage adipose stress, showing no correlation with terminal glycemic failure (HbA1c, P = 0.489), renal failure (Creatinine), or systemic macrophage activation (sCD163).

Functional Flux Modeling: A linear regression model proxying Predicted Butyrate Flux (1.5x abundance) confirmed that despite high metabolic potential, A. hallii fails to deliver compensatory incretin benefits (P = 0.027 for host stress correlation; P = 0.217 for GLP-1).

Repository Structure
Anaerobutyricum_Gut_Project.Rproj: Main RStudio Project file.

karlsson_data_ready.RData: Cleaned, pre-processed phyloseq objects and clinical metadata.

Project_Checkpoint_Feb16.RData: Serialized workspace containing all final linear models, aggregated dataframes, and filtered taxonomic tables.

Thesis.docx: The working manuscript detailing the Introduction, Materials and Methods, Results, and Discussion.

figures directory: High-resolution png and pdf outputs of scatter plots, boxplots, and statistical correlations.

Computational Reproducibility
Absolute computational reproducibility is maintained using the renv package manager to prevent dependency conflicts.

Instructions for Replication:

Clone the repository: git clone https://github.com/BaradaChakraborty/Anaerobutyricum_Gut_Project.git

Open the project via Anaerobutyricum_Gut_Project.Rproj in RStudio.

Restore the environment by running renv::restore() in the R console.

Load the data state by running load(Project_Checkpoint_Feb16.RData).

Data Source and Acknowledgements
The raw shotgun metagenomic sequencing and corresponding clinical metadata analyzed in this pipeline were originally sequenced and published by Karlsson, F. H., et al. (2013). Gut metagenome in European women with normal, impaired and diabetic glucose control. Nature, 498(7452), 99-103.

Raw sequencing reads are publicly available via the European Nucleotide Archive (ENA) or NCBI Sequence Read Archive (SRA) under the accessions detailed in the primary publication.