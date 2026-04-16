# Anaerobutyricum hallii Acts as a Metabolically Uncoupled Modulator of Adipose Tissue Stress in Early-Stage Type 2 Diabetes

### 📄 Live Manuscript
The complete, up-to-date research article detailing the biological mechanisms and discussion can be viewed here: 
[Read the Active Manuscript on Google Docs](https://docs.google.com/document/d/1r8a76PO35YL1yJmP9PIfRXARNNz9eN37f5gqXiRXNfo/edit?usp=drive_link)

## 🔬 Project Overview
This repository contains the full computational pipeline and secondary metagenomic analysis of the Karlsson et al. (2013) European women cohort (n=145). 

The study systematically challenges the prevailing Metabolic Endotoxemia hypothesis in the etiology of early-stage Type 2 Diabetes. By isolating specific bacterial drivers and utilizing a Predicted Butyrate Flux model, the data demonstrates that adipose tissue stress is driven not by broad Gram-negative Lipopolysaccharide (LPS) loads, but rather by Gram-positive metabolic inflammation. Specifically, the historically beneficial butyrate-producing commensal, *Anaerobutyricum hallii*, emerges as a highly specific pre-glycemic biomarker and functional effector.

## 📊 Key Mechanistic Findings
* **Endotoxemia Rejection:** Aggregate Gram-negative load showed no significant correlation with early adipose tissue distress (LAR; P=0.394), computationally rejecting classical LPS/TLR4 signaling as the primary driver.
* **The Adipose 'Dual-Hit':** *A. hallii* expansion is strongly coupled with host lipid overflow (Triglycerides, P=0.002). It drives distinct adipose dysregulation by simultaneously elevating inflammatory Leptin (P=0.006) while acting as the top negative correlate for insulin-sensitizing Adiponectin among 50 gut genera.
* **Pre-Glycemic Specificity:** This microbial shift is localized to early metabolic stress. It occurs prior to terminal glycemic failure (HbA1c, P=0.489) and is entirely uncoupled from systemic organ damage (Creatinine, P=0.666; sCD163, P=0.467).
* **The Butyrate Paradox:** Despite its characterization as a beneficial commensal, functional modeling (R²=0.034, P=0.027) reveals *A. hallii* acts as a **Metabolically Uncoupled Modulator**. It possesses a high capacity for short-chain fatty acid flux but fails to stimulate protective GLP-1 incretin pathways (P=0.217).

## 💻 Computational Reproducibility & Methodology
All analyses were conducted in the R statistical computing environment (v4.4.1). 
* **Dependency Management:** Package versions (phyloseq, ggplot2, ggpubr) are locked using `renv` to prevent dependency conflicts.
* **Taxonomic Filtering:** Utilized a custom direct-search algorithm bypassing standard `tax_glom` agglomeration to prevent database nomenclature data loss.
* **Statistical Framework:** Non-parametric Spearman correlation profiling alongside Simple Linear Regression (Predicted Butyrate Flux = Abundance × 1.5).

### Repository Structure
* `/scripts`: R scripts for data ingestion, quality control, taxonomic filtering, and statistical modeling.
* `/figures`: High-resolution `.png` and `.pdf` outputs of scatter plots, boxplots, and statistical correlations used in the manuscript.
* `Project_Checkpoint_Feb16.RData`: Serialized workspace containing all final linear models and aggregated dataframes.
* `renv.lock`: The reproducibility lockfile for all R packages.

## 👥 Authors
* **Barada Chakraborty** (Lead Researcher)
* **Harsh Kumar** (Co-Author)
* **Dr. Mohit Mazumder** (Corresponding Author)
* Affiliation: OmicsLogic Bioinformatics & Data Science