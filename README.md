================================================================================
REPOSITORY OVERVIEW: Mitochondrial Nucleotide Skew and Life-History / 
                     Ecological Traits in Birds and Mammals
================================================================================

DESCRIPTION:
This repository contains the datasets, R scripts, summary statistical tables, 
and publication figures investigating mitochondrial DNA (mtDNA) neutral 
nucleotide asymmetry (GhAhSkew and ThChSkew) across birds (Aves, N = 766) 
and mammals (Mammalia, N = 4356), as well as its relationship with avian 
life-history traits, flightlessness, and diving behavior.

REQUIREMENTS (R >= 4.0):
Install required R packages prior to running the scripts:
  install.packages(c("ggplot2", "ggpubr", "dplyr", "ape", "nlme"))

NOTE ON WORKING DIRECTORY:
All scripts use relative paths (e.g., "../Birds_dataset_paper.csv") and are 
designed to be executed from within their respective figure subdirectories 
(e.g., setwd("Picture 1") or by opening the script directly in RStudio).


================================================================================
STEP 1: Comparative Analysis of Mutational Spectra, Nucleotide Skew, and 
        Amino Acid Composition (Figure 1)
================================================================================

Script: Picture 1.R  
OVERVIEW:
This script performs the primary statistical analyses and generates Figure 1, 
the main summary visualization of our first study. It compares evolutionary 
patterns in mitochondrial DNA (mtDNA) across 13 protein-coding genes between 
birds (Aves, N = 766) and mammals (Mammalia, N = 4356).

INPUT FILES:
  * ../Birds_mtDNA_data.csv
      Synonymous nucleotide and codon counts for avian mitochondrial genes.
  * ../AllGenesCodonUsageNoOverlap.txt
      Codon usage and neutral nucleotide counts for mammalian mitochondrial genes.
  * ../MutSups.csv
      Summary table of mutational spectra (substitution frequencies) for 
      Aves and Mammalia.

WORKFLOW & KEY STEPS:
  1. Nucleotide Skew Calculation:
     Computes neutral nucleotide asymmetry metrics (GhAhSkew and ThChSkew) for 
     each gene and adjusts the sign for ND6, which is encoded on the opposite 
     DNA strand.

  2. Amino Acid Shift Estimation:
     Calculates the ratio of Proline to Phenylalanine + Leucine codons 
     (Pro / (Phe + Leu)) to assess mutation-driven shifts in protein 
     composition (using complementary codons for ND6).

  3. Statistical Modeling:
     - Fits linear regression models (lm) evaluating the effects of taxonomic 
       class (Aves vs. Mammalia) and Time Spent Single-Stranded during 
       replication (TBSS) on nucleotide skew.
     - Performs Mann-Whitney U tests (wilcox.test) to compare amino acid 
       ratios between birds and mammals.

  4. Visualization:
     Combines mutational spectra bar plots, nucleotide skew boxplots, and 
     amino acid ratio boxplots into a single multi-panel figure (graph_final).


================================================================================
STEP 2: Correlation Between Nucleotide Skew (GhAhSkew) and Avian Life-History / 
        Physiological Traits (Figure 2 & Summary Table)
================================================================================

Script: Picture 2.R  <-- (replace with your actual filename)

OVERVIEW:
This script tests whether mitochondrial neutral nucleotide asymmetry (GhAhSkew) 
correlates with key physiological and life-history traits across birds: adult 
body mass, Basal Metabolic Rate (BMR), maximum longevity, and clutch size. It 
generates the 2x2 composite scatter plot (Figure 2) and outputs a summary table 
comparing p-values across standard Ordinary Least Squares (OLS), Phylogenetic 
Independent Contrasts (PIC), and Phylogenetic Generalized Least Squares (PGLS).

INPUT FILES:
  * ../Birds_dataset_paper.csv
      Species-level mitochondrial metrics (12 H-strand genes) and body mass 
      data across 766 avian species.
  * ../Species_life-histories.csv
      Avian clutch size records.
  * ../GlobalBMRbase.csv
      Basal Metabolic Rate (BMR) measurements across bird species.
  * ../AVES_longevity.csv
      Species longevity records compiled from literature sources.
  * ../Ultrametric_feathertree.nex
      Ultrametric avian phylogenetic tree used for PIC and PGLS analyses.

WORKFLOW & KEY STEPS:
  1. Taxonomic Standardization & Species Aggregation:
     Harmonizes recent taxonomic synonyms (Excalfactoria chinensis -> Coturnix 
     chinensis; Crithagra albogularis -> Serinus albogularis; Drepanis coccinea 
     -> Vestiaria coccinea) to ensure exact alignment across all datasets and 
     the phylogenetic tree (N = 766). Calculates species-level mean values 
     for GhAhSkew and log10-transformed body mass.

  2. Trait Integration:
     Merges species-mean mtDNA skew with clutch size, mean log10-transformed 
     BMR, and mean longevity across multiple literature records per species.

  3. Visualization (Figure 2):
     Generates a 2x2 multi-panel figure (graph_final) showing linear regressions 
     of GhAhSkew against log10(Mass), log10(BMR), Longevity, and Clutch size, 
     annotated with sample sizes (N).

  4. Phylogenetic Comparative Analysis:
     Prunes the phylogenetic tree to match each trait subset and computes 
     p-values using three statistical frameworks:
     - LM:   Standard linear regression (OLS).
     - PIC:  Phylogenetic Independent Contrasts (regression through the origin).
     - PGLS: Phylogenetic Generalized Least Squares accounting for Pagel's 
             lambda.
OUTPUT FILES:
  * Figure2_pvalues_summary.csv
      Saved in the script directory; contains the summary matrix of p-values 
      (rows: LM, PIC, PGLS; columns: log_Mass, log_BMR, Longevity, Clutch).


================================================================================
STEP 3: Nucleotide Skew Comparison Between Flying and Flightless Bird Clades
        (Figure 3 & Supplementary Material)
================================================================================

Script: 03_figure3_flightless_birds.R  <-- (replace with your actual filename)

OVERVIEW:
This script investigates whether the loss of flight in birds is associated 
with shifts in mitochondrial neutral nucleotide asymmetry. It compares flying 
birds against multiple independently evolved flightless avian orders (including 
ratites/paleognaths and flightless neognaths such as penguins), generating 
Figure 3 (GhAhSkew) and a corresponding supplementary figure (ThChSkew), along 
with phylogenetic comparative analyses (PIC and PGLS) with and without penguins 
(Sphenisciformes).

INPUT FILES:
  * ../Birds_dataset_paper.csv
      Species-level mitochondrial metrics (12 H-strand genes) across 766 bird 
      species.
  * ../flying_birds.csv
      Classification of bird species into flying and flightless taxonomic orders.
  * ../Ultrametric_feathertree.nex
      Ultrametric avian phylogenetic tree used for PIC and PGLS analyses.

WORKFLOW & KEY STEPS:
  1. Data Harmonization & Flight Group Classification:
     Standardizes taxonomic synonyms in the mtDNA dataset to match flight 
     metadata and the phylogenetic tree, then merges both datasets and encodes 
     a binary flight trait (1 = flying birds, 0 = flightless clades).

  2. Visualization (Main & Supplementary Figures):
     Generates jittered strip plots comparing GhAhSkew (main figure) and 
     ThChSkew (supplementary figure) across flying birds and 10 flightless 
     avian orders.

  3. Standard & Phylogenetic Statistical Analyses:
     - Performs two-sample t-tests comparing GhAhSkew between flying birds and 
       specific flightless groups (paleognaths, neognaths, and penguins).
     - Fits Phylogenetic Independent Contrasts (PIC) and Phylogenetic 
       Generalized Least Squares (PGLS, Pagel's lambda) models for both 
       GhAhSkew and ThChSkew, evaluated both with and without penguins 
       (Sphenisciformes).

OUTPUT FILES:
  * Figure3_flight_pvalues_summary.csv
      Saved in the script directory; summarizes sample sizes (N) and p-values 
      (PIC and PGLS) for GhAhSkew and ThChSkew with and without penguins.


================================================================================
STEP 4: Nucleotide Skew in Diving vs. Non-Diving Birds and Interaction 
        Between Diving and Flight Ability (Figure 4 & Supplementary Material)
================================================================================

Script: 04_figure4_diving_birds.R  <-- (replace with your actual filename)

OVERVIEW:
This script examines whether diving behavior in birds is associated with shifts 
in mitochondrial neutral nucleotide asymmetry, and tests the combined effect 
(interaction) of diving behavior and flight loss on nucleotide skew. It 
generates the main group comparison figure (GhAhSkew), a supplementary figure 
(ThChSkew), and fits phylogenetic comparative models (PGLS) across all diving 
clades as well as core specialized diving orders.

INPUT FILES:
  * ../Birds_dataset_paper.csv
      Species-level mitochondrial metrics (12 H-strand genes) across 766 bird 
      species.
  * ../flying_birds.csv
      Annotations of diving behavior and flight ability across avian orders.
  * ../Ultrametric_feathertree.nex
      Ultrametric avian phylogenetic tree used for PGLS analyses.

WORKFLOW & KEY STEPS:
  1. Data Harmonization & Trait Encoding:
     Standardizes taxonomic synonyms in the mtDNA dataset to align with trait 
     annotations and the phylogenetic tree. Encodes binary indicators for 
     diving behavior (abtd: 1 = diving, 0 = non-diving) and flight ability 
     (abtf: 1 = flying, 0 = flightless).

  2. Visualization (Main & Supplementary Figures):
     Generates jittered strip plots comparing GhAhSkew (main figure) and 
     ThChSkew (supplementary figure) between non-diving birds and 10 diving 
     avian orders.

  3. Statistical & Phylogenetic Comparative Analyses (PGLS):
     - Performs two-sample t-tests comparing GhAhSkew between non-diving birds 
       and diving clades (all diving orders, core specialized divers, and 
       occasional/minor diving orders).
     - Fits PGLS models (Pagel's lambda) testing the effect of diving behavior 
       alone across all diving orders and after excluding minor diving orders 
       (Coraciiformes, Passeriformes, Gruiformes, Charadriiformes, 
       Procellariiformes).
     - Fits the primary interaction PGLS model (GhAhSkew ~ abtd * abtf, plus 
       ThChSkew ~ abtd * abtf for supplementary material) to evaluate how 
       diving and flightlessness jointly influence mitochondrial skew.

OUTPUT FILES:
  * Figure4_diving_pvalues_summary.csv
      Saved in the script directory; summarizes parameter estimates and 
      p-values for the diving and interaction PGLS models.
