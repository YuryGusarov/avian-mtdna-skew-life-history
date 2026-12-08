# Clear environment and load required libraries
rm(list = ls(all = TRUE))
library(ggplot2)
library(ggpubr)
library(dplyr)
library(ape)
library(nlme)

# 1. Load and aggregate main mtDNA dataset by species (mean across 12 genes, N = 766)
df_short <- read.csv("../Birds_dataset_paper.csv", header = TRUE, sep = ";") %>%
  mutate(
    # Standardize taxonomic synonyms to match Birds_mtDNA_data.csv and the phylogenetic tree
    Species = recode(
      Species,
      "Excalfactoria chinensis" = "Coturnix chinensis",
      "Crithagra albogularis"   = "Serinus albogularis",
      "Drepanis coccinea"       = "Vestiaria coccinea"
    ),
    Mass = as.numeric(gsub(",", ".", Mass)),
    ghahSkew = as.numeric(gsub(",", ".", ghahSkew)),
    chthSkew = as.numeric(gsub(",", ".", chthSkew))
  ) %>%
  group_by(Species) %>%
  summarise(
    GhAhSkew = sum(ghahSkew) / 12,
    ThChSkew = sum(chthSkew) / 12,
    Mass = sum(Mass) / 12,
    .groups = "drop"
  ) %>%
  mutate(
    log_mass = log10(Mass),
    Species_tree = gsub(" ", "_", Species)
  )

# 2. Load and merge life-history & physiological traits

# Clutch size
df_clutch <- read.csv("../Species_life-histories.csv") %>%
  select(Species, Clutch) %>%
  na.omit() %>%
  inner_join(df_short, by = "Species")

# Basal Metabolic Rate (BMR)
df_bmr <- read.csv("../GlobalBMRbase.csv", sep = ";") %>%
  filter(Trait == "BMR") %>%
  mutate(TraitValue = suppressWarnings(as.numeric(gsub(",", ".", TraitValue)))) %>%
  group_by(Species) %>%
  summarise(BMR_value = mean(TraitValue), .groups = "drop") %>%
  inner_join(df_short, by = "Species") %>%
  mutate(logBMR = log10(BMR_value))

# Longevity (mean across multiple literature records per species)
df_long <- read.csv("../AVES_longevity.csv") %>%
  mutate(Species = paste0(toupper(substr(scinam, 1, 1)), substr(scinam, 2, nchar(scinam)))) %>%
  group_by(Species) %>%
  summarise(Longevity = mean(longevity, na.rm = TRUE), .groups = "drop") %>%
  mutate(Species_tree = gsub(" ", "_", Species)) %>%
  inner_join(df_short, by = "Species_tree")

# 3. Build 2x2 composite figure (Figure 2)
plot_trait <- function(df, x_col, x_lab, text_x) {
  ggplot(df, aes(x = .data[[x_col]], y = GhAhSkew)) +
    geom_point() +
    geom_smooth(method = "lm") +
    annotate("text", x = text_x, y = 0.1, label = paste0("N = ", nrow(df))) +
    xlab(x_lab) +
    ylab("GhAhSkew")
}

p_mass   <- plot_trait(df_short,  "log_mass",  "Decimal logarithm of mass", 4)
p_bmr    <- plot_trait(df_bmr,    "logBMR",    "Decimal logarithm of BMR", 2)
p_long   <- plot_trait(df_long,   "Longevity", "Longevity", 10)
p_clutch <- plot_trait(df_clutch, "Clutch",    "Clutch size", 4)

graph_final <- ggarrange(p_mass, p_bmr, p_long, p_clutch, ncol = 2, nrow = 2)
graph_final

# 4. Statistical analysis: OLS (lm), PIC, and PGLS p-value summary table
feathertree <- read.nexus("../Ultrametric_feathertree.nex")
feathertree$node.label <- NULL

analyze_trait <- function(df, predictor, tree) {
  # 4a. Standard linear model (OLS)
  fml <- as.formula(paste("GhAhSkew ~", predictor))
  lm_pval <- summary(lm(fml, data = df))$coefficients[2, 4]
  
  # Prepare dataset matched to the phylogenetic tree
  df_tree <- df %>%
    filter(Species_tree %in% tree$tip.label) %>%
    as.data.frame()
  rownames(df_tree) <- df_tree$Species_tree
  
  pruned_tree <- drop.tip(tree, setdiff(tree$tip.label, df_tree$Species_tree))
  # Align row order with tree tip labels for accurate PIC calculation
  df_tree <- df_tree[pruned_tree$tip.label, ]
  
  # 4b. Phylogenetic Independent Contrasts (PIC, regression through origin)
  pic_x <- pic(setNames(df_tree[[predictor]], rownames(df_tree)), pruned_tree)
  pic_y <- pic(setNames(df_tree[["GhAhSkew"]], rownames(df_tree)), pruned_tree)
  pic_pval <- summary(lm(pic_y ~ pic_x + 0))$coefficients[1, 4]
  
  # 4c. Phylogenetic Generalized Least Squares (PGLS, Pagel's lambda)
  cor_lambda <- corPagel(value = 1, phy = pruned_tree, form = ~Species_tree)
  pgls_fit <- gls(fml, data = df_tree, correlation = cor_lambda)
  pgls_pval <- summary(pgls_fit)$tTable[2, 4]
  
  return(c(LM = lm_pval, PIC = pic_pval, PGLS = pgls_pval))
}

# Assemble summary p-value table (Rows: LM, PIC, PGLS; Columns: Traits)
pvalue_table <- data.frame(
  log_Mass  = analyze_trait(df_short,  "log_mass",  feathertree),
  log_BMR   = analyze_trait(df_bmr,    "logBMR",    feathertree),
  Longevity = analyze_trait(df_long,   "Longevity", feathertree),
  Clutch    = analyze_trait(df_clutch, "Clutch",    feathertree)
)

print(pvalue_table)

script_dir <- tryCatch(
  dirname(rstudioapi::getSourceEditorContext()$path),
  error = function(e) getwd()
)
if (script_dir == "") script_dir <- getwd()

write.csv(
  pvalue_table,
  file = file.path(script_dir, "Figure2_pvalues_summary.csv"),
  row.names = TRUE
)



