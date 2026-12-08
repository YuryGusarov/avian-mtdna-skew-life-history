# Clear environment and load required libraries
rm(list = ls(all = TRUE))
library(ggplot2)
library(dplyr)
library(ape)
library(nlme)

# Order of bird groups for plotting
FLIGHT_ORDERS <- c(
  "Flying birds", "Tinamiformes", "Apterygiformes", "Casuariiformes",
  "Struthioniformes", "Rheiformes", "Psittaciformes", "Columbiformes",
  "Eurypygiformes", "Gruiformes", "Sphenisciformes"
)

# 1. Load and aggregate mtDNA dataset by species (mean across 12 H-strand genes)
df_short <- read.csv("../Birds_dataset_paper.csv", header = TRUE, sep = ";") %>%
  mutate(
    # Standardize taxonomic synonyms to match flying_birds.csv and the phylogenetic tree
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
  mutate(Species = gsub(" ", "_", Species))

# 2. Load and clean flightlessness metadata
df_fly_final <- read.csv("../flying_birds.csv")[, c(2, 3, 4)] %>%
  setNames(c("Species", "flightless", "diving")) %>%
  filter(!is.na(flightless), flightless != "Galliformes") %>%
  mutate(
    flightless = case_when(
      flightless == "Almost_flightless" ~ "Tinamiformes",
      flightless == "Flightless"        ~ "Casuariiformes",
      flightless == "0"                 ~ "Flying birds",
      TRUE                              ~ flightless
    ),
    Species = gsub(" ", "_", Species)
  ) %>%
  inner_join(df_short, by = "Species") %>%
  mutate(
    flightless_factor = factor(flightless, levels = FLIGHT_ORDERS),
    # Binary flight ability indicator: 1 = Flying birds, 0 = Flightless groups
    abtf = ifelse(flightless == "Flying birds", 1, 0)
  )

# 3. Build plots: Main figure (GhAhSkew) and Supplementary figure (ThChSkew)
plot_flight_skew <- function(df, y_col, y_lab) {
  ggplot(df, aes(x = flightless_factor, y = .data[[y_col]], color = flightless_factor)) +
    geom_point(position = position_jitter(width = 0.2)) +
    xlab("Birds groups") +
    ylab(y_lab) +
    xlim(FLIGHT_ORDERS) +
    scale_color_discrete(name = "Birds orders") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
}

graph_main_ghah <- plot_flight_skew(df_fly_final, "GhAhSkew", "GhAhSkew")
graph_supp_thch <- plot_flight_skew(df_fly_final, "ThChSkew", "ThChSkew")

# Display plots
graph_main_ghah
graph_supp_thch

# 4. Two-sample t-tests comparing flying vs. flightless clades (GhAhSkew)
flying_gh <- df_fly_final$GhAhSkew[df_fly_final$flightless == "Flying birds"]
paleognaths <- c("Tinamiformes", "Apterygiformes", "Casuariiformes", "Struthioniformes", "Rheiformes")
neognaths_all <- c("Psittaciformes", "Columbiformes", "Eurypygiformes", "Gruiformes", "Sphenisciformes")
neognaths_no_peng <- c("Psittaciformes", "Columbiformes", "Eurypygiformes", "Gruiformes")

t.test(flying_gh, df_fly_final$GhAhSkew[df_fly_final$flightless %in% paleognaths])
t.test(flying_gh, df_fly_final$GhAhSkew[df_fly_final$flightless %in% neognaths_all])
t.test(flying_gh, df_fly_final$GhAhSkew[df_fly_final$flightless %in% neognaths_no_peng])
t.test(flying_gh, df_fly_final$GhAhSkew[df_fly_final$flightless == "Sphenisciformes"])

# 5. Phylogenetic comparative analyses (PIC & PGLS)
feathertree <- read.nexus("../Ultrametric_feathertree.nex")
feathertree$node.label <- NULL

run_phylo_models <- function(df, response_var, tree) {
  # Match dataset to phylogenetic tree tips
  df_tree <- df %>%
    filter(Species %in% tree$tip.label) %>%
    as.data.frame()
  rownames(df_tree) <- df_tree$Species
  
  pruned_tree <- drop.tip(tree, setdiff(tree$tip.label, df_tree$Species))
  df_tree <- df_tree[pruned_tree$tip.label, ]
  
  # 5a. Phylogenetic Independent Contrasts (PIC, regression through origin)
  pic_x <- pic(setNames(df_tree[["abtf"]], rownames(df_tree)), pruned_tree)
  pic_y <- pic(setNames(df_tree[[response_var]], rownames(df_tree)), pruned_tree)
  pic_fit <- lm(pic_y ~ pic_x + 0)
  pic_pval <- summary(pic_fit)$coefficients[1, 4]
  
  # 5b. Phylogenetic Generalized Least Squares (PGLS, Pagel's lambda)
  fml <- as.formula(paste(response_var, "~ abtf"))
  cor_lambda <- corPagel(value = 1, phy = pruned_tree, form = ~Species)
  pgls_fit <- gls(fml, data = df_tree, correlation = cor_lambda)
  pgls_pval <- summary(pgls_fit)$tTable[2, 4]
  
  return(list(
    n_species = nrow(df_tree),
    pic_summary = summary(pic_fit),
    pgls_summary = summary(pgls_fit),
    pvalues = c(N = nrow(df_tree), PIC_pval = pic_pval, PGLS_pval = pgls_pval)
  ))
}

# Dataset without penguins (Sphenisciformes)
df_no_penguins <- filter(df_fly_final, flightless != "Sphenisciformes")

# Run models for Main (GhAhSkew) and Supplementary (ThChSkew)
res_gh_all     <- run_phylo_models(df_fly_final,   "GhAhSkew", feathertree)
res_gh_no_peng <- run_phylo_models(df_no_penguins, "GhAhSkew", feathertree)
res_th_all     <- run_phylo_models(df_fly_final,   "ThChSkew", feathertree)
res_th_no_peng <- run_phylo_models(df_no_penguins, "ThChSkew", feathertree)

# Print detailed model summaries
res_gh_all$pgls_summary
res_gh_all$pic_summary
res_gh_no_peng$pgls_summary
res_gh_no_peng$pic_summary
res_th_all$pgls_summary
res_th_no_peng$pgls_summary

# Assemble and save summary p-value table to the script directory
flight_pvalues <- data.frame(
  GhAhSkew_WithPenguins    = res_gh_all$pvalues,
  GhAhSkew_WithoutPenguins = res_gh_no_peng$pvalues,
  ThChSkew_WithPenguins    = res_th_all$pvalues,
  ThChSkew_WithoutPenguins = res_th_no_peng$pvalues
)
print(flight_pvalues)

script_dir <- tryCatch(
  dirname(rstudioapi::getSourceEditorContext()$path),
  error = function(e) getwd()
)
if (script_dir == "") script_dir <- getwd()

write.csv(
  flight_pvalues,
  file = file.path(script_dir, "Figure3_flight_pvalues_summary.csv"),
  row.names = TRUE
)
