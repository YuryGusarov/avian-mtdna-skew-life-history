# Clear environment and load required libraries
rm(list = ls(all = TRUE))
library(ggplot2)
library(dplyr)
library(ape)
library(nlme)

# Order of bird groups for plotting
DIVING_ORDERS <- c(
  "Non-diving birds", "Anseriformes", "Sphenisciformes", "Podicipediformes",
  "Gaviiformes", "Suliformes", "Coraciiformes", "Passeriformes",
  "Gruiformes", "Charadriiformes", "Procellariiformes"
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

# 2. Load and clean diving & flight metadata
df_dive_final <- read.csv("../flying_birds.csv")[, c(2, 3, 4)] %>%
  setNames(c("Species", "flightless", "diving")) %>%
  filter(!is.na(diving), diving != "waterbird") %>%
  mutate(
    diving = ifelse(diving == "0", "Non-diving birds", diving),
    Species = gsub(" ", "_", Species)
  ) %>%
  inner_join(df_short, by = "Species") %>%
  mutate(
    diving_factor = factor(diving, levels = DIVING_ORDERS),
    # Binary diving indicator: 1 = Diving birds, 0 = Non-diving birds
    abtd = ifelse(diving == "Non-diving birds", 0, 1)
  )

# 3. Build plots: Main figure (GhAhSkew) and Supplementary figure (ThChSkew)
plot_diving_skew <- function(df, y_col, y_lab) {
  ggplot(df, aes(x = diving_factor, y = .data[[y_col]], color = diving_factor)) +
    geom_point(position = position_jitter(width = 0.2)) +
    xlab("Birds groups") +
    ylab(y_lab) +
    xlim(DIVING_ORDERS) +
    scale_color_discrete(name = "Birds orders") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
}

graph_main_ghah <- plot_diving_skew(df_dive_final, "GhAhSkew", "GhAhSkew")
graph_supp_thch <- plot_diving_skew(df_dive_final, "ThChSkew", "ThChSkew")

# Display plots
graph_main_ghah
graph_supp_thch

# 4. Two-sample t-tests comparing non-diving vs. diving clades (GhAhSkew)
non_diving_gh <- df_dive_final$GhAhSkew[df_dive_final$diving == "Non-diving birds"]
all_divers    <- DIVING_ORDERS[DIVING_ORDERS != "Non-diving birds"]
core_divers   <- c("Anseriformes", "Sphenisciformes", "Podicipediformes", "Gaviiformes", "Suliformes")
minor_divers  <- c("Coraciiformes", "Passeriformes", "Gruiformes", "Charadriiformes", "Procellariiformes")

t.test(non_diving_gh, df_dive_final$GhAhSkew[df_dive_final$diving %in% all_divers])
t.test(non_diving_gh, df_dive_final$GhAhSkew[df_dive_final$diving %in% core_divers])
t.test(non_diving_gh, df_dive_final$GhAhSkew[df_dive_final$diving %in% minor_divers])

# 5. Phylogenetic Generalized Least Squares (PGLS, Pagel's lambda)
feathertree <- read.nexus("../Ultrametric_feathertree.nex")
feathertree$node.label <- NULL

fit_pgls <- function(df, formula_str, tree) {
  df_tree <- df %>%
    filter(Species %in% tree$tip.label) %>%
    as.data.frame()
  rownames(df_tree) <- df_tree$Species
  
  pruned_tree <- drop.tip(tree, setdiff(tree$tip.label, df_tree$Species))
  df_tree <- df_tree[pruned_tree$tip.label, ]
  
  cor_lambda <- corPagel(value = 1, phy = pruned_tree, form = ~Species)
  gls(as.formula(formula_str), data = df_tree, correlation = cor_lambda)
}

# 5a. Diving vs. non-diving PGLS (all orders vs. core diving orders only)
df_dive_cut <- filter(df_dive_final, !(diving %in% minor_divers))

pgls_dive_all_gh  <- fit_pgls(df_dive_final, "GhAhSkew ~ abtd", feathertree)
pgls_dive_all_th  <- fit_pgls(df_dive_final, "ThChSkew ~ abtd", feathertree)
pgls_dive_cut_gh  <- fit_pgls(df_dive_cut,   "GhAhSkew ~ abtd", feathertree)

summary(pgls_dive_all_gh)
summary(pgls_dive_all_th)
summary(pgls_dive_cut_gh)

# 5b. MAIN MODEL: Interaction between diving (abtd) and flight ability (abtf)
df_divegls <- df_dive_final %>%
  filter(!is.na(flightless), flightless != "Galliformes") %>%
  mutate(
    flightless = case_when(
      flightless == "Almost_flightless" ~ "Tinamiformes",
      flightless == "Flightless"        ~ "Casuariiformes",
      flightless == "0"                 ~ "Flying birds",
      TRUE                              ~ flightless
    ),
    # Binary flight ability indicator: 1 = Flying birds, 0 = Flightless groups
    abtf = ifelse(flightless == "Flying birds", 1, 0)
  )

pgls_interaction_gh <- fit_pgls(df_divegls, "GhAhSkew ~ abtd * abtf", feathertree)
pgls_interaction_th <- fit_pgls(df_divegls, "ThChSkew ~ abtd * abtf", feathertree)

summary(pgls_interaction_gh)
summary(pgls_interaction_th)

# 6. Export PGLS summary p-values to the script directory
interaction_summary <- as.data.frame(summary(pgls_interaction_gh)$tTable)
interaction_summary$Model <- "Main_GhAhSkew (abtd * abtf)"

dive_models_pvalues <- data.frame(
  Model = c(
    "Diving_AllOrders_GhAhSkew (abtd)",
    "Diving_CoreOrders_GhAhSkew (abtd)",
    "Diving_AllOrders_ThChSkew (abtd)",
    "Interaction_GhAhSkew_abtd",
    "Interaction_GhAhSkew_abtf",
    "Interaction_GhAhSkew_abtd:abtf",
    "Interaction_ThChSkew_abtd:abtf"
  ),
  Estimate = c(
    summary(pgls_dive_all_gh)$tTable["abtd", "Value"],
    summary(pgls_dive_cut_gh)$tTable["abtd", "Value"],
    summary(pgls_dive_all_th)$tTable["abtd", "Value"],
    summary(pgls_interaction_gh)$tTable["abtd", "Value"],
    summary(pgls_interaction_gh)$tTable["abtf", "Value"],
    summary(pgls_interaction_gh)$tTable["abtd:abtf", "Value"],
    summary(pgls_interaction_th)$tTable["abtd:abtf", "Value"]
  ),
  p_value = c(
    summary(pgls_dive_all_gh)$tTable["abtd", "p-value"],
    summary(pgls_dive_cut_gh)$tTable["abtd", "p-value"],
    summary(pgls_dive_all_th)$tTable["abtd", "p-value"],
    summary(pgls_interaction_gh)$tTable["abtd", "p-value"],
    summary(pgls_interaction_gh)$tTable["abtf", "p-value"],
    summary(pgls_interaction_gh)$tTable["abtd:abtf", "p-value"],
    summary(pgls_interaction_th)$tTable["abtd:abtf", "p-value"]
  )
)

print(dive_models_pvalues)

script_dir <- tryCatch(
  dirname(rstudioapi::getSourceEditorContext()$path),
  error = function(e) getwd()
)
if (script_dir == "") script_dir <- getwd()

write.csv(
  dive_models_pvalues,
  file = file.path(script_dir, "Figure4_diving_pgls_summary.csv"),
  row.names = FALSE
)
