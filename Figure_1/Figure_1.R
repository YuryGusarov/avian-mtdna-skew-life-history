# Clear environment and load required libraries
rm(list = ls(all = TRUE))
library(ggplot2)
library(ggpubr)
library(dplyr)

# Constants for consistent gene ordering and codon selection
GENE_ORDER <- c("COX1", "COX2", "ATP8", "ATP6", "COX3", "ND3", 
                "ND4L", "ND4", "ND5", "CYTB", "ND6", "ND1", "ND2")
CODONS <- c("CCA", "CCC", "CCG", "CCT", "TTA", "TTC", "TTG", "TTT", 
            "AAA", "GAA", "TAA", "CAA", "AGG", "GGG", "TGG", "CGG")

# 1. Load and preprocess bird and mammal mtDNA datasets
df_bird <- read.csv("../Birds_mtDNA_data.csv") %>%
  mutate(
    GhAhSkew = (neutral_c - neutral_T) / (neutral_c + neutral_T),
    ThChSkew = (neutral_A - neutral_g) / (neutral_A + neutral_g),
    species_name = gsub(" ", "_", species_name),
    Class = "Aves"
  ) %>%
  select(species_name, gene_name, all_of(CODONS), GhAhSkew, ThChSkew, Class)

df_mam <- read.table("../AllGenesCodonUsageNoOverlap.txt.gz", header = TRUE, sep = "\t") %>%
  mutate(
    GhAhSkew = (NeutralC - NeutralT) / (NeutralC + NeutralT),
    ThChSkew = (NeutralA - NeutralG) / (NeutralA + NeutralG),
    Gene = ifelse(Gene == "CytB", "CYTB", Gene),
    Class = "Mammalia"
  ) %>%
  select(species_name = Species, gene_name = Gene, all_of(CODONS), GhAhSkew, ThChSkew, Class)

# Merge datasets and calculate evolutionary metrics
new_big <- bind_rows(df_mam, df_bird) %>%
  mutate(
    classbinar = ifelse(Class == "Aves", 1, 0),
    TBSS = match(gene_name, GENE_ORDER),
    # Invert skew sign for ND6 (encoded on the opposite DNA strand)
    GhAhSkew_abs = ifelse(gene_name == "ND6", abs(GhAhSkew), GhAhSkew),
    ThChSkew_abs = ifelse(gene_name == "ND6", abs(ThChSkew), ThChSkew),
    # Amino acid ratio: Pro / (Phe + Leu) for 12 H-strand genes; complement for ND6
    Pro_PheLeu = ifelse(
      gene_name == "ND6",
      (AAA + GAA + TAA + CAA) / (AGG + GGG + TGG + CGG),
      (CCT + CCA + CCG + CCC) / (TTT + TTC + TTA + TTG)
    )
  )


# 2. Statistical analysis (Linear models and Wilcoxon rank-sum tests for 12 H-strand protein-coding genes only, excluding ND6)
GENE_ORDER_H <- c("COX1", "COX2", "ATP8", "ATP6", "COX3", "ND3", 
                  "ND4L", "ND4", "ND5", "CYTB", "ND1", "ND2")

new_big_h <- new_big %>%
  filter(gene_name != "ND6") %>%
  mutate(TBSS = match(gene_name, GENE_ORDER_H))

TBSS_lmGh   <- lm(GhAhSkew ~ scale(classbinar) + scale(TBSS), data = new_big_h)
TBSS_lmGh_1 <- lm(GhAhSkew ~ scale(classbinar) * scale(TBSS), data = new_big_h)

TBSS_lmTh   <- lm(ThChSkew ~ scale(classbinar) + scale(TBSS), data = new_big_h)
TBSS_lmTh_1 <- lm(ThChSkew ~ scale(classbinar) * scale(TBSS), data = new_big_h)

# Print summaries for all linear models
lapply(list(TBSS_lmGh, TBSS_lmGh_1, TBSS_lmTh, TBSS_lmTh_1), summary)


# Non-parametric comparison of amino acid ratios between classes
wilcox.test(Pro_PheLeu ~ Class, data = filter(new_big, gene_name != "ND6"))
wilcox.test(Pro_PheLeu ~ Class, data = filter(new_big, gene_name == "ND6"))

# Linear model testing the effect of taxonomic class and strand on amino acid shift
new_big_exp <- new_big %>%
  filter(is.finite(Pro_PheLeu)) %>%
  mutate(trand = ifelse(gene_name == "ND6", 0, 1))

summary(lm(Pro_PheLeu ~ scale(classbinar) + scale(trand), data = new_big_exp))

# 3. Load and format mutational spectra data (MutSpec)
mutspec <- read.csv("../MutSups.csv", skip = 1)[1:192, c(1, 4, 6)]
names(mutspec) <- c("Mut", "Aves", "Mammalia")
mutspec <- mutspec %>%
  mutate(
    Mut = substr(Mut, 3, 5),
    Aves = as.numeric(Aves),
    Mammalia = as.numeric(Mammalia)
  )

# 4. Generate subplots for the final composite figure
plot_skew <- function(df, y_col, y_lab, note_text) {
  ggplot(df, aes(x = gene_name, y = .data[[y_col]], fill = Class)) +
    geom_boxplot(notch = TRUE, outlier.alpha = FALSE) +
    ylab(y_lab) +
    xlim(GENE_ORDER) +
    ylim(-1, 1) +
    annotate("text", x = 4.5, y = -0.75, label = note_text) +
    theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
          axis.ticks.x = element_blank(), legend.position = "none")
}

graph1 <- plot_skew(new_big, "GhAhSkew", "GhAhSkew", "N birds = 766")
graph2 <- plot_skew(new_big, "ThChSkew", "ThChSkew", "N mammals = 4356")

graph_4 <- ggplot(mutspec, aes(x = Mut, y = Aves)) + geom_bar(stat = "identity")
graph_5 <- ggplot(mutspec, aes(x = Mut, y = Mammalia)) + geom_bar(stat = "identity")

graph6 <- ggplot(new_big, aes(x = gene_name, y = Pro_PheLeu, fill = Class)) +
  geom_boxplot(notch = TRUE, outlier.alpha = FALSE) +
  xlab("Mitochondrial genes") +
  ylab("ProPheLeu") +
  xlim(GENE_ORDER) +
  ylim(0, 4.1) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        legend.position = "none")

# Assemble final multi-panel plot (Figure 1)
graph_final <- ggarrange(graph_4, graph_5, graph1, graph2, graph6, graph6,
                         ncol = 2, nrow = 3)
graph_final
