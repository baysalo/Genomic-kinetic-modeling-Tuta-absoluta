# ==============================================================================
# GBS19 Pathogenesis Analysis: GBS19 vs. Tuta absoluta
# Author: Omur Baysal
# Date: 2026
# ==============================================================================

# --- 0. Setup & Libraries ---
if (!require("pacman")) install.packages("pacman")
pacman::p_load(ggplot2, dplyr, tidyr, msa, seqinr, ape, ggtree, knitr)

# --- 1. THE VIRULENCE ARSENAL (Fig 6) ---
# Visualizing the density of secreted weapons
arsenal_data <- data.frame(
  Factor = c("Chitinases", "Proteases", "T6SS", "Lipases", "Vip3A-like"),
  Count = c(12, 18, 8, 5, 2)
)

fig6_arsenal <- ggplot(arsenal_data, aes(x = reorder(Factor, -Count), y = Count, fill = Factor)) +
  geom_bar(stat = "identity", color = "black", width = 0.7) +
  scale_fill_brewer(palette = "Reds") +
  theme_minimal() +
  labs(title = "Figure 6. Secreted Virulence Arsenal of GBS19",
       x = "Functional Category", y = "Gene Count")

# --- 2. PROTEIN DOMAIN ARCHITECTURE (Fig 8) ---
# Modeling the CBM "Velcro" modules
proteins <- data.frame(protein = c("ChiA", "ChiB", "ChiC"), start = 0, end = c(560, 495, 480), y = c(3, 2, 1))
domains <- data.frame(
  protein = c("ChiA", "ChiA", "ChiB", "ChiB", "ChiC"),
  start = c(1, 400, 1, 350, 50), end = c(390, 550, 340, 480, 450),
  y = c(3, 3, 2, 2, 1),
  type = c("GH18 (Catalytic)", "CBM (Binding)", "GH18 (Catalytic)", "CBM (Binding)", "GH18 (Catalytic)")
)

fig8_domains <- ggplot() +
  geom_segment(data = proteins, aes(x = start, xend = end, y = y, yend = y), linewidth = 2, color = "grey80") +
  geom_rect(data = domains, aes(xmin = start, xmax = end, ymin = y-0.2, ymax = y+0.2, fill = type), color = "black") +
  geom_text(data = proteins, aes(x = -10, y = y, label = protein), hjust = 1, fontface = "bold") +
  scale_fill_manual(values = c("GH18 (Catalytic)" = "#2C3E50", "CBM (Binding)" = "#F1C40F")) +
  theme_void() + theme(legend.position = "bottom") +
  labs(title = "Figure 8. Domain Architecture of GBS19 Chitinases")

# --- 3. STATISTICAL ENRICHMENT (Fig 9) ---
# Fisher's Exact Test to prove pathogenicity
test_matrix <- matrix(c(12, 3, 4500, 4800), nrow = 2)
fisher_res <- fisher.test(test_matrix)

fig9_enrichment <- data.frame(OR = fisher_res$estimate, Lower = fisher_res$conf.int[1], Upper = fisher_res$conf.int[2]) %>%
  ggplot(aes(x = "Virulence Factors", y = OR)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") +
  geom_point(size = 5) + geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.2) +
  theme_minimal() + labs(title = "Figure 9. Genomic Pathogenic Enrichment", y = "Odds Ratio")

# --- 4. THE KINETIC RACE MODEL (Fig 15) ---
# Solving the 2-hour mining window problem
time_hrs <- seq(0, 5, length.out = 100)
larval_entry <- pmin(100, (100 / 2.5) * time_hrs) 
static_enzyme <- 18 * time_hrs 
gbs19_living <- pmin(100, 15 * time_hrs^1.5)

plot_df <- data.frame(
  Time = rep(time_hrs, 3), Progress = c(larval_entry, static_enzyme, gbs19_living),
  Category = rep(c("Tuta Mining Progress", "Static Enzyme", "GBS19 (Synergistic)"), each = 100)
)

fig15_race <- ggplot(plot_df, aes(x = Time, y = Progress, color = Category, linetype = Category)) +
  geom_line(linewidth = 1.3) +
  annotate("rect", xmin = 2.5, xmax = 5, ymin = 0, ymax = 110, alpha = .1, fill = "red") +
  scale_color_manual(values = c("GBS19 (Synergistic)" = "#C0392B", "Tuta Mining Progress" = "black", "Static Enzyme" = "#7F8C8D")) +
  theme_minimal() + labs(title = "Figure 15. The Race to the Leaf Mine", x = "Hours", y = "Progress (%)")

# --- 5. Export Results ---
ggsave("Fig6_Arsenal.png", fig6_arsenal, width = 8, height = 5)
ggsave("Fig8_Domains.png", fig8_domains, width = 10, height = 4)
ggsave("Fig9_Enrichment.png", fig9_enrichment, width = 5, height = 6)
ggsave("Fig15_Race.png", fig15_race, width = 9, height = 6)

print(">>> ALL FIGURES GENERATED SUCCESSFULLY <<<")
