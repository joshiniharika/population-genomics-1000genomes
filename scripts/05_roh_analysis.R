# =============================================================================
# Script 05: ROH - Runs of Homozygosity Analysis
# Author: Niharika Joshi
# Description: Detects runs of homozygosity (ROH) using PLINK and analyses
#              their distribution across superpopulations. ROH are genomic
#              regions inherited identically from both parents, reflecting
#              recent shared ancestry and inbreeding.
#
#              ROH here are called with PLINK from hard genotype calls in 
#              high-coverage modern genomes. hapROH uses a different, 
#              haplotype-based model designed for low-coverage ancient DNA; 
#              the biological concept of ROH is shared.
# Requirements: ggplot2, dplyr, tidyr, RColorBrewer, cowplot
# =============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(RColorBrewer)
library(cowplot)

# --- Configuration ---
QC_DIR   <- "data/qc"
DATA_DIR <- "data"
FIGS_DIR <- "results/figures"
CHR      <- 22

dir.create(FIGS_DIR, recursive = TRUE, showWarnings = FALSE)

cat("============================================\n")
cat("  ROH Analysis\n")
cat("============================================\n")

# =============================================================================
# Step 1: Run PLINK --homozyg to detect ROH
# =============================================================================
cat("[1/4] Detecting ROH with PLINK...\n")

# PLINK homozyg parameters:
# --homozyg-window-snp 50   : sliding window of 50 SNPs
# --homozyg-snp 50          : minimum 50 SNPs in ROH
# --homozyg-kb 500          : minimum ROH length 500 kb
# --homozyg-gap 1000        : maximum gap within ROH 1000 kb
# --homozyg-density 50      : at least 1 SNP per 50 kb
# --homozyg-het 1           : allow max 1 heterozygous call per window

plink_cmd <- sprintf(
  paste(
    "plink --bfile %s/chr%s_qc",
    "--homozyg",
    "--homozyg-window-snp 50",
    "--homozyg-snp 50",
    "--homozyg-kb 500",
    "--homozyg-gap 1000",
    "--homozyg-density 50",
    "--homozyg-het 1",
    "--out %s/chr%s_roh",
    "--allow-extra-chr"
  ),
  QC_DIR, CHR, QC_DIR, CHR
)

system(plink_cmd)
cat(" ROH detection complete\n")

# =============================================================================
# Step 2: Load ROH results and population panel
# =============================================================================
cat("[2/4] Loading ROH results...\n")

# Load ROH segments per individual
roh <- read.table(
  file.path(QC_DIR, paste0("chr", CHR, "_roh.hom")),
  header = TRUE
)

# Load ROH summary per individual (total ROH length, count)
roh_indiv <- read.table(
  file.path(QC_DIR, paste0("chr", CHR, "_roh.hom.indiv")),
  header = TRUE
)

# Load population labels
panel <- read.table(
  file.path(DATA_DIR, "integrated_call_samples_v3.20130502.ALL.panel"),
  header = TRUE
)

# Merge with population info
roh_indiv <- roh_indiv %>%
  left_join(panel %>% select(sample, pop, super_pop),
            by = c("IID" = "sample"))

# Calculate FROH (fraction of genome in ROH - proxy for inbreeding)

bim <- read.table(file.path(QC_DIR, paste0("chr", CHR, "_qc.bim")))
CHR22_LENGTH_KB <- (max(bim$V4) - min(bim$V4)) / 1000   # SNP-covered span
roh_indiv <- roh_indiv %>%
  mutate(FROH = KB / CHR22_LENGTH_KB)

cat(sprintf("  Loaded %d individuals with ROH data\n", nrow(roh_indiv)))

# =============================================================================
# Step 3: Define colour scheme
# =============================================================================
superpop_colours <- c(
  "AFR" = "#E41A1C",
  "AMR" = "#FF7F00",
  "EAS" = "#4DAF4A",
  "EUR" = "#377EB8",
  "SAS" = "#984EA3"
)

# =============================================================================
# Step 4: Plot ROH distributions
# =============================================================================
cat("[3/4] Generating ROH plots...\n")

# Segments with population labels
roh_with_pop <- roh %>%
  left_join(panel %>% select(sample, super_pop), by = c("IID" = "sample"))

# A: proportion of individuals carrying at least one ROH
prop_roh <- roh_indiv %>%
  group_by(super_pop) %>%
  summarise(pct = 100 * mean(NSEG > 0), .groups = "drop")

p_prop <- ggplot(prop_roh, aes(x = super_pop, y = pct, fill = super_pop)) +
  geom_col(alpha = 0.85) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), vjust = -0.4, size = 3.5) +
  scale_fill_manual(values = superpop_colours, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(title = "Individuals with at least one ROH",
       subtitle = "1000 Genomes Phase 3, chromosome 22 only",
       x = "Superpopulation", y = "% of individuals") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey50", size = 10))

# B: total ROH length, only individuals who carry ROH
carriers <- roh_indiv %>% filter(NSEG > 0)

p_len <- ggplot(carriers, aes(x = super_pop, y = KB / 1000, colour = super_pop)) +
  geom_boxplot(outlier.shape = NA, fill = NA, colour = "grey40", width = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1) +
  scale_colour_manual(values = superpop_colours, guide = "none") +
  labs(title = "Total ROH length (carriers only)",
       x = "Superpopulation", y = "Total ROH length (Mb)") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

# C: histogram of all ROH segment lengths
p_hist <- ggplot(roh_with_pop, aes(x = KB / 1000)) +
  geom_histogram(binwidth = 0.1, boundary = 0.5,
                 fill = "grey40", colour = "white") +
  labs(title = "ROH segment lengths (all populations)",
       subtitle = "Minimum length threshold: 500 kb",
       x = "ROH length (Mb)", y = "Number of segments") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey50", size = 10))

# D: mean number of ROH segments per individual
p_mean <- roh_indiv %>%
  group_by(super_pop) %>%
  summarise(mean_nseg = mean(NSEG), .groups = "drop") %>%
  ggplot(aes(x = super_pop, y = mean_nseg, fill = super_pop)) +
  geom_col(alpha = 0.85) +
  scale_fill_manual(values = superpop_colours, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(title = "Mean ROH segments per individual",
       x = "Superpopulation", y = "Mean number of segments") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"))

combined <- plot_grid(p_prop, p_len, p_hist, p_mean,
                      ncol = 2, labels = c("A", "B", "C", "D"))

ggsave(file.path(FIGS_DIR, "02_roh_analysis.png"),
       combined, width = 12, height = 9, dpi = 300, bg = "white")

cat("ROH plot saved: results/figures/02_roh_analysis.png\n")

# =============================================================================
# Step 5: Summary statistics table
# =============================================================================
cat("[4/4] Computing summary statistics...\n")

summary_table <- roh_indiv %>%
  group_by(super_pop) %>%
  summarise(
    n_individuals    = n(),
    mean_roh_mb      = round(mean(KB) / 1000, 3),
    median_roh_mb    = round(median(KB) / 1000, 3),
    mean_n_segments  = round(mean(NSEG), 1),
    mean_froh        = round(mean(FROH), 5),
    .groups = "drop"
  )

print(summary_table)
write.csv(summary_table,
          file.path("results", "roh_summary_by_superpopulation.csv"),
          row.names = FALSE)

cat("\n============================================\n")
cat("  ROH analysis complete. Output:\n")
cat("  results/figures/02_roh_analysis.png\n")
cat("  results/roh_summary_by_superpopulation.csv\n")
cat("============================================\n")
