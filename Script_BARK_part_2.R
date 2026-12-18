#######################################
# Complete R script for BARK analysis #
#  by A.G. de Brevern - DSIMB - 2026  #
#######################################
# R --no-save                         #
# source("Script_BARK_part_2.R")       #
#######################################

thr_kl <- 1.684211

tdeb <- Sys.time()

# =========================
# Global label definitions
# =========================

conf_levels_raw <- c(
  "Low_complexity_vs_Low_complexity",
  "Low_complexity_vs_Other",
  "Other_vs_Low_complexity",
  "Other_vs_Other"
)

conf_labels_internal <- c(
  "LC_SEG/LC_BARK",
  "LC_SEG/O_BARK",
  "O_SEG/LC_BARK",
  "O_SEG/O_BARK"
)

conf_labels_plot <- c(
  "LC_SEG/LC_BARK" = 'LC[SEG]*"/"*LC[BARK]',
  "LC_SEG/O_BARK"  = 'LC[SEG]*"/"*O[BARK]',
  "O_SEG/LC_BARK"  = 'O[SEG]*"/"*LC[BARK]',
  "O_SEG/O_BARK"   = 'O[SEG]*"/"*O[BARK]'
)

conf_labels_plot_raw <- c(
  "Low_complexity_vs_Low_complexity" = 'LC[SEG]*"/"*LC[BARK]',
  "Low_complexity_vs_Other" = 'LC[SEG]*"/"*O[BARK]',
  "Other_vs_Low_complexity" = 'O[SEG]*"/"*LC[BARK]',
  "Other_vs_Other" = 'O[SEG]*"/"*O[BARK]'
)

apply_conf_labels <- function(x) {
  factor(x, levels = conf_levels_raw, labels = conf_labels_internal)
}

#######################################################################################
### 13 - Amino-acid analysis
#######################################################################################

library(data.table)

t1 <- Sys.time()

# =========================
# 1) Read input file
# =========================
dt <- fread("DATA/08_all_windows_scores.tsv", sep = "\t", header = TRUE)

dt[, window_entropy := as.numeric(window_entropy)]
dt[, window_bark_kl := as.numeric(window_bark_kl)]

dt <- dt[!is.na(window_entropy) & !is.na(window_bark_kl) & !is.na(window_seq)]

# =========================
# 2) Define classes
# =========================
# thr_kl must already be defined, for example:
# thr_kl <- 1.684211

dt[, SEG_classical := ifelse(window_entropy <= 2.5, "Low_complexity", "Other")]
dt[, SEG_bark := ifelse(window_bark_kl >= thr_kl, "Low_complexity", "Other")]

dt[, conf_class := paste(SEG_classical, SEG_bark, sep = "_vs_")]

# =========================
# 3) Count amino acids by class
# =========================
aa_levels <- c("A","R","N","D","C","Q","E","G","H","I",
               "L","K","M","F","P","S","T","W","Y","V")

count_aa_freq <- function(seqs, aa_levels) {
  chars <- unlist(strsplit(seqs, split = ""))
  chars <- chars[chars %in% aa_levels]
  counts <- table(factor(chars, levels = aa_levels))
  data.table(
    amino_acid = aa_levels,
    count = as.integer(counts)
  )
}

aa_by_class <- rbindlist(
  lapply(unique(dt$conf_class), function(cl) {
    tmp <- count_aa_freq(dt[conf_class == cl, window_seq], aa_levels)
    tmp[, conf_class := cl]
    tmp
  }),
  use.names = TRUE
)

setcolorder(aa_by_class, c("conf_class", "amino_acid", "count"))

# =========================
# 4) Wide count table
# =========================
aa_count_wide <- dcast(
  aa_by_class,
  amino_acid ~ conf_class,
  value.var = "count",
  fill = 0
)

# print(aa_count_wide)

# =========================
# 5) Expected Swiss-Prot frequencies
# =========================
expected_dt <- data.table(
  amino_acid = c("A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y"),
  expected_freq = c(
    0.0825, 0.0138, 0.0546, 0.0671, 0.0386,
    0.0707, 0.0227, 0.0590, 0.0579, 0.0964,
    0.0241, 0.0406, 0.0474, 0.0393, 0.0552,
    0.0666, 0.0536, 0.0685, 0.0110, 0.0292
  )
)

# =========================
# 6) Observed / expected
# =========================
aa_obs_exp <- copy(aa_count_wide)

class_cols <- setdiff(names(aa_obs_exp), "amino_acid")

# Convert counts into observed frequencies within each class
for (col in class_cols) {
  aa_obs_exp[[col]] <- aa_obs_exp[[col]] / sum(aa_obs_exp[[col]], na.rm = TRUE)
}

# Merge expected frequencies
aa_obs_exp <- merge(aa_obs_exp, expected_dt, by = "amino_acid")

# Normalize by the expected frequencies
for (col in class_cols) {
  aa_obs_exp[[col]] <- aa_obs_exp[[col]] / aa_obs_exp[["expected_freq"]]
}

# print(aa_obs_exp)

fwrite(aa_count_wide, "RESULTS/13-aa_count_wide.tsv", sep = "\t")
fwrite(aa_obs_exp, "RESULTS/13-aa_observed_over_expected_by_confusion_class.tsv", sep = "\t")

t2 <- Sys.time()
cat("Time for Part 13 - Amino-acid analysis:", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

##########
# 13 v2
##########

library(data.table)
library(ggplot2)

t1 <- Sys.time()

# =========================
# 1) Read data
# =========================
dt <- fread("DATA/08_all_windows_scores.tsv", sep = "\t", header = TRUE)

dt[, window_entropy := as.numeric(window_entropy)]
dt[, window_bark_kl := as.numeric(window_bark_kl)]

dt <- dt[!is.na(window_entropy) & !is.na(window_bark_kl) & !is.na(window_seq)]

# =========================
# 2) Define thresholds
# =========================
# Classical SEG extension threshold
thr_classical <- 2.5

# Percentage selected by the classical SEG extension threshold
pct_low_ext <- 100 * mean(dt$window_entropy <= thr_classical)
cat("Classical SEG extension percentage:", round(pct_low_ext, 4), "%\n")

# UniProt-aware threshold chosen to match the same percentage
thr_kl <- as.numeric(
  quantile(
    dt$window_bark_kl,
    probs = 1 - pct_low_ext / 100,
    na.rm = TRUE,
    type = 7
  )
)

cat("Matching BARK threshold (thr_kl):", thr_kl, "\n")
cat("BARK percentage:", round(100 * mean(dt$window_bark_kl >= thr_kl), 4), "%\n")

# =========================
# 3) Define confusion-table classes
# =========================
dt[, SEG_classical := ifelse(window_entropy <= thr_classical, "Low_complexity", "Other")]
dt[, SEG_uniprot := ifelse(window_bark_kl >= thr_kl, "Low_complexity", "Other")]

dt[, conf_class := paste(SEG_classical, SEG_uniprot, sep = "_vs_")]
dt[, conf_class := apply_conf_labels(conf_class)]

# =========================
# 4) Count amino acids by confusion class
# =========================
aa_levels <- c("A","R","N","D","C","Q","E","G","H","I",
               "L","K","M","F","P","S","T","W","Y","V")

count_aa <- function(seqs, aa_levels) {
  chars <- unlist(strsplit(seqs, split = ""))
  chars <- chars[chars %in% aa_levels]
  counts <- table(factor(chars, levels = aa_levels))
  data.table(
    amino_acid = aa_levels,
    count = as.integer(counts)
  )
}

aa_by_class <- rbindlist(
  lapply(levels(dt$conf_class), function(cl) {
    tmp <- count_aa(dt[conf_class == cl, window_seq], aa_levels)
    tmp[, conf_class := cl]
    tmp
  }),
  use.names = TRUE
)

setcolorder(aa_by_class, c("conf_class", "amino_acid", "count"))

# =========================
# 5) Wide count table
# =========================
aa_count_wide <- dcast(
  aa_by_class,
  amino_acid ~ conf_class,
  value.var = "count",
  fill = 0
)

# print(aa_count_wide)
fwrite(aa_count_wide, "RESULTS/13b-aa_count_wide.tsv", sep = "\t")

# =========================
# 6) Expected Swiss-Prot frequencies
# =========================
expected_dt <- data.table(
  amino_acid = c("A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y"),
  expected_freq = c(
    0.0825, 0.0138, 0.0546, 0.0671, 0.0386,
    0.0707, 0.0227, 0.0590, 0.0579, 0.0964,
    0.0241, 0.0406, 0.0474, 0.0393, 0.0552,
    0.0666, 0.0536, 0.0685, 0.0110, 0.0292
  )
)

# =========================
# 7) Observed / expected
# =========================
aa_obs_exp <- copy(aa_count_wide)

class_cols <- setdiff(names(aa_obs_exp), "amino_acid")

# Convert counts to observed frequencies within each class
for (col in class_cols) {
  aa_obs_exp[[col]] <- aa_obs_exp[[col]] / sum(aa_obs_exp[[col]], na.rm = TRUE)
}

# Merge expected frequencies
aa_obs_exp <- merge(aa_obs_exp, expected_dt, by = "amino_acid")

# Observed / expected
for (col in class_cols) {
  aa_obs_exp[[col]] <- aa_obs_exp[[col]] / aa_obs_exp[["expected_freq"]]
}

# print(aa_obs_exp)
fwrite(aa_obs_exp, "RESULTS/13b-aa_observed_over_expected_by_confusion_class.tsv", sep = "\t")

# =========================
# 8) Prepare plot table
# =========================
plot_dt <- melt(
  aa_obs_exp[, c("amino_acid", class_cols), with = FALSE],
  id.vars = "amino_acid",
  variable.name = "conf_class",
  value.name = "obs_over_exp"
)

plot_dt[, log2_obs_over_exp := log2(obs_over_exp)]

aa_order <- c("A","R","N","D","C","Q","E","G","H","I",
              "L","K","M","F","P","S","T","W","Y","V")

plot_dt[, amino_acid := factor(amino_acid, levels = aa_order)]
plot_dt[, conf_class := factor(conf_class, levels = conf_labels_internal)]

# =========================
# 9) Heatmap plot
# =========================
p <- ggplot(plot_dt, aes(x = conf_class, y = amino_acid, fill = log2_obs_over_exp)) +
  geom_tile(color = "black", linewidth = 0.2) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    name = "log2(O/E)"
  ) +
  scale_x_discrete(
    labels = function(x) parse(text = unname(conf_labels_plot[x]))
  ) +
  theme_classic() +
  labs(
    x = "Confusion-table class",
    y = "Amino acid",
    title = "Amino-acid enrichment by SEG confusion-table class"
  ) +
  theme(
    axis.text.x = element_text(size = 8, angle = 45, hjust = 1, vjust = 1),
    axis.title.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(size = 11)
  )

# print(p)

# =========================
# 10) Save plot
# =========================
ggsave(
  filename = "FIGURES/Plot_013b-aa_log2_observed_expected_heatmap.pdf",
  plot = p,
  width = 8,
  height = 6,
  units = "in"
)

t2 <- Sys.time()
cat("Time for Part 13 - Amino-acid analysis (part 2):", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

##########
# 13 v3
##########

library(data.table)
library(ggplot2)

t1 <- Sys.time()

# =========================
# 1) Read data
# =========================
dt <- fread("DATA/08_all_windows_scores.tsv", sep = "\t", header = TRUE)

dt[, window_entropy := as.numeric(window_entropy)]
dt[, window_bark_kl := as.numeric(window_bark_kl)]

dt <- dt[!is.na(window_entropy) & !is.na(window_bark_kl) & !is.na(window_seq)]

# =========================
# 2) Define thresholds
# =========================
# Classical SEG extension threshold
thr_classical <- 2.5

# Percentage selected by the classical SEG extension threshold
pct_low_ext <- 100 * mean(dt$window_entropy <= thr_classical)
cat("Classical SEG extension percentage:", round(pct_low_ext, 4), "%\n")

# UniProt-aware threshold chosen to match the same percentage
thr_kl <- as.numeric(
  quantile(
    dt$window_bark_kl,
    probs = 1 - pct_low_ext / 100,
    na.rm = TRUE,
    type = 7
  )
)

cat("Matching BARK threshold (thr_kl):", thr_kl, "\n")
cat("BARK percentage:", round(100 * mean(dt$window_bark_kl >= thr_kl), 4), "%\n")

# =========================
# 3) Define confusion-table classes
# =========================
dt[, SEG_classical := ifelse(window_entropy <= thr_classical, "Low_complexity", "Other")]
dt[, SEG_uniprot := ifelse(window_bark_kl >= thr_kl, "Low_complexity", "Other")]

dt[, conf_class := paste(SEG_classical, SEG_uniprot, sep = "_vs_")]
dt[, conf_class := apply_conf_labels(conf_class)]

# =========================
# 4) Count amino acids by confusion class
# =========================
aa_levels <- c("A","R","N","D","C","Q","E","G","H","I",
               "L","K","M","F","P","S","T","W","Y","V")

count_aa <- function(seqs, aa_levels) {
  chars <- unlist(strsplit(seqs, split = ""))
  chars <- chars[chars %in% aa_levels]
  counts <- table(factor(chars, levels = aa_levels))
  data.table(
    amino_acid = aa_levels,
    count = as.integer(counts)
  )
}

aa_by_class <- rbindlist(
  lapply(levels(dt$conf_class), function(cl) {
    tmp <- count_aa(dt[conf_class == cl, window_seq], aa_levels)
    tmp[, conf_class := cl]
    tmp
  }),
  use.names = TRUE
)

setcolorder(aa_by_class, c("conf_class", "amino_acid", "count"))

# =========================
# 5) Wide count table
# =========================
aa_count_wide <- dcast(
  aa_by_class,
  amino_acid ~ conf_class,
  value.var = "count",
  fill = 0
)

# print(aa_count_wide)
fwrite(aa_count_wide, "RESULTS/13c-aa_count_wide.tsv", sep = "\t")

# =========================
# 6) Expected Swiss-Prot frequencies
# =========================
expected_dt <- data.table(
  amino_acid = c("A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y"),
  expected_freq = c(
    0.0825, 0.0138, 0.0546, 0.0671, 0.0386,
    0.0707, 0.0227, 0.0590, 0.0579, 0.0964,
    0.0241, 0.0406, 0.0474, 0.0393, 0.0552,
    0.0666, 0.0536, 0.0685, 0.0110, 0.0292
  )
)

# =========================
# 7) Observed / expected
# =========================
aa_obs_exp <- copy(aa_count_wide)

class_cols <- setdiff(names(aa_obs_exp), "amino_acid")

for (col in class_cols) {
  aa_obs_exp[[col]] <- aa_obs_exp[[col]] / sum(aa_obs_exp[[col]], na.rm = TRUE)
}

aa_obs_exp <- merge(aa_obs_exp, expected_dt, by = "amino_acid")

for (col in class_cols) {
  aa_obs_exp[[col]] <- aa_obs_exp[[col]] / aa_obs_exp[["expected_freq"]]
}

# print(aa_obs_exp)
fwrite(aa_obs_exp, "RESULTS/13c-aa_observed_over_expected_by_confusion_class.tsv", sep = "\t")

# =========================
# 8) Prepare plot table
# =========================
plot_dt <- melt(
  aa_obs_exp[, c("amino_acid", class_cols), with = FALSE],
  id.vars = "amino_acid",
  variable.name = "conf_class",
  value.name = "obs_over_exp"
)

plot_dt[, log2_obs_over_exp := log2(obs_over_exp)]
plot_dt[, label_value := sprintf("%.2f", log2_obs_over_exp)]

aa_order <- c("A","R","N","D","C","Q","E","G","H","I",
              "L","K","M","F","P","S","T","W","Y","V")

plot_dt[, amino_acid := factor(amino_acid, levels = aa_order)]
plot_dt[, conf_class := factor(conf_class, levels = conf_labels_internal)]

# Optional: choose text color depending on the background intensity
plot_dt[, text_col := ifelse(abs(log2_obs_over_exp) > 1, "white", "black")]

# =========================
# 9) Heatmap plot with values
# =========================
p <- ggplot(plot_dt, aes(x = conf_class, y = amino_acid, fill = log2_obs_over_exp)) +
  geom_tile(color = "black", linewidth = 0.2) +
  geom_text(aes(label = label_value, color = text_col), size = 3) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    name = "log2(O/E)"
  ) +
  scale_x_discrete(
    labels = function(x) parse(text = unname(conf_labels_plot[x]))
  ) +
  theme_classic() +
  labs(
    x = "Confusion-table class",
    y = "Amino acid",
    title = "Amino-acid enrichment by SEG confusion-table class"
  ) +
  theme(
    axis.text.x = element_text(size = 8, angle = 45, hjust = 1, vjust = 1),
    axis.title.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(size = 11),
    legend.position = "right"
  )

# print(p)

# =========================
# 10) Save plot
# =========================
ggsave(
  filename = "FIGURES/13c-aa_log2_observed_expected_heatmap_with_values.pdf",
  plot = p,
  width = 8,
  height = 6,
  units = "in"
)

t2 <- Sys.time()
cat("Time for Part 13 - Amino-acid analysis (part 3):", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

##############################
# v4 - final main figure
##############################

library(data.table)
library(ggplot2)

t1 <- Sys.time()

# =========================
# 1) Read data
# =========================
dt <- fread("DATA/08_all_windows_scores.tsv", sep = "\t", header = TRUE)

dt[, window_entropy := as.numeric(window_entropy)]
dt[, window_bark_kl := as.numeric(window_bark_kl)]

dt <- dt[!is.na(window_entropy) & !is.na(window_bark_kl) & !is.na(window_seq)]

# =========================
# 2) Thresholds
# =========================
# Classical SEG extension threshold
thr_classical <- 2.5

# Percentage selected by the classical SEG extension threshold
pct_low_ext <- 100 * mean(dt$window_entropy <= thr_classical)
cat("Classical SEG extension percentage:", round(pct_low_ext, 4), "%\n")

# UniProt-aware threshold chosen to match the same percentage
thr_kl <- as.numeric(
  quantile(
    dt$window_bark_kl,
    probs = 1 - pct_low_ext / 100,
    na.rm = TRUE,
    type = 7
  )
)

cat("Matching BARK threshold (thr_kl):", thr_kl, "\n")
cat("BARK percentage:", round(100 * mean(dt$window_bark_kl >= thr_kl), 4), "%\n")

# =========================
# 3) Define confusion-table classes
# =========================
dt[, SEG_classical := ifelse(window_entropy <= thr_classical, "Low_complexity", "Other")]
dt[, SEG_uniprot := ifelse(window_bark_kl >= thr_kl, "Low_complexity", "Other")]

dt[, conf_class := paste(SEG_classical, SEG_uniprot, sep = "_vs_")]
dt[, conf_class := apply_conf_labels(conf_class)]

# =========================
# 4) Amino-acid alphabet
# =========================
aa_levels <- c("A","R","N","D","C","Q","E","G","H","I",
               "L","K","M","F","P","S","T","W","Y","V")

count_aa <- function(seqs, aa_levels) {
  chars <- unlist(strsplit(seqs, split = ""))
  chars <- chars[chars %in% aa_levels]
  counts <- table(factor(chars, levels = aa_levels))
  data.table(
    amino_acid = aa_levels,
    count = as.integer(counts)
  )
}

# =========================
# 5) Global expected frequencies from all 12-aa windows
# =========================
aa_expected <- count_aa(dt$window_seq, aa_levels)
aa_expected[, expected_freq := count / sum(count)]

# cat("\nExpected amino-acid frequencies from all 12-aa windows:\n")
# print(aa_expected[, .(amino_acid, expected_freq)])

fwrite(
  aa_expected[, .(amino_acid, expected_freq)],
  "RESULTS/13d-aa_expected_freq_from_all_12mer_windows.tsv",
  sep = "\t"
)

# =========================
# 6) Count amino acids by confusion class
# =========================
aa_by_class <- rbindlist(
  lapply(levels(dt$conf_class), function(cl) {
    tmp <- count_aa(dt[conf_class == cl, window_seq], aa_levels)
    tmp[, conf_class := cl]
    tmp
  }),
  use.names = TRUE
)

setcolorder(aa_by_class, c("conf_class", "amino_acid", "count"))

# Wide count table
aa_count_wide <- dcast(
  aa_by_class,
  amino_acid ~ conf_class,
  value.var = "count",
  fill = 0
)

# print(aa_count_wide)
fwrite(aa_count_wide, "RESULTS/13d-aa_count_wide.tsv", sep = "\t")

# =========================
# 7) Observed / expected using the all-12mer background
# =========================
aa_obs_exp <- copy(aa_count_wide)

class_cols <- setdiff(names(aa_obs_exp), "amino_acid")

# Convert counts to observed frequencies within each class
for (col in class_cols) {
  aa_obs_exp[[col]] <- aa_obs_exp[[col]] / sum(aa_obs_exp[[col]], na.rm = TRUE)
}

# Merge expected frequencies from all windows
aa_obs_exp <- merge(
  aa_obs_exp,
  aa_expected[, .(amino_acid, expected_freq)],
  by = "amino_acid"
)

# Observed / expected
for (col in class_cols) {
  aa_obs_exp[[col]] <- aa_obs_exp[[col]] / aa_obs_exp[["expected_freq"]]
}

# print(aa_obs_exp)
fwrite(aa_obs_exp, "RESULTS/13d-aa_observed_over_expected_by_confusion_class_12mer_background.tsv", sep = "\t")

# Optional log2 table
aa_log2_oe <- copy(aa_obs_exp)
for (col in class_cols) {
  aa_log2_oe[[col]] <- log2(aa_log2_oe[[col]])
}
fwrite(aa_log2_oe, "RESULTS/13d-aa_log2_observed_over_expected_by_confusion_class_12mer_background.tsv", sep = "\t")

# =========================
# 8) Prepare plot table
# =========================
plot_dt <- melt(
  aa_obs_exp[, c("amino_acid", class_cols), with = FALSE],
  id.vars = "amino_acid",
  variable.name = "conf_class",
  value.name = "obs_over_exp"
)

plot_dt[, log2_obs_over_exp := log2(obs_over_exp)]
plot_dt[, label_value := sprintf("%.2f", obs_over_exp)]

aa_order <- c("A","R","N","D","C","Q","E","G","H","I",
              "L","K","M","F","P","S","T","W","Y","V")

plot_dt[, amino_acid := factor(amino_acid, levels = aa_order)]
plot_dt[, conf_class := factor(conf_class, levels = conf_labels_internal)]

# Text color depending on the background intensity
plot_dt[, text_col := ifelse(abs(log2_obs_over_exp) > 0.7, "white", "black")]

# =========================
# 9) Heatmap plot
# =========================
p <- ggplot(plot_dt, aes(x = conf_class, y = amino_acid, fill = log2_obs_over_exp)) +
  geom_tile(color = "black", linewidth = 0.2) +
  geom_text(aes(label = label_value, color = text_col), size = 3) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    name = "log2(O/E)"
  ) +
  scale_x_discrete(
    labels = function(x) parse(text = unname(conf_labels_plot[x]))
  ) +
  theme_classic() +
  labs(
    x = "Confusion-table class",
    y = "Amino acid",
    title = "Amino-acid enrichment using all 12-aa windows as background"
  ) +
  theme(
    axis.text.x = element_text(size = 8, angle = 45, hjust = 1, vjust = 1),
    axis.title.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(size = 11),
    legend.position = "right"
  )

# print(p)

ggsave(
  filename = "FIGURES/Plot_013d-aa_log2_observed_expected_heatmap_12mer_background_with_values-FIGURE-X2.pdf",
  plot = p,
  width = 8,
  height = 6,
  units = "in"
)

t2 <- Sys.time()
cat("Time for Part 13 - Amino-acid analysis (part 4 - final figure):", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")


#######################################################################################
# 14 - Correlation between the 4 classes
#######################################################################################

library(data.table)

t1 <- Sys.time()

# aa_obs_exp should contain:
# amino_acid | LC_SEG/LC_BARK | LC_SEG/O_BARK | O_SEG/LC_BARK | O_SEG/O_BARK | expected_freq

class_cols <- setdiff(names(aa_obs_exp), c("amino_acid", "expected_freq"))

# Build the log2(O/E) matrix
mat <- as.matrix(aa_obs_exp[, ..class_cols])
mat_log2 <- log2(mat)

# 4 x 4 correlation tables
cor_pearson <- cor(mat_log2, method = "pearson", use = "complete.obs")
cor_spearman <- cor(mat_log2, method = "spearman", use = "complete.obs")

# print(cor_pearson)
# print(cor_spearman)

fwrite(as.data.table(cor_pearson, keep.rownames = "class"),
       "RESULTS/14-correlation_4x4_pearson.tsv", sep = "\t")
fwrite(as.data.table(cor_spearman, keep.rownames = "class"),
       "RESULTS/14-correlation_4x4_spearman.tsv", sep = "\t")

library(data.table)

aa_obs_exp <- fread("RESULTS/13d-aa_observed_over_expected_by_confusion_class_12mer_background.tsv")

# Harmonize any older labels if present
if ("LC_{SEG}/LC_{BARK}" %in% names(aa_obs_exp)) setnames(aa_obs_exp, "LC_{SEG}/LC_{BARK}", "LC_SEG/LC_BARK")
if ("LC_{SEG}/O_{BARK}" %in% names(aa_obs_exp)) setnames(aa_obs_exp, "LC_{SEG}/O_{BARK}", "LC_SEG/O_BARK")
if ("O_S{EG}/LC_{BARK}" %in% names(aa_obs_exp)) setnames(aa_obs_exp, "O_S{EG}/LC_{BARK}", "O_SEG/LC_BARK")
if ("O_{SEG}/O_{BARK}" %in% names(aa_obs_exp)) setnames(aa_obs_exp, "O_{SEG}/O_{BARK}", "O_SEG/O_BARK")

class_cols <- setdiff(names(aa_obs_exp), c("amino_acid", "expected_freq"))

mat <- as.matrix(aa_obs_exp[, ..class_cols])
mat_log2 <- log2(mat)

cor_pearson <- cor(mat_log2, method = "pearson", use = "complete.obs")
cor_spearman <- cor(mat_log2, method = "spearman", use = "complete.obs")

# print(cor_pearson)
# print(cor_spearman)

t2 <- Sys.time()
cat("Time for Part 14 - Correlation between the 4 classes:", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

#######################################################################################
# 15 - Hierarchical clustering
#######################################################################################
#######################################################################################
# 15 - hierarchical clustering
#######################################################################################

library(data.table)

t1 <- Sys.time()

# Internal class names, same as Figure 13
conf_labels_internal <- c(
  "LC_SEG/LC_BARK",
  "LC_SEG/O_BARK",
  "O_SEG/LC_BARK",
  "O_SEG/O_BARK"
)

# Harmonize old names if still present
setnames(
  aa_obs_exp,
  old = c("LC_{SEG}/LC_{BARK}", "LC_{SEG}/O_{BARK}", "O_S{EG}/LC_{BARK}", "O_{SEG}/O_{BARK}"),
  new = c("LC_SEG/LC_BARK", "LC_SEG/O_BARK", "O_SEG/LC_BARK", "O_SEG/O_BARK"),
  skip_absent = TRUE
)

class_cols <- setdiff(names(aa_obs_exp), c("amino_acid", "expected_freq"))
class_cols <- conf_labels_internal[conf_labels_internal %in% class_cols]

# Matrix: rows = amino acids, columns = classes
mat <- as.matrix(aa_obs_exp[, ..class_cols])

# Use log2(O/E)
mat_log2 <- log2(mat)

# Correlation between class profiles
cor_mat <- cor(mat_log2, method = "pearson", use = "complete.obs")

# Distance = 1 - correlation
dist_mat <- as.dist(1 - cor_mat)

# Hierarchical clustering
hc <- hclust(dist_mat, method = "average")

# True plotmath expressions, identical in meaning to Figure 13
label_expr_map <- list(
  "LC_SEG/LC_BARK" = expression(LC[SEG] / LC[BARK])[[1]],
  "LC_SEG/O_BARK"  = expression(LC[SEG] / O[BARK])[[1]],
  "O_SEG/LC_BARK"  = expression(O[SEG] / LC[BARK])[[1]],
  "O_SEG/O_BARK"   = expression(O[SEG] / O[BARK])[[1]]
)

# Reorder labels according to the dendrogram leaves
lab_expr <- as.expression(label_expr_map[hc$labels[hc$order]])

# Save dendrogram to PDF
cairo_pdf("FIGURES/Plot_015-hclust.pdf", width = 8, height = 6)

op <- par(mar = c(8, 4, 4, 2) + 0.1)

plot(
  hc,
  labels = FALSE,
  main = "Hierarchical clustering of the 4 confusion classes",
  xlab = "",
  sub = "",
  hang = -1
)

usr <- par("usr")
y_text <- usr[3] - 0.04 * (usr[4] - usr[3])

text(
  x = seq_along(hc$order),
  y = rep(y_text, length(hc$order)),
  labels = lab_expr,
  srt = 45,
  adj = 1,
  xpd = TRUE,
  cex = 0.9
)

par(op)
dev.off()

t2 <- Sys.time()
cat("Time for Part 15. hclust :", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

#######################################################################################
# 16 - Final additional analyses
#######################################################################################

library(data.table)

t1 <- Sys.time()

# =========================
# 1) Read input file
# =========================
dt <- fread("DATA/08_all_windows_scores.tsv", sep = "\t", header = TRUE)

dt[, window_entropy := as.numeric(window_entropy)]
dt[, window_bark_kl := as.numeric(window_bark_kl)]

dt <- dt[!is.na(window_entropy) & !is.na(window_bark_kl) & !is.na(window_seq)]

# =========================
# 2) Define classes
# =========================
dt[, SEG_classical := ifelse(window_entropy <= 2.5, "Low_complexity", "Other")]
dt[, SEG_uniprot := ifelse(window_bark_kl >= thr_kl, "Low_complexity", "Other")]

dt[, conf_class := paste(SEG_classical, SEG_uniprot, sep = "_vs_")]

# =========================
# 3) Count amino acids by class
# =========================
aa_levels <- c("A","R","N","D","C","Q","E","G","H","I",
               "L","K","M","F","P","S","T","W","Y","V")

count_aa_freq <- function(seqs, aa_levels) {
  chars <- unlist(strsplit(seqs, split = ""))
  chars <- chars[chars %in% aa_levels]
  counts <- table(factor(chars, levels = aa_levels))
  data.table(
    amino_acid = aa_levels,
    count = as.integer(counts)
  )
}

aa_by_class <- rbindlist(
  lapply(unique(dt$conf_class), function(cl) {
    tmp <- count_aa_freq(dt[conf_class == cl, window_seq], aa_levels)
    tmp[, conf_class := cl]
    tmp
  }),
  use.names = TRUE
)

setcolorder(aa_by_class, c("conf_class", "amino_acid", "count"))

# =========================
# 4) Wide count table
# =========================
aa_count_wide <- dcast(
  aa_by_class,
  amino_acid ~ conf_class,
  value.var = "count",
  fill = 0
)

print(aa_count_wide)

# =========================
# 5) Expected Swiss-Prot frequencies
# =========================
expected_dt <- data.table(
  amino_acid = c("A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y"),
  expected_freq = c(
    0.0825, 0.0138, 0.0546, 0.0671, 0.0386,
    0.0707, 0.0227, 0.0590, 0.0579, 0.0964,
    0.0241, 0.0406, 0.0474, 0.0393, 0.0552,
    0.0666, 0.0536, 0.0685, 0.0110, 0.0292
  )
)

# =========================
# 6) Observed / expected
# =========================
aa_obs_exp <- copy(aa_count_wide)

class_cols <- setdiff(names(aa_obs_exp), "amino_acid")

# Convert counts into observed frequencies by class
for (col in class_cols) {
  aa_obs_exp[[col]] <- aa_obs_exp[[col]] / sum(aa_obs_exp[[col]], na.rm = TRUE)
}

# Merge expected frequencies
aa_obs_exp <- merge(aa_obs_exp, expected_dt, by = "amino_acid")

# Normalize by the expected frequencies
for (col in class_cols) {
  aa_obs_exp[[col]] <- aa_obs_exp[[col]] / aa_obs_exp[["expected_freq"]]
}

# print(aa_obs_exp)

fwrite(aa_count_wide, "RESULTS/16-aa_count_wide.tsv", sep = "\t")
fwrite(aa_obs_exp, "RESULTS/16-aa_observed_over_expected_by_confusion_class.tsv", sep = "\t")

####################

library(data.table)
library(ggplot2)

# aa_obs_exp should contain:
# amino_acid | class1 | class2 | class3 | class4 | expected_freq

class_cols <- setdiff(names(aa_obs_exp), c("amino_acid", "expected_freq"))

plot_dt <- melt(
  aa_obs_exp[, c("amino_acid", class_cols), with = FALSE],
  id.vars = "amino_acid",
  variable.name = "conf_class",
  value.name = "obs_over_exp"
)

# Optional: log2 scale, usually easier to read
plot_dt[, log2_obs_over_exp := log2(obs_over_exp)]

aa_order <- c("A","R","N","D","C","Q","E","G","H","I",
              "L","K","M","F","P","S","T","W","Y","V")

plot_dt[, amino_acid := factor(amino_acid, levels = aa_order)]
plot_dt[, conf_class := factor(conf_class, levels = conf_levels_raw)]

p <- ggplot(plot_dt, aes(x = conf_class, y = amino_acid, fill = log2_obs_over_exp)) +
  geom_tile(color = "black", linewidth = 0.2) +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    name = "log2(O/E)"
  ) +
  scale_x_discrete(
    labels = function(x) parse(text = unname(conf_labels_plot_raw[x]))
  ) +
  theme_classic() +
  xlab("Confusion-table class") +
  ylab("Amino acid") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
  )

# print(p)

ggsave(
  "FIGURES/Plot_016-aa_log2_observed_expected_heatmap.pdf",
  plot = p,
  width = 8,
  height = 6
)

######################################################

t2 <- Sys.time()
cat("Time for Part 16 - Final additional analyses:", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")


tfin <- Sys.time()
cat("Script BARK part 2 completed in", round(as.numeric(difftime(tfin, tdeb, units = "secs")), 1), "seconds\n")
