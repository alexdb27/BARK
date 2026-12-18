#######################################
# complete script R for BARK Analysis #
#  by A.G. de Brevern - DSIMB - 2026  #
#######################################
# R --no-save                         #
# source("Script_BARK_part_1.R")      #
#######################################

tdeb <- Sys.time()
library(data.table)

# seq_id  seq_length      global_entropy  global_complexity       global_bark_kl  window_start    window_end      window_seq      window_entropy  window_complexity window_bark_kl  score_mode      window_active_score

dt <- fread(
  "DATA/08_all_windows_scores.tsv",
  sep = "\t",
  header = TRUE,
  select = c(
    "seq_id",
    "window_start",
    "window_end",
    "window_seq",
    "window_entropy",
    "window_complexity",
    "window_bark_kl"
  )
)

# str(dt)
# summary(dt)

#############################################################################################################################################

dt[, classical_SEG := as.numeric(window_entropy)]
dt[, classical_complexity := as.numeric(window_complexity)]
dt[, bark_ := as.numeric(window_bark_kl)]

#####################################################################################################################################
### 1. Correlations 
#####################################################################################################################################

t1 <- Sys.time()

pearson_r <- cor(
  dt$classical_SEG,
  dt$bark_,
  method = "pearson",
  use = "complete.obs"
)

spearman_rho <- cor(
  dt$classical_SEG,
  dt$bark_,
  method = "spearman",
  use = "complete.obs"
)

report_lines <- c(
  "Correlation analysis between classical SEG and BARK",
  "--------------------------------------------------",
  "",
  paste0(
    "The Pearson correlation coefficient between the classical SEG (entropy score) and ",
    "the BARK (KL-based score) was ", sprintf("%.6f", pearson_r), ", indicating the strength and direction of their linear association. ",
    "The corresponding Spearman correlation coefficient was ", sprintf("%.6f", spearman_rho), ", reflecting the strength and direction of their rank-based monotonic association."
  )
)

# Write report to file
if (!dir.exists("RESULTS")) dir.create("RESULTS", recursive = TRUE)
writeLines(report_lines, con = "RESULTS/01-correlation_classical_SEG_vs_BARK.txt")

# Also print to console
# cat(paste(report_lines, collapse = "\n"), "\n")

t2 <- Sys.time()
cat("Time for Part 1. Correlations :", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

#####################################################################################################################################
### 2. Scatter plots
#####################################################################################################################################

t1 <- Sys.time()

library(ggplot2)

p001<-ggplot(dt, aes(x = classical_SEG, y = bark_)) +
  geom_point(alpha = 0.1, size = 0.4) +
  theme_classic() +
  xlab("SEG values") +
  ylab("BARK values") 

	ggsave(
	  "FIGURES/Plot_01.pdf",
	  plot = p001,
	  width = 7,
	  height = 5,
	  units = "in",
	  device = "pdf"
	)

############
# v2
############
	
p002<-ggplot(dt, aes(x = classical_SEG, y = bark_)) +
	  geom_point(size = 2) +
	  theme_classic(base_size = 12) +
  	xlab("SEG values") +
  	ylab("BARK values") 

ggsave(
	  "FIGURES/Plot_02.pdf",
	  plot = p002,
	  width = 7,
	  height = 5,
	  units = "in",
	  device = "pdf"
	)

# If there are too many points, use a 2D density/bin plot instead:

p003<-ggplot(dt, aes(x = classical_SEG, y = bark_)) +
  geom_bin2d() +
  theme_classic() +
  xlab("SEG values") +
  ylab("BARK values") 
	
ggsave(
	  "FIGURES/Plot_03.pdf",
	  plot = p003,
	  width = 7,
	  height = 5,
	  units = "in",
	  device = "pdf"
	)
	
library(ggplot2)

p003b <- ggplot(dt, aes(x = classical_SEG, y = bark_)) +
	  geom_bin2d(bins = 30) +   #  bins 
	  theme_classic() +
	  xlab("SEG values") +
	  ylab("BARK values") +
	  scale_fill_gradientn(
	    colours = c("lightblue", "blue", "purple", "yellow", "orange", "red"),
	    name = "Count"
	  )

ggsave(
	  "FIGURES/Plot_03b.pdf",
	  plot = p003b,
	  width = 7,
	  height = 5,
	  units = "in",
	  device = "pdf"
	)

t2 <- Sys.time()
cat("Time for Part 2. Scatter plots :", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

#####################################################################################################################################
### 3 to 6. Distribution of both scores
#####################################################################################################################################

t1 <- Sys.time()

p004<-ggplot(dt, aes(x = classical_SEG)) +
	  geom_histogram(bins = 100) +
	  theme_classic() +
	  xlab("SEG values")

ggsave(
		  "FIGURES/Plot_04.pdf",
		  plot = p004,
		  width = 7,
		  height = 5,
		  units = "in",
		  device = "pdf"
		)

p005<-ggplot(dt, aes(x = bark_)) +
	  geom_histogram(bins = 100) +
	  theme_classic() +
	  xlab("BARK values")
	
ggsave(
		  "FIGURES/Plot_05.pdf",
		  plot = p005,
		  width = 7,
		  height = 5,
		  units = "in",
		  device = "pdf"
		)
	
#	Important interpretation
#
#	These two scores do not vary in the same direction:
#
#	classical SEG entropy: lower value means more low-complexity
#	BARK (KL based on) : higher value means composition is more biased relative to Swiss-Prot background
#
#	So a low-complexity 12-mer is often expected to have:
#
#	low entropy
#	high KL divergence
#
#	That means you may see a negative correlation between window_entropy and window_bark_kl.
#
#	To visualize that directly:
	
p006<-ggplot(dt, aes(x = classical_SEG, y = bark_)) +
		  geom_point(alpha = 0.05, size = 0.3) +
		  geom_smooth(method = "lm", se = FALSE) +
		  theme_classic() +
		  xlab("SEG values") +
		  ylab("BARK values")	
	
ggsave(
			  "FIGURES/Plot_06.pdf",
			  plot = p006,
			  width = 7,
			  height = 5,
			  units = "in",
			  device = "pdf"
			)

t2 <- Sys.time()
cat("Time for Parts 3 to 6. Distribution of both scores :", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

##############################################################################################################
### 7 - a nice composite Figure
##############################################################################################################

t1 <- Sys.time()

library(ggplot2)
library(patchwork)
library(scales)
library(grid)

# Common limits
xlim_seg  <- range(dt$classical_SEG, na.rm = TRUE)
ylim_bark <- range(dt$bark_, na.rm = TRUE)

############################
# Main plot: central panel
############################

p003b_main <- ggplot(dt, aes(x = classical_SEG, y = bark_)) +
  geom_bin2d(bins = 30) +
  theme_classic(base_size = 12) +
  xlab("SEG values") +
  ylab("BARK values") +
  scale_fill_gradientn(
    colours = c("lightblue", "blue", "purple", "yellow", "orange", "red"),
    name = "Count"
  ) +
  coord_cartesian(xlim = xlim_seg, ylim = ylim_bark) +
  theme(
    plot.margin = margin(0, 0, 0, 0),

    # Legend inside the empty upper-right corner
    legend.position = c(0.97, 0.97),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = alpha("white", 0.80), colour = "grey60"),
    legend.key.height = unit(0.35, "cm"),
    legend.key.width  = unit(0.45, "cm"),
    legend.title = element_text(size = 10),
    legend.text  = element_text(size = 8)
  )

############################
# Top marginal: SEG values
############################

p004_top <- ggplot(dt, aes(x = classical_SEG)) +
  geom_histogram(bins = 100, fill = "blue", colour = "blue4", linewidth = 0.2) +
  theme_classic(base_size = 12) +
  coord_cartesian(xlim = xlim_seg) +
  xlab(NULL) +
  ylab("Count") +
  theme(
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin  = margin(5.5, 0, 0, 0)
  )

############################
# Right marginal: BARK values
############################

p005_right <- ggplot(dt, aes(x = bark_)) +
  geom_histogram(bins = 100, fill = "blue", colour = "blue4", linewidth = 0.2) +
  theme_classic(base_size = 12) +
  coord_flip(xlim = ylim_bark) +
  xlab(NULL) +
  ylab("Count") +

  # BARK values axis: fewer labels
  scale_x_continuous(
    breaks = pretty_breaks(n = 4),
    labels = label_number(accuracy = 0.1)
  ) +

  # Count axis: fewer labels, shorter format
  scale_y_continuous(
    breaks = pretty_breaks(n = 3),
    labels = label_number(big.mark = " ", accuracy = 1)
  ) +

  theme(
    plot.margin = margin(0, 5.5, 0, 0),
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(size = 8),
    axis.ticks.y = element_line(),
    axis.ticks.x = element_line()
  )

############################
# Composite layout
############################

top_row <- p004_top + plot_spacer() +
  plot_layout(widths = c(4, 1.2))

bottom_row <- p003b_main + p005_right +
  plot_layout(widths = c(4, 1.2))

p007 <- top_row / bottom_row +
  plot_layout(heights = c(1.2, 4))

ggsave(
  "FIGURES/Plot_07_composite-FIGURE-X1.pdf",
  plot = p007,
  width = 9,
  height = 7,
  units = "in",
  device = cairo_pdf
)

t2 <- Sys.time()
cat("Time for Part 7 - a nice composite Figure :", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

##############################################################################################################
### 8 - Focuss low complexity
##############################################################################################################

t1 <- Sys.time()

dt[, is_low_complexity_trigger := !is.na(window_entropy) & window_entropy <= 2.2]
dt[, is_low_complexity_extension := !is.na(window_entropy) & window_entropy <= 2.5]

table(dt$is_low_complexity_trigger, useNA = "ifany")
table(dt$is_low_complexity_extension, useNA = "ifany")

lowc <- dt[!is.na(window_entropy)][order(window_entropy)]
head(lowc[, .(seq_id, window_start, window_end, window_seq, window_entropy)], 20)

dt[, classical_SEG_low_complexity := !is.na(window_entropy) & window_entropy <= 2.2]


library(data.table)
library(ggplot2)

dt <- fread("DATA/08_all_windows_scores.tsv", sep = "\t", header = TRUE)

dt[, window_entropy := as.numeric(window_entropy)]
dt[, window_bark_kl := as.numeric(window_bark_kl)]

# Classical SEG low-complexity windows only
dt_low <- dt[!is.na(window_entropy) &
             !is.na(window_bark_kl) &
             window_entropy <= 2.2]

p008a <- ggplot(dt_low, aes(x = window_entropy, y = window_bark_kl)) +
  geom_bin2d(bins = 120) +
  theme_classic() +
  xlab("SEG values (low-complexity windows only)") +
  ylab("BARK values")

ggsave(
	  "FIGURES/Plot_08a.pdf",
	  plot = p008a,
	  width = 9,
	  height = 7,
	  units = "in",
	  device = cairo_pdf
	)

# extended SEG low-complexity 

dt_low <- dt[!is.na(window_entropy) &
             !is.na(window_bark_kl) &
             window_entropy <= 2.5]

p008b <- ggplot(dt_low, aes(x = window_entropy, y = window_bark_kl)) +
						   geom_bin2d(bins = 120) +
						   theme_classic() +
						   xlab("SEG values (low-complexity windows only)") +
						   ylab("BARK values")

ggsave(
	  "FIGURES/Plot_08b.pdf",
	  plot = p008b,
	  width = 9,
	  height = 7,
	  units = "in",
	  device = cairo_pdf
	  )

# density (hex)

p008c <- ggplot(dt_low, aes(x = window_entropy, y = window_bark_kl)) +
						   geom_hex(bins = 100) +
						   theme_classic() +
						   xlab("SEG values (low-complexity windows only)") +
						   ylab("BARK values")

ggsave(
	  "FIGURES/Plot_08c.pdf",
	  plot = p008c,
	  width = 9,
	  height = 7,
	  units = "in",
	  device = cairo_pdf
	  )

# corelation on low SEG

pearson_r_low <- cor(
		  dt_low$window_entropy,
		  dt_low$window_bark_kl,
		  method = "pearson",
		  use = "complete.obs"
		)

spearman_rho_low <- cor(
		  dt_low$window_entropy,
		  dt_low$window_bark_kl,
		  method = "spearman",
		  use = "complete.obs"
		)


report_lines <- c(
  "Correlation analysis between classical SEG and BARK (only low SEG)",
  "--------------------------------------------------",
  "",
  paste0(
    "The Pearson correlation coefficient between the classical SEG (entropy score) and ",
    "the BARK (KL-based score) was ", sprintf("%.6f", pearson_r_low), ", indicating the strength and direction of their linear association. ",
    "The corresponding Spearman correlation coefficient was ", sprintf("%.6f", spearman_rho_low), ", reflecting the strength and direction of their rank-based monotonic association."
  )
)

# Write report to file
if (!dir.exists("RESULTS")) dir.create("RESULTS", recursive = TRUE)
writeLines(report_lines, con = "RESULTS/08-correlation_classical_SEG_vs_BARK.txt")

# Also print to console
# cat(paste(report_lines, collapse = "\n"), "\n")

t2 <- Sys.time()
cat("Time for Part 8 - Focuss low complexity :", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

#################################################################################################################@
### 09- Windows NOT taken into account in the classical low-complexity set
#################################################################################################################@

t1 <- Sys.time()

dt_other <- dt[!is.na(window_entropy) &
               !is.na(window_bark_kl) &
               window_entropy > 2.2]

p009a <- ggplot(dt_other, aes(x = window_entropy, y = window_bark_kl)) +
  geom_bin2d(bins = 120) +
  theme_classic() +
  xlab("SEG (non-low-complexity windows)") +
  ylab("BARK")


ggsave(
		  "FIGURES/Plot_09a.pdf",
		  plot = p009a,
		  width = 9,
		  height = 7,
		  units = "in",
		  device = cairo_pdf
		  )

p009b <- ggplot(dt_other, aes(x = window_entropy, y = window_bark_kl)) +
	geom_bin2d(bins = 40) +
	theme_classic() +
  xlab("SEG (non-low-complexity windows)") +
  ylab("BARK")

ggsave(
			  "FIGURES/Plot_09b.pdf",
			  plot = p009b,
			  width = 9,
			  height = 7,
			  units = "in",
			  device = cairo_pdf
			  )
								
dt_plot <- dt[!is.na(window_entropy) & !is.na(window_bark_kl)]
dt_plot[, seg_class := ifelse(window_entropy <= 2.2,
													                               "Low complexity",
													                               "Other windows")]

p009c <- ggplot(dt_plot, aes(x = window_entropy, y = window_bark_kl)) +
			  geom_bin2d(bins = 120) +
			  facet_wrap(~ seg_class) +
			  theme_classic() +
			  xlab("SEG values") +
			  ylab("BARK values")
	
ggsave(
			  "FIGURES/Plot_09c.pdf",
			  plot = p009c,
			  width = 9,
			  height = 7,
			  units = "in",
			  device = cairo_pdf
			  )
			
# install.packages("ggh4x")

library(data.table)
library(ggplot2)
library(ggh4x)


dt_plot <- dt[!is.na(window_entropy) & !is.na(window_bark_kl)]
dt_plot[, seg_class := ifelse(window_entropy <= 2.2, "Low complexity", "Other windows")]

xmax_other <- max(dt_plot[seg_class == "Other windows", window_entropy], na.rm = TRUE)

p009d <- ggplot(dt_plot, aes(x = window_entropy, y = window_bark_kl)) +
				  geom_bin2d(bins = 120) +
				  facet_wrap(~ seg_class, scales = "free_x") +
				  facetted_pos_scales(
				    x = list(
				      seg_class == "Low complexity" ~ scale_x_continuous(limits = c(0, 2.5)),
				      seg_class == "Other windows" ~ scale_x_continuous(limits = c(2.0, xmax_other))
				    )
				  ) +
				  theme_classic() +
				  xlab("SEG values") +
				  ylab("BARK values")


ggsave(
	"FIGURES/Plot_09d.pdf",
	plot = p009d,
	width = 9,
	height = 7,
	units = "in",
	device = cairo_pdf
	)

t2 <- Sys.time()
cat("Time for Part 09- Windows NOT taken into account in the classical low-complexity set :", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

#################################################################################################################@
### 10- Windows taken and NOT taken into account in the classical low-complexity set
#################################################################################################################@

t1 <- Sys.time()

library(data.table)
library(ggplot2)
library(patchwork)

# Read file
dt <- fread("DATA/08_all_windows_scores.tsv", sep = "\t", header = TRUE)

# Convert score columns
dt[, window_entropy := as.numeric(window_entropy)]
dt[, window_bark_kl := as.numeric(window_bark_kl)]

# Keep only valid rows
dt <- dt[!is.na(window_entropy) & !is.na(window_bark_kl)]

# Define the two classes
dt_low   <- dt[window_entropy <= 2.2]
dt_other <- dt[window_entropy >  2.2]

# Maximum x for the "other" panel
xmax_other <- max(dt_other$window_entropy, na.rm = TRUE)

# Common color scale: blue -> green -> red
my_fill_scale <- scale_fill_gradientn(
	  colours = c("blue", "green", "red"),
	  name = "Count"
	)

# Plot for low-complexity windows
p_low <- ggplot(dt_low, aes(x = window_entropy, y = window_bark_kl)) +
	  geom_bin2d(bins = 120) +
	  my_fill_scale +
	  coord_cartesian(xlim = c(0, 2.5)) +
	  theme_classic() +
	  labs(
	    title = "Low-complexity windows",
	    x = "SEG values",
	    y = "BARK values"
	    )

# Plot for other windows
p_other <- ggplot(dt_other, aes(x = window_entropy, y = window_bark_kl)) +
	  geom_bin2d(bins = 120) +
	  my_fill_scale +
	  coord_cartesian(xlim = c(2.0, xmax_other)) +
	  theme_classic() +
	  labs(
	    title = "Other windows",
	    x = "SEG values",
	    y = "BARK values"
	  )

# Combine the two plots
p0010a <- p_low + p_other

# Show on screen
# print(p_final)

# Save to file
ggsave(
	  filename = "FIGURES/Plot_010a.pdf",
	  plot = p0010a,
	  width = 12,
	  height = 5,
	  dpi = 300
	)

########

# Common axis ranges
yrng <- range(dt$window_bark_kl, na.rm = TRUE)
xmax_other <- max(dt_other$window_entropy, na.rm = TRUE)

# Common color scale: blue -> green -> red
my_fill_scale <- scale_fill_gradientn(
  colours = c("blue", "green", "red"),
  name = "Count"
)

# Low-complexity panel
p_low <- ggplot(dt_low, aes(x = window_entropy, y = window_bark_kl)) +
  geom_hex(bins = 100) +
  my_fill_scale +
  coord_cartesian(xlim = c(0, 2.5), ylim = yrng) +
  theme_classic() +
  labs(
    title = "Low-complexity windows",
    x = "SEG values",
    y = "BARK values"
  )

# Other windows panel
p_other <- ggplot(dt_other, aes(x = window_entropy, y = window_bark_kl)) +
  geom_hex(bins = 100) +
  my_fill_scale +
  coord_cartesian(xlim = c(2.0, xmax_other), ylim = yrng) +
  theme_classic() +
  labs(
    title = "Other windows",
    x = "SEG values",
    y = "BARK values"
  )

# Combine with shared legend
p0010b <- p_low + p_other + plot_layout(guides = "collect")

# Show
# print(p0010b)

# Save
ggsave(
  filename = "FIGURES/Plot_010b.pdf",
  plot = p0010b,
  width = 12,
  height = 5,
  dpi = 300
)


library(data.table)
library(ggplot2)
library(patchwork)
library(hexbin)

# Read file
dt <- fread("DATA/08_all_windows_scores.tsv", sep = "\t", header = TRUE)

# Convert score columns
dt[, window_entropy := as.numeric(window_entropy)]
dt[, window_bark_kl := as.numeric(window_bark_kl)]

# Keep only valid rows
dt <- dt[!is.na(window_entropy) & !is.na(window_bark_kl)]

# Broader classical SEG extension range
dt_low   <- dt[window_entropy <= 2.5]
dt_other <- dt[window_entropy >  2.5]

# Common y-axis range for both panels
yrng <- range(dt$window_bark_kl, na.rm = TRUE)

# Maximum x for the "other windows" panel
xmax_other <- max(dt_other$window_entropy, na.rm = TRUE)

# Blue -> green -> red color scale
my_fill_scale <- scale_fill_gradientn(
  colours = c("blue", "green", "red"),
  name = "Count"
)

# Low-complexity / extension-range windows
p_low <- ggplot(dt_low, aes(x = window_entropy, y = window_bark_kl)) +
  geom_hex(bins = 100) +
  my_fill_scale +
  coord_cartesian(xlim = c(0, 2.5), ylim = yrng) +
  theme_classic() +
  labs(
    title = "Classical SEG extension-range windows",
    x = "Classical SEG entropy",
    y = "bark- KL score"
  )

# Other windows
p_other <- ggplot(dt_other, aes(x = window_entropy, y = window_bark_kl)) +
  geom_hex(bins = 100) +
  my_fill_scale +
  coord_cartesian(xlim = c(2.0, xmax_other), ylim = yrng) +
  theme_classic() +
  labs(
    title = "Other windows",
    x = "Classical SEG entropy",
    y = "bark- KL score"
  )

# Combine with shared legend
p0010c <- p_low + p_other + plot_layout(guides = "collect")

# Show
# print(p0010c)

# Save
ggsave(
  filename = "FIGURES/Plot_010c.pdf",
  plot = p0010c,
  width = 12,
  height = 5,
  dpi = 300
)

t2 <- Sys.time()
cat("Time for Part 10- Windows taken and NOT taken into account in the classical low-complexity set  :", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

#######################################################################################
### 11- determinaion of the percentage of low complexity occurence 
###     and determination of BARK threshold
###############################################################################

t1 <- Sys.time()

library(data.table)

# dt must already exist before this block
# and should contain window_entropy and window_bark_kl

# keep valid SEG windows only
dt[, window_entropy := as.numeric(window_entropy)]
dt[, window_bark_kl := as.numeric(window_bark_kl)]

dt_valid_seg <- dt[!is.na(window_entropy)]

n_total <- nrow(dt_valid_seg)
n_low_ext <- nrow(dt_valid_seg[window_entropy <= 2.5])

pct_low_ext <- 100 * n_low_ext / n_total

# keep valid BARK windows only
dt_valid_bark <- dt[!is.na(window_bark_kl)]

target_pct  <- pct_low_ext
target_prop <- target_pct / 100

# Threshold so that the upper tail matches the SEG proportion
thr_kl <- as.numeric(
  quantile(
    dt_valid_bark$window_bark_kl,
    probs = 1 - target_prop,
    na.rm = TRUE,
    type = 7
  )
)

observed_pct <- mean(dt_valid_bark$window_bark_kl >= thr_kl) * 100

# Build output lines
report_lines <- c(
  "BARK threshold derived from SEG low-complexity proportion",
  "=========================================================",
  "",
  paste0("Total valid SEG windows: ", n_total),
  paste0("Low-complexity SEG windows (window_entropy <= 2.5): ", n_low_ext),
  paste0("Percentage of SEG low-complexity windows: ", round(pct_low_ext, 3), "%"),
  "",
  paste0("Target proportion used for BARK upper tail: ", round(target_pct, 3), "%"),
  paste0("Computed BARK threshold (thr_kl): ", sprintf("%.6f", thr_kl)),
  paste0("Observed percentage of windows with window_bark_kl >= thr_kl: ", round(observed_pct, 3), "%")
)

# Write results to file
if (!dir.exists("RESULTS")) dir.create("RESULTS", recursive = TRUE)

writeLines(
  report_lines,
  con = "RESULTS/11-BARK_threshold_from_SEG_percentage.txt"
)

# Optional: also print to console
# cat(paste(report_lines, collapse = "\n"), "\n")

t2 <- Sys.time()
cat("Time for Part  11- determinaion of the percentage of low complexity occurence and determination of BARK threshold :", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

#######################################################################################
### 12 - Confusion Table
#######################################################################################

t1 <- Sys.time()

# Classical SEG classes
dt[, SEG_classical := ifelse(window_entropy <= 2.5,
                             "Low_complexity",
                             "Other")]

# bark- classes
dt[, SEG_bark := ifelse(window_bark_kl >= thr_kl,
                           "Low_complexity",
                           "Other")]

# Confusion table
conf_tab <- table(dt$SEG_classical, dt$SEG_bark)
conf_tab


# Confusion table
conf_tab <- table(dt$SEG_classical, dt$SEG_bark)
conf_tab

# Percentage table
conf_tab_pct <- 100 * conf_tab / sum(conf_tab)
conf_tab_pct

# Write to file
if (!dir.exists("RESULTS")) dir.create("RESULTS", recursive = TRUE)

sink("RESULTS/12-confusion_table.txt")
cat("Confusion table\n")
print(conf_tab)
cat("\nPercentage table (% of all windows)\n")
print(conf_tab_pct)
sink()

t2 <- Sys.time()
cat("Time for Part 12 - Confusion Table :", round(as.numeric(difftime(t2, t1, units = "secs")), 1), "seconds\n")

tfin <- Sys.time()
cat("Script BARK part 1 done in ", round(as.numeric(difftime(tfin, tdeb, units = "secs")), 1), "seconds\n")

