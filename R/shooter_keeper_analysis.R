# Shooter and goalkeeper efficiency analysis for the penalty-shootout paper.
#
# This script reproduces the ranking / efficiency by-product analysis from the
# main paper using the fitted M0 model. It expects:
#   1) prepared data from R/data_prep.R
#   2) fitted model objects from R/fit_models.R (results/alloutputs_main.RData)
#   3) helper functions in R/ranking_functions.R
#
# Outputs are written to outputs/rankings/.

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(forcats)
})

prep_file <- file.path("data", "derived", "analysis_data.rds")
fit_file  <- file.path("results", "alloutputs_main.RData")
rank_fun  <- file.path("R", "ranking_functions.R")

if (!file.exists(prep_file)) stop("Prepared data not found. Run R/data_prep.R first.")
if (!file.exists(fit_file)) stop("Model outputs not found. Run R/fit_models.R first.")
if (!file.exists(rank_fun)) stop("Missing helper file: R/ranking_functions.R")

source(rank_fun)
prep <- readRDS(prep_file)
load(fit_file)  # loads M0..M4 in the same format used in the paper

out_dir <- file.path("outputs", "rankings")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# -----------------------------------------------------------------------------
# Pull the objects we need.
# -----------------------------------------------------------------------------
df      <- prep$df
X       <- prep$X
players <- prep$players
fit     <- M0[[3]]

# Reference covariate profile used for the headline rankings.
# This mirrors the paper's implementation: "shooting first, score parity,
# other match stage, international cup, average club scale".
X_ref <- c(1, 0, 0, 0, 0, 0, 0, 0, 1, mean(X[, 10]))

# -----------------------------------------------------------------------------
# Compute shooter and goalkeeper posterior summaries.
# -----------------------------------------------------------------------------
shoot_tab <- rank_shooters(fit, X_ref = X_ref)
keep_tab  <- rank_keepers(fit, X_ref = X_ref)

# Map Stan indices back to player IDs and names.
sh_map <- unique(data.frame(
  shooter_id = as.integer(df$player_id),
  player_id  = df$player_id,
  stringsAsFactors = FALSE
))

gk_map <- unique(data.frame(
  keeper_id = as.integer(df$gk_id),
  player_id = df$gk_id,
  stringsAsFactors = FALSE
))

name_map <- prep$players[, c("player_id", "name")]

shooters <- shoot_tab %>%
  left_join(sh_map,  by = "shooter_id") %>%
  left_join(name_map, by = "player_id")

keepers <- keep_tab %>%
  left_join(gk_map,  by = "keeper_id") %>%
  left_join(name_map, by = "player_id")

# Attempt counts for context.
sh_attempts <- df %>%
  group_by(shooter_id = as.integer(player_id)) %>%
  summarise(attempts = n(), .groups = "drop")

gk_attempts <- df %>%
  group_by(keeper_id = as.integer(gk_id)) %>%
  summarise(attempts = n(), .groups = "drop")

shooters_plot <- shooters %>%
  left_join(sh_attempts, by = "shooter_id") %>%
  mutate(attempts = ifelse(is.na(attempts), 0L, attempts)) %>%
  arrange(rank_mean)

keepers_plot <- keepers %>%
  left_join(gk_attempts, by = "keeper_id") %>%
  mutate(attempts = ifelse(is.na(attempts), 0L, attempts)) %>%
  arrange(rank_mean)

# Save full tables.
write.csv(shooters_plot, file.path(out_dir, "shooters_full.csv"), row.names = FALSE)
write.csv(keepers_plot, file.path(out_dir, "keepers_full.csv"), row.names = FALSE)
write.csv(shooters_plot[1:20, ], file.path(out_dir, "shooters_top20.csv"), row.names = FALSE)
write.csv(keepers_plot[1:20, ], file.path(out_dir, "keepers_top20.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Plot helper used in the paper for top-20 interval rankings.
# -----------------------------------------------------------------------------
plot_rank_intervals <- function(dat, id_col, name_col = NULL, title = NULL) {
  has_name <- !is.null(name_col) && name_col %in% names(dat)
  lab <- if (has_name) name_col else id_col

  dat2 <- dat %>%
    mutate(
      label_chr = as.character(.data[[lab]]),
      pt_color  = if ("pr_above_avg" %in% names(.)) pr_above_avg else 0.5,
      name_fac  = fct_reorder(label_chr, rank_mean, .desc = TRUE)
    )

  ggplot(dat2, aes(y = name_fac)) +
    geom_segment(aes(x = rank_p05, xend = rank_p95, yend = name_fac),
                 linewidth = 0.4, alpha = 0.6) +
    geom_point(aes(x = rank_mean, color = pt_color), alpha = 0.85, size = 1.8) +
    scale_color_viridis_c(name = "Pr(> avg)", limits = c(0, 1)) +
    scale_x_reverse() +
    labs(x = "Posterior rank (mean with 90% interval)", y = NULL, title = title) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.major.y = element_blank(),
      axis.text.y = element_text(size = 7),
      legend.position = "bottom"
    )
}

p_shoot <- plot_rank_intervals(
  shooters_plot[1:20, ],
  id_col = "shooter_id",
  name_col = "name",
  title = "Top 20 shooters"
)

p_keep <- plot_rank_intervals(
  keepers_plot[1:20, ],
  id_col = "keeper_id",
  name_col = "name",
  title = "Top 20 goalkeepers"
)

ggsave(file.path(out_dir, "top20_shooters.png"), p_shoot, width = 8, height = 6, dpi = 300)
ggsave(file.path(out_dir, "top20_keepers.png"), p_keep, width = 8, height = 6, dpi = 300)

message("Saved ranking tables and plots to ", out_dir)
