# Case-study script for optimum shooting order under model M0.
#
# This script reproduces the simulation-based ordering exercise from the paper.
# It expects:
#   1) prepared data from R/data_prep.R
#   2) fitted model objects from R/fit_models.R (results/alloutputs_main.RData)
#   3) helper functions in R/optim_functions.R and R/eval_functions.R
#
# Outputs are written to outputs/optimization/.
#
# The default case study is the Real Madrid vs Atletico Madrid shootout used in
# the paper. Adjust `g_id`, rosters, and keeper IDs below for other matches.

suppressPackageStartupMessages({
  library(tidyverse)
})

prep_file <- file.path("data", "derived", "analysis_data.rds")
fit_file  <- file.path("results", "alloutputs_main.RData")
optim_fun <- file.path("R", "optim_functions.R")
eval_fun  <- file.path("R", "eval_functions.R")

if (!file.exists(prep_file)) stop("Prepared data not found. Run R/data_prep.R first.")
if (!file.exists(fit_file)) stop("Model outputs not found. Run R/fit_models.R first.")
if (!file.exists(optim_fun)) stop("Missing helper file: R/optim_functions.R")
if (!file.exists(eval_fun)) stop("Missing helper file: R/eval_functions.R")

source(optim_fun)
source(eval_fun)
prep <- readRDS(prep_file)
load(fit_file)  # loads M0..M4

out_dir <- file.path("outputs", "optimization")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# -----------------------------------------------------------------------------
# Data and fitted model.
# -----------------------------------------------------------------------------
df      <- prep$df
X       <- prep$X
players <- prep$players
clubs   <- prep$clubs
fit     <- M0[[3]]

# -----------------------------------------------------------------------------
# Default case study from the paper.
# Users can replace these IDs to analyze a different shootout.
# -----------------------------------------------------------------------------
g_id <- 4547637
m_info <- df %>% filter(game_id == g_id)
if (nrow(m_info) == 0) stop("Chosen game_id not found in prepared data.")

team1_id <- as.character(unique(m_info$club_id))[1]
team2_id <- as.character(unique(m_info$club_id))[2]

team1_players <- as.character(unique(subset(m_info, club_id == team1_id)$player_id))
team2_players <- as.character(unique(subset(m_info, club_id == team2_id)$player_id))

# Optional manually added unseen player used in the paper's case study.
team2_players <- c(team2_players, "576024")

# Goalkeeper IDs supplied at the raw player-ID level.
team1_gk <- "108390"
team2_gk <- "121483"

# -----------------------------------------------------------------------------
# Build Stan-index mappings from the prepared data.
# -----------------------------------------------------------------------------
sh_map <- unique(data.frame(
  player_id = as.character(df$player_id),
  stan_id   = as.integer(df$player_id),
  stringsAsFactors = FALSE
))

gk_map <- unique(data.frame(
  gk_id    = as.character(df$gk_id),
  stan_id  = as.integer(df$gk_id),
  stringsAsFactors = FALSE
))

club_map <- unique(data.frame(
  club_id  = as.character(df$club_id),
  stan_id  = as.integer(df$club_id),
  stringsAsFactors = FALSE
))

ids1 <- sh_map$stan_id[match(team1_players, sh_map$player_id)]
ids2 <- sh_map$stan_id[match(team2_players, sh_map$player_id)]

# Allow one unseen Atletico taker in the case study.
ids2[is.na(ids2)] <- NA_integer_

gk1 <- gk_map$stan_id[match(team1_gk, gk_map$gk_id)]
gk2 <- gk_map$stan_id[match(team2_gk, gk_map$gk_id)]

cl1 <- club_map$stan_id[match(team1_id, club_map$club_id)]
cl2 <- club_map$stan_id[match(team2_id, club_map$club_id)]

# -----------------------------------------------------------------------------
# Build match-specific reference covariate vectors. These must align with the
# design matrix columns used in the fit.
# -----------------------------------------------------------------------------
att1 <- log(subset(clubs, club_id == team1_id)$stadium_seats)
att2 <- log(subset(clubs, club_id == team2_id)$stadium_seats)

# The vectors below follow the ordering of the paper's design matrix columns.
# Adjust if you change the covariate set in data_prep.R.
X_ref_team1 <- c(0, 0, 0, 0, 0, 1, 0, 0, 1, att1)
X_ref_team2 <- c(0, 0, 0, 0, 0, 1, 0, 0, 1, att2)

or_col <- which(colnames(X) == "Order")
le_col <- which(colnames(X) == "ScoreStatusLead")
tr_col <- which(colnames(X) == "ScoreStatusTrail")

# -----------------------------------------------------------------------------
# Run the optimization for each side under the role used in the case study.
# -----------------------------------------------------------------------------
ans1 <- optimize_order_M0_fast(
  fit,
  our_ids = ids1,
  our_team_id = cl1,
  opp_team_id = cl2,
  opp_gk_id = gk2,
  x_ref = X_ref_team1,
  opp_ids = ids2,
  ndraw = 100,
  Bsim = 100,
  new_level = "sample",
  order_col = or_col,
  lead_col = le_col,
  trail_col = tr_col
)

ans2 <- optimize_order_M0_fast(
  fit,
  our_ids = ids2,
  our_team_id = cl2,
  opp_team_id = cl1,
  opp_gk_id = gk1,
  x_ref = X_ref_team2,
  opp_ids = ids1,
  ndraw = 100,
  Bsim = 100,
  new_level = "sample",
  order_col = or_col,
  lead_col = le_col,
  trail_col = tr_col
)

# -----------------------------------------------------------------------------
# Translate the recommended Stan indices back to player names.
# -----------------------------------------------------------------------------
player_lookup <- unique(data.frame(
  player_id = as.character(players$player_id),
  name = players$name,
  stringsAsFactors = FALSE
))

stan_to_name <- function(perm, sh_map, player_lookup) {
  sapply(perm, function(x) {
    if (is.na(x)) return(NA_character_)
    pid <- sh_map$player_id[match(x, sh_map$stan_id)]
    player_lookup$name[match(pid, player_lookup$player_id)]
  })
}

rm_order <- stan_to_name(ans1$start_first$perm, sh_map, player_lookup)
atm_order <- stan_to_name(ans2$start_second$perm, sh_map, player_lookup)

recommended_orders <- list(
  game_id = g_id,
  team1_id = team1_id,
  team2_id = team2_id,
  team1_order_if_first = rm_order,
  team2_order_if_second = atm_order,
  team1_summary = ans1$start_first$winprob,
  team2_summary = ans2$start_second$winprob
)

saveRDS(recommended_orders, file.path(out_dir, "case_study_orders.rds"))
write.csv(
  data.frame(order = seq_along(rm_order), name = rm_order),
  file.path(out_dir, "team1_recommended_order.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(order = seq_along(atm_order), name = atm_order),
  file.path(out_dir, "team2_recommended_order.csv"),
  row.names = FALSE
)

message("Recommended order for team 1 (if shooting first): ")
print(rm_order)
message("Recommended order for team 2 (if shooting second): ")
print(atm_order)
message("Saved optimization outputs to ", out_dir)
