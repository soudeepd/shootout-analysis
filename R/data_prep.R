# Data preparation script for the penalty-shootout paper.
#
# This script reads the minimally required raw files, reproduces the core data
# preparation steps used in the main paper, and saves a single derived object
# that can be passed directly to the Stan fitting script.

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
})

raw_dir <- file.path("data", "raw")
derived_dir <- file.path("data", "derived")
if (!dir.exists(derived_dir)) dir.create(derived_dir, recursive = TRUE)

message("Reading raw input files...")

games <- read.csv(file.path(raw_dir, "games.csv"))
competitions <- read.csv(file.path(raw_dir, "competitions.csv"))
players <- read.csv(file.path(raw_dir, "players.csv"))
clubs <- read.csv(file.path(raw_dir, "clubs.csv"))
shootouts_raw <- read_xlsx(file.path(raw_dir, "cleaned_data.xlsx"))

# -----------------------------------------------------------------------------
# Merge stadium capacity into the shootout-level data.
# Missing capacities are imputed by the global mean, which mirrors the paper's
# main-code implementation.
# -----------------------------------------------------------------------------
shootouts <- merge(shootouts_raw, clubs[, c("club_id", "stadium_seats")], all.x = TRUE)
shootouts$stadium_seats[is.na(shootouts$stadium_seats)] <- mean(clubs$stadium_seats, na.rm = TRUE)

# Basic type harmonization
shootouts$date <- as.Date(shootouts$date)
shootouts$game_id <- as.factor(shootouts$game_id)
shootouts$match_id <- as.factor(shootouts$match_id)
shootouts$player_id <- as.factor(shootouts$player_id)
shootouts$club_id <- as.factor(shootouts$club_id)
shootouts$gk_id <- as.factor(shootouts$gk_id)

# -----------------------------------------------------------------------------
# Construct tournament-stage labels used in the paper.
# -----------------------------------------------------------------------------
semi_labels <- c("Semi-Finals", "Semi-Finals 2nd Leg", "semi-finals deciders")
quarter_labels <- c("quarter-finals deciders", "Quarter-Finals 2nd leg", "Quarter-Finals")
r16_labels <- c("last 16 2nd leg", "Round of 16", "Round of 16 Replay")

games_df <- games %>%
  filter(game_id %in% unique(shootouts$game_id)) %>%
  mutate(
    stage = ifelse(round == "Final", "F",
                   ifelse(round %in% semi_labels, "SF",
                          ifelse(round %in% quarter_labels, "QF",
                                 ifelse(round %in% r16_labels, "R16", "All others"))))
  )

games_df <- merge(games_df, competitions[, c("competition_id", "type")], all.x = TRUE)
games_df$competition_type <- factor(
  games_df$competition_type,
  levels = c("other", "domestic_cup", "international_cup")
)
games_df$game_id <- as.factor(games_df$game_id)

# -----------------------------------------------------------------------------
# Merge the shootout and match-level information and construct covariates.
# -----------------------------------------------------------------------------
df <- merge(shootouts, games_df[, c("game_id", "stage", "competition_type")], all.x = TRUE)

df <- df %>%
  arrange(date, t_in_match) %>%
  mutate(
    ScoreStatus = ifelse(ScoreDiff == 0, "Equal",
                         ifelse(ScoreDiff > 0, "Lead", "Trail"))
  )

df$game_id <- as.factor(df$game_id)
df$match_id <- as.factor(df$match_id)
df$player_id <- as.factor(df$player_id)
df$gk_id <- as.factor(df$gk_id)
df$club_id <- as.factor(df$club_id)

# Sort explicitly by shootout and within-shootout kick order. This is essential
# for the AR(1) models, which assume the data arrive in this order.
df <- df[order(df$match_id, df$t_in_match), ]

# Club-scale covariate used in the main analysis.
df$log_seats <- as.numeric(log(df$stadium_seats))
df$log_seats_z <- as.numeric(scale(log(pmax(df$stadium_seats, 1))))

# Design matrix used in the main paper.
X <- model.matrix(~ Order + ScoreStatus + stage + competition_type + log_seats_z, data = df)
X <- X[, -1, drop = FALSE]

# Core dimensions and simple baseline probability.
N <- nrow(df)
M <- length(unique(df$match_id))
S <- length(unique(df$player_id))
Gk <- length(unique(df$gk_id))
V <- length(unique(df$club_id))
P <- ncol(X)

p_bar <- mean(df$Scored)
alpha0 <- qlogis(p_bar)

analysis_data <- list(
  df = df,
  X = X,
  players = players,
  clubs = clubs,
  games = games,
  competitions = competitions,
  N = N,
  M = M,
  S = S,
  Gk = Gk,
  V = V,
  P = P,
  alpha0 = alpha0,
  x_colnames = colnames(X)
)

# use the following command to save the data as RDS
saveRDS(analysis_data, file.path(derived_dir, "analysis_data.rds"))
