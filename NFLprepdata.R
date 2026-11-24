# ==============================================================================
# ISE 3230 - NFL Offensive Play-Calling LP Optimization
# Data Preparation Script (nflverse 2022-2025, All 32 Teams)
#
# Outputs (written to ./data/):
#   1. epa_segments.csv    - Shrunk EPA, diminishing-returns slopes, & e[s,p,k]
#   2. transitions.csv     - Shrunk Markov transition probabilities P[s',p',s]
#   3. baseline_drives.csv - Observed average annual drive starts A[s]
#   4. historical_mix.csv  - Target team baseline counts, shares, & EPA/success
# ==============================================================================


library(tidyverse)
library(nflreadr)


# 1. CONFIGURATION

TARGET_TEAM  <- "PHI"        # Swap to any NFL team abbreviation (e.g., "PHI", "BAL", "KC")
SEASONS      <- 2022:2025    # 4 full regular seasons (matches project proposal)
N_SEASONS    <- length(SEASONS)

SHRINK_M     <- 30           # Empirical Bayes prior weight toward league mean
K_SEGMENTS   <- 20            # Number of diminishing-returns share bands
SEG_WIDTHS   <- rep(1 / K_SEGMENTS, K_SEGMENTS) # 0.05 each
SEG_MIDS     <- cumsum(SEG_WIDTHS) - SEG_WIDTHS / 2

BETA_CAP     <- -0.02        # Slopes above this (flat/positive from selection bias) get fallback
BETA_DEFAULT <- -0.15        # Concave fallback prior (EPA drop per +100% share shift)
BETA_FLOOR   <- -1.50        # Guardrail against extreme negative noise in small cells

OUT_DIR      <- "data"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

SITUATIONS <- c(
  "1st_Down",
  "2nd_Short", "2nd_Med", "2nd_Long",
  "3rd_Short", "3rd_Med", "3rd_Long",
  "Goal_to_Go"
)
ALL_NEXT_SITUATIONS <- c(SITUATIONS, "ABSORBING")
PLAY_TYPES <- c("Run", "Short_Pass", "Interm_Pass", "Deep_Pass")
PASS_TYPES <- c("Short_Pass", "Interm_Pass", "Deep_Pass")


# 2. LOAD & LABEL PLAY-BY-PLAY DATA

message("Loading nflverse play-by-play data for ", min(SEASONS), "-", max(SEASONS), "...")
pbp_raw <- load_pbp(SEASONS)

# Keep regular-season scrimmage + drive-ending plays FIRST so lead() tracks
# true next-play transitions accurately before dropping 4th downs / garbage time.
pbp_seq <- pbp_raw |>
  filter(
    season_type == "REG",
    !is.na(posteam),
    !is.na(fixed_drive),
    !is.na(down),
    play_type %in% c("run", "pass", "punt", "field_goal", "qb_kneel", "qb_spike")
  ) |>
  mutate(
    is_garbage = (qtr == 4 & !is.na(wp) & (wp < 0.05 | wp > 0.95)),
    situation = case_when(
      play_type %in% c("punt", "field_goal", "qb_kneel", "qb_spike") ~ "ABSORBING",
      down == 4                                                      ~ "ABSORBING",
      down %in% 1:3 & !is.na(yardline_100) & yardline_100 <= 10      ~ "Goal_to_Go",
      down == 1                                                      ~ "1st_Down",
      down == 2 & ydstogo <= 3                                       ~ "2nd_Short",
      down == 2 & ydstogo <= 7                                       ~ "2nd_Med",
      down == 2                                                      ~ "2nd_Long",
      down == 3 & ydstogo <= 3                                       ~ "3rd_Short",
      down == 3 & ydstogo <= 7                                       ~ "3rd_Med",
      down == 3                                                      ~ "3rd_Long",
      TRUE                                                           ~ "ABSORBING"
    )
  ) |>
  arrange(game_id, fixed_drive, play_id) |>
  group_by(game_id, fixed_drive, posteam) |>
  mutate(
    drive_play_idx = row_number(),
    next_situation = lead(situation, default = "ABSORBING")
  ) |>
  ungroup()


# 3. BASELINE DRIVE STARTS A[s] (TARGET TEAM, PER-SEASON AVERAGE)
baseline_drives <- pbp_seq |>
  filter(
    posteam == TARGET_TEAM,
    drive_play_idx == 1,
    situation %in% SITUATIONS,
    !is_garbage
  ) |>
  count(situation, name = "total_drive_starts") |>
  complete(situation = SITUATIONS, fill = list(total_drive_starts = 0)) |>
  mutate(
    A_s = total_drive_starts / N_SEASONS,
    situation = factor(situation, levels = SITUATIONS)
  ) |>
  arrange(situation) |>
  mutate(situation = as.character(situation))


# 4. FILTER TO ROUTINE 1ST-3RD DOWN PLAYS & CLASSIFY PLAY TYPES

# rush == 1 is designed runs; pass == 1 includes throws, sacks,
# and QB scrambles. Plays with pass == 1 and is.na(air_yards) are non-throw
# dropbacks (sacks, scrambles, throwaways) and are attributed proportionally.
pbp_clean <- pbp_seq |>
  filter(
    down %in% 1:3,
    situation %in% SITUATIONS,
    play_type %in% c("run", "pass"),
    rush == 1 | pass == 1,
    qb_kneel == 0,
    qb_spike == 0,
    !is_garbage,
    !is.na(epa),
    !is.na(ydstogo),
    !is.na(yardline_100)
  ) |>
  mutate(
    raw_play_type = case_when(
      rush == 1                                                               ~ "Run",
      pass == 1 & is.na(air_yards)                                            ~ "Dropback_NoAir",
      pass == 1 & situation == "Goal_to_Go" & air_yards >= 10                 ~ "Interm_Pass",
      pass == 1 & air_yards < 10                                              ~ "Short_Pass",
      pass == 1 & air_yards >= 10 & air_yards < 20                            ~ "Interm_Pass",
      pass == 1 & air_yards >= 20                                             ~ "Deep_Pass",
      TRUE                                                                    ~ NA_character_
    )
  ) |>
  filter(!is.na(raw_play_type))


# 5. HELPER: AGGREGATE PLAYS WITH PROPORTIONAL DROPBACK ATTRIBUTION

aggregate_with_attribution <- function(df, group_vars = character(0)) {
  grp_sit <- c(group_vars, "situation")
  
  # Designed runs
  runs <- df |>
    filter(raw_play_type == "Run") |>
    group_by(across(all_of(grp_sit))) |>
    summarise(
      n_eff        = as.numeric(n()),
      epa_adj      = mean(epa),
      success_adj  = mean(success, na.rm = TRUE),
      .groups      = "drop"
    ) |>
    mutate(play_type = "Run")
  
  # Non-throw dropbacks (sacks, scrambles, throwaways) per (group, situation)
  noair <- df |>
    filter(raw_play_type == "Dropback_NoAir") |>
    group_by(across(all_of(grp_sit))) |>
    summarise(
      N_noair       = as.numeric(n()),
      epa_noair     = mean(epa),
      success_noair = mean(success, na.rm = TRUE),
      .groups       = "drop"
    )
  
  # Thrown passes blended with non-throw dropbacks by situation dropback rate r
  thrown <- df |>
    filter(raw_play_type %in% PASS_TYPES) |>
    group_by(across(all_of(c(grp_sit, "raw_play_type")))) |>
    summarise(
      n_thrown       = as.numeric(n()),
      epa_thrown     = mean(epa),
      success_thrown = mean(success, na.rm = TRUE),
      .groups        = "drop"
    ) |>
    rename(play_type = raw_play_type) |>
    group_by(across(all_of(grp_sit))) |>
    mutate(N_thrown = sum(n_thrown)) |>
    ungroup() |>
    left_join(noair, by = grp_sit) |>
    mutate(
      N_noair       = replace_na(N_noair, 0),
      epa_noair     = replace_na(epa_noair, 0),
      success_noair = replace_na(success_noair, 0),
      r_noair       = if_else(N_thrown + N_noair > 0, N_noair / (N_thrown + N_noair), 0),
      n_eff         = if_else(N_thrown > 0, n_thrown / (1 - r_noair), 0),
      epa_adj       = (1 - r_noair) * epa_thrown + r_noair * epa_noair,
      success_adj   = (1 - r_noair) * success_thrown + r_noair * success_noair
    ) |>
    select(all_of(grp_sit), play_type, n_eff, epa_adj, success_adj)
  
  # Combine runs + attributed passes and compute play shares within situation
  bind_rows(runs, thrown) |>
    group_by(across(all_of(grp_sit))) |>
    mutate(play_share = n_eff / sum(n_eff)) |>
    ungroup()
}

# calc League, Target Team, and Team-Season panel aggregates
league_agg <- aggregate_with_attribution(pbp_clean, group_vars = character(0)) |>
  rename(
    n_league       = n_eff,
    epa_league     = epa_adj,
    success_league = success_adj,
    share_league   = play_share
  )

team_agg <- pbp_clean |>
  filter(posteam == TARGET_TEAM) |>
  aggregate_with_attribution(group_vars = character(0)) |>
  rename(
    n_team       = n_eff,
    epa_team     = epa_adj,
    success_team = success_adj,
    share_team   = play_share
  )

panel_agg <- aggregate_with_attribution(pbp_clean, group_vars = c("season", "posteam"))


#DIMINISHING RETURNS REGRESSION (TEAM-SEASON FIXED EFFECTS)

panel_fe <- panel_agg |>
  mutate(
    is_feasible = !(situation == "Goal_to_Go" & play_type == "Deep_Pass"),
    team_season = paste(posteam, season, sep = "_"),
    sp_id       = paste(situation, play_type, sep = "__")
  ) |>
  filter(is_feasible, n_eff > 0)

# Weighted OLS with team-season fixed effects controlling for team offensive strength
fe_model <- lm(
  epa_adj ~ 0 + sp_id + factor(team_season) + sp_id:play_share,
  data    = panel_fe,
  weights = n_eff
)

fe_coefs <- coef(summary(fe_model))
slope_rows <- rownames(fe_coefs)[str_detect(rownames(fe_coefs), ":play_share$")]

slopes_df <- tibble(
  term     = slope_rows,
  beta_raw = fe_coefs[slope_rows, "Estimate"],
  beta_se  = fe_coefs[slope_rows, "Std. Error"]
) |>
  mutate(
    sp_clean = str_remove(term, "^sp_id") |> str_remove(":play_share$")
  ) |>
  separate(sp_clean, into = c("situation", "play_type"), sep = "__") |>
  select(situation, play_type, beta_raw, beta_se)


# 7. BUILD HISTORICAL MIX & PIECEWISE-LINEAR EPA SEGMENTS

base_grid <- expand_grid(situation = SITUATIONS, play_type = PLAY_TYPES) |>
  mutate(is_feasible = !(situation == "Goal_to_Go" & play_type == "Deep_Pass")) |>
  left_join(league_agg, by = c("situation", "play_type")) |>
  left_join(team_agg,   by = c("situation", "play_type")) |>
  left_join(slopes_df,  by = c("situation", "play_type")) |>
  mutate(
    n_team         = replace_na(n_team, 0),
    n_league       = replace_na(n_league, 0),
    share_team     = replace_na(share_team, 0),
    share_league   = replace_na(share_league, 0),
    # Empirical Bayes shrinkage of target team EPA toward league average
    e_shrunk = if_else(
      is_feasible,
      (n_team * coalesce(epa_team, 0) + SHRINK_M * coalesce(epa_league, 0)) / (n_team + SHRINK_M),
      0
    ),
    # Anchor share for diminishing-returns calibration
    f_bar = if_else(n_team > 0, share_team, share_league),
    # Ensure concave (stirct negative) slope for LP segment ordering
    beta_clamped = is.na(beta_raw) | beta_raw > BETA_CAP | beta_raw < BETA_FLOOR,
    beta_used = case_when(
      !is_feasible            ~ 0,
      is.na(beta_raw)         ~ BETA_DEFAULT,
      beta_raw > BETA_CAP     ~ BETA_DEFAULT,
      beta_raw < BETA_FLOOR   ~ BETA_FLOOR,
      TRUE                    ~ beta_raw
    )
  )

# Output 4: historical_mix.csv
historical_mix <- base_grid |>
  transmute(
    team                    = TARGET_TEAM,
    situation,
    play_type,
    is_feasible,
    actual_plays_total      = round(n_team, 2),
    actual_plays_per_season = round(n_team / N_SEASONS, 2),
    actual_share            = round(share_team, 6),
    league_share            = round(share_league, 6),
    epa_team                = round(epa_team, 5),
    epa_league              = round(epa_league, 5),
    e_shrunk                = round(e_shrunk, 5),
    success_rate_team       = round(success_team, 4),
    success_rate_league     = round(success_league, 4)
  )

# Output 1: epa_segments.csv
# Exact marginal EPA for band k with midpoint m_k: e[s,p,k] = e_shrunk + beta * (2*m_k - f_bar)
segments_tbl <- tibble(
  k   = seq_len(K_SEGMENTS),
  w_k = SEG_WIDTHS,
  m_k = SEG_MIDS
)

epa_segments <- base_grid |>
  crossing(segments_tbl) |>
  mutate(
    e_s_p_k = if_else(is_feasible, e_shrunk + beta_used * (2 * m_k - f_bar), 0)
  ) |>
  transmute(
    team = TARGET_TEAM,
    situation,
    play_type,
    is_feasible,
    k,
    w_k,
    m_k,
    n_team       = round(n_team, 2),
    epa_team     = round(epa_team, 5),
    epa_league   = round(epa_league, 5),
    e_shrunk     = round(e_shrunk, 5),
    f_bar        = round(f_bar, 6),
    beta_raw     = round(beta_raw, 5),
    beta_used    = round(beta_used, 5),
    beta_clamped,
    e_s_p_k      = round(e_s_p_k, 6)
  )


# 8. TRANSITION PROBABILITIES P[s_from, p_from, s_to] (WITH ATTRIBUTION + SHRINKAGE)

compute_transitions <- function(df) {

    trans_run <- df |>
    filter(raw_play_type == "Run") |>
    count(situation, next_situation, name = "n_trans") |>
    complete(situation = SITUATIONS, next_situation = ALL_NEXT_SITUATIONS, fill = list(n_trans = 0)) |>
    group_by(situation) |>
    mutate(
      tot  = sum(n_trans),
      prob = if_else(tot > 0, n_trans / tot, 0)
    ) |>
    ungroup() |>
    mutate(play_type = "Run") |>
    select(situation, play_type, next_situation, prob)
  
  #Non-throw dropback transition distribution & non-throw rate r per situation
  noair_counts <- df |>
    filter(raw_play_type == "Dropback_NoAir") |>
    count(situation, next_situation, name = "n_noair_trans") |>
    complete(situation = SITUATIONS, next_situation = ALL_NEXT_SITUATIONS, fill = list(n_noair_trans = 0)) |>
    group_by(situation) |>
    mutate(
      N_noair = sum(n_noair_trans),
      p_noair = if_else(N_noair > 0, n_noair_trans / N_noair, 0)
    ) |>
    ungroup()
  
  thrown_totals <- df |>
    filter(raw_play_type %in% PASS_TYPES) |>
    count(situation, name = "N_thrown") |>
    complete(situation = SITUATIONS, fill = list(N_thrown = 0))
  
  r_tbl <- noair_counts |>
    distinct(situation, N_noair) |>
    left_join(thrown_totals, by = "situation") |>
    mutate(r_noair = if_else(N_thrown + N_noair > 0, N_noair / (N_thrown + N_noair), 0))
  
  # Thrown pass transitions blended with non-throw dropbacks
  trans_pass <- df |>
    filter(raw_play_type %in% PASS_TYPES) |>
    count(situation, raw_play_type, next_situation, name = "n_trans") |>
    complete(
      situation      = SITUATIONS,
      raw_play_type  = PASS_TYPES,
      next_situation = ALL_NEXT_SITUATIONS,
      fill           = list(n_trans = 0)
    ) |>
    group_by(situation, raw_play_type) |>
    mutate(
      tot      = sum(n_trans),
      p_thrown = if_else(tot > 0, n_trans / tot, NA_real_)
    ) |>
    ungroup() |>
    left_join(noair_counts |> select(situation, next_situation, p_noair),
              by = c("situation", "next_situation")) |>
    left_join(r_tbl |> select(situation, r_noair), by = "situation") |>
    mutate(
      prob = if_else(!is.na(p_thrown), (1 - r_noair) * p_thrown + r_noair * p_noair, NA_real_)
    ) |>
    rename(play_type = raw_play_type) |>
    select(situation, play_type, next_situation, prob)
  
  bind_rows(trans_run, trans_pass)
}

trans_league <- compute_transitions(pbp_clean) |>
  rename(prob_league = prob)

trans_team <- pbp_clean |>
  filter(posteam == TARGET_TEAM) |>
  compute_transitions() |>
  rename(prob_team = prob)

transitions <- trans_league |>
  left_join(trans_team, by = c("situation", "play_type", "next_situation")) |>
  left_join(base_grid |> select(situation, play_type, is_feasible, n_team),
            by = c("situation", "play_type")) |>
  mutate(
    prob_shrunk = if_else(
      is_feasible,
      (n_team * coalesce(prob_team, 0) + SHRINK_M * coalesce(prob_league, 0)) / (n_team + SHRINK_M),
      0
    )
  ) |>
  # Exact floating-point normalization per feasible (situation, play_type)
  group_by(situation, play_type) |>
  mutate(
    row_sum = sum(prob_shrunk),
    prob    = if_else(is_feasible & row_sum > 0, prob_shrunk / row_sum, 0)
  ) |>
  ungroup() |>
  transmute(
    team        = TARGET_TEAM,
    s_from      = situation,
    p_from      = play_type,
    s_to        = next_situation,
    is_feasible,
    prob_team   = round(prob_team, 6),
    prob_league = round(prob_league, 6),
    prob        = round(prob, 6)
  )


# 9. EXPORT ALL 4 CSVs

write_csv(epa_segments,    file.path(OUT_DIR, "epa_segments.csv"))
write_csv(transitions,     file.path(OUT_DIR, "transitions.csv"))
write_csv(baseline_drives, file.path(OUT_DIR, "baseline_drives.csv"))
write_csv(historical_mix,  file.path(OUT_DIR, "historical_mix.csv"))