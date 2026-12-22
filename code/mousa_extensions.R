### Extensions for Mousa (2020) replication ###


library(tidyverse)
library(dplyr)
library(ri2)

load("mousa_data.RData")


### Extension 1: Randomization inference that follows the real assignment ###

set.seed(12345)

# Wave 2: each block should hold 2 teams, 1 treated
df %>% distinct(team, block, treated) %>% count(block, treated)

df       <- df       %>% mutate(block_ri = as.character(block))
mosul_df <- mosul_df %>% mutate(block_ri = as.character(block))

# Pooled data (waves 1 + 2) has no block column, so take each team's block from df.
# Wave-1 teams won't match (NA), so they share one "wave1" block, and RI shuffles them among themselves
team_blocks <- df %>% distinct(team, block)

merged_pilot <- merged_pilot %>%
  left_join(team_blocks, by = "team") %>%
  mutate(block_ri = ifelse(is.na(block), "wave1", as.character(block)))

# treat block 9 + block 14 as one bigger block with 2 treated and 2 control
# (b/c block 14 has 2/2 control and block 9 has 2/2 treatment)
fix_blocks <- function(d) d %>%
  mutate(block_ri = ifelse(block_ri %in% c("9", "14"), "9_14", block_ri))
df <- fix_blocks(df); mosul_df <- fix_blocks(mosul_df); merged_pilot <- fix_blocks(merged_pilot)

# Check: "wave1" should have 14 teams; "9_14" should have 2 treated + 2 control
merged_pilot %>% distinct(team, block_ri, treated) %>% count(block_ri, treated)


# RI for one outcome
# Shuffles treatment at the team level, within blocks, keeping the
# number of treated teams per block equal to what really happened.
# Test statistic = the same covariate-adjusted OLS coefficient

ri_one <- function(dta, dv, covars, sims = 30000) {
  
  # keep rows with the outcome and all covariates
  dta <- dta %>% drop_na(all_of(c(dv, covars)))
  
  # number of treated teams in each block, in the block order ri2 uses
  m_by_block <- dta %>%
    distinct(team, block_ri, treated) %>%
    group_by(block_ri) %>%
    summarize(m = sum(treated))
  
  block_levels <- levels(factor(dta$block_ri))
  block_m <- m_by_block$m[match(block_levels, m_by_block$block_ri)]
  
  decl <- declare_ra(
    N        = nrow(dta),
    blocks   = dta$block_ri,
    clusters = dta$team,
    block_m  = block_m
  )
  
  f <- as.formula(paste(dv, "~", paste(c("treated", covars), collapse = " + ")))
  
  out <- conduct_ri(
    formula          = f,
    assignment       = "treated",
    declaration      = decl,
    sharp_hypothesis = 0,
    data             = dta,
    sims             = sims   # if fewer possible assignments exist, ri2 uses all of them
  )
  
  s <- summary(out)
  tibble(outcome = dv, estimate = s$estimate,
         ri_p_two_sided = s$two_tailed_p_value,
         n = nrow(dta), teams = n_distinct(dta$team))
}


# uses paper's exact specifications

ri_results <- bind_rows(
  ri_one(df,           "own_group_preference", covariates),
  ri_one(df,           "voted_muslim_extra",   covariates),
  ri_one(merged_pilot, "train_t1",             c(covariates_merged, "train_t0")),
  ri_one(merged_pilot, "attend",               covariates_merged),
  ri_one(mosul_df,     "went_mosul",           c("block")),
  ri_one(df,           "donate_t1_new1",       c(covariates, "donate_t0_new1")),
  ri_one(df,           "dv_secular_t1",        c(covariates, "dv_secular_t0")),
  ri_one(df,           "dv_neigh_t1",          c(covariates, "dv_neigh_t0")),
  ri_one(df,           "dv_blame_t1",          c(covariates, "dv_blame_t0"))
)

ri_results


# also with no covariates (plain difference in means) 
# checks that the RI result doesn't hinge on the controls

ri_results_block <- bind_rows(
  ri_one(df,           "own_group_preference", c("block")),
  ri_one(df,           "voted_muslim_extra",   c("block")),
  ri_one(merged_pilot, "train_t1",             c("block")),
  ri_one(merged_pilot, "attend",               c("block")),
  ri_one(mosul_df,     "went_mosul",           c("block")),
  ri_one(df,           "donate_t1_new1",       c("block")),
  ri_one(df,           "dv_secular_t1",        c("block")),
  ri_one(df,           "dv_neigh_t1",          c("block")),
  ri_one(df,           "dv_blame_t1",          c("block"))
)

ri_results_block


### Extension 2: Wild cluster bootstrap ###

library(fixest)
library(fwildclusterboot)

set.seed(12345)
dqrng::dqset.seed(12345)  

# Wild cluster bootstrap for one outcome

# uses same regression as the paper, coin flips are per team (cluster),
# null of zero effect imposed, +1/-1 weights

wcb_one <- function(dta, dv, covars, B = 10000) {
  
  # keep rows with the outcome and all covariates
  dta <- dta %>% drop_na(all_of(c(dv, covars)))
  
  f <- as.formula(paste(dv, "~", paste(c("treated", covars), collapse = " + ")))
  m <- feols(f, data = dta, cluster = ~team)
  
  bt <- boottest(
    m,
    param     = "treated",
    clustid   = "team",
    B         = B,
    type      = "rademacher",
    impose_null = TRUE
  )
  
  tibble(outcome = dv,
         estimate = unname(coef(m)["treated"]),
         wcb_p    = bt$p_val,
         ci_lb    = bt$conf_int[1],
         ci_ub    = bt$conf_int[2],
         n = nrow(dta), teams = n_distinct(dta$team))
}


# uses paper's exact specifications

wcb_results <- bind_rows(
  wcb_one(df,           "own_group_preference", covariates),
  wcb_one(df,           "voted_muslim_extra",   covariates),
  wcb_one(merged_pilot, "train_t1",             c(covariates_merged, "train_t0")),
  wcb_one(merged_pilot, "attend",               covariates_merged),
  wcb_one(mosul_df,     "went_mosul",           c("block")),
  wcb_one(df,           "donate_t1_new1",       c(covariates, "donate_t0_new1")),
  wcb_one(df,           "dv_secular_t1",        c(covariates, "dv_secular_t0")),
  wcb_one(df,           "dv_neigh_t1",          c(covariates, "dv_neigh_t0")),
  wcb_one(df,           "dv_blame_t1",          c(covariates, "dv_blame_t0"))
)

wcb_results

### Extension 3: Missing outcomes (award vote) ##

# no player ID shared by df and mosul_df, so this is team by team
# mosul_df = full wave-2 roster; df = players with a recorded outcome


# full roster: number of players on each wave-2 team
roster <- mosul_df %>%
  count(team, treated, block, block_ri, name = "n_roster")


miss_one <- function(dv) {
  
  # how many players on each team have this outcome
  reported <- df %>%
    filter(!is.na(.data[[dv]])) %>%
    count(team, name = "n_obs")
  
  miss <- roster %>%
    left_join(reported, by = "team") %>%
    mutate(n_obs     = replace_na(n_obs, 0),
           n_missing = n_roster - n_obs)
  
  # Check: no team should have more outcomes than players on its roster
  stopifnot(all(miss$n_missing >= 0))
  
  # One row per roster player: missing = 1 if no outcome recorded
  players <- bind_rows(
    miss %>% uncount(n_obs)     %>% mutate(missing = 0),
    miss %>% uncount(n_missing) %>% mutate(missing = 1)
  )
  
  # Does missingness depend on treatment? (RI, same design as Extension 1)
  ri <- ri_one(players, "missing", c("block"))
  
  out <- tibble(
    outcome         = dv,
    missing_control = mean(players$missing[players$treated == 0]),
    missing_treated = mean(players$missing[players$treated == 1]),
    missing_ri_p    = ri$ri_p_two_sided
  )
  
  # Extreme value bounds: only for 0/1 outcomes
  # (for the attitude indices there is no natural min/max, so bounds are not informative)
  # Lower bound: missing treated = 0, missing control = 1; upper bound: the reverse
  # No covariates, because the missing players have no survey data
  if (all(df[[dv]] %in% c(0, 1, NA))) {
    
    observed <- df %>%
      filter(!is.na(.data[[dv]])) %>%
      select(team, treated, block, block_ri, y = all_of(dv))
    
    missing_rows <- miss %>%
      uncount(n_missing) %>%
      select(team, treated, block, block_ri)
    
    lower <- bind_rows(observed, missing_rows %>% mutate(y = ifelse(treated == 1, 0, 1)))
    upper <- bind_rows(observed, missing_rows %>% mutate(y = ifelse(treated == 1, 1, 0)))
    
    est <- function(d) unname(coef(lm(y ~ treated + block, data = d))["treated"])
    
    out <- out %>% mutate(observed_est = est(observed),
                          lower_bound  = est(lower),
                          upper_bound  = est(upper))
  }
  
  out
}


miss_results <- bind_rows(
  miss_one("own_group_preference"),
  miss_one("voted_muslim_extra"),
  miss_one("donate_t1_new1"),
  miss_one("dv_secular_t1"),
  miss_one("dv_neigh_t1"),
  miss_one("dv_blame_t1")
)

miss_results
