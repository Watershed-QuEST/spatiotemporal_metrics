#### READ ME ####

# Project: Spatiotemporal Metrics
# Metric:  Spatial persistence, two ways of calculating it:
#   SPfwmc  = per survey t, Spearman correlation across sites between the survey's
#             concentrations and each site's long-term FWMC 
#   SPpairs = per survey t, median Spearman correlation across sites between survey t and
#             every OTHER survey (t != i); this removes the self-inclusion that inflates SPfwmc
# Author:  Jazzmyn Luna, 2026-11-05 (based of Monte Carlo analysis code originally authored by Alex Webster, both with support of Claude)
# Last update: Jazzmyn Luna, 2026-12-04

# Requires: 02_build_synthetic_data.R must be run first 

# Both metrics are computed on the SAME Monte Carlo draws, so differences between them
# reflect the metrics, not different random samples. This script answers, for each metric:
#   (1) how it changes with the number of sites sampled (space),
#   (2) how it changes with the number of campaigns sampled (time),
#   (3) how it changes with random missing data, and
#   (4) how it changes with where sites sit in the network (mainstem vs. tributary).

# SPfwmc definition:
#   1. Each site's long-term value (FWMC) = mean of its campaigns (Q-weighted in the real
#      data; plain mean in the synthetic data, which has no Q).
#   2. For each campaign, SPfwmc = Spearman correlation across sites between that
#      campaign's values and the sites' FWMC (pairwise complete observations).
#   3. A single SPfwmc for a draw = mean of the per-campaign correlations.
#   NOTE: the FWMC includes the campaign being correlated, so with few campaigns SPfwmc is inflated.

# SPpairs definition :
#   1. For each campaign t, correlate (across sites) its concentrations with each other
#      campaign's concentrations, using Spearman. (rcorr() defaults to Pearson unless
#      type = "spearman"; I used Spearman to match SPfwmc. Tell me if yours is Pearson.)
#   2. Pairs of campaigns need at least `min_shared_sites` sites sampled in both.
#   3. SPpairs for campaign t = the MEDIAN of those correlations over all other campaigns.
#   4. A single SPpairs for a draw = `sppairs_stat` ("mean" or "median") across campaigns,
#      chosen to mirror how SPfwmc is averaged across campaigns.
#   With 3 real campaigns each campaign has only 2 partners, so the median is their average.

# Monte Carlo "realizations":
#   - Space analysis:        each iteration draws a random set of `actual_n_campaigns`
#                            campaigns, then subsamples N sites.
#   - Time analysis:         each iteration draws a random set of `actual_n_sites` sites,
#                            then subsamples N campaigns.
#   - Distribution analysis: same as space, but sites are picked by mainstem/tributary mix.

# Outputs (suffix _nm / _br), in output/data and output/plots:
#   data/SP_MC_summary_<loc>.csv, 
#        SP_missing_data_summary_<loc>.csv, 
#        SP_distribution_summary_<loc>.csv,
#        SP_real_by_campaign_<loc>.csv, 
#        SP_optimal_N_<loc>.csv, 
#        SP_allowable_missing_<loc>.csv
#   plots/SP_MC_plot_<loc>.png (space | time), 
#         SP_sample_size_space_plot_<loc>.png,
#         SP_sample_size_time_plot_<loc>.png,
#         SP_sensitivity_sampling_space_metrics_plot_<loc>.png,
#         SP_sensitivity_sampling_time_metrics_plot_<loc>.png,
#         SP_sensitivity_missing_data_plot_<loc>.png, 
#         SP_sensitivity_distribution_plot_<loc>.png,
#         SP_network_map_<loc>.png

# HOW TO RUN: fill in the GitHub settings below (owner, repo, branch, folder), then Source the
# whole script (or run top to bottom). Results go to ./output/data and ./output/plots on this computer.
# To run one location only, set locations_to_run <- "nm" (or "br") near the bottom.

#### Setup ####
library(tidyverse)
library(patchwork)
library(matrixStats)


#GitHub repository
github_owner  <- "Watershed-QuEST"   
github_repo   <- "Spatiotemporal_metrics"  
github_branch <- "main"        
github_folder <- "data"        

# Outputs to local device
# To save somewhere else, set output_dir to a full path, e.g. output_dir <- "~/Documents/sp_results"
output_dir   <- file.path(getwd(), "output")
data_out_dir <- file.path(output_dir, "data")    # summary tables (CSV)
plot_dir     <- file.path(output_dir, "plots")   # figures (PNG)
dir.create(data_out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(plot_dir,     showWarnings = FALSE, recursive = TRUE)

## Read file from GitHub
read_input <- function(file_name) {
  path <- paste(c(github_folder[nzchar(github_folder)], file_name), collapse = "/")
  url  <- paste0("https://raw.githubusercontent.com/", github_owner, "/", github_repo, "/",
                 github_branch, "/", path)
  tryCatch(
    read_csv(url, show_col_types = FALSE),
    error = function(e) stop("Could not read ", url, "\nCheck github_owner, github_repo, github_branch, ",
                             "github_folder and the file name (and that the repository is public).\n",
                             "Original error: ", conditionMessage(e), call. = FALSE))
}

# Constituents 
constituents <- c("NPOC..mg.C.L.", "TDN..mg.N.L.")

# The two ways of calculating spatial persistence
metrics <- c("SPfwmc", "SPpairs")

# Locations and their real number of sampled sites -- update if that changes
locations <- tibble(loc = c("nm", "br"), actual_n_sites = c(23, 19))

actual_n_campaigns <- 3   # real number of campaigns sampled -- same for nm and br

n_iter        <- 10000                      # Monte Carlo iterations
site_grid     <- c(3:50, 75, 100, 150, 300) # site counts to test
campaign_grid <- c(3:30, 40, 50, 60)        # campaign counts to test
missing_grid  <- c(0.05, 0.10, 0.2, 0.3, 0.4, 0.50, 0.6, 0.7, 0.8)  # fraction missing

# SPpairs settings
sppairs_stat     <- "mean"  # how per-campaign SPpairs values combine into one number per draw: "mean" or "median"
min_shared_sites <- 3       # two campaigns need at least this many sites sampled in both

# Optimum / tolerance settings
bias_tol          <- 10    # percent; acceptable bias vs. model truth
elbow_fraction    <- 0.05  # elbow = marginal gain dropped to this fraction of its steepest value
bias_tol_missing  <- 10    # percent; acceptable bias vs. no-missing-data baseline
width_tol_missing <- 20    # percent; acceptable P05-P95 band width relative to baseline

# Distribution (mainstem vs. tributary) settings
shift_fraction            <- 0.99  # how far to move the real mainstem fraction toward each extreme
mainstem_frac_of_total    <- 0.06  # mainstem = Area_m2 >= this fraction of the largest area (tune)
min_separation_mainstem_m <- 400   # minimum spacing between mainstem candidate points
min_separation_trib_m     <- 400   # minimum spacing between tributary candidate points

#### Helper functions ####

## Row medians 
row_medians <- function(m) {
  out <- matrixStats::rowMedians(m, na.rm = TRUE)
  out[is.nan(out)] <- NA_real_    # rows with no values -> NA
  out
}

## Combine per-campaign values into one number per draw
agg_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
sp_agg   <- function(x) if (all(is.na(x))) NA_real_ else match.fun(sppairs_stat)(x, na.rm = TRUE)

## The calculation, for any sites x campaigns matrix (NA allowed; optional Q weights).
## SPpairs uses pairwise-complete correlations between campaigns. by_campaign = TRUE returns one row per campaign for both metrics.
calc_sp_mat <- function(mat, w = NULL, by_campaign = FALSE) {
  ## --- SPfwmc
  if (is.null(w)) {
    fwmc <- rowMeans(mat, na.rm = TRUE)
  } else {
    ok   <- !is.na(mat) & !is.na(w)  # readings with missing Q are left out of the FWMC
    fwmc <- rowSums(ifelse(ok, mat * w, 0)) / rowSums(ifelse(ok, w, 0))
  }
  fwmc[!is.finite(fwmc)] <- NA_real_
  rho_fwmc <- vapply(seq_len(ncol(mat)), function(j) {
    keep <- !is.na(fwmc) & !is.na(mat[, j])
    if (sum(keep) < 3) return(NA_real_)
    suppressWarnings(cor(fwmc[keep], mat[keep, j], method = "spearman"))
  }, numeric(1))
  
  ## --- SPpairs
  has_na <- anyNA(mat)
  cm <- suppressWarnings(cor(mat, method = "spearman",
                             use = if (has_na) "pairwise.complete.obs" else "everything"))
  if (has_na) {
    cm[crossprod(1 * !is.na(mat)) < min_shared_sites] <- NA_real_   # too few shared sites
  } else if (nrow(mat) < min_shared_sites) {
    cm[] <- NA_real_
  }
  diag(cm) <- NA_real_
  rho_pairs <- row_medians(cm)
  
  if (by_campaign) {
    return(tibble(CampaignID = colnames(mat), SPfwmc = rho_fwmc, SPpairs = rho_pairs))
  }
  c(SPfwmc = agg_mean(rho_fwmc), SPpairs = sp_agg(rho_pairs))
}

## Rank-once shortcut, used ONLY in the campaign-sampling analysis. It returns the same two
## numbers as calc_sp_mat() for a COMPLETE sites x campaigns matrix (no NA, no Q weights), but
## takes ranks that were computed beforehand:
##   r_mat   = sites x campaigns matrix of RANKS of the sites within each campaign
##   fw_rank = ranks of the sites' long-term value (mean across the campaigns being used)

calc_sp_from_ranks <- function(r_mat, fw_rank) {
  sp_fwmc <- suppressWarnings(mean(cor(fw_rank, r_mat)))
  if (ncol(r_mat) < 2) {
    sp_pairs <- NA_real_
  } else {
    cm <- suppressWarnings(cor(r_mat))    # campaign x campaign Spearman correlations
    diag(cm) <- NA_real_
    sp_pairs <- sp_agg(row_medians(cm))
  }
  c(SPfwmc = sp_fwmc, SPpairs = sp_pairs)
}

## Self-check. Runs three versions of the calculation on a small made-up dataset (12 sites x
## 5 campaigns) and prints them side by side:
##   1. Script_calculation: calc_sp_mat(), the function used everywhere in this script
##   2. Step_by_step:       the same calculation written out with plain loops
##   3. Rank_once_shortcut: calc_sp_from_ranks(), used only in the campaign analysis
## It STOPS with an error if any version differs from the step-by-step one.
## If they all agree you will see "Self-check passed".
check_sp_equivalence <- function() {
  set.seed(1)
  tm <- matrix(rlnorm(12 * 5), nrow = 12, ncol = 5, dimnames = list(NULL, paste0("c", 1:5)))
  fw <- rowMeans(tm)
  step_fwmc  <- agg_mean(sapply(1:5, function(t) cor(fw, tm[, t], method = "spearman")))
  step_pairs <- sp_agg(sapply(1:5, function(t)
    median(sapply(setdiff(1:5, t), function(s) cor(tm[, t], tm[, s], method = "spearman")))))
  got   <- calc_sp_mat(tm)
  short <- calc_sp_from_ranks(apply(tm, 2, rank), rank(fw))
  check <- data.frame(Metric = c("SPfwmc", "SPpairs"),
                      Script_calculation = c(got[["SPfwmc"]], got[["SPpairs"]]),
                      Step_by_step       = c(step_fwmc, step_pairs),
                      Rank_once_shortcut = c(short[["SPfwmc"]], short[["SPpairs"]]))
  check$Diff_script   <- check$Script_calculation - check$Step_by_step
  check$Diff_shortcut <- check$Rank_once_shortcut - check$Step_by_step
  print(check)
  if (any(abs(c(check$Diff_script, check$Diff_shortcut)) > 1e-8)) {
    stop("Self-check FAILED: the versions give different results (see the Diff columns above).", call. = FALSE)
  }
  cat("Self-check passed: all versions give the same results.\n")
}

## sample() misbehaves when x is a single number, so index explicitly
resample <- function(x, size) x[sample.int(length(x), size)]

## Thin points so none are closer than min_dist 
decluster_points <- function(predids, coords_lookup, min_dist, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  pts       <- coords_lookup %>% filter(predID %in% predids)
  keep      <- character(0)
  remaining <- pts
  while (nrow(remaining) > 0) {
    pick      <- remaining[sample(nrow(remaining), 1), ]
    keep      <- c(keep, pick$predID)
    d         <- sqrt((remaining$X - pick$X)^2 + (remaining$Y - pick$Y)^2)
    remaining <- remaining[d >= min_dist, ]
  }
  keep
}

## Turn an iterations x metrics matrix of draws into long format, one block per metric.
## refs = named list of named vectors (one value per metric), e.g.
##   list(Ref_SP_Real = c(SPfwmc = , SPpairs = ), Ref_SP_MC = c(...)); ... = id columns
long_draws <- function(draws, refs, ...) {
  base <- list(...)
  map_dfr(metrics, function(mt) {
    ref_cols <- lapply(refs, function(r) r[[mt]])
    tibble(!!!base, Metric = mt, SP = draws[, mt], !!!ref_cols)
  })
}

## Summarize sample-size MC draws (used for both space and time)
summarize_sample_size_mc <- function(res) {
  res %>%
    group_by(Constituent, Metric, N) %>%
    summarize(Median_SP = median(SP, na.rm = TRUE),
              P05_SP = quantile(SP, 0.05, na.rm = TRUE),
              P95_SP = quantile(SP, 0.95, na.rm = TRUE),
              SD_SP = sd(SP, na.rm = TRUE),
              Pct_Undefined = mean(is.na(SP)) * 100,
              Ref_SP_Real = first(Ref_SP_Real),
              Ref_SP_MC = first(Ref_SP_MC),
              .groups = "drop") %>%
    mutate(Pct_Bias_vs_MC     = (Median_SP - Ref_SP_MC) / Ref_SP_MC * 100,
           Pct_Bias_vs_Real   = (Median_SP - Ref_SP_Real) / Ref_SP_Real * 100,
           Pct_Gap_Real_vs_MC = (Ref_SP_Real - Ref_SP_MC) / Ref_SP_MC * 100,
           Rel_Width_Pct      = (P95_SP - P05_SP) / Ref_SP_MC * 100)
}

## SP vs N with reference lines and bias annotation (rows = constituent, columns = metric)
plot_sample_size_mc <- function(summary_df, actual_n, xlab, title, real_label) {
  bias_annot <- summary_df %>% filter(N == actual_n) %>%
    mutate(label = sprintf("At N=%d: %+.1f%% bias", N, Pct_Bias_vs_MC))
  
  ggplot(summary_df, aes(x = N, y = Median_SP)) +
    geom_ribbon(aes(ymin = P05_SP, ymax = P95_SP), fill = "grey70", alpha = 0.5) +
    geom_line() + geom_point(size = 1.2) +
    geom_hline(aes(yintercept = Ref_SP_MC, color = "Model truth (MC population)"), linetype = "dashed") +
    geom_hline(aes(yintercept = Ref_SP_Real, color = real_label), linetype = "dashed") +
    geom_vline(xintercept = actual_n, color = "red", linetype = "dotted") +
    geom_text(data = bias_annot, aes(x = Inf, y = Inf, label = label),
              hjust = 1.1, vjust = 1.5, size = 3, color = "red", inherit.aes = FALSE) +
    scale_color_manual(name = "Reference",
                       values = setNames(c("blue", "darkgreen"),
                                         c("Model truth (MC population)", real_label))) +
    facet_grid(Constituent ~ Metric, scales = "free_y") +
    labs(x = xlab, y = "Median, 5th-95th pct band", title = title,
         subtitle = "Dashed = reference value; dotted red = actual sample size") +
    theme_bw() +
    theme(legend.position = "bottom")
}

## Percent bias, SD, and relative band width vs N, metrics compared directly
plot_sensitivity_metrics <- function(summary_df, actual_n, xlab, title) {
  base <- list(aes(x = N, color = Metric, linetype = Constituent),
               geom_line(), geom_point(size = 1.2),
               geom_vline(xintercept = actual_n, color = "red", linetype = "dotted"),
               theme_bw())
  p_bias <- ggplot(summary_df, aes(y = Pct_Bias_vs_MC)) + base +
    geom_hline(yintercept = 0, color = "grey40") +
    geom_hline(yintercept = c(-bias_tol, bias_tol), linetype = "dashed", color = "grey60") +
    labs(x = xlab, y = "Percent bias vs. model truth (%)", title = "Bias")
  p_sd <- ggplot(summary_df, aes(y = SD_SP)) + base +
    labs(x = xlab, y = "SD across MC draws", title = "Spread (SD)")
  p_width <- ggplot(summary_df, aes(y = Rel_Width_Pct)) + base +
    labs(x = xlab, y = "5th-95th band width (% of model truth)", title = "Relative band width")
  (p_bias | p_sd | p_width) + plot_layout(guides = "collect") + plot_annotation(title = title) &
    theme(legend.position = "bottom")
}

## Optimal N by (1) precision elbow and (2) bias tolerance, per constituent and metric
compute_optimal_n <- function(summary_df) {
  summary_df %>%
    group_by(Constituent, Metric) %>%
    arrange(N, .by_group = TRUE) %>%
    group_modify(function(d, key) {
      n_vals    <- d$N
      width_pct <- (d$P95_SP - d$P05_SP) / d$Ref_SP_MC * 100
      
      ## Criterion 1: precision elbow
      marginal_rate   <- -diff(width_pct) / diff(n_vals)
      elbow_idx       <- which(marginal_rate <= elbow_fraction * max(marginal_rate, na.rm = TRUE))[1]
      n_opt_precision <- if (is.na(elbow_idx)) NA_real_ else n_vals[elbow_idx + 1]
      
      ## Criterion 2: smallest N from which bias stays within tolerance
      within_tol   <- abs(d$Pct_Bias_vs_MC) <= bias_tol
      stays_within <- sapply(seq_along(within_tol), function(i) all(within_tol[i:length(within_tol)]))
      bias_idx     <- which(stays_within)[1]
      n_opt_bias   <- if (is.na(bias_idx)) NA_real_ else n_vals[bias_idx]
      
      tibble(N_optimal_precision = n_opt_precision, N_optimal_bias = n_opt_bias)
    }) %>%
    ungroup()
}

## Linear-interpolate the missing-data rate at which a metric (bias or band width,
## both as % of the baseline) first crosses a tolerance
find_allowable_pct <- function(pct_missing_vals, metric_vals, tol) {
  pct_missing_vals <- c(0, pct_missing_vals)
  metric_vals      <- c(0, metric_vals)
  if (anyNA(metric_vals)) {
    # undefined draws at high missingness: use only the rates before the first NA
    first_na         <- which(is.na(metric_vals))[1]
    pct_missing_vals <- pct_missing_vals[seq_len(first_na - 1)]
    metric_vals      <- metric_vals[seq_len(first_na - 1)]
  }
  if (length(metric_vals) < 2) return(0)
  if (all(metric_vals <= tol)) {
    max(pct_missing_vals)           # never crosses tolerance in the tested range
  } else if (metric_vals[2] > tol) {
    0                               # already exceeds tolerance at the smallest tested rate
  } else {
    approx(x = metric_vals, y = pct_missing_vals, xout = tol, ties = "ordered")$y
  }
}

#### Run one location: runs every analysis and saves every plot and table ####
run_location <- function(loc) {
  actual_n_sites <- locations$actual_n_sites[locations$loc == loc]
  cat("\n=====", toupper(loc), "=====\n")
  set.seed(42)
  
  #### Load data ####
  clean              <- read_input(paste0(loc, "_clean.csv"))
  synthetic_extended <- read_input(paste0(loc, "_synthetic_with_real.csv"))
  
  # Campaigns and synthetic locations that correspond to the real survey
  real_campaign_nums <- synthetic_extended %>% filter(Source == "real") %>% pull(CampaignNum) %>% unique()
  real_predids       <- synthetic_extended %>% filter(Source == "real") %>% pull(predID) %>% unique()
  
  ## Synthetic population: one sites (predID) x campaigns matrix per constituent
  pop_mats <- lapply(setNames(constituents, constituents), function(cc) {
    wide <- synthetic_extended %>%
      filter(Constituent == cc) %>%
      select(predID, CampaignNum, Conc) %>%
      pivot_wider(names_from = CampaignNum, values_from = Conc) %>%
      arrange(predID)
    mat <- as.matrix(wide[, -1])
    rownames(mat) <- wide$predID
    mat <- mat[, as.character(sort(unique(synthetic_extended$CampaignNum))), drop = FALSE]
    
    # The synthetic population should have every site in every campaign; drop any incomplete site
    n_incomplete <- sum(!complete.cases(mat))
    if (n_incomplete > 0) {
      message(loc, " / ", cc, ": dropping ", n_incomplete, " predIDs with missing campaigns")
      mat <- mat[complete.cases(mat), , drop = FALSE]
    }
    mat
  })
  
  ## Real data: sites x campaigns matrices of concentration and discharge (Q)
  real_mats <- lapply(setNames(constituents, constituents), function(cc) {
    d <- clean %>% select(Site, CampaignID, Q, Value = all_of(cc)) %>% filter(!is.na(Value))
    list(val = tapply(d$Value, list(d$Site, d$CampaignID), mean),
         q   = tapply(d$Q,     list(d$Site, d$CampaignID), mean))
  })
  
  #### Look at real data ####
  ## Both metrics per real campaign (SPfwmc should match SPfwmc_by_campaign.csv from PART B)
  real_sp <- map_dfr(constituents, function(cc) {
    calc_sp_mat(real_mats[[cc]]$val, real_mats[[cc]]$q, by_campaign = TRUE) %>%
      mutate(Constituent = cc, .before = 1)
  })
  print(real_sp)
  write_csv(real_sp %>% mutate(Catchment = loc), file.path(data_out_dir, paste0("SP_real_by_campaign_", loc, ".csv")))
  
  #### Varying sample size in space ####
  cat('[', loc, '] running space sample-size MC...\n', sep = '')
  ## Per iteration: draw a random set of actual_n_campaigns campaigns, then
  ## subsample N sites and compute both metrics (FWMC is built from those campaigns only).
  
  space_results_list <- list()
  for (cc in constituents) {
    pop_mat <- pop_mats[[cc]]
    m       <- nrow(pop_mat)   # number of synthetic locations
    K       <- ncol(pop_mat)   # number of synthetic campaigns
    this_site_grid <- sort(unique(c(site_grid[site_grid <= m], m)))  # always test the full population too
    
    ## "Realized truth": both metrics for the real-equivalent campaigns over all m locations
    real_cols   <- which(colnames(pop_mat) %in% as.character(real_campaign_nums))
    ref_sp_real <- calc_sp_mat(pop_mat[, real_cols, drop = FALSE])
    
    ## One random campaign set per iteration (shared across all N, so results are paired)
    camp_sets <- replicate(n_iter, sample(K, actual_n_campaigns))
    
    ## "Model truth": full-population value (all m locations) for each campaign set,
    ## averaged across iterations, so the median converges to it as N -> m.
    full_pop  <- t(apply(camp_sets, 2, function(ci) calc_sp_mat(pop_mat[, ci, drop = FALSE])))
    ref_sp_mc <- colMeans(full_pop, na.rm = TRUE)
    
    mc_results <- list()
    for (n in this_site_grid) {
      draws <- matrix(NA_real_, nrow = n_iter, ncol = 2, dimnames = list(NULL, metrics))
      for (i in seq_len(n_iter)) {
        idx        <- sample(m, n)
        sub        <- pop_mat[idx, camp_sets[, i], drop = FALSE]
        draws[i, ] <- calc_sp_from_ranks(apply(sub, 2, rank), rank(rowMeans(sub)))
      }
      mc_results[[paste(n)]] <- long_draws(draws, list(Ref_SP_Real = ref_sp_real, Ref_SP_MC = ref_sp_mc),
                                           Constituent = cc, N = n)
    }
    space_results_list[[cc]] <- bind_rows(mc_results)
  }
  space_mc_summary <- summarize_sample_size_mc(bind_rows(space_results_list))
  
  p_space <- plot_sample_size_mc(space_mc_summary, actual_n_sites, "Sample size (N sites)",
                                 paste0("Spatial sample-size sensitivity -- ", loc),
                                 "Realized truth (real campaigns)")
  p_space_metrics <- plot_sensitivity_metrics(space_mc_summary, actual_n_sites, "Sample size (N sites)",
                                              paste0("SPfwmc vs SPpairs: bias and spread vs. N sites -- ", loc))
  print(p_space)
  ggsave(file.path(plot_dir, paste0("SP_sample_size_space_plot_", loc, ".png")), p_space, width = 9, height = 8, dpi = 150)
  print(p_space_metrics)
  ggsave(file.path(plot_dir, paste0("SP_sensitivity_sampling_space_metrics_plot_", loc, ".png")),
         p_space_metrics, width = 13, height = 4.5, dpi = 150)
  
  optimal_n_sites <- compute_optimal_n(space_mc_summary)
  print(optimal_n_sites)
  
  #### Varying sample size in time ####
  cat('[', loc, '] running time sample-size MC...\n', sep = '')
  ## Per iteration: draw a random set of actual_n_sites sites (a hypothetical network),
  ## then subsample N campaigns. Uses the rank-once shortcut (calc_sp_from_ranks, defined above):
  ## the random draws are unchanged; only the repeated ranking is saved.
  
  time_results_list <- list()
  for (cc in constituents) {
    pop_mat <- pop_mats[[cc]]
    m       <- nrow(pop_mat)
    K       <- ncol(pop_mat)
    this_campaign_grid <- sort(unique(c(campaign_grid[campaign_grid <= K], K)))
    G <- length(this_campaign_grid)
    
    ## "Realized truth": both metrics at the real-equivalent sites over all K campaigns
    real_rows   <- which(rownames(pop_mat) %in% real_predids)
    ref_sp_real <- calc_sp_mat(pop_mat[real_rows, , drop = FALSE])
    
    sp_draws <- array(NA_real_, dim = c(n_iter, G, 2), dimnames = list(NULL, NULL, metrics))
    full_pop <- matrix(NA_real_, nrow = n_iter, ncol = 2, dimnames = list(NULL, metrics))
    for (i in seq_len(n_iter)) {
      sub   <- pop_mat[sample(m, actual_n_sites), , drop = FALSE]  # random site set (the random draw)
      r_sub <- apply(sub, 2, rank)    # rank the sites within each campaign ONCE for this site set
      
      ## "Model truth" for this network: both metrics using ALL K campaigns
      full_pop[i, ] <- calc_sp_from_ranks(r_sub, rank(rowMeans(sub)))
      
      for (g in seq_len(G)) {
        idx <- sample(K, this_campaign_grid[g])                    # random campaigns (the random draw)
        ## reuse the stored within-campaign ranks; re-rank the long-term value (it depends on idx)
        sp_draws[i, g, ] <- calc_sp_from_ranks(r_sub[, idx, drop = FALSE],
                                               rank(rowMeans(sub[, idx, drop = FALSE])))
      }
    }
    ref_sp_mc <- colMeans(full_pop, na.rm = TRUE)
    
    time_results_list[[cc]] <- map_dfr(seq_len(G), function(g) {
      long_draws(sp_draws[, g, ], list(Ref_SP_Real = ref_sp_real, Ref_SP_MC = ref_sp_mc),
                 Constituent = cc, N = this_campaign_grid[g])
    })
  }
  time_mc_summary <- summarize_sample_size_mc(bind_rows(time_results_list))
  
  p_time <- plot_sample_size_mc(time_mc_summary, actual_n_campaigns, "Sample size (N campaigns)",
                                paste0("Temporal sample-size sensitivity -- ", loc),
                                "Realized truth (real sites)")
  p_time_metrics <- plot_sensitivity_metrics(time_mc_summary, actual_n_campaigns, "Sample size (N campaigns)",
                                             paste0("SPfwmc vs SPpairs: bias and spread vs. N campaigns -- ", loc))
  print(p_time)
  ggsave(file.path(plot_dir, paste0("SP_sample_size_time_plot_", loc, ".png")), p_time, width = 9, height = 8, dpi = 150)
  print(p_time_metrics)
  ggsave(file.path(plot_dir, paste0("SP_sensitivity_sampling_time_metrics_plot_", loc, ".png")),
         p_time_metrics, width = 13, height = 4.5, dpi = 150)
  
  optimal_n_campaigns <- compute_optimal_n(time_mc_summary)
  print(optimal_n_campaigns)
  write_csv(bind_rows(optimal_n_sites %>% mutate(Analysis = "Space (N sites)"),
                      optimal_n_campaigns %>% mutate(Analysis = "Time (N campaigns)")) %>%
              mutate(Catchment = loc) %>% relocate(Catchment, Analysis),
            file.path(data_out_dir, paste0("SP_optimal_N_", loc, ".csv")))
  
  ## Combined sample-size outputs (space + time)
  p_mc <- (p_space | p_time)
  print(p_mc)
  ggsave(file.path(plot_dir, paste0("SP_MC_plot_", loc, ".png")), p_mc, width = 18, height = 8, dpi = 150)
  
  mc_summary <- bind_rows(space_mc_summary %>% mutate(Analysis = "Space (N sites)"),
                          time_mc_summary  %>% mutate(Analysis = "Time (N campaigns)")) %>%
    mutate(Catchment = loc) %>%
    relocate(Catchment, Analysis)
  write_csv(mc_summary, file.path(data_out_dir, paste0("SP_MC_summary_", loc, ".csv")))
  
  #### Testing missing-data tolerance ####
  cat('[', loc, '] running missing-data MC...\n', sep = '')
  ## Starting from the real data as collected (3 real campaigns, ~actual_n_sites sites),
  ## randomly drop INDIVIDUAL site x campaign readings (not whole campaigns, which would
  ## only allow 3 coarse outcomes). Q-weighted FWMC, SPfwmc and SPpairs are recomputed from
  ## whatever remains. Draws where a metric cannot be computed are NA (Pct_Undefined).
  
  missing_mc_results_list <- list()
  for (cc in constituents) {
    val_mat <- real_mats[[cc]]$val
    q_mat   <- real_mats[[cc]]$q
    obs_idx <- which(!is.na(val_mat))
    n_obs   <- length(obs_idx)
    
    ## Baseline: both metrics using all real readings (no missingness)
    ref_sp_missing <- calc_sp_mat(val_mat, q_mat)
    
    mc_results <- list()
    for (pct_missing in missing_grid) {
      n_keep <- max(1, round(n_obs * (1 - pct_missing)))
      draws  <- matrix(NA_real_, nrow = n_iter, ncol = 2, dimnames = list(NULL, metrics))
      for (i in seq_len(n_iter)) {
        keep        <- sample(obs_idx, n_keep)
        val_k       <- matrix(NA_real_, nrow(val_mat), ncol(val_mat), dimnames = dimnames(val_mat))
        q_k         <- val_k
        val_k[keep] <- val_mat[keep]
        q_k[keep]   <- q_mat[keep]
        draws[i, ]  <- calc_sp_mat(val_k, q_k)
      }
      mc_results[[paste(pct_missing)]] <- long_draws(draws, list(Ref_SP_Missing = ref_sp_missing),
                                                     Constituent = cc, Pct_Missing = pct_missing * 100)
    }
    missing_mc_results_list[[cc]] <- bind_rows(mc_results)
  }
  missing_mc_results <- bind_rows(missing_mc_results_list)
  
  missing_mc_summary <- missing_mc_results %>%
    group_by(Constituent, Metric, Pct_Missing) %>%
    summarize(Median_SP = median(SP, na.rm = TRUE),
              P05_SP = quantile(SP, 0.05, na.rm = TRUE),
              P95_SP = quantile(SP, 0.95, na.rm = TRUE),
              SD_SP = sd(SP, na.rm = TRUE),
              Pct_Undefined = mean(is.na(SP)) * 100,
              Ref_SP_Missing = first(Ref_SP_Missing), .groups = "drop") %>%
    mutate(Pct_Bias = (Median_SP - Ref_SP_Missing) / Ref_SP_Missing * 100)
  write_csv(missing_mc_summary %>% mutate(Catchment = loc),
            file.path(data_out_dir, paste0("SP_missing_data_summary_", loc, ".csv")))
  
  p_missing <- ggplot(missing_mc_summary, aes(x = Pct_Missing, y = Median_SP)) +
    geom_ribbon(aes(ymin = P05_SP, ymax = P95_SP), fill = "grey70", alpha = 0.5) +
    geom_line() + geom_point(size = 1.5) +
    geom_hline(aes(yintercept = Ref_SP_Missing), color = "blue", linetype = "dashed") +
    facet_grid(Metric ~ Constituent, scales = "free_y") +
    labs(x = "Missing data (%)", y = "Median, 5th-95th pct band",
         title = paste0("Missing-data tolerance -- ", loc),
         subtitle = paste0("Blue dashed = no-missing-data baseline (", actual_n_campaigns,
                           " real campaigns, ~", actual_n_sites, " sites)")) +
    theme_bw()
  print(p_missing)
  ggsave(file.path(plot_dir, paste0("SP_sensitivity_missing_data_plot_", loc, ".png")),
         p_missing, width = 8, height = 6, dpi = 150)
  
  ## Maximum allowable % missing data (bias and band width), interpolated between grid values
  allowable_missing <- missing_mc_summary %>%
    group_by(Constituent, Metric) %>%
    arrange(Pct_Missing, .by_group = TRUE) %>%
    group_modify(function(d, key) {
      width_pct           <- (d$P95_SP - d$P05_SP) / d$Ref_SP_Missing * 100
      pct_allowable_bias  <- find_allowable_pct(d$Pct_Missing, abs(d$Pct_Bias), bias_tol_missing)
      pct_allowable_width <- find_allowable_pct(d$Pct_Missing, width_pct, width_tol_missing)
      tibble(Allowable_Pct_Missing_Bias  = pct_allowable_bias,
             Allowable_Pct_Missing_Width = pct_allowable_width,
             Allowable_Pct_Missing       = min(pct_allowable_bias, pct_allowable_width))
    }) %>%
    ungroup()
  print(allowable_missing)
  write_csv(allowable_missing %>% mutate(Catchment = loc),
            file.path(data_out_dir, paste0("SP_allowable_missing_", loc, ".csv")))
  
  #### Varying spatial distribution of sites (mainstem vs. tributary) ####
  cat('[', loc, '] running distribution MC...\n', sep = '')
  ## Holds N fixed at actual_n_sites and varies where those sites sit in the network:
  ## tributary-dominated, uniform (the real network's own mainstem:tributary mix), or
  ## mainstem-dominated. "Mainstem-like" = Area_m2 >= mainstem_frac_of_total x the largest
  ## drainage area (from *_predpts_attributes.csv).
  
  predpts_attrs <- read_input(paste0(loc, "_predpts_attributes.csv"))
  
  # Keep only locations that are in the synthetic population
  site_ids      <- rownames(pop_mats[[1]])
  predpts_attrs <- predpts_attrs %>% filter(predID %in% site_ids)
  area_lookup   <- setNames(predpts_attrs$Area_m2, predpts_attrs$predID)
  
  mainstem_threshold <- mainstem_frac_of_total * max(predpts_attrs$Area_m2)
  is_mainstem_all    <- area_lookup >= mainstem_threshold
  
  # Real sites' own mainstem fraction (full, un-thinned classification)
  real_in_lookup <- real_predids[real_predids %in% names(area_lookup)]
  p_real         <- mean(is_mainstem_all[real_in_lookup])
  
  # Nearest-neighbor spacing, to help choose the minimum separation distance
  nn_dist_mat <- as.matrix(dist(predpts_attrs[, c("X", "Y")]))
  diag(nn_dist_mat) <- NA
  print(summary(apply(nn_dist_mat, 1, min, na.rm = TRUE)))
  
  # Candidate pools, thinned so points are mutually separated
  mainstem_predids_pool <- names(area_lookup)[is_mainstem_all]
  trib_predids_pool     <- names(area_lookup)[!is_mainstem_all]
  mainstem_predids_thin <- decluster_points(mainstem_predids_pool, predpts_attrs, min_separation_mainstem_m, seed = 1)
  trib_predids_thin     <- decluster_points(trib_predids_pool,     predpts_attrs, min_separation_trib_m,     seed = 2)
  
  cat("Mainstem pool:", length(mainstem_predids_pool), "-> thinned to", length(mainstem_predids_thin), "\n")
  cat("Tributary pool:", length(trib_predids_pool), "-> thinned to", length(trib_predids_thin), "\n")
  cat("Need at least", actual_n_sites, "candidates available in the more restrictive pool.\n")
  
  # Simple map of the mainstem/tributary sampling pools
  predpts_attrs <- predpts_attrs %>%
    mutate(Group = case_when(
      predID %in% mainstem_predids_thin ~ "Mainstem (sampling pool)",
      predID %in% trib_predids_thin     ~ "Tributary (sampling pool)",
      is_mainstem_all[predID]           ~ "Mainstem (thinned out)",
      TRUE                              ~ "Tributary (thinned out)"))
  p_network_map <- ggplot(predpts_attrs, aes(x = X, y = Y, color = Group)) +
    geom_point(size = 1.8, alpha = 0.8) +
    coord_equal() +
    scale_color_manual(values = c("Mainstem (sampling pool)"  = "red",
                                  "Tributary (sampling pool)" = "orange",
                                  "Mainstem (thinned out)"    = "grey",
                                  "Tributary (thinned out)"   = "#2e86c1")) +
    labs(title = paste0(toupper(loc), ": mainstem/tributary sampling pools"),
         x = NULL, y = NULL, color = NULL) +
    theme_minimal()
  print(p_network_map)
  ggsave(file.path(plot_dir, paste0("SP_network_map_", loc, ".png")), p_network_map, width = 7, height = 6, dpi = 150)
  
  scenarios <- tibble(
    Scenario = c("Tributary-dominated", "Uniform (real mix)", "Mainstem-dominated"),
    Target_mainstem_frac = c(p_real * (1 - shift_fraction), p_real,
                             p_real + shift_fraction * (1 - p_real)))
  
  distribution_mc_results_list <- list()
  for (cc in constituents) {
    pop_mat <- pop_mats[[cc]]
    m       <- nrow(pop_mat)
    K       <- ncol(pop_mat)
    
    # Row indices of the thinned pools in this constituent's matrix
    mainstem_idx <- match(mainstem_predids_thin, rownames(pop_mat))
    trib_idx     <- match(trib_predids_thin,     rownames(pop_mat))
    
    # Same realization logic as the space analysis: random campaign set per iteration
    real_cols   <- which(colnames(pop_mat) %in% as.character(real_campaign_nums))
    ref_sp_real <- calc_sp_mat(pop_mat[, real_cols, drop = FALSE])
    camp_sets   <- replicate(n_iter, sample(K, actual_n_campaigns))
    full_pop    <- t(apply(camp_sets, 2, function(ci) calc_sp_mat(pop_mat[, ci, drop = FALSE])))
    ref_sp_mc   <- colMeans(full_pop, na.rm = TRUE)
    
    mc_results <- list()
    for (s in seq_len(nrow(scenarios))) {
      scen_name  <- scenarios$Scenario[s]
      n_mainstem <- min(max(round(scenarios$Target_mainstem_frac[s] * actual_n_sites), 0), actual_n_sites)
      n_trib     <- actual_n_sites - n_mainstem
      if (n_mainstem > length(mainstem_idx) || n_trib > length(trib_idx)) {
        stop(loc, " / ", scen_name, ": not enough thinned candidates (need ", n_mainstem,
             " mainstem and ", n_trib, " tributary; have ", length(mainstem_idx), " and ",
             length(trib_idx), "). Reduce the min separation distances.")
      }
      
      draws <- matrix(NA_real_, nrow = n_iter, ncol = 2, dimnames = list(NULL, metrics))
      for (i in seq_len(n_iter)) {
        idx        <- c(resample(mainstem_idx, n_mainstem), resample(trib_idx, n_trib))
        sub        <- pop_mat[idx, camp_sets[, i], drop = FALSE]
        draws[i, ] <- calc_sp_from_ranks(apply(sub, 2, rank), rank(rowMeans(sub)))
      }
      mc_results[[scen_name]] <- long_draws(draws, list(Ref_SP_Real = ref_sp_real, Ref_SP_MC = ref_sp_mc),
                                            Constituent = cc, Scenario = scen_name)
    }
    distribution_mc_results_list[[cc]] <- bind_rows(mc_results)
  }
  distribution_mc_results <- bind_rows(distribution_mc_results_list)
  
  distribution_mc_summary <- distribution_mc_results %>%
    mutate(Scenario = factor(Scenario, levels = c("Tributary-dominated", "Uniform (real mix)", "Mainstem-dominated"))) %>%
    group_by(Constituent, Metric, Scenario) %>%
    summarize(Median_SP = median(SP, na.rm = TRUE),
              P05_SP = quantile(SP, 0.05, na.rm = TRUE),
              P95_SP = quantile(SP, 0.95, na.rm = TRUE),
              SD_SP = sd(SP, na.rm = TRUE),
              Ref_SP_Real = first(Ref_SP_Real),
              Ref_SP_MC = first(Ref_SP_MC), .groups = "drop") %>%
    mutate(Pct_Bias_vs_MC   = (Median_SP - Ref_SP_MC) / Ref_SP_MC * 100,
           Pct_Bias_vs_Real = (Median_SP - Ref_SP_Real) / Ref_SP_Real * 100)
  write_csv(distribution_mc_summary %>% mutate(Catchment = loc),
            file.path(data_out_dir, paste0("SP_distribution_summary_", loc, ".csv")))
  
  p_dist <- ggplot(distribution_mc_summary, aes(x = Scenario, y = Median_SP)) +
    geom_pointrange(aes(ymin = P05_SP, ymax = P95_SP)) +
    geom_hline(aes(yintercept = Ref_SP_MC, color = "Model truth (MC population)"), linetype = "dashed") +
    geom_hline(aes(yintercept = Ref_SP_Real, color = "Realized truth (real campaigns)"), linetype = "dashed") +
    scale_color_manual(name = "Reference",
                       values = c("Model truth (MC population)" = "blue",
                                  "Realized truth (real campaigns)" = "darkgreen")) +
    facet_grid(Metric ~ Constituent, scales = "free_y") +
    labs(x = NULL, y = "Median, 5th-95th pct band",
         title = paste0("Spatial sampling-distribution sensitivity -- ", loc),
         subtitle = paste0("N fixed at actual_n_sites = ", actual_n_sites, "; dashed = reference value")) +
    theme_bw() +
    theme(legend.position = "bottom", axis.text.x = element_text(angle = 20, hjust = 1))
  print(p_dist)
  ggsave(file.path(plot_dir, paste0("SP_sensitivity_distribution_plot_", loc, ".png")),
         p_dist, width = 8, height = 6, dpi = 150)
  
  cat("[", loc, "] done. Files saved to ", plot_dir, " and ", data_out_dir, "\n", sep = "")
  invisible(NULL)
}

#### Run ####
check_sp_equivalence()              # confirms the calculation matches an explicit version
locations_to_run <- "br"   # e.g. "nm" to run one location only
invisible(read_input(paste0(locations_to_run[1], "_clean.csv")))   # fail fast if the GitHub settings are wrong
cat("GitHub access OK.\n")
for (loc in locations_to_run) run_location(loc)
