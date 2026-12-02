#### READ ME ####

# Project: Spatiotemporal Metrics
# Author: Alex Webster, 2026-12-01

# Requires: 02_build_synthetic_data.R must be run to produce data/[dataset]_clean.csv
# for each dataset, plus the SSN objects (ssn_objects.rds / ssn_objects_br.rds).

# This script performs sensitivity analyses to answer the questions:
# 1) how much does a Source Area Residual (SAR) estimate vary depending on how many sites you sample?
# 2) how much does a SAR estimate vary depending on how much data is missing?
# 3) how much does a SAR estimate vary depending on how sampling sites are distributed on mainstems vs tributaries?

# SAR_ij = log10(Load_ij) - y_i, where y_i comes from a master regression
# (AQ model: log10(load) ~ log10(area) + log10(discharge)) refit on just the
# sampled sites each MC draw. Because each draw refits its own regression,
# mean residual is ~0 by OLS construction, so spread is the signal instead:
# sigma_hat (df-corrected residual SE, like summary(lm)$sigma), plus mean
# absolute residual as a robust companion. A light AQ-vs-area-only
# divergence check (sigma_hat ratio, flagged outside 0.67-1.5) rides along
# with the AQ-focused main results, without full duplicate plotting.

# Outputs:
#   data/sar_MC_summary_[nm|br].csv, plots/sar_MC_plot_[nm|br].png
#   data/sar_missing_data_summary_[nm|br].csv, plots/sar_missing_data_plot_[nm|br].png
#   data/sar_distribution_summary_[nm|br].csv, plots/sar_distribution_plot_[nm|br].png

#### Packages ####
library(tidyverse)
library(patchwork)
library(SSN2)

# source_area_residuals_updated.R calls three small plumbing helpers it
# doesn't define: by_constituent_and_watershed() (constituent/watershed
# dispatch), valid_identifier() (flags missing/blank IDs), and
# first_occurrence_rows() (duplicate-event resolution, only exercised when
# event_col is supplied). These normally live inside the watershedmetrics
# package, but we're deliberately NOT pulling them from there -- the package
# copy needs updating and we only want this standalone file's logic. So
# they're reimplemented here instead, scoped to exactly what this script
# does: a named load_col vector (one or more constituents), watershed_col
# and constituent_col always NULL, and event_col never supplied (every row
# passed to source_area_residuals() here is already one distinct site-level
# observation, so no duplicate-event check is ever needed).

valid_identifier <- function(x) {
  x_chr <- as.character(x)
  !is.na(x_chr) & trimws(x_chr) != ""
}

first_occurrence_rows <- function(key_df, label, valid) {
  # Not exercised anywhere in this script (we never pass event_col), but
  # defined so source_area_residuals() still has it available: keeps the
  # first row per key among valid rows, then the first among invalid rows
  # whose key has no valid row at all.
  key  <- do.call(paste, c(key_df, sep = "\r"))
  keep <- rep(FALSE, length(key))
  keep[valid]  <- !duplicated(key[valid])
  keep[!valid] <- !duplicated(key[!valid]) & !(key[!valid] %in% key[valid])
  if (anyDuplicated(key)) {
    warning("Duplicate ", label, " rows detected; keeping the first occurrence of each.", call. = FALSE)
  }
  keep
}

by_constituent_and_watershed <- function(data, load_col, watershed_col, constituent_col, fun) {
  if (!is.null(watershed_col) || !is.null(constituent_col)) {
    stop("This standalone build only supports a named load_col vector with ",
         "watershed_col and constituent_col left NULL -- the only calling ",
         "pattern this script uses.", call. = FALSE)
  }
  labels <- names(load_col)
  if (is.null(labels)) labels <- load_col
  
  group_results <- lapply(seq_along(load_col), function(k) {
    res <- fun(data, unname(load_col[[k]]))
    res$observations$Constituent      <- labels[k]
    res$by_site$Constituent           <- labels[k]
    res$watershed_summary$Constituent <- labels[k]
    res
  })
  
  list(
    observations      = bind_rows(lapply(group_results, `[[`, "observations")),
    by_site           = bind_rows(lapply(group_results, `[[`, "by_site")),
    watershed_summary = bind_rows(lapply(group_results, `[[`, "watershed_summary"))
  )
}

source("source-area-residuals_updated.R")
theme_set(theme_classic(base_size = 11))

#### ----- nm ----- ####
#### Configure in/outputs and file structure ####

data_out_dir <- "data"
plot_dir     <- "plots"

constituents <- c("NPOC..mg.C.L.", "TDN..mg.N.L.")

n_iter       <- 1000   # first-pass value; raise once the setup checks out
site_grid    <- c(3:50, 75, 100, 150, 300)
min_n_sample <- 5                # SAR needs more df than leverage; floor the grid

actual_n_sites <- 23
outlet_site_id <- "USF12"

aq_divergence_band <- c(0.67, 1.5)

set.seed(42)

clean              <- read_csv(file.path(data_out_dir, "nm_clean.csv"), show_col_types = FALSE)
field_setups       <- readRDS(file.path(data_out_dir, "nm_field_setups.rds"))
synthetic_extended <- read_csv(file.path(data_out_dir, "nm_synthetic_with_real.csv"), show_col_types = FALSE)
predpts_attrs      <- read_csv(file.path(data_out_dir, "nm_predpts_attributes.csv"), show_col_types = FALSE)
ssn_obj            <- readRDS(file.path(data_out_dir, "ssn_objects.rds"))$nm
area_lookup        <- setNames(predpts_attrs$Area_m2, predpts_attrs$predID)
outlet_predID      <- names(area_lookup)[which.max(area_lookup)]

real_campaign_nums <- synthetic_extended %>%
  filter(Source == "real") %>% pull(CampaignNum) %>% unique()

synthetic_extended <- synthetic_extended %>%
  filter(CampaignNum %in% real_campaign_nums)

real_predids <- synthetic_extended %>%
  filter(Source == "real") %>% pull(predID) %>% unique()

## Load = concentration x discharge; real Q is measured, so real Load is
## the exact mass flux; synthetic Load (below) uses bootstrapped discharge.
clean_prepped <- clean %>%
  mutate(Watershed = "nm", SpecificDischarge = Q / Area.m2) %>%
  mutate(across(all_of(constituents), ~ Q * ., .names = "Load_{.col}"))

## Each real site's own specific-discharge measurements, kept separate so the
## bootstrap below preserves real spatial structure instead of pooling across sites.
real_site_sd_pool <- split(clean_prepped$SpecificDischarge, clean_prepped$Site)

#### SAR-specific helpers (identical across nm/br and across all three analyses) ####

## df-corrected residual SE, analogous to summary(lm)$sigma -- naive sd()
## of refit-per-draw residuals is biased low at small N, this corrects for it.
sigma_from_resid <- function(resid, k) {
  df <- length(resid) - k
  if (df <= 0) return(NA_real_)
  sqrt(sum(resid^2) / df)
}

## Fit SAR on one draw's data (AQ by default, A as the lightweight check),
## return sigma_hat + mean|resid| + a fit-failure flag.
fit_sar_draw <- function(d, cc, model = "AQ") {
  # There's no `model` argument on source_area_residuals() itself -- A vs. AQ
  # is selected purely by whether discharge_col is supplied (NULL = area-only).
  k <- if (model == "AQ") 3 else 2
  if (nrow(d) < k + 1) return(c(sigma_hat = NA_real_, mean_abs_resid = NA_real_, failed = 1))
  out <- tryCatch(
    source_area_residuals(d, load_col = setNames(paste0("Load_", cc), cc), site_col = "Site",
                          contributing_area_col = "Area.m2",
                          discharge_col = if (model == "AQ") "Q" else NULL),
    error = function(e) NULL)
  if (is.null(out)) return(c(sigma_hat = NA_real_, mean_abs_resid = NA_real_, failed = 1))
  # a single named load_col means by_site already holds just this constituent's rows
  resid <- out$by_site$mean_source_area_residual
  c(sigma_hat = sigma_from_resid(resid, k), mean_abs_resid = mean(abs(resid), na.rm = TRUE), failed = 0)
}

## Assign each synthetic point to the real site it is genuinely upstream of
## (true network-routed distance via SSN2, not Euclidean or an area heuristic),
## so synthetic discharge is bootstrapped from a hydrologically sensible source.
assign_upstream_site <- function(ssn_object, outlet_site_id, valid_sites) {
  # ssn_get_stream_distmat()'s row/column names are SSN2's internal `pid`
  # values, NOT predID ("P1".."Pm") or Site -- same gotcha 02_build_synthetic_data.R
  # already works around. preds$predpts and obs both already carry plain pid/
  # predID/Site columns (confirmed directly in ssn_objects.rds), so build the
  # pid-keyed lookups straight from those rather than via ssn_get_netgeom(),
  # which adds a reformatting step we have no independent way to check here.
  pred_lookup     <- setNames(ssn_object$preds$predpts$predID, as.character(ssn_object$preds$predpts$pid))
  site_lookup_all <- setNames(ssn_object$obs$Site, as.character(ssn_object$obs$pid))
  
  dm <- ssn_get_stream_distmat(ssn_object, name = "predpts")
  a  <- t(dm$dist.net1.a)   # pred rows x obs cols (pid-named); a>0 -> pred upstream of obs
  b  <- dm$dist.net1.b      # pred rows x obs cols (pid-named); b>0 -> pred downstream of obs
  
  # Fail loudly here, with specifics, rather than three steps downstream as a
  # bare "subscript out of bounds" -- if the pid keys don't line up this says why.
  bad_pred <- setdiff(rownames(a), names(pred_lookup))
  bad_obs  <- setdiff(colnames(a), names(site_lookup_all))
  if (length(bad_pred) || length(bad_obs)) {
    stop("assign_upstream_site(): ", length(bad_pred), " predpt pid(s) and ", length(bad_obs),
         " obs pid(s) in the distance matrix aren't in preds$predpts$pid / obs$pid.", call. = FALSE)
  }
  
  # ssn_object$obs can include sites with no entry in clean_prepped (and so no
  # specific-discharge pool to bootstrap from) -- restrict candidates to sites
  # that actually have data, so every assignment is guaranteed usable.
  keep_pid    <- names(site_lookup_all)[site_lookup_all %in% valid_sites]
  a           <- a[, keep_pid, drop = FALSE]
  b           <- b[, keep_pid, drop = FALSE]
  site_lookup <- site_lookup_all[keep_pid]
  
  assigned <- sapply(seq_len(nrow(a)), function(p) {
    up <- a[p, ] > 0 & b[p, ] == 0
    if (!any(up)) return(outlet_site_id)
    nearest_obs_pid <- colnames(a)[up][which.min(a[p, up])]
    site_lookup[[nearest_obs_pid]]
  })
  names(assigned) <- pred_lookup[rownames(a)]   # keyed by predID ("P1".."Pm"), matching pred_ids elsewhere
  assigned
}

## One-time real-data SAR baseline (AQ model), computed once for all constituents.
## by_constituent_and_watershed() stacks all constituents into one data frame
## with a Constituent column (not a per-constituent list), so pull each out by filtering.
real_sar <- source_area_residuals(clean_prepped, load_col = setNames(paste0("Load_", constituents), constituents),
                                  site_col = "Site", contributing_area_col = "Area.m2", discharge_col = "Q")

ref_sar_real_by_cc <- setNames(
  sapply(constituents, function(cc) {
    resid <- real_sar$by_site$mean_source_area_residual[real_sar$by_site$Constituent == cc]
    sigma_from_resid(resid, k = 3)
  }),
  constituents)

assigned_site <- assign_upstream_site(ssn_obj, outlet_site_id, valid_sites = unique(clean_prepped$Site))
cat("assigned_site covers", length(assigned_site), "predpts; predpts_attributes.csv has", nrow(predpts_attrs),
    "rows -- these should match (both come from the same predpts set).\n")

# Every site assigned_site can point to (including the outlet_site_id fallback)
# must have a real_site_sd_pool entry, or the discharge bootstrap below hands
# sample() a zero-length vector and fails deep inside sample.int() with an
# unhelpful "invalid first argument". Fail here instead, naming the site(s).
missing_pool_sites <- setdiff(unique(assigned_site), names(real_site_sd_pool))
if (length(missing_pool_sites)) {
  stop("assigned_site references site(s) with no entry in real_site_sd_pool: ",
       paste(missing_pool_sites, collapse = ", "),
       " -- ssn_object$obs$Site and clean_prepped$Site must use matching site names/spelling.",
       call. = FALSE)
}

# NOTE: unlike leverage's closed-form arithmetic, each SAR draw below refits
# a regression, so this is far more expensive per-iteration. Consider a
# smaller n_iter for a first pass, then scaling up once the setup checks out.

#### Varying sample size in space ####

spatial_mc_results_list <- list()
for (cc in constituents) {
  fs      <- field_setups[[cc]]
  m       <- fs$setup$m
  mu_cond <- fs$setup$mu_cond
  L_space <- fs$setup$L_space
  this_site_grid <- sort(unique(c(site_grid[site_grid <= m & site_grid >= min_n_sample], m)))
  
  pred_ids     <- paste0("P", seq_len(m))
  area_by_pred <- area_lookup[pred_ids]
  
  z             <- matrix(rnorm(m * n_iter), nrow = m, ncol = n_iter)
  spatial_noise <- t(L_space) %*% z
  sim_mat       <- exp(mu_cond + spatial_noise)
  
  ## synthetic discharge: bootstrap each point's own assigned real site's
  ## specific discharge, fresh every draw; synthetic Load = conc x discharge.
  discharge_sim_mat <- t(sapply(pred_ids, function(p) sample(real_site_sd_pool[[assigned_site[[p]]]], n_iter, replace = TRUE))) * area_by_pred
  load_sim_mat <- sim_mat * discharge_sim_mat
  
  ## "Model truth": full-population SAR spread, averaged across MC draws.
  full_sigma_aq <- sapply(seq_len(n_iter), function(i) {
    d_full <- tibble(Site = pred_ids, Area.m2 = area_by_pred, Q = discharge_sim_mat[, i], Load = load_sim_mat[, i])
    names(d_full)[names(d_full) == "Load"] <- paste0("Load_", cc)
    fit_sar_draw(d_full, cc, "AQ")["sigma_hat"]
  })
  ref_sigma_mc <- mean(full_sigma_aq, na.rm = TRUE)
  
  mc_results <- list()
  for (n in this_site_grid) {
    sigma_aq <- mabs_aq <- sigma_a <- fail_aq <- numeric(n_iter)
    for (i in seq_len(n_iter)) {
      idx <- sample(seq_len(m), n)
      d   <- tibble(Site = pred_ids[idx], Area.m2 = area_by_pred[idx],
                    Q = discharge_sim_mat[idx, i], Load = load_sim_mat[idx, i])
      names(d)[names(d) == "Load"] <- paste0("Load_", cc)
      fit_aq <- fit_sar_draw(d, cc, "AQ")
      sigma_aq[i] <- fit_aq["sigma_hat"]
      mabs_aq[i]  <- fit_aq["mean_abs_resid"]
      fail_aq[i]  <- fit_aq["failed"]
      sigma_a[i]  <- fit_sar_draw(d, cc, "A")["sigma_hat"]
    }
    mc_results[[paste(n)]] <- tibble(Constituent = cc, N = n,
                                     SigmaHat_AQ = sigma_aq, MeanAbsResid_AQ = mabs_aq,
                                     SigmaHat_A = sigma_a, Failed_AQ = fail_aq,
                                     Ref_SigmaHat_MC = ref_sigma_mc, Ref_SigmaHat_Real = ref_sar_real_by_cc[[cc]])
  }
  spatial_mc_results_list[[cc]] <- bind_rows(mc_results)
}
spatial_mc_results <- bind_rows(spatial_mc_results_list)

spatial_mc_summary <- spatial_mc_results %>%
  group_by(Constituent, N) %>%
  summarize(Median_SigmaHat_AQ = median(SigmaHat_AQ, na.rm = TRUE), P05_SigmaHat_AQ = quantile(SigmaHat_AQ, 0.05, na.rm = TRUE),
            P95_SigmaHat_AQ = quantile(SigmaHat_AQ, 0.95, na.rm = TRUE), SD_SigmaHat_AQ = sd(SigmaHat_AQ, na.rm = TRUE),
            Median_MeanAbsResid_AQ = median(MeanAbsResid_AQ, na.rm = TRUE),
            Median_SigmaHat_A = median(SigmaHat_A, na.rm = TRUE),
            Fit_Failure_Rate = mean(Failed_AQ, na.rm = TRUE),
            Ref_SigmaHat_MC = first(Ref_SigmaHat_MC), Ref_SigmaHat_Real = first(Ref_SigmaHat_Real),
            .groups = "drop") %>%
  mutate(Abs_Bias_vs_MC     = Median_SigmaHat_AQ - Ref_SigmaHat_MC,
         Ratio_A_vs_AQ      = Median_SigmaHat_A / Median_SigmaHat_AQ,
         Flag_AQ_Divergence = Ratio_A_vs_AQ < aq_divergence_band[1] | Ratio_A_vs_AQ > aq_divergence_band[2])
write_csv(spatial_mc_summary, file.path(data_out_dir, "sar_MC_summary_nm.csv"))

bias_annot <- spatial_mc_summary %>% filter(N == actual_n_sites) %>%
  mutate(label = sprintf("At N=%d: %+.3f bias in sigma_hat", N, Abs_Bias_vs_MC))

p_sar <- ggplot(spatial_mc_summary, aes(x = N, y = Median_SigmaHat_AQ)) +
  geom_ribbon(aes(ymin = P05_SigmaHat_AQ, ymax = P95_SigmaHat_AQ), fill = "grey70", alpha = 0.5) +
  geom_line() + geom_point(size = 1.5) +
  geom_hline(aes(yintercept = Ref_SigmaHat_MC, color = "Model truth (MC population)"), linetype = "dashed") +
  geom_hline(aes(yintercept = Ref_SigmaHat_Real, color = "Realized truth (3 real campaigns)"), linetype = "dashed") +
  geom_vline(xintercept = actual_n_sites, color = "red", linetype = "dotted") +
  geom_text(data = bias_annot, aes(x = Inf, y = Inf, label = label),
            hjust = 1.1, vjust = 1.5, size = 3.5, color = "red", inherit.aes = FALSE) +
  scale_color_manual(name = "Reference",
                     values = c("Model truth (MC population)" = "blue",
                                "Realized truth (3 real campaigns)" = "darkgreen")) +
  facet_wrap(~ Constituent, scales = "free_y", ncol = 2) +
  labs(x = "Sample size (N sites)", y = "sigma_hat (residual SE, log10 load units)",
       title = "Spatial sample-size sensitivity (SAR, AQ model) -- nm",
       subtitle = "Dashed = reference sigma_hat; dotted red = actual sample size") +
  theme_bw() +
  theme(legend.position = "bottom")
p_sar
ggsave(file.path(plot_dir, "sar_MC_plot_nm.png"), p_sar, width = 7, height = 5, dpi = 150)

if (any(spatial_mc_summary$Flag_AQ_Divergence, na.rm = TRUE)) {
  cat("nm -- AQ vs A divergence flagged at:\n")
  print(spatial_mc_summary %>% filter(Flag_AQ_Divergence) %>% select(Constituent, N, Ratio_A_vs_AQ))
}

# compute optimums
bias_tol_sigma <- 0.05   # allowable |bias| in sigma_hat (log10 load units) -- tune to taste
elbow_fraction <- 0.05

optimal_n_list <- list()
for (cc in constituents) {
  cc_summary <- spatial_mc_summary %>% filter(Constituent == cc) %>% arrange(N)
  
  n_vals    <- cc_summary$N
  width_pct <- (cc_summary$P95_SigmaHat_AQ - cc_summary$P05_SigmaHat_AQ) / abs(cc_summary$Ref_SigmaHat_MC) * 100
  
  marginal_rate   <- -diff(width_pct) / diff(n_vals)
  elbow_idx       <- which(marginal_rate <= elbow_fraction * max(marginal_rate))[1]
  n_opt_precision <- if (is.na(elbow_idx)) NA_real_ else n_vals[elbow_idx + 1]
  
  within_tol   <- abs(cc_summary$Abs_Bias_vs_MC) <= bias_tol_sigma
  stays_within <- sapply(seq_along(within_tol), function(i) all(within_tol[i:length(within_tol)]))
  bias_idx     <- which(stays_within)[1]
  n_opt_bias   <- if (is.na(bias_idx)) NA_real_ else n_vals[bias_idx]
  
  optimal_n_list[[cc]] <- tibble(Constituent = cc, N_optimal_precision = n_opt_precision, N_optimal_bias = n_opt_bias)
}
optimal_n <- bind_rows(optimal_n_list)
print(optimal_n)


#### Testing missing-data tolerance ####

missing_grid <- c(0.05, 0.10, 0.2, 0.3, 0.4, 0.50, 0.6, 0.7, 0.8)

find_allowable_pct <- function(pct_missing_vals, metric_vals, tol) {
  pct_missing_vals <- c(0, pct_missing_vals)
  metric_vals      <- c(0, metric_vals)
  if (all(metric_vals <= tol)) {
    max(pct_missing_vals)
  } else if (metric_vals[2] > tol) {
    0
  } else {
    approx(x = metric_vals, y = pct_missing_vals, xout = tol)$y
  }
}

bias_tol_missing_sigma  <- 0.03   # sigma_hat bias tolerance (log10 load units) -- tune to taste
width_tol_missing_sigma <- 0.05   # sigma_hat width tolerance (log10 load units) -- tune to taste

missing_mc_results_list <- list()
for (cc in constituents) {
  load_col <- paste0("Load_", cc)
  cc_data <- clean_prepped %>%
    transmute(Site, CampaignID, Area.m2, Q, Load = .data[[load_col]])
  names(cc_data)[names(cc_data) == "Load"] <- load_col
  
  campaign_sites <- split(cc_data, cc_data$CampaignID)
  
  ref_campaign_sar  <- sapply(campaign_sites, fit_sar_draw, cc = cc, model = "AQ")
  ref_sigma_missing <- mean(ref_campaign_sar["sigma_hat", ], na.rm = TRUE)
  
  mc_results <- list()
  for (pct_missing in missing_grid) {
    sigma_draws <- mabs_draws <- numeric(n_iter)
    for (i in seq_len(n_iter)) {
      campaign_fits <- sapply(campaign_sites, function(d) {
        n_keep <- max(1, round(nrow(d) * (1 - pct_missing)))
        kept   <- d[sample(nrow(d), n_keep), ]
        fit_sar_draw(kept, cc, "AQ")
      })
      sigma_draws[i] <- mean(campaign_fits["sigma_hat", ], na.rm = TRUE)
      mabs_draws[i]  <- mean(campaign_fits["mean_abs_resid", ], na.rm = TRUE)
    }
    mc_results[[paste(pct_missing)]] <- tibble(Constituent = cc, Pct_Missing = pct_missing * 100,
                                               SigmaHat = sigma_draws, MeanAbsResid = mabs_draws,
                                               Ref_SigmaHat_Missing = ref_sigma_missing)
  }
  missing_mc_results_list[[cc]] <- bind_rows(mc_results)
}
missing_mc_results <- bind_rows(missing_mc_results_list)

missing_mc_summary <- missing_mc_results %>%
  group_by(Constituent, Pct_Missing) %>%
  summarize(Median_SigmaHat = median(SigmaHat, na.rm = TRUE), P05_SigmaHat = quantile(SigmaHat, 0.05, na.rm = TRUE),
            P95_SigmaHat = quantile(SigmaHat, 0.95, na.rm = TRUE), SD_SigmaHat = sd(SigmaHat, na.rm = TRUE),
            Median_MeanAbsResid = median(MeanAbsResid, na.rm = TRUE),
            Ref_SigmaHat_Missing = first(Ref_SigmaHat_Missing), .groups = "drop") %>%
  mutate(Abs_Bias = Median_SigmaHat - Ref_SigmaHat_Missing)
write_csv(missing_mc_summary, file.path(data_out_dir, "sar_missing_data_summary_nm.csv"))

p_missing <- ggplot(missing_mc_summary, aes(x = Pct_Missing, y = Median_SigmaHat)) +
  geom_ribbon(aes(ymin = P05_SigmaHat, ymax = P95_SigmaHat), fill = "grey70", alpha = 0.5) +
  geom_line() + geom_point(size = 1.5) +
  geom_hline(aes(yintercept = Ref_SigmaHat_Missing), color = "blue", linetype = "dashed") +
  facet_wrap(~ Constituent, scales = "free_y", ncol = 2) +
  labs(x = "Missing data (%)", y = "sigma_hat (residual SE, log10 load units)",
       title = "Missing-data tolerance (SAR, AQ model) -- nm",
       subtitle = "Blue dashed = no-missing-data baseline (3 real campaigns)") +
  theme_bw()
p_missing
ggsave(file.path(plot_dir, "sar_missing_data_plot_nm.png"), p_missing, width = 7, height = 5, dpi = 150)

### calculate allowable missing

allowable_missing_list <- list()
for (cc in constituents) {
  cc_summary <- missing_mc_summary %>%
    filter(Constituent == cc) %>%
    arrange(Pct_Missing) %>%
    mutate(Width_abs = P95_SigmaHat - P05_SigmaHat)
  
  pct_allowable_bias  <- find_allowable_pct(cc_summary$Pct_Missing, abs(cc_summary$Abs_Bias), bias_tol_missing_sigma)
  pct_allowable_width <- find_allowable_pct(cc_summary$Pct_Missing, cc_summary$Width_abs, width_tol_missing_sigma)
  
  allowable_missing_list[[cc]] <- tibble(Constituent = cc,
                                         Allowable_Pct_Missing_Bias  = pct_allowable_bias,
                                         Allowable_Pct_Missing_Width = pct_allowable_width)
}
allowable_missing <- bind_rows(allowable_missing_list)
print(allowable_missing)

#
#### Varying spatial distribution of sites (mainstem vs. tributary) ####

shift_fraction <- 0.99

total_watershed_area  <- max(predpts_attrs$Area_m2)
mainstem_frac_of_total <- 0.06
mainstem_threshold     <- mainstem_frac_of_total * total_watershed_area

real_is_mainstem <- area_lookup[real_predids] >= mainstem_threshold
p_real <- mean(real_is_mainstem)

min_separation_mainstem_m <- 350
min_separation_trib_m     <- 400

decluster_points <- function(predids, coords_lookup, min_dist, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  pts <- coords_lookup %>% filter(predID %in% predids)
  keep <- character(0)
  remaining <- pts
  while (nrow(remaining) > 0) {
    pick <- remaining[sample(nrow(remaining), 1), ]
    keep <- c(keep, pick$predID)
    d <- sqrt((remaining$X - pick$X)^2 + (remaining$Y - pick$Y)^2)
    remaining <- remaining[d >= min_dist, ]
  }
  keep
}

is_mainstem_all <- area_lookup >= mainstem_threshold
mainstem_predids_pool <- names(area_lookup)[is_mainstem_all]
trib_predids_pool     <- names(area_lookup)[!is_mainstem_all]

mainstem_predids_thin <- decluster_points(mainstem_predids_pool, predpts_attrs, min_separation_mainstem_m, seed = 1)
trib_predids_thin     <- decluster_points(trib_predids_pool,     predpts_attrs, min_separation_trib_m, seed = 2)

cat("Mainstem pool:", length(mainstem_predids_pool), "-> thinned to", length(mainstem_predids_thin), "\n")
cat("Tributary pool:", length(trib_predids_pool), "-> thinned to", length(trib_predids_thin), "\n")
cat("Need at least", actual_n_sites, "candidates available (no outlet forced for SAR).\n")

predpts_attrs <- predpts_attrs %>%
  mutate(
    Group = case_when(
      predID %in% mainstem_predids_thin ~ "Mainstem (sampling pool)",
      predID %in% trib_predids_thin     ~ "Tributary (sampling pool)",
      is_mainstem_all[predID]           ~ "Mainstem (thinned out)",
      TRUE                               ~ "Tributary (thinned out)"
    )
  )
p_network_map <- ggplot(predpts_attrs, aes(x = X, y = Y, color = Group)) +
  geom_point(size = 1.8, alpha = 0.8) +
  coord_equal() +
  scale_color_manual(values = c(
    "Mainstem (sampling pool)"  = "red",
    "Tributary (sampling pool)" = "orange",
    "Mainstem (thinned out)"    = "grey",
    "Tributary (thinned out)"   = "#2e86c1"
  )) +
  labs(title = "nm: mainstem/tributary sampling pools (SAR)", x = NULL, y = NULL, color = NULL) +
  theme_minimal()
p_network_map

distribution_mc_results_list <- list()
for (cc in constituents) {
  fs      <- field_setups[[cc]]
  m       <- fs$setup$m
  mu_cond <- fs$setup$mu_cond
  L_space <- fs$setup$L_space
  
  pred_ids     <- paste0("P", seq_len(m))
  area_by_pred <- area_lookup[pred_ids]
  is_mainstem  <- area_by_pred >= mainstem_threshold
  mainstem_idx <- match(mainstem_predids_thin, pred_ids)
  trib_idx     <- match(trib_predids_thin,     pred_ids)
  
  p_real <- mean(is_mainstem[real_predids])
  
  scenarios <- tibble(
    Scenario = c("Tributary-dominated", "Uniform (real mix)", "Mainstem-dominated"),
    Target_mainstem_frac = c(p_real * (1 - shift_fraction), p_real,
                             p_real + shift_fraction * (1 - p_real))
  )
  
  z             <- matrix(rnorm(m * n_iter), nrow = m, ncol = n_iter)
  spatial_noise <- t(L_space) %*% z
  sim_mat       <- exp(mu_cond + spatial_noise)
  
  discharge_sim_mat <- t(sapply(pred_ids, function(p) sample(real_site_sd_pool[[assigned_site[[p]]]], n_iter, replace = TRUE))) * area_by_pred
  load_sim_mat <- sim_mat * discharge_sim_mat
  
  mc_results <- list()
  for (s in seq_len(nrow(scenarios))) {
    scen_name  <- scenarios$Scenario[s]
    n_mainstem <- min(max(round(scenarios$Target_mainstem_frac[s] * actual_n_sites), 0), actual_n_sites)
    n_trib     <- actual_n_sites - n_mainstem
    
    sigma_draws <- mabs_draws <- numeric(n_iter)
    for (i in seq_len(n_iter)) {
      idx <- c(sample(mainstem_idx, n_mainstem), sample(trib_idx, n_trib))
      d   <- tibble(Site = pred_ids[idx], Area.m2 = area_by_pred[idx],
                    Q = discharge_sim_mat[idx, i], Load = load_sim_mat[idx, i])
      names(d)[names(d) == "Load"] <- paste0("Load_", cc)
      fit <- fit_sar_draw(d, cc, "AQ")
      sigma_draws[i] <- fit["sigma_hat"]
      mabs_draws[i]  <- fit["mean_abs_resid"]
    }
    mc_results[[scen_name]] <- tibble(Constituent = cc, Scenario = scen_name,
                                      SigmaHat = sigma_draws, MeanAbsResid = mabs_draws)
  }
  distribution_mc_results_list[[cc]] <- bind_rows(mc_results)
}
distribution_mc_results <- bind_rows(distribution_mc_results_list)

distribution_mc_summary <- distribution_mc_results %>%
  mutate(Scenario = factor(Scenario, levels = c("Tributary-dominated", "Uniform (real mix)", "Mainstem-dominated"))) %>%
  group_by(Constituent, Scenario) %>%
  summarize(Median_SigmaHat = median(SigmaHat, na.rm = TRUE), P05_SigmaHat = quantile(SigmaHat, 0.05, na.rm = TRUE),
            P95_SigmaHat = quantile(SigmaHat, 0.95, na.rm = TRUE), SD_SigmaHat = sd(SigmaHat, na.rm = TRUE),
            Median_MeanAbsResid = median(MeanAbsResid, na.rm = TRUE), .groups = "drop") %>%
  mutate(Ref_SigmaHat_Real = ref_sar_real_by_cc[as.character(Constituent)],
         Abs_Bias_vs_Real  = Median_SigmaHat - Ref_SigmaHat_Real,
         Width_abs         = P95_SigmaHat - P05_SigmaHat)
write_csv(distribution_mc_summary, file.path(data_out_dir, "sar_distribution_summary_nm.csv"))

p_dist_sar <- ggplot(distribution_mc_summary, aes(x = Scenario, y = Median_SigmaHat)) +
  geom_pointrange(aes(ymin = P05_SigmaHat, ymax = P95_SigmaHat)) +
  geom_hline(aes(yintercept = Ref_SigmaHat_Real), color = "darkgreen", linetype = "dashed") +
  facet_wrap(~ Constituent, scales = "free_y", ncol = 2) +
  labs(x = NULL, y = "sigma_hat (residual SE, log10 load units)",
       title = "Spatial sampling-distribution sensitivity (SAR, AQ model) -- nm",
       subtitle = paste0("N fixed at actual_n_sites = ", actual_n_sites, " (no outlet forced); dashed = real-data baseline")) +
  theme_bw() +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 20, hjust = 1))
p_dist_sar
ggsave(file.path(plot_dir, "sar_distribution_plot_nm.png"), p_dist_sar, width = 7, height = 5, dpi = 150)

#
#### ----- br ----- ####
#### Configure in/outputs and file structure ####

data_out_dir <- "data"
plot_dir     <- "plots"

constituents <- c("NPOC..mg.C.L.", "TDN..mg.N.L.")

n_iter       <- 100   # first-pass value; raise once the setup checks out
site_grid    <- c(3:50, 75, 100, 150, 300)
min_n_sample <- 10

actual_n_sites <- 19
outlet_site_id <- "BRM01"

aq_divergence_band <- c(0.67, 1.5)

set.seed(42)

clean              <- read_csv(file.path(data_out_dir, "br_clean.csv"), show_col_types = FALSE)
field_setups       <- readRDS(file.path(data_out_dir, "br_field_setups.rds"))
synthetic_extended <- read_csv(file.path(data_out_dir, "br_synthetic_with_real.csv"), show_col_types = FALSE)
predpts_attrs      <- read_csv(file.path(data_out_dir, "br_predpts_attributes.csv"), show_col_types = FALSE)
ssn_obj            <- readRDS(file.path(data_out_dir, "ssn_objects_br.rds"))$br
area_lookup        <- setNames(predpts_attrs$Area_m2, predpts_attrs$predID)
outlet_predID      <- names(area_lookup)[which.max(area_lookup)]

real_campaign_nums <- synthetic_extended %>%
  filter(Source == "real") %>% pull(CampaignNum) %>% unique()

synthetic_extended <- synthetic_extended %>%
  filter(CampaignNum %in% real_campaign_nums)

real_predids <- synthetic_extended %>%
  filter(Source == "real") %>% pull(predID) %>% unique()

clean_prepped <- clean %>%
  mutate(Watershed = "br", SpecificDischarge = Q / Area.m2) %>%
  mutate(across(all_of(constituents), ~ Q * ., .names = "Load_{.col}"))

real_site_sd_pool <- split(clean_prepped$SpecificDischarge, clean_prepped$Site)

real_sar <- source_area_residuals(clean_prepped, load_col = setNames(paste0("Load_", constituents), constituents),
                                  site_col = "Site", contributing_area_col = "Area.m2", discharge_col = "Q")

ref_sar_real_by_cc <- setNames(
  sapply(constituents, function(cc) {
    resid <- real_sar$by_site$mean_source_area_residual[real_sar$by_site$Constituent == cc]
    sigma_from_resid(resid, k = 3)
  }),
  constituents)

assigned_site <- assign_upstream_site(ssn_obj, outlet_site_id, valid_sites = unique(clean_prepped$Site))
cat("assigned_site covers", length(assigned_site), "predpts; predpts_attributes.csv has", nrow(predpts_attrs),
    "rows -- these should match (both come from the same predpts set).\n")

# Every site assigned_site can point to (including the outlet_site_id fallback)
# must have a real_site_sd_pool entry, or the discharge bootstrap below hands
# sample() a zero-length vector and fails deep inside sample.int() with an
# unhelpful "invalid first argument". Fail here instead, naming the site(s).
missing_pool_sites <- setdiff(unique(assigned_site), names(real_site_sd_pool))
if (length(missing_pool_sites)) {
  stop("assigned_site references site(s) with no entry in real_site_sd_pool: ",
       paste(missing_pool_sites, collapse = ", "),
       " -- ssn_object$obs$Site and clean_prepped$Site must use matching site names/spelling.",
       call. = FALSE)
}

#### Varying sample size in space ####

spatial_mc_results_list <- list()
for (cc in constituents) {
  fs      <- field_setups[[cc]]
  m       <- fs$setup$m
  mu_cond <- fs$setup$mu_cond
  L_space <- fs$setup$L_space
  this_site_grid <- sort(unique(c(site_grid[site_grid <= m & site_grid >= min_n_sample], m)))
  
  pred_ids     <- paste0("P", seq_len(m))
  area_by_pred <- area_lookup[pred_ids]
  
  z             <- matrix(rnorm(m * n_iter), nrow = m, ncol = n_iter)
  spatial_noise <- t(L_space) %*% z
  sim_mat       <- exp(mu_cond + spatial_noise)
  
  discharge_sim_mat <- t(sapply(pred_ids, function(p) sample(real_site_sd_pool[[assigned_site[[p]]]], n_iter, replace = TRUE))) * area_by_pred
  load_sim_mat <- sim_mat * discharge_sim_mat
  
  full_sigma_aq <- sapply(seq_len(n_iter), function(i) {
    d_full <- tibble(Site = pred_ids, Area.m2 = area_by_pred, Q = discharge_sim_mat[, i], Load = load_sim_mat[, i])
    names(d_full)[names(d_full) == "Load"] <- paste0("Load_", cc)
    fit_sar_draw(d_full, cc, "AQ")["sigma_hat"]
  })
  ref_sigma_mc <- mean(full_sigma_aq, na.rm = TRUE)
  
  mc_results <- list()
  for (n in this_site_grid) {
    sigma_aq <- mabs_aq <- sigma_a <- fail_aq <- numeric(n_iter)
    for (i in seq_len(n_iter)) {
      idx <- sample(seq_len(m), n)
      d   <- tibble(Site = pred_ids[idx], Area.m2 = area_by_pred[idx],
                    Q = discharge_sim_mat[idx, i], Load = load_sim_mat[idx, i])
      names(d)[names(d) == "Load"] <- paste0("Load_", cc)
      fit_aq <- fit_sar_draw(d, cc, "AQ")
      sigma_aq[i] <- fit_aq["sigma_hat"]
      mabs_aq[i]  <- fit_aq["mean_abs_resid"]
      fail_aq[i]  <- fit_aq["failed"]
      sigma_a[i]  <- fit_sar_draw(d, cc, "A")["sigma_hat"]
    }
    mc_results[[paste(n)]] <- tibble(Constituent = cc, N = n,
                                     SigmaHat_AQ = sigma_aq, MeanAbsResid_AQ = mabs_aq,
                                     SigmaHat_A = sigma_a, Failed_AQ = fail_aq,
                                     Ref_SigmaHat_MC = ref_sigma_mc, Ref_SigmaHat_Real = ref_sar_real_by_cc[[cc]])
  }
  spatial_mc_results_list[[cc]] <- bind_rows(mc_results)
}
spatial_mc_results <- bind_rows(spatial_mc_results_list)

spatial_mc_summary <- spatial_mc_results %>%
  group_by(Constituent, N) %>%
  summarize(Median_SigmaHat_AQ = median(SigmaHat_AQ, na.rm = TRUE), P05_SigmaHat_AQ = quantile(SigmaHat_AQ, 0.05, na.rm = TRUE),
            P95_SigmaHat_AQ = quantile(SigmaHat_AQ, 0.95, na.rm = TRUE), SD_SigmaHat_AQ = sd(SigmaHat_AQ, na.rm = TRUE),
            Median_MeanAbsResid_AQ = median(MeanAbsResid_AQ, na.rm = TRUE),
            Median_SigmaHat_A = median(SigmaHat_A, na.rm = TRUE),
            Fit_Failure_Rate = mean(Failed_AQ, na.rm = TRUE),
            Ref_SigmaHat_MC = first(Ref_SigmaHat_MC), Ref_SigmaHat_Real = first(Ref_SigmaHat_Real),
            .groups = "drop") %>%
  mutate(Abs_Bias_vs_MC     = Median_SigmaHat_AQ - Ref_SigmaHat_MC,
         Ratio_A_vs_AQ      = Median_SigmaHat_A / Median_SigmaHat_AQ,
         Flag_AQ_Divergence = Ratio_A_vs_AQ < aq_divergence_band[1] | Ratio_A_vs_AQ > aq_divergence_band[2])
write_csv(spatial_mc_summary, file.path(data_out_dir, "sar_MC_summary_br.csv"))

bias_annot <- spatial_mc_summary %>% filter(N == actual_n_sites) %>%
  mutate(label = sprintf("At N=%d: %+.3f bias in sigma_hat", N, Abs_Bias_vs_MC))

p_sar <- ggplot(spatial_mc_summary, aes(x = N, y = Median_SigmaHat_AQ)) +
  geom_ribbon(aes(ymin = P05_SigmaHat_AQ, ymax = P95_SigmaHat_AQ), fill = "grey70", alpha = 0.5) +
  geom_line() + geom_point(size = 1.5) +
  geom_hline(aes(yintercept = Ref_SigmaHat_MC, color = "Model truth (MC population)"), linetype = "dashed") +
  geom_hline(aes(yintercept = Ref_SigmaHat_Real, color = "Realized truth (3 real campaigns)"), linetype = "dashed") +
  geom_vline(xintercept = actual_n_sites, color = "red", linetype = "dotted") +
  geom_text(data = bias_annot, aes(x = Inf, y = Inf, label = label),
            hjust = 1.1, vjust = 1.5, size = 3.5, color = "red", inherit.aes = FALSE) +
  scale_color_manual(name = "Reference",
                     values = c("Model truth (MC population)" = "blue",
                                "Realized truth (3 real campaigns)" = "darkgreen")) +
  facet_wrap(~ Constituent, scales = "free_y", ncol = 2) +
  labs(x = "Sample size (N sites)", y = "sigma_hat (residual SE, log10 load units)",
       title = "Spatial sample-size sensitivity (SAR, AQ model) -- br",
       subtitle = "Dashed = reference sigma_hat; dotted red = actual sample size") +
  theme_bw() +
  theme(legend.position = "bottom")
p_sar
ggsave(file.path(plot_dir, "sar_MC_plot_br.png"), p_sar, width = 7, height = 5, dpi = 150)

if (any(spatial_mc_summary$Flag_AQ_Divergence, na.rm = TRUE)) {
  cat("br -- AQ vs A divergence flagged at:\n")
  print(spatial_mc_summary %>% filter(Flag_AQ_Divergence) %>% select(Constituent, N, Ratio_A_vs_AQ))
}

# compute optimums
bias_tol_sigma <- 0.05
elbow_fraction <- 0.05

optimal_n_list <- list()
for (cc in constituents) {
  cc_summary <- spatial_mc_summary %>% filter(Constituent == cc) %>% arrange(N)
  
  n_vals    <- cc_summary$N
  width_pct <- (cc_summary$P95_SigmaHat_AQ - cc_summary$P05_SigmaHat_AQ) / abs(cc_summary$Ref_SigmaHat_MC) * 100
  
  marginal_rate   <- -diff(width_pct) / diff(n_vals)
  elbow_idx       <- which(marginal_rate <= elbow_fraction * max(marginal_rate))[1]
  n_opt_precision <- if (is.na(elbow_idx)) NA_real_ else n_vals[elbow_idx + 1]
  
  within_tol   <- abs(cc_summary$Abs_Bias_vs_MC) <= bias_tol_sigma
  stays_within <- sapply(seq_along(within_tol), function(i) all(within_tol[i:length(within_tol)]))
  bias_idx     <- which(stays_within)[1]
  n_opt_bias   <- if (is.na(bias_idx)) NA_real_ else n_vals[bias_idx]
  
  optimal_n_list[[cc]] <- tibble(Constituent = cc, N_optimal_precision = n_opt_precision, N_optimal_bias = n_opt_bias)
}
optimal_n <- bind_rows(optimal_n_list)
print(optimal_n)


#### Testing missing-data tolerance ####

missing_grid <- c(0.05, 0.10, 0.2, 0.3, 0.4, 0.50, 0.6, 0.7, 0.8)
bias_tol_missing_sigma  <- 0.03
width_tol_missing_sigma <- 0.05

missing_mc_results_list <- list()
for (cc in constituents) {
  load_col <- paste0("Load_", cc)
  cc_data <- clean_prepped %>%
    transmute(Site, CampaignID, Area.m2, Q, Load = .data[[load_col]])
  names(cc_data)[names(cc_data) == "Load"] <- load_col
  
  campaign_sites <- split(cc_data, cc_data$CampaignID)
  
  ref_campaign_sar  <- sapply(campaign_sites, fit_sar_draw, cc = cc, model = "AQ")
  ref_sigma_missing <- mean(ref_campaign_sar["sigma_hat", ], na.rm = TRUE)
  
  mc_results <- list()
  for (pct_missing in missing_grid) {
    sigma_draws <- mabs_draws <- numeric(n_iter)
    for (i in seq_len(n_iter)) {
      campaign_fits <- sapply(campaign_sites, function(d) {
        n_keep <- max(1, round(nrow(d) * (1 - pct_missing)))
        kept   <- d[sample(nrow(d), n_keep), ]
        fit_sar_draw(kept, cc, "AQ")
      })
      sigma_draws[i] <- mean(campaign_fits["sigma_hat", ], na.rm = TRUE)
      mabs_draws[i]  <- mean(campaign_fits["mean_abs_resid", ], na.rm = TRUE)
    }
    mc_results[[paste(pct_missing)]] <- tibble(Constituent = cc, Pct_Missing = pct_missing * 100,
                                               SigmaHat = sigma_draws, MeanAbsResid = mabs_draws,
                                               Ref_SigmaHat_Missing = ref_sigma_missing)
  }
  missing_mc_results_list[[cc]] <- bind_rows(mc_results)
}
missing_mc_results <- bind_rows(missing_mc_results_list)

missing_mc_summary <- missing_mc_results %>%
  group_by(Constituent, Pct_Missing) %>%
  summarize(Median_SigmaHat = median(SigmaHat, na.rm = TRUE), P05_SigmaHat = quantile(SigmaHat, 0.05, na.rm = TRUE),
            P95_SigmaHat = quantile(SigmaHat, 0.95, na.rm = TRUE), SD_SigmaHat = sd(SigmaHat, na.rm = TRUE),
            Median_MeanAbsResid = median(MeanAbsResid, na.rm = TRUE),
            Ref_SigmaHat_Missing = first(Ref_SigmaHat_Missing), .groups = "drop") %>%
  mutate(Abs_Bias = Median_SigmaHat - Ref_SigmaHat_Missing)
write_csv(missing_mc_summary, file.path(data_out_dir, "sar_missing_data_summary_br.csv"))

p_missing <- ggplot(missing_mc_summary, aes(x = Pct_Missing, y = Median_SigmaHat)) +
  geom_ribbon(aes(ymin = P05_SigmaHat, ymax = P95_SigmaHat), fill = "grey70", alpha = 0.5) +
  geom_line() + geom_point(size = 1.5) +
  geom_hline(aes(yintercept = Ref_SigmaHat_Missing), color = "blue", linetype = "dashed") +
  facet_wrap(~ Constituent, scales = "free_y", ncol = 2) +
  labs(x = "Missing data (%)", y = "sigma_hat (residual SE, log10 load units)",
       title = "Missing-data tolerance (SAR, AQ model) -- br",
       subtitle = "Blue dashed = no-missing-data baseline (3 real campaigns)") +
  theme_bw()
p_missing
ggsave(file.path(plot_dir, "sar_missing_data_plot_br.png"), p_missing, width = 7, height = 5, dpi = 150)

### calculate allowable missing

allowable_missing_list <- list()
for (cc in constituents) {
  cc_summary <- missing_mc_summary %>%
    filter(Constituent == cc) %>%
    arrange(Pct_Missing) %>%
    mutate(Width_abs = P95_SigmaHat - P05_SigmaHat)
  
  pct_allowable_bias  <- find_allowable_pct(cc_summary$Pct_Missing, abs(cc_summary$Abs_Bias), bias_tol_missing_sigma)
  pct_allowable_width <- find_allowable_pct(cc_summary$Pct_Missing, cc_summary$Width_abs, width_tol_missing_sigma)
  
  allowable_missing_list[[cc]] <- tibble(Constituent = cc,
                                         Allowable_Pct_Missing_Bias  = pct_allowable_bias,
                                         Allowable_Pct_Missing_Width = pct_allowable_width)
}
allowable_missing <- bind_rows(allowable_missing_list)
print(allowable_missing)

#
#### Varying spatial distribution of sites (mainstem vs. tributary) ####

shift_fraction <- 0.99

total_watershed_area  <- max(predpts_attrs$Area_m2)
mainstem_frac_of_total <- 0.06
mainstem_threshold     <- mainstem_frac_of_total * total_watershed_area

real_is_mainstem <- area_lookup[real_predids] >= mainstem_threshold
p_real <- mean(real_is_mainstem)

min_separation_mainstem_m <- 350
min_separation_trib_m     <- 400

is_mainstem_all <- area_lookup >= mainstem_threshold
mainstem_predids_pool <- names(area_lookup)[is_mainstem_all]
trib_predids_pool     <- names(area_lookup)[!is_mainstem_all]

mainstem_predids_thin <- decluster_points(mainstem_predids_pool, predpts_attrs, min_separation_mainstem_m, seed = 1)
trib_predids_thin     <- decluster_points(trib_predids_pool,     predpts_attrs, min_separation_trib_m, seed = 2)

cat("Mainstem pool:", length(mainstem_predids_pool), "-> thinned to", length(mainstem_predids_thin), "\n")
cat("Tributary pool:", length(trib_predids_pool), "-> thinned to", length(trib_predids_thin), "\n")
cat("Need at least", actual_n_sites, "candidates available (no outlet forced for SAR).\n")

predpts_attrs <- predpts_attrs %>%
  mutate(
    Group = case_when(
      predID %in% mainstem_predids_thin ~ "Mainstem (sampling pool)",
      predID %in% trib_predids_thin     ~ "Tributary (sampling pool)",
      is_mainstem_all[predID]           ~ "Mainstem (thinned out)",
      TRUE                               ~ "Tributary (thinned out)"
    )
  )
p_network_map <- ggplot(predpts_attrs, aes(x = X, y = Y, color = Group)) +
  geom_point(size = 1.8, alpha = 0.8) +
  coord_equal() +
  scale_color_manual(values = c(
    "Mainstem (sampling pool)"  = "red",
    "Tributary (sampling pool)" = "orange",
    "Mainstem (thinned out)"    = "grey",
    "Tributary (thinned out)"   = "#2e86c1"
  )) +
  labs(title = "br: mainstem/tributary sampling pools (SAR)", x = NULL, y = NULL, color = NULL) +
  theme_minimal()
p_network_map

distribution_mc_results_list <- list()
for (cc in constituents) {
  fs      <- field_setups[[cc]]
  m       <- fs$setup$m
  mu_cond <- fs$setup$mu_cond
  L_space <- fs$setup$L_space
  
  pred_ids     <- paste0("P", seq_len(m))
  area_by_pred <- area_lookup[pred_ids]
  is_mainstem  <- area_by_pred >= mainstem_threshold
  mainstem_idx <- match(mainstem_predids_thin, pred_ids)
  trib_idx     <- match(trib_predids_thin,     pred_ids)
  
  p_real <- mean(is_mainstem[real_predids])
  
  scenarios <- tibble(
    Scenario = c("Tributary-dominated", "Uniform (real mix)", "Mainstem-dominated"),
    Target_mainstem_frac = c(p_real * (1 - shift_fraction), p_real,
                             p_real + shift_fraction * (1 - p_real))
  )
  
  z             <- matrix(rnorm(m * n_iter), nrow = m, ncol = n_iter)
  spatial_noise <- t(L_space) %*% z
  sim_mat       <- exp(mu_cond + spatial_noise)
  
  discharge_sim_mat <- t(sapply(pred_ids, function(p) sample(real_site_sd_pool[[assigned_site[[p]]]], n_iter, replace = TRUE))) * area_by_pred
  load_sim_mat <- sim_mat * discharge_sim_mat
  
  mc_results <- list()
  for (s in seq_len(nrow(scenarios))) {
    scen_name  <- scenarios$Scenario[s]
    n_mainstem <- min(max(round(scenarios$Target_mainstem_frac[s] * actual_n_sites), 0), actual_n_sites)
    n_trib     <- actual_n_sites - n_mainstem
    
    sigma_draws <- mabs_draws <- numeric(n_iter)
    for (i in seq_len(n_iter)) {
      idx <- c(sample(mainstem_idx, n_mainstem), sample(trib_idx, n_trib))
      d   <- tibble(Site = pred_ids[idx], Area.m2 = area_by_pred[idx],
                    Q = discharge_sim_mat[idx, i], Load = load_sim_mat[idx, i])
      names(d)[names(d) == "Load"] <- paste0("Load_", cc)
      fit <- fit_sar_draw(d, cc, "AQ")
      sigma_draws[i] <- fit["sigma_hat"]
      mabs_draws[i]  <- fit["mean_abs_resid"]
    }
    mc_results[[scen_name]] <- tibble(Constituent = cc, Scenario = scen_name,
                                      SigmaHat = sigma_draws, MeanAbsResid = mabs_draws)
  }
  distribution_mc_results_list[[cc]] <- bind_rows(mc_results)
}
distribution_mc_results <- bind_rows(distribution_mc_results_list)

distribution_mc_summary <- distribution_mc_results %>%
  mutate(Scenario = factor(Scenario, levels = c("Tributary-dominated", "Uniform (real mix)", "Mainstem-dominated"))) %>%
  group_by(Constituent, Scenario) %>%
  summarize(Median_SigmaHat = median(SigmaHat, na.rm = TRUE), P05_SigmaHat = quantile(SigmaHat, 0.05, na.rm = TRUE),
            P95_SigmaHat = quantile(SigmaHat, 0.95, na.rm = TRUE), SD_SigmaHat = sd(SigmaHat, na.rm = TRUE),
            Median_MeanAbsResid = median(MeanAbsResid, na.rm = TRUE), .groups = "drop") %>%
  mutate(Ref_SigmaHat_Real = ref_sar_real_by_cc[as.character(Constituent)],
         Abs_Bias_vs_Real  = Median_SigmaHat - Ref_SigmaHat_Real,
         Width_abs         = P95_SigmaHat - P05_SigmaHat)
write_csv(distribution_mc_summary, file.path(data_out_dir, "sar_distribution_summary_br.csv"))

p_dist_sar <- ggplot(distribution_mc_summary, aes(x = Scenario, y = Median_SigmaHat)) +
  geom_pointrange(aes(ymin = P05_SigmaHat, ymax = P95_SigmaHat)) +
  geom_hline(aes(yintercept = Ref_SigmaHat_Real), color = "darkgreen", linetype = "dashed") +
  facet_wrap(~ Constituent, scales = "free_y", ncol = 2) +
  labs(x = NULL, y = "sigma_hat (residual SE, log10 load units)",
       title = "Spatial sampling-distribution sensitivity (SAR, AQ model) -- br",
       subtitle = paste0("N fixed at actual_n_sites = ", actual_n_sites, " (no outlet forced); dashed = real-data baseline")) +
  theme_bw() +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 20, hjust = 1))
p_dist_sar
ggsave(file.path(plot_dir, "sar_distribution_plot_br.png"), p_dist_sar, width = 7, height = 5, dpi = 150)