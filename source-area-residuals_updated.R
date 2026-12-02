#' Source-area residuals
#'
#' Calculates how far each observed mass load sits above or below the load
#' expected from a site's contributing area (and, optionally, discharge).
#' A log-log "master" regression is fit to site-averaged loads, and each
#' individual observation (one site during one sampling event) is then
#' compared with its site's predicted load:
#' \deqn{SAR_{ij} = \log_{10}(M_{ij}) - y_i}
#' where \eqn{M_{ij}} is the observed mass load for observation \eqn{j} at site
#' \eqn{i} and \eqn{y_i} is the predicted (log10) load at site \eqn{i}.
#'
#' Two forms of \eqn{y_i} are available:
#'
#' - **Area only** (`discharge_col = NULL`, the default):
#'   \deqn{y_{i,A} = \beta_A + \alpha_A \log_{10}(A_i)}
#' - **Area and discharge** (`discharge_col` supplied):
#'   \deqn{y_{i,AQ} = \beta_{AQ} + \alpha_A \log_{10}(A_i) + \alpha_Q \log_{10}(Q_i)}
#'
#' Here \eqn{A_i} is total contributing area upstream of site \eqn{i},
#' \eqn{Q_i} is the site's mean discharge across events, \eqn{\beta} is the
#' regression intercept, and \eqn{\alpha} the slopes.
#'
#' The master regression is fit separately for each watershed and constituent
#' (all rows are treated as one group when `watershed_col` and
#' `constituent_col` are `NULL` and `load_col` names one column) using one
#' point per site: the log10 of the site's mean load (and mean discharge) across events.
#' Residuals are then calculated for every observation and summarized per site
#' as a mean and standard error across events.
#'
#' Mass load must be calculated before calling this function, e.g. as total
#' discharge multiplied by concentration. Contributing area must be total
#' upstream area, positive, and constant within a site. Loads and discharges
#' that are zero or negative cannot be log-transformed: those observations get
#' an `NA` residual, with a warning, and a site whose mean load or discharge is
#' not positive is left out of the regression.
#'
#' Rows with a missing or blank site, event, watershed, or constituent
#' identifier are excluded and counted in the returned object's `excluded_missing_group`
#' attribute. When `event_col` is supplied, duplicate
#' watershed-constituent-site-event rows
#' are handled by setting aside rows with missing values first, then keeping
#' the first remaining row for each combination, with a warning. Without
#' `event_col`, every row is assumed to be a distinct observation and no
#' duplicate check is possible.
#'
#' @param data A long-format data frame with one row per site-event
#'   observation.
#' @param load_col Name of the numeric mass-load column (\eqn{M_{ij}}), or a
#'   character vector of several load columns (wide format, one per
#'   constituent). Vector names are used as constituent labels, so
#'   `c(TDN = "load")` labels a single column.
#' @param site_col Name of the site column.
#' @param contributing_area_col Name of the numeric total upstream
#'   contributing-area column (\eqn{A_i}).
#' @param event_col Optional name of the sampling-event column. Supply it so
#'   duplicate observations can be detected.
#' @param watershed_col Optional name of a watershed column. A separate master
#'   regression is fit within each watershed. If `NULL`, all rows are treated
#'   as one watershed.
#' @param constituent_col Optional name of a constituent column, for long data
#'   with one row per constituent observation. A separate master regression is
#'   fit for each constituent. Use either this or several `load_col` columns,
#'   not both.
#' @param discharge_col Optional name of the numeric total-discharge column.
#'   `NULL` (default) fits the area-only model; supplying it fits the
#'   area-and-discharge model.
#' @param min_sites Minimum number of sites with usable site means required to
#'   fit a group's regression. Groups below this get `NA` predictions
#'   and residuals, with a warning.
#'
#' @return A list with three data frames:
#'   \describe{
#'     \item{observations}{`data` (minus excluded and duplicate rows) with
#'       `log10_load`, `predicted_log10_load` (\eqn{y_i}),
#'       `source_area_residual` (\eqn{SAR_{ij}}), and `source_area_model`
#'       (`"A"` or `"AQ"`) appended.}
#'     \item{by_site}{One row per site, with the site column, `contributing_area`, `log10_contributing_area`,
#'       `mean_load`, `log10_mean_load`, `mean_discharge` and
#'       `log10_mean_discharge` (area-and-discharge model only),
#'       `predicted_log10_load`,
#'       `n_observations`, `n_used` (non-missing residuals), `n_missing`,
#'       `mean_source_area_residual`, and `se_source_area_residual` (standard
#'       error of the mean, `sd / sqrt(n_used)`; `NA` when `n_used < 2`).}
#'     \item{watershed_summary}{One row per group with the master
#'       regression: `source_area_model`, `n_sites`, `n_sites_used` (sites in
#'       the fit), `intercept` (\eqn{\beta}), `slope_area` (\eqn{\alpha_A}),
#'       `slope_discharge` (\eqn{\alpha_Q}; `NA` for the area-only model),
#'       `r_squared`, and `equation` (a text label of the fitted equation and
#'       \eqn{R^2} at full precision; round for display, e.g. with
#'       `sprintf()` on the numeric columns inside `aes()`).}
#'   }
#'   When constituents are supplied (named or several `load_col` columns, or
#'   `constituent_col`), every table starts with a `Constituent` column; with
#'   `watershed_col`, `by_site` and `watershed_summary` also carry the
#'   watershed column (`observations` already has it).
#'   `by_site` holds everything needed to plot the master regression (the
#'   log10 area and mean-load columns, with `predicted_log10_load` as the
#'   fitted line) and the per-site mean residuals with standard-error bars,
#'   without further reshaping.
#' @export
#'
#' @examples
#' d <- data.frame(
#'   site = rep(c("a", "b", "c", "d"), each = 2),
#'   event = rep(c("e1", "e2"), times = 4),
#'   contributing_area = rep(c(10, 50, 200, 1000), each = 2),
#'   discharge = c(1, 2, 4, 6, 15, 25, 90, 110),
#'   concentration = c(2, 2.4, 1.5, 1.8, 1.2, 1, 0.9, 0.8)
#' )
#' d$load <- d$discharge * d$concentration
#'
#' # Area only
#' sar <- source_area_residuals(d, "load", "site", "contributing_area", "event")
#' sar$by_site
#' sar$watershed_summary
#'
#' # Area and discharge, labelled as a constituent
#' source_area_residuals(
#'   d, c(TDN = "load"), "site", "contributing_area", "event",
#'   discharge_col = "discharge"
#' )$watershed_summary
source_area_residuals <- function(
    data,
    load_col,
    site_col,
    contributing_area_col,
    event_col = NULL,
    watershed_col = NULL,
    constituent_col = NULL,
    discharge_col = NULL,
    min_sites = 3L
) {
  if (!is.data.frame(data)) stop("data must be a data frame.", call. = FALSE)

  column_args <- list(
    site_col = site_col, contributing_area_col = contributing_area_col,
    event_col = event_col, discharge_col = discharge_col
  )
  column_args <- column_args[!vapply(column_args, is.null, logical(1))]
  bad_arg <- vapply(column_args, function(x) {
    !is.character(x) || length(x) != 1L || is.na(x) || x == ""
  }, logical(1))
  if (any(bad_arg)) {
    stop("Each column argument must be one non-missing column name.",
         call. = FALSE)
  }
  if (!is.numeric(min_sites) || length(min_sites) != 1L || is.na(min_sites) ||
      min_sites < 2) {
    stop("min_sites must be a single number of at least 2.", call. = FALSE)
  }

  result <- by_constituent_and_watershed(
    data, load_col, watershed_col, constituent_col,
    function(data, load_col) {
      source_area_residuals_one_group(
        data, load_col, site_col, contributing_area_col, event_col,
        discharge_col, min_sites
      )
    }
  )
  class(result) <- c("watershed_source_area_residuals", "list")
  result
}

# source_area_residuals() for one load column in one watershed.
source_area_residuals_one_group <- function(
    data, load_col, site_col, contributing_area_col, event_col, discharge_col,
    min_sites
) {
  model <- if (is.null(discharge_col)) "A" else "AQ"
  column_args <- c(load_col, site_col, contributing_area_col, event_col,
                   discharge_col)
  missing_cols <- setdiff(column_args, names(data))
  if (length(missing_cols)) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "),
         call. = FALSE)
  }

  numeric_cols <- c(load_col, contributing_area_col, discharge_col)
  if (!all(vapply(data[numeric_cols], is.numeric, logical(1)))) {
    stop("Load, contributing area, and discharge columns must be numeric.",
         call. = FALSE)
  }
  if (any(data[[contributing_area_col]] <= 0, na.rm = TRUE)) {
    stop("Contributing area must be positive.", call. = FALSE)
  }

  # --- Exclude rows without identifiers, then resolve duplicates ---
  valid_group <- valid_identifier(data[[site_col]])
  if (!is.null(event_col)) {
    valid_group <- valid_group & valid_identifier(data[[event_col]])
  }
  observations <- data[valid_group, , drop = FALSE]
  if (nrow(observations) == 0L) {
    stop("No rows have non-missing site and event identifiers.",
         call. = FALSE)
  }
  if (!is.null(event_col)) {
    has_values <- stats::complete.cases(observations[numeric_cols])
    observations <- observations[
      first_occurrence_rows(
        observations[c(site_col, event_col)],
        "site-event",
        valid = has_values
      ), , drop = FALSE
    ]
  }
  rownames(observations) <- NULL

  load <- observations[[load_col]]
  area <- observations[[contributing_area_col]]
  discharge <- if (model == "AQ") observations[[discharge_col]] else NULL

  nonpositive <- !is.na(load) & load <= 0
  if (model == "AQ") nonpositive <- nonpositive | (!is.na(discharge) & discharge <= 0)
  if (any(nonpositive)) {
    warning(
      sum(nonpositive), " row(s) have load or discharge <= 0; their ",
      "residuals are NA.", call. = FALSE
    )
  }

  safe_log10 <- function(x) ifelse(!is.na(x) & x > 0, log10(x), NA_real_)
  site_key <- as.character(observations[[site_col]])

  # --- Site-level means used to fit the master regression ---
  site_rows <- split(seq_len(nrow(observations)),
                     factor(site_key, levels = unique(site_key)))
  site_first <- vapply(site_rows, `[`, integer(1), 1L)
  site_mean <- function(x) {
    vapply(site_rows, function(rows) {
      v <- x[rows][!is.na(x[rows])]
      if (length(v) == 0L) NA_real_ else mean(v)
    }, numeric(1))
  }
  varying_area <- vapply(site_rows, function(rows) {
    length(unique(area[rows][!is.na(area[rows])])) > 1L
  }, logical(1))
  if (any(varying_area)) {
    warning(
      sum(varying_area), " site(s) have more than one contributing area; the ",
      "first value was used.", call. = FALSE
    )
  }

  sites <- data.frame(
    observations[site_first, site_col, drop = FALSE],
    contributing_area = vapply(site_rows, function(rows) {
      a <- area[rows][!is.na(area[rows])]
      if (length(a) == 0L) NA_real_ else a[1L]
    }, numeric(1)),
    mean_log10_load = site_mean(safe_log10(load)), #Changed to calculating the mean of log10(load) instead of log10(mean(load))
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  if (model == "AQ") sites$mean_log10_discharge <- site_mean(safe_log10(discharge))
  model_frame <- data.frame(
    log_load = sites$mean_log10_load,
    log_area = safe_log10(sites$contributing_area)
  )
  if (model == "AQ") model_frame$log_discharge <- (sites$mean_log10_discharge)
  formula <- if (model == "A") {
    log_load ~ log_area
  } else {
    log_load ~ log_area + log_discharge
  }
  predictors <- setdiff(all.vars(formula), "log_load")

  # Log-scale columns so the master regression can be plotted directly.
  log_cols <- data.frame(
    log10_contributing_area = model_frame$log_area,
    mean_log10_load = model_frame$log_load #Correction of log
  )
  if (model == "AQ") log_cols$log10_mean_discharge <- model_frame$log_discharge
  sites <- cbind(
    sites,
    log_cols[setdiff(names(log_cols), names(sites))]
  )
  
  sites <- sites[c(
    setdiff(names(sites), c("mean_log10_discharge", "log10_mean_discharge")),
    if (model == "AQ") c("mean_log10_discharge", "log10_mean_discharge")
  )]
  sites$predicted_log10_load <- NA_real_

  # --- Fit the master regression ---
  fit <- NULL.   #Added this to prevent function from using non-existent model based on # of usable sites
  usable <- stats::complete.cases(model_frame)
  watershed_summary <- data.frame(
    source_area_model = model,
    n_sites = nrow(sites),
    n_sites_used = sum(usable),
    intercept = NA_real_,
    slope_area = NA_real_,
    slope_discharge = NA_real_,
    r_squared = NA_real_,
    equation = NA_character_,
    stringsAsFactors = FALSE
  )
  if (sum(usable) < max(min_sites, length(predictors) + 2L)) {
    warning("Only ", sum(usable), " usable sites; no regression fit.",
            call. = FALSE)
  } else {
    fit <- stats::lm(formula, data = model_frame[usable, , drop = FALSE])
    coefs <- stats::coef(fit)
    if (anyNA(coefs)) {
      warning("Rank-deficient regression (e.g. only one unique area); ",
              "residuals may not be meaningful.", call. = FALSE)
    }
    # Predict every site with predictors, including sites whose mean load
    # could not be log-transformed.
    predictable <- stats::complete.cases(model_frame[predictors])
    sites$predicted_log10_load[predictable] <- unname(stats::predict(
      fit, newdata = model_frame[predictable, , drop = FALSE]
    ))

    watershed_summary$intercept <- unname(coefs["(Intercept)"])
    watershed_summary$slope_area <- unname(coefs["log_area"])
    if (model == "AQ") {
      watershed_summary$slope_discharge <- unname(coefs["log_discharge"])
    }
    watershed_summary$r_squared <- summary(fit)$r.squared
    watershed_summary$equation <- regression_label(coefs, watershed_summary$r_squared)
  }

  # --- Observation-level residuals using individual predictors ---
  observations$log10_load <- safe_log10(load)
  
  #Changed: Predicted value was calculated using mean Q, which results in the same predicted value 
  # for all observations at a site. Now, predicted value is calculated using the individual Q for each observation, 
  # which results in different predicted values for each observation at a site. 
  
  observations$predicted_log10_load <- NA_real_. 
  
  if (!is.null(fit)) {
    
    observation_model_frame <- data.frame(
      log_area = safe_log10(area)
    )
    
    if (model == "AQ") {
      observation_model_frame$log_discharge <- safe_log10(discharge)
    }
    
    predictable_observations <- stats::complete.cases(
      observation_model_frame
    )
    
    if (any(predictable_observations)) {
      observations$predicted_log10_load[predictable_observations] <-
        unname(stats::predict(
          fit,
          newdata = observation_model_frame[
            predictable_observations, , drop = FALSE
          ]
        ))
    }
  }
  
  observations$source_area_residual <-
    observations$log10_load - observations$predicted_log10_load
  
  observations$source_area_model <- model

  # --- Per-site summary across events ---
  residual <- observations$source_area_residual
  sites$n_observations <- lengths(site_rows, use.names = FALSE)
  sites$n_used <- vapply(site_rows, function(rows) sum(!is.na(residual[rows])),
                         integer(1))
  sites$n_missing <- sites$n_observations - sites$n_used
  sites$mean_source_area_residual <- vapply(site_rows, function(rows) {
    r <- residual[rows][!is.na(residual[rows])]
    if (length(r) == 0L) NA_real_ else mean(r)
  }, numeric(1))
  sites$se_source_area_residual <- vapply(site_rows, function(rows) {
    r <- residual[rows][!is.na(residual[rows])]
    if (length(r) < 2L) NA_real_ else stats::sd(r) / sqrt(length(r))
  }, numeric(1))
  by_site <- sites
  rownames(by_site) <- NULL

  structure(
    list(
      observations = observations,
      by_site = by_site,
      watershed_summary = watershed_summary
    ),
    excluded_missing_group = sum(!valid_group),
    class = c("watershed_source_area_residuals", "list")
  )
}

#' Plot label for a master regression, at full precision, e.g.
#' "y = -7.76234 + 1.38051 log10(A), R2 = 0.75112". Round for display outside
#' the package, or build a label from the numeric columns.
#' @noRd
regression_label <- function(coefs, r_squared) {
  terms <- c(log_area = "log10(A)", log_discharge = "log10(Q)")
  label <- as.character(unname(coefs["(Intercept)"]))
  for (term in intersect(names(terms), names(coefs))) {
    value <- unname(coefs[term])
    label <- paste0(
      label, if (!is.na(value) && value < 0) " - " else " + ",
      as.character(abs(value)), " ", terms[[term]]
    )
  }
  paste0("y = ", label, ", R2 = ", as.character(r_squared))
}

