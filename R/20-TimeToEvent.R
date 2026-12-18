#' Check inputs of the Cox model functions
#'
#' Checks the model, the data and the stratification settings used by
#' [compare_ObsPredSurvivalCox()] and [table_CoxEstimates()] and returns the
#' `coxph` object.
#'
#' @param fit A fitted Cox proportional hazards model (`coxph` object) or `IQRcoxRegression` object.
#' @param data Data frame used to fit the model. Must contain all model covariates.
#' @param strata_cat Names of categorical stratification columns in `data` (Default: `NULL`).
#' @param strata_cont Names of continuous (numeric) stratification columns in `data` (Default: `NULL`).
#' @param strata_cont_units Units of `strata_cont`, same length as `strata_cont` (Default: `NULL`).
#' @param conf_int Confidence level between 0 and 1, or `NULL`/`NA` for no confidence interval (Default: 0.95).
#' @param signif_digits Number of significant digits between 1 and 10 (Default: 3).
#'
#' @return The `coxph` object (extracted from `fit` if `fit` is an `IQRcoxRegression` object).
#'
#' @keywords internal
#' @author Karsten Kuritz (IntiQuan)
#' @family Time To Event
aux_checkCoxInput <- function(fit,
                              data,
                              strata_cat        = NULL,
                              strata_cont       = NULL,
                              strata_cont_units = NULL,
                              conf_int          = 0.95,
                              signif_digits     = 3) {

  # Model:
  if (!inherits(fit, c("coxph", "IQRcoxRegression"))) {
    IQRtools::stopIQR("Input 'fit' must be a coxph or IQRcoxRegression object")
  }
  cox_model <- if (inherits(fit, "IQRcoxRegression")) attr(fit, "fit") else fit

  # Data:
  if (!is.data.frame(data)) {
    IQRtools::stopIQR("Input 'data' must be a data.frame")
  }
  covariate_vars <- all.vars(stats::formula(cox_model)[[3]])
  missing_covars <- setdiff(covariate_vars, names(data))
  if (length(missing_covars) > 0) {
    IQRtools::stopIQR("Model covariates not found in data: ", paste(missing_covars, collapse = ", "))
  }

  # Stratification variables:
  missing_strata <- setdiff(c(strata_cat, strata_cont), names(data))
  if (length(missing_strata) > 0) {
    IQRtools::stopIQR("Stratification variables not found in data: ", paste(missing_strata, collapse = ", "))
  }
  both_strata <- intersect(strata_cat, strata_cont)
  if (length(both_strata) > 0) {
    IQRtools::stopIQR("Variables given in both 'strata_cat' and 'strata_cont': ", paste(both_strata, collapse = ", "))
  }
  not_numeric <- strata_cont[!vapply(data[strata_cont], is.numeric, logical(1))]
  if (length(not_numeric) > 0) {
    IQRtools::stopIQR("Variables in 'strata_cont' must be numeric: ", paste(not_numeric, collapse = ", "))
  }
  if (!is.null(strata_cont_units) && length(strata_cont_units) != length(strata_cont)) {
    IQRtools::stopIQR("Length of 'strata_cont_units' must match length of 'strata_cont'")
  }

  # Confidence level and digits:
  if (!is.null(conf_int) && !is.na(conf_int)) {
    if (!is.numeric(conf_int) || conf_int <= 0 || conf_int >= 1) {
      IQRtools::stopIQR("Parameter 'conf_int' must be a numeric value between 0 and 1")
    }
  }
  if (!is.numeric(signif_digits) || length(signif_digits) != 1 || signif_digits < 1 || signif_digits > 10) {
    IQRtools::stopIQR("Parameter 'signif_digits' must be a single numeric value between 1 and 10")
  }

  cox_model
}


#' Get the subject ID column for counting process Cox models
#'
#' For a Cox model fitted on counting process data (`Surv(tstart, tstop, event)`),
#' returns the name of the subject ID column in `data`: `usubjidCOL` if given, else
#' the `id` of [survival::tmerge()] if available, else `"USUBJID"`.
#'
#' @param cox_model A fitted Cox proportional hazards model (`coxph` object).
#' @param data Data frame used to fit the model.
#' @param usubjidCOL Name of the subject ID column in `data` or `NULL` (Default: `NULL`).
#'
#' @return Name of the subject ID column, `NULL` if the model is not fitted on counting process data.
#'
#' @keywords internal
#' @author Karsten Kuritz (IntiQuan)
#' @family Time To Event
aux_getUsubjidCOLCox <- function(cox_model, data, usubjidCOL = NULL) {

  surv_type <- attr(cox_model$y, "type")
  if (is.null(surv_type)) {
    surv_type <- attr(stats::model.response(stats::model.frame(cox_model)), "type")
  }
  if (!identical(surv_type, "counting")) {
    return(NULL)
  }

  if (is.null(usubjidCOL)) {
    usubjidCOL <- attr(data, "tm.retain")$tname$idname
    if (is.null(usubjidCOL)) {
      usubjidCOL <- "USUBJID"
    }
  }
  if (!usubjidCOL %in% names(data)) {
    IQRtools::stopIQR("ID column '", usubjidCOL, "' not found in data")
  }

  usubjidCOL
}


#' Convert survfit curves to a data frame
#'
#' Stacks all curves of a `survfit` object (vector or matrix of survival
#' probabilities) into one data frame.
#'
#' @param surv_fit A `survfit` object.
#'
#' @return Data frame with columns `time`, `estimate`, `conf.low` and `conf.high` (`NA` without confidence interval).
#'
#' @keywords internal
#' @author Karsten Kuritz (IntiQuan)
#' @family Time To Event
aux_survfitToDataFrame <- function(surv_fit) {

  # Matrix columns are curves on a common time grid:
  n_rows <- length(surv_fit$surv)

  data.frame(
    time      = rep(surv_fit$time, length.out = n_rows),
    estimate  = as.vector(surv_fit$surv),
    conf.low  = if (is.null(surv_fit$lower)) NA_real_ else as.vector(surv_fit$lower),
    conf.high = if (is.null(surv_fit$upper)) NA_real_ else as.vector(surv_fit$upper)
  )
}


#' Compare observed and predicted survival curves of a Cox model
#'
#' Compares the survival curves predicted by a Cox proportional hazards model with
#' the observed Kaplan-Meier curves, optionally stratified by categorical and/or
#' continuous variables. Continuous variables are split into quantile groups.
#'
#' For each stratum, an individual survival curve is predicted for every subject
#' with [survival::survfit()] (following the subject's own covariate path for
#' time-dependent covariates). The predicted curve of the stratum is the mean of
#' the individual curves (marginal survival, comparable to the Kaplan-Meier curve),
#' and the shown interval is the mean of the individual confidence bounds
#' (approximation, as the individual curves are not independent).
#'
#' If neither `strata_cat` nor `strata_cont` is given, the model covariates are used:
#' numeric covariates as continuous, all others as categorical. Time-dependent
#' covariates are never used for stratification. Quantiles of continuous variables
#' are calculated over subjects (one value per subject and value for counting process
#' data). A continuous variable with too few unique quantile breaks is used as
#' categorical variable (with a warning).
#'
#' @param fit A fitted Cox proportional hazards model (`coxph` object) or `IQRcoxRegression` object.
#' @param data Data frame used for prediction and Kaplan-Meier curves. Must contain all model covariates and `usubjidCOL`.
#' @param type `"survival"` for survival probability or `"cdf"` for cumulative distribution function (1 - survival) (Default: `"survival"`).
#' @param strata_cat Names of columns in `data` used as categorical stratification variables (Default: `NULL`).
#' @param strata_cont Names of numeric columns in `data` used as continuous stratification variables, split by `probs_cont` quantiles (Default: `NULL`).
#' @param strata_cont_units Units of `strata_cont` used in the stratum labels, same length as `strata_cont` (Default: `NULL`).
#' @param time_dependent_covs Names of time-dependent covariates, excluded from stratification (Default: `NULL`).
#' @param probs_cont Probabilities (between 0 and 1) of the quantile breaks of continuous stratification variables (Default: `c(0.5)`).
#' @param conf_int Confidence level between 0 and 1, `NULL` or `NA` for no confidence interval (Default: 0.95).
#' @param signif_digits Number of significant digits of the quantile breaks (Default: 3).
#' @param usubjidCOL Name of the subject ID column in `data`, only used for counting process data (`Surv(tstart, tstop, event)`). If `NULL`, the `id` of [survival::tmerge()] is used if available, else `"USUBJID"` (Default: `NULL`).
#'
#' @return ggplot object with observed and predicted curves, faceted by stratum.
#'
#' @examples
#' lung <- survival::lung
#' lung$USUBJID <- seq_len(nrow(lung))
#' lung$sex <- factor(lung$sex, levels = 1:2, labels = c("Male", "Female"))
#' fit <- survival::coxph(survival::Surv(time, status) ~ age + sex, data = lung)
#'
#' # Stratified by the model covariates (age split at its median)
#' p <- compare_ObsPredSurvivalCox(fit, lung)
#'
#' # Stratified by sex and age tertiles, as cumulative distribution function
#' p <- compare_ObsPredSurvivalCox(fit, lung, type = "cdf",
#'                                 strata_cat = "sex", strata_cont = "age",
#'                                 strata_cont_units = "years", probs_cont = c(1/3, 2/3))
#'
#' @export
#' @importFrom dplyr %>%
#' @importFrom rlang .data
#' @author Karsten Kuritz (IntiQuan)
#' @family Time To Event
compare_ObsPredSurvivalCox <- function(fit,
                                       data,
                                       type                = "survival",
                                       strata_cat          = NULL,
                                       strata_cont         = NULL,
                                       strata_cont_units   = NULL,
                                       time_dependent_covs = NULL,
                                       probs_cont          = c(0.5),
                                       conf_int            = 0.95,
                                       signif_digits       = 3,
                                       usubjidCOL          = NULL) {

  #---------------------------------------------------#
  # STEP 1: Check input ----
  #---------------------------------------------------#

  cox_model <- aux_checkCoxInput(fit               = fit,
                                 data              = data,
                                 strata_cat        = strata_cat,
                                 strata_cont       = strata_cont,
                                 strata_cont_units = strata_cont_units,
                                 conf_int          = conf_int,
                                 signif_digits     = signif_digits)

  if (!type %in% c("survival", "cdf")) {
    IQRtools::stopIQR("Parameter 'type' must be either 'survival' or 'cdf', got: ", type)
  }
  if (!all(probs_cont >= 0 & probs_cont <= 1)) {
    IQRtools::stopIQR("All values in 'probs_cont' must be between 0 and 1")
  }

  # Confidence interval:
  with_conf <- !is.null(conf_int) && !is.na(conf_int)
  ci_label  <- if (with_conf) paste0(round(conf_int * 100, 1), "%-CI") else "No CI"

  # Counting process data (tstart, tstop) need the ID name in the dataset:
  usubjidCOL  <- aux_getUsubjidCOLCox(cox_model, data, usubjidCOL)
  is_counting <- !is.null(usubjidCOL)

  #---------------------------------------------------#
  # STEP 2: Define strata ----
  #---------------------------------------------------#

  model_formula  <- stats::formula(cox_model)
  covariate_vars <- all.vars(model_formula[[3]])

  # If no strata specified, use model covariates (numeric as continuous):
  if (is.null(strata_cat) && is.null(strata_cont)) {
    is_numeric  <- vapply(data[covariate_vars], is.numeric, logical(1))
    strata_cont <- covariate_vars[is_numeric]
    strata_cat  <- covariate_vars[!is_numeric]
  } else if (!is.null(strata_cont_units)) {
    names(strata_cont_units) <- strata_cont
  }

  # Remove time-dependent covariates:
  strata_cat  <- setdiff(strata_cat, time_dependent_covs)
  strata_cont <- setdiff(strata_cont, time_dependent_covs)
  all_strata  <- c(strata_cat, strata_cont)

  # Convert continuous stratification variables to quantile groups:
  data_processed <- data
  for (var in strata_cont) {

    # Values per subject (counting process data have several rows per subject):
    values_var <- data_processed[[var]]
    if (is_counting) {
      values_var <- dplyr::distinct(data_processed[c(usubjidCOL, var)])[[var]]
    }

    # Calculate quantile breaks (unrounded for cutting, rounded for labels)
    breaks_raw <- unique(as.vector(
      stats::quantile(values_var,
                      probs = unique(c(0, probs_cont, 1)),
                      na.rm = TRUE)
    ))
    breaks <- signif(breaks_raw, signif_digits)

    # Use as categorical variable if not enough unique breaks
    if (length(breaks_raw) < length(probs_cont) + 2) {
      warning("Not enough unique quantile breaks for variable '", var,
              "'. Used as categorical variable.")
      next
    }

    # Create informative labels
    units_suffix <- if (!is.null(strata_cont_units)) paste0(" ", strata_cont_units[[var]]) else ""
    labels <- paste0(
      var, "_Q", seq_len(length(breaks) - 1),
      " [", utils::head(breaks, -1), ", ", utils::tail(breaks, -1),
      ifelse(seq_along(utils::head(breaks, -1)) == length(breaks) - 1, "]", ")"),
      units_suffix
    )

    # Create categorical variable and replace name in strata
    new_var_name <- paste0("Q_", var)
    data_processed[[new_var_name]] <- cut(
      data_processed[[var]],
      breaks         = breaks_raw,
      labels         = labels,
      include.lowest = TRUE,
      right          = FALSE
    )
    all_strata[all_strata == var] <- new_var_name
  }

  #---------------------------------------------------#
  # STEP 3: Predicted and observed survival per stratum ----
  #---------------------------------------------------#

  # Formula for Kaplan-Meier estimation:
  km_formula <- stats::reformulate("1", response = model_formula[[2]])
  conf_type  <- if (with_conf) "log" else "none"
  conf_level <- if (with_conf) conf_int else 0.95

  # Grid of unique strata combinations:
  strata_grid <- data_processed %>%
    dplyr::select(dplyr::all_of(all_strata)) %>%
    dplyr::distinct()
  if (length(all_strata) == 0) {
    strata_grid <- data.frame(row.names = 1)
  }

  surv_list <- vector("list", nrow(strata_grid))
  for (i in seq_len(nrow(strata_grid))) {

    # Data of current stratum (all data if no strata are given):
    current_strata <- strata_grid[i, , drop = FALSE]
    stratum_data   <- data_processed
    if (length(all_strata) > 0) {
      stratum_data <- stratum_data %>%
        dplyr::semi_join(current_strata, by = all_strata)
    }

    # Individual predicted survival curves (counting process: one curve per id, evaluated in newdata):
    if (is_counting) {
      surv_pred <- eval(bquote(survival::survfit(cox_model,
                                                 newdata   = stratum_data,
                                                 conf.int  = conf_level,
                                                 conf.type = conf_type,
                                                 id        = .(as.name(usubjidCOL)))))
    } else {
      surv_pred <- survival::survfit(cox_model, newdata = stratum_data, conf.int = conf_level, conf.type = conf_type)
    }

    # Mean over subjects at each time point:
    pred_df <- aux_survfitToDataFrame(surv_pred) %>%
      dplyr::group_by(.data$time) %>%
      dplyr::summarise(
        estimate  = mean(.data$estimate),
        conf.low  = mean(.data$conf.low),
        conf.high = mean(.data$conf.high),
        .groups   = "drop"
      ) %>%
      dplyr::mutate(type = "Predicted")

    # Observed Kaplan-Meier curve:
    obs_surv <- survival::survfit(km_formula, data = stratum_data, conf.int = conf_level, conf.type = conf_type)
    obs_df   <- aux_survfitToDataFrame(obs_surv) %>%
      dplyr::mutate(type = "Observed")

    # Add strata information:
    surv_list[[i]] <- dplyr::bind_rows(obs_df, pred_df) %>%
      dplyr::bind_cols(current_strata[rep(1, nrow(obs_df) + nrow(pred_df)), , drop = FALSE])
  }

  plot_data <- dplyr::bind_rows(surv_list)

  # Keep factor levels of strata (quantile groups in increasing order):
  for (this_strata in all_strata) {
    plot_data[[this_strata]] <- if (is.factor(data_processed[[this_strata]])) {
      factor(plot_data[[this_strata]], levels = levels(data_processed[[this_strata]]))
    } else {
      factor(plot_data[[this_strata]])
    }
  }

  # Transform to cumulative distribution function:
  if (type == "cdf") {
    plot_data <- plot_data %>%
      dplyr::mutate(
        estimate  = 1 - .data$estimate,
        conf.low  = 1 - .data$conf.low,
        conf.high = 1 - .data$conf.high
      )
  }

  #---------------------------------------------------#
  # STEP 4: Plot ----
  #---------------------------------------------------#

  y_label <- if (type == "cdf") "Cumulative Distribution Function" else "Survival Probability"
  caption <- paste0(
    "Gray line and area: KM curve of observations with ", ci_label, "\n",
    "Red line and area: Predicted mean and mean of individual ", ci_label
  )

  # Gray/red replace the MMVggplot colour scales (message suppressed):
  p <- suppressMessages(
    MMVbase::MMVggplot(plot_data,
                       ggplot2::aes(x = .data$time, y = .data$estimate, color = .data$type, fill = .data$type),
                       Caption = caption) +
      ggplot2::geom_line(linewidth = 1) +
      ggplot2::scale_color_manual("", values = c(Observed = "darkgray", Predicted = "firebrick")) +
      ggplot2::scale_fill_manual("", values = c(Observed = "darkgray", Predicted = "firebrick"))
  )

  # Add confidence intervals:
  if (with_conf) {
    p <- p + ggplot2::geom_ribbon(
      ggplot2::aes(ymin = .data$conf.high, ymax = .data$conf.low),
      alpha    = 0.2,
      linetype = 3
    )
  }

  # Add faceting if there are strata:
  if (length(all_strata) > 0) {
    p <- p + ggplot2::facet_wrap(stats::reformulate(all_strata))
  }

  p <- p +
    ggplot2::labs(
      y        = y_label,
      x        = "Time",
      title    = "Predicted and observed KM",
      subtitle = paste("Model:", deparse(model_formula, width.cutoff = 200))
    ) +
    ggplot2::theme(legend.position = "top")

  p
}


#' Create estimation table of a Cox model
#'
#' Generates a table of a fitted Cox proportional hazards model with hazard ratios,
#' confidence intervals, p-values, proportional hazards (PH) test results and
#' global model metrics.
#'
#' Coefficients of categorical variables are labelled `variable=level`; the first
#' level is the reference category. The PH assumption is tested per model term with
#' [survival::cox.zph()] (Kaplan-Meier transform), so all coefficients of a term share
#' the same PH p-value. Coefficients without a PH test result (e.g. aliased
#' coefficients) are kept in the table with `-`.
#'
#' @param model A fitted Cox proportional hazards model (`coxph` object).
#' @param data Data frame used to fit the model (used to check the model covariates).
#' @param signif_digits Number of significant digits in the table (Default: 3).
#' @param conf_int Confidence level between 0 and 1 (Default: 0.95).
#' @param FLAGreport Logical, passed to `report` of [IQRtools::IQRoutputTable()] (Default: `TRUE`).
#' @param include_global_ph Logical, adds the global PH test if the model has only one term (Default: `TRUE`).
#'
#' @return `IQRoutputTable` object with the estimates, a metrics row (OBJ, DF, DeltaOBJ, global PH test) and a footer with model details.
#'
#' @examples
#' lung <- survival::lung
#' lung$sex <- factor(lung$sex, levels = 1:2, labels = c("Male", "Female"))
#' fit <- survival::coxph(survival::Surv(time, status) ~ age + sex, data = lung)
#' table_CoxEstimates(fit, lung)
#'
#' @export
#' @author Karsten Kuritz (IntiQuan)
#' @family Time To Event
table_CoxEstimates <- function(model,
                               data,
                               signif_digits     = 3,
                               conf_int          = 0.95,
                               FLAGreport        = TRUE,
                               include_global_ph = TRUE) {

  #---------------------------------------------------#
  # STEP 1: Check input ----
  #---------------------------------------------------#

  if (!inherits(model, "coxph")) {
    IQRtools::stopIQR("Input 'model' must be a coxph object from the survival package")
  }
  aux_checkCoxInput(fit = model, data = data, conf_int = conf_int, signif_digits = signif_digits)

  model_formula <- stats::formula(model)
  ci_label      <- if (!is.null(conf_int) && !is.na(conf_int)) paste0(round(conf_int * 100, 1), "%-CI") else "No CI"

  #---------------------------------------------------#
  # STEP 2: Coefficient names, terms and labels ----
  #---------------------------------------------------#

  # Model term of each coefficient:
  coef_names <- names(model$coefficients)
  coef_terms <- rep(NA_character_, length(coef_names))
  for (term in names(model$assign)) {
    coef_terms[model$assign[[term]]] <- term
  }

  # Display names "variable=level" for categorical variables (also in interactions):
  categorical_levels <- model$xlevels
  display_names <- vapply(strsplit(coef_names, ":", fixed = TRUE), function(parts) {
    for (cat_var in names(categorical_levels)) {
      model_names <- paste0(cat_var, categorical_levels[[cat_var]])
      idx <- match(parts, model_names)
      parts[!is.na(idx)] <- paste0(cat_var, "=", categorical_levels[[cat_var]][idx[!is.na(idx)]])
    }
    paste(parts, collapse = ":")
  }, character(1))

  #---------------------------------------------------#
  # STEP 3: Proportional hazards test ----
  #---------------------------------------------------#

  ph_test <- survival::cox.zph(model, transform = "km", global = TRUE)

  # Handle case where there's only one predictor (add global row)
  if (nrow(ph_test$table) == 1 && include_global_ph) {
    ph_test$table <- rbind(ph_test$table, ph_test$table[1, ])
    rownames(ph_test$table) <- c(rownames(ph_test$table)[1], "GLOBAL")
  }

  #---------------------------------------------------#
  # STEP 4: Estimates and global metrics ----
  #---------------------------------------------------#

  model_summary <- summary(model, conf.int = conf_int)
  idx_summary   <- match(coef_names, rownames(model_summary$coefficients))

  estimates_with_ph <- data.frame(
    Parameter  = display_names,
    exp_Value  = exp(model$coefficients),
    CI_lower   = model_summary$conf.int[idx_summary, 3],
    CI_upper   = model_summary$conf.int[idx_summary, 4],
    P_value    = model_summary$coefficients[idx_summary, "Pr(>|z|)"],
    P_value_PH = ph_test$table[match(coef_terms, rownames(ph_test$table)), "p"],
    stringsAsFactors = FALSE
  )

  global_with_ph <- data.frame(
    Parameter  = "GLOBAL",
    OBJ        = -2 * as.numeric(stats::logLik(model)),
    DF         = model_summary$logtest[["df"]],
    DeltaOBJ   = -2 * diff(model$loglik),
    P_value_PH = if ("GLOBAL" %in% rownames(ph_test$table)) ph_test$table["GLOBAL", "p"] else NA,
    stringsAsFactors = FALSE
  )

  #---------------------------------------------------#
  # STEP 5: Format table ----
  #---------------------------------------------------#

  # Round, convert to character and replace NA by dash:
  format_table <- function(x) {
    numeric_cols <- vapply(x, is.numeric, logical(1))
    x[numeric_cols] <- lapply(x[numeric_cols], signif, signif_digits)
    x <- data.frame(lapply(x, as.character), stringsAsFactors = FALSE)
    x[] <- lapply(x, function(y) {
      y[is.na(y) | grepl("^NA$", trimws(y))] <- "-"
      y
    })
    x
  }
  formatted_table  <- format_table(estimates_with_ph)
  formatted_global <- format_table(global_with_ph)

  # Combine confidence interval columns into single column
  ci_combined <- paste0("[", formatted_table$CI_lower, ", ", formatted_table$CI_upper, "]")
  ci_combined[formatted_table$CI_lower == "-"] <- "-"
  ci_column_index <- which(names(formatted_table) == "CI_lower")
  formatted_table[[ci_column_index]] <- ci_combined
  names(formatted_table)[ci_column_index] <- ci_label
  formatted_table$CI_upper <- NULL

  # Add spacing row, metrics header and metrics
  formatted_global$Parameter <- ""
  empty_row      <- rep("", ncol(formatted_table))
  metrics_header <- gsub("Parameter", "**Metrics**", names(formatted_global))
  final_table <- rbind(
    formatted_table,
    empty_row,
    metrics_header,
    unlist(formatted_global)
  )
  rownames(final_table) <- NULL
  names(final_table)[2] <- "exp(Value)"

  #---------------------------------------------------#
  # STEP 6: Title, footer and output ----
  #---------------------------------------------------#

  table_title  <- "Estimates for Cox proportional hazards regression model"
  table_footer <- paste0(
    "Model: ", deparse(model_formula), "\n",
    "Implemented as: ", paste0(IQRtools::aux_strtrim(deparse(model$call)), collapse = " ")
  )

  # Reference categories for categorical predictors
  for (cat_var in names(categorical_levels)) {
    table_footer <- paste0(
      table_footer, "\n",
      "Reference category for ", cat_var, ": ", categorical_levels[[cat_var]][1]
    )
  }

  table_footer <- paste0(
    table_footer, "\n",
    "exp(Value): Hazard ratio estimate for predictor. ",
    "OBJ: -2*log-likelihood, DeltaOBJ: OBJ difference to null model. ",
    "P_value: statistical significance of predictor variable. ",
    "P_value_PH: p-value for testing proportional hazard assumption ",
    "(valid assumption if >0.05, value in OBJ row is global value).", "\n",
    "Values rounded to ", signif_digits, " significant digits."
  )

  IQRtools::IQRoutputTable(
    final_table,
    xtitle   = table_title,
    xfooter  = table_footer,
    filename = NULL,
    report   = FLAGreport
  )
}


#' Likelihood ratio tests between Cox models
#'
#' Performs likelihood ratio tests (LRT) of each reference model against each test
#' model. The test models are assumed to be the more complex (nested) models.
#'
#' @param ref Named list of reference models, each element a list with a `Model` component (`coxph` object), e.g. output of [create_CoxProject()].
#' @param test Named list of test models, same structure as `ref`.
#' @param data Data frame on which the models are refitted before the test (e.g. a subset). If `NULL`, the models are compared as fitted (Default: `NULL`).
#' @param signif_digits Number of significant digits between 1 and 10 (Default: 3).
#'
#' @return Data frame with columns `Reference`, `Test`, `loglik` (of the test model), `Chisq`, `Df` and `Pr(>|Chi|)`. Failed comparisons give a warning and a row with `NA`.
#'
#' @examples
#' lung <- survival::lung[!is.na(survival::lung$ph.ecog), ]
#' ref  <- list("~ age" = list(Model = survival::coxph(survival::Surv(time, status) ~ age, data = lung)))
#' test <- list("~ age + sex"     = list(Model = survival::coxph(survival::Surv(time, status) ~ age + sex, data = lung)),
#'              "~ age + ph.ecog" = list(Model = survival::coxph(survival::Surv(time, status) ~ age + ph.ecog, data = lung)))
#' likelihoodRatioTestCox(ref, test)
#'
#' # Refit on a subset
#' likelihoodRatioTestCox(ref, test, data = lung[lung$age > 60, ])
#'
#' @export
#' @author Karsten Kuritz (IntiQuan)
#' @family Time To Event
likelihoodRatioTestCox <- function(ref,
                                   test,
                                   data          = NULL,
                                   signif_digits = 3) {

  #---------------------------------------------------#
  # STEP 1: Check input ----
  #---------------------------------------------------#

  if (!is.list(ref) || is.null(names(ref))) {
    IQRtools::stopIQR("Parameter 'ref' must be a named list")
  }
  if (!is.list(test) || is.null(names(test))) {
    IQRtools::stopIQR("Parameter 'test' must be a named list")
  }
  if (!is.numeric(signif_digits) || length(signif_digits) != 1 ||
      signif_digits < 1 || signif_digits > 10) {
    IQRtools::stopIQR("Parameter 'signif_digits' must be a single numeric value between 1 and 10")
  }

  # Extract models from the nested structure
  ref_models <- lapply(ref, function(x) {
    if (!"Model" %in% names(x)) {
      IQRtools::stopIQR("Each element in 'ref' must contain a 'Model' component")
    }
    x$Model
  })
  test_models <- lapply(test, function(x) {
    if (!"Model" %in% names(x)) {
      IQRtools::stopIQR("Each element in 'test' must contain a 'Model' component")
    }
    x$Model
  })

  #---------------------------------------------------#
  # STEP 2: Likelihood ratio tests ----
  #---------------------------------------------------#

  result_list <- vector("list", length(ref_models))
  for (i in seq_along(ref_models)) {
    current_ref_model <- ref_models[[i]]
    current_ref_name  <- names(ref)[i]

    inner_result_list <- vector("list", length(test_models))
    for (j in seq_along(test_models)) {
      current_test_model <- test_models[[j]]
      current_test_name  <- names(test)[j]

      inner_result_list[[j]] <- tryCatch({
        if (is.null(data)) {
          # Standard anova, second row is the test model comparison
          lrt_result     <- stats::anova(current_ref_model, current_test_model, test = "LRT")
          comparison_row <- as.data.frame(lrt_result[2, , drop = FALSE])
          comparison_row <- comparison_row[c("loglik", "Chisq", "Df", "Pr(>|Chi|)")]
        } else {
          # Refit models on data
          update_ref_model  <- stats::update(current_ref_model, formula = stats::formula(current_ref_model), data = data)
          update_test_model <- stats::update(current_test_model, formula = stats::formula(current_test_model), data = data)

          ll1   <- stats::logLik(update_ref_model)
          ll2   <- stats::logLik(update_test_model)
          chisq <- 2 * (as.numeric(ll2) - as.numeric(ll1))
          Df    <- attr(ll2, "df") - attr(ll1, "df")

          comparison_row <- data.frame(
            loglik       = as.numeric(ll2),
            Chisq        = chisq,
            Df           = Df,
            `Pr(>|Chi|)` = stats::pchisq(chisq, df = Df, lower.tail = FALSE),
            check.names  = FALSE
          )
        }

        full_result <- cbind(
          data.frame(Reference = current_ref_name, Test = current_test_name, stringsAsFactors = FALSE),
          comparison_row
        )
        numeric_cols <- vapply(full_result, is.numeric, logical(1))
        full_result[numeric_cols] <- lapply(full_result[numeric_cols], signif, signif_digits)
        full_result

      }, error = function(e) {
        warning(paste("Error comparing", current_ref_name, "vs", current_test_name, ":", conditionMessage(e)))
        data.frame(
          Reference    = current_ref_name,
          Test         = current_test_name,
          loglik       = NA_real_,
          Chisq        = NA_real_,
          Df           = NA_real_,
          `Pr(>|Chi|)` = NA_real_,
          stringsAsFactors = FALSE,
          check.names  = FALSE
        )
      })
    }

    result_list[[i]] <- do.call(rbind, inner_result_list)
  }

  final_result <- do.call(rbind, result_list)
  rownames(final_result) <- NULL

  final_result
}


#' Create a Cox model project
#'
#' Collects a fitted Cox proportional hazards model with its data, summary
#' statistics, hazard ratio and estimation tables, a deviance residual histogram,
#' a forest plot and an observed vs predicted survival plot. If `pathname` is
#' given, the results are written with [export_CoxProject()].
#'
#' @param model A fitted Cox proportional hazards model (`coxph` object).
#' @param model_name Name of the model (used in the summary table).
#' @param data Data frame used to fit the model.
#' @param time_dependent_covs Names of time-dependent covariates, excluded from stratification in the observed vs predicted plot (Default: `NULL`).
#' @param type `"survival"` or `"cdf"` for the observed vs predicted plot (Default: `"survival"`).
#' @param conf_int Confidence level between 0 and 1 (Default: 0.95).
#' @param signif_digits Number of significant digits for quantile breaks and table values (Default: 3).
#' @param pathname Folder to which the results are written. If `NULL`, nothing is written (Default: `NULL`).
#' @param usubjidCOL Name of the subject ID column in `data`, see [compare_ObsPredSurvivalCox()] (Default: `NULL`).
#'
#' @return List with
#' * `Model`: the `coxph` object,
#' * `Data`: `data`,
#' * `Formula`: model formula,
#' * `ResultTable`: estimation table, see [table_CoxEstimates()],
#' * `HRtable`: hazard ratios with confidence interval (level `conf_int`) and p-values,
#' * `Summary`: data frame with model name, formula, log-likelihood, AIC, BIC and concordance,
#' * `Pathname`: `pathname`,
#' * `DevianceHistogramm`: histogram of deviance residuals (ggplot),
#' * `ForestPlot`: forest plot (ggplot),
#' * `ObsPred`: observed vs predicted survival (ggplot), see [compare_ObsPredSurvivalCox()].
#'
#' @examples
#' lung <- survival::lung
#' lung$USUBJID <- seq_len(nrow(lung))
#' lung$sex <- factor(lung$sex, levels = 1:2, labels = c("Male", "Female"))
#' fit <- survival::coxph(survival::Surv(time, status) ~ age + sex, data = lung)
#' res <- create_CoxProject(fit, model_name = "AgeSex", data = lung)
#' res$Summary
#'
#' # Write results to a folder (needs compliance mode initialized)
#' IQRtools::IQRinitCompliance("example")
#' res <- create_CoxProject(fit, model_name = "AgeSex", data = lung,
#'                          pathname = file.path(tempdir(), "AgeSex"))
#'
#' @export
#' @author Karsten Kuritz (IntiQuan)
#' @family Time To Event
create_CoxProject <- function(model,
                              model_name,
                              data,
                              time_dependent_covs = NULL,
                              type                = "survival",
                              conf_int            = 0.95,
                              signif_digits       = 3,
                              pathname            = NULL,
                              usubjidCOL          = NULL) {

  # 1. Observed vs predicted survival
  pObsPred <- compare_ObsPredSurvivalCox(
    model,
    data                = data,
    type                = type,
    time_dependent_covs = time_dependent_covs,
    conf_int            = conf_int,
    signif_digits       = signif_digits,
    usubjidCOL          = usubjidCOL
  )

  # 2. Deviance residuals histogram (one residual per subject for counting process data)
  usubjidCOL <- aux_getUsubjidCOLCox(model, data, usubjidCOL)
  if (is.null(usubjidCOL)) {
    residuals__ <- data.frame(Deviance = stats::residuals(model, type = "deviance"))
  } else {
    residuals__ <- data.frame(Deviance = stats::residuals(model, type = "deviance", collapse = data[[usubjidCOL]]))
  }
  pDevHist    <- MMVbase::MMVggplot(residuals__, ggplot2::aes(.data$Deviance)) + ggplot2::geom_histogram()

  # 3. Summary statistics
  ModelTable <- data.frame(
    model_name  = model_name,
    formula     = deparse(stats::formula(model), width.cutoff = 200),
    loglik      = stats::logLik(model)[1] %>% signif(signif_digits),
    aic         = stats::AIC(model) %>% signif(signif_digits),
    bic         = stats::BIC(model) %>% signif(signif_digits),
    concordance = summary(model)$concordance[[1]] %>% signif(signif_digits)
  )

  # 4. Hazard ratio table
  HRtable <- cbind(
    "HR" = exp(summary(model)$coef[, "coef"]) %>% signif(signif_digits),
    exp(stats::confint(model, level = conf_int)) %>% signif(signif_digits),
    "p-value" = summary(model)$coef[, "Pr(>|z|)"] %>% signif(signif_digits)
  ) %>% as.data.frame()
  HRtable <- data.frame(Parameter = rownames(HRtable), HRtable, row.names = NULL, check.names = FALSE)

  # 5. Estimation table
  ResultTable <- table_CoxEstimates(model, data, conf_int = conf_int, signif_digits = signif_digits)

  # 6. Forest plot
  pForestPlot <- survminer::ggforest(model, data = data) + MMVbase::MMVtheme()

  # 7. Combine results
  outList__ <- list(
    Model              = model,
    Data               = data,
    Formula            = stats::formula(model),
    ResultTable        = ResultTable,
    HRtable            = HRtable,
    Summary            = ModelTable,
    Pathname           = pathname,
    DevianceHistogramm = pDevHist,
    ForestPlot         = pForestPlot,
    ObsPred            = pObsPred
  )

  # Output to files if path given
  if (!is.null(pathname)) {
    export_CoxProject(outList__, pathname)
  }

  outList__
}


#' Export a Cox model project
#'
#' Writes the content of a Cox model project (output of [create_CoxProject()]) to a folder:
#' `data.csv`, `fittedModel.rds`, `parameters_table.txt`, `HRtable.txt`,
#' `DevianceHistogramm.pdf`, `ForestPlot.pdf` and `ObsPred.pdf`.
#'
#' @param obj Cox model project, output of [create_CoxProject()].
#' @param pathname Folder to which the results are written.
#'
#' @return `NULL` (invisible).
#'
#' @examples
#' lung <- survival::lung
#' lung$USUBJID <- seq_len(nrow(lung))
#' fit <- survival::coxph(survival::Surv(time, status) ~ age, data = lung)
#' res <- create_CoxProject(fit, model_name = "Age", data = lung)
#' IQRtools::IQRinitCompliance("example")
#' export_CoxProject(res, file.path(tempdir(), "Age"))
#'
#' @export
#' @author Karsten Kuritz (IntiQuan)
#' @family Time To Event
export_CoxProject <- function(obj, pathname) {

  # Data
  filename__ <- file.path(pathname, "data.csv")
  IQRtools::IQRoutputCSV(obj$Data, filename = filename__, FLAGattributes = FALSE)

  # Model
  filename__ <- file.path(pathname, "fittedModel.rds")
  saveRDS(obj$Model, file = filename__)

  # ResultsTable
  filename__ <- file.path(pathname, "parameters_table.txt")
  table__ <- IQRtools::IQRoutputTable(xtable = obj$ResultTable$xtable, xtitle = obj$ResultTable$xtitle, xfooter = obj$ResultTable$xfooter, filename = filename__, report = TRUE, na.string = "-")

  # HRtable
  filename__ <- file.path(pathname, "HRtable.txt")
  table__ <- IQRtools::IQRoutputTable(obj$HRtable, xtitle = "Hazard Ratio", filename = filename__, report = TRUE, na.string = "-")

  # DevianceHistogramm
  filename__ <- file.path(pathname, "DevianceHistogramm.pdf")
  figure__ <- IQRtools::IQRoutputFigure(obj$DevianceHistogramm, filename = filename__)

  # ForestPlot
  filename__ <- file.path(pathname, "ForestPlot.pdf")
  figure__ <- IQRtools::IQRoutputFigure(obj$ForestPlot, filename = filename__)

  # ObsPred
  filename__ <- file.path(pathname, "ObsPred.pdf")
  figure__ <- IQRtools::IQRoutputFigure(obj$ObsPred, filename = filename__)

  invisible(NULL)
}
