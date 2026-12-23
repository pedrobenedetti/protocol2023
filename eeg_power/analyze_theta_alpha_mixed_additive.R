# Protocol 2023: additive linear mixed models for theta and alpha power.
# COMPANION SCRIPT: plot_theta_alpha_mixed_additive.py (same directory).
# Run this R script first; it exports the tables consumed by that Python script.
# Workflow: extracted participant-condition-zone means -> cohort validation ->
# four nlme models (one per group and band) -> local CSVs for Python figures.
# No EEG processing or additional participant exclusion is performed here.
# Inputs: 690 power rows (23 x 3 x 5 x 2) and 25 behavioral rows.
# Analysis: 630 rows (21 x 3 x 5 x 2); one observation per subject/cell.
# See MIXED_ADDITIVE.md for assumptions, output dimensions and local execution.

BASE_DIR <- "D:/Doctorado/protocol2023/analisisFinal"
POWER_SCALE <- "log10" # "linear" or "log10"; Python reads this from the export.
POWER_DIR <- file.path(BASE_DIR, "Resultados", "EEG", "PotenciaBandas")
POWER_FILE <- file.path(POWER_DIR, "power_subject_condition_zone.csv")
BEHAVIOR_FILE <- file.path(BASE_DIR, "Protocolo2023_conducta.xlsx")
OUTPUT_DIR <- file.path(POWER_DIR, "Estadistica_Mixto_Aditivo")
SCRIPT_FILE <- file.path(BASE_DIR, "Scripts", "eeg_power", "analyze_theta_alpha_mixed_additive.R")

PACKAGES <- c("nlme", "emmeans", "readxl")
GROUP_COUNTS <- c(Novelty = 13L, Habituation = 8L)
CONDITIONS <- c("Resting", "REY", "AUT")
CONDITION_CODES <- setNames(c(40L, 60L, 100L), CONDITIONS)
ZONE_COUNTS <- c(frontal = 21L, central = 43L, temporal_L = 18L,
                 temporal_R = 18L, occipital = 28L)
ZONES <- names(ZONE_COUNTS)
BANDS <- c("theta", "alpha")
EXCLUSIONS <- c("02" = "REY behavioral outlier", "15" = "REY behavioral outlier",
                "12" = "EEG exclusion", "23" = "Poor EEG signal quality")
ALPHA <- 0.05

# Input: one logical predicate and one message. Output: invisible NULL or error.
check <- function(ok, message) {
  if (!isTRUE(ok)) stop(message, call. = FALSE)
  invisible(NULL)
}

# Input: N recording stems or IDs. Output: N zero-padded participant IDs.
participant_id <- function(x) {
  x <- trimws(as.character(x))
  valid <- !is.na(x) & grepl("^[0-9]{1,2}(_test_2023(_merged_raw)?)?$", x)
  check(all(valid), "Unrecognized participant identifier.")
  sprintf("%02d", as.integer(sub("_.*$", "", x)))
}

# Input: extracted CSV and behavioral XLSX paths. Output: list with 630 validated
# observations and four exclusion rows; all IDs are character, factors ordered.
load_data <- function(power_path, behavior_path) {
  check(file.exists(power_path) && file.exists(behavior_path), "Missing input file.")
  power <- read.csv(power_path, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE,
                    colClasses = c(subject = "character"))
  behavior <- as.data.frame(readxl::read_excel(behavior_path, sheet = "Hoja1",
                                               col_types = "text"))
  check(all(c("subject", "condition", "condition_code", "zone", "band",
              "mean_power_uv2", "n_epochs", "n_channels") %in% names(power)) &&
          all(c("subject", "Grupo") %in% names(behavior)), "Unexpected input columns.")
  behavior$participant <- participant_id(behavior$subject)
  power$participant <- participant_id(power$subject)
  check(nrow(behavior) == 25L && !anyDuplicated(behavior$participant),
        "Expected exactly 25 unique behavioral participants.")
  check(all(behavior$Grupo %in% c("Novedad", "Habituaci\u00f3n")), "Invalid group label.")
  behavior$group <- ifelse(behavior$Grupo == "Novedad", "Novelty", "Habituation")
  check(all(names(EXCLUSIONS) %in% behavior$participant), "Missing expected exclusion.")
  expected <- expand.grid(participant = setdiff(behavior$participant, c("12", "23")),
                          condition = CONDITIONS, zone = ZONES, band = BANDS,
                          stringsAsFactors = FALSE)
  key <- function(d) with(d, paste(participant, condition, zone, band, sep = "|"))
  check(nrow(power) == 690L && !anyDuplicated(key(power)) &&
          setequal(key(power), key(expected)), "Incomplete or duplicated power cells.")
  check(all(power$condition_code == unname(CONDITION_CODES[power$condition])) &&
          all(power$n_epochs == 12L) &&
          all(power$n_channels == unname(ZONE_COUNTS[power$zone])),
        "Unexpected condition code, epoch count or region size.")
  check(is.numeric(power$mean_power_uv2) && all(is.finite(power$mean_power_uv2)) &&
          all(power$mean_power_uv2 > 0), "Power must be finite and positive.")
  power$group <- behavior$group[match(power$participant, behavior$participant)]
  data <- power[!(power$participant %in% names(EXCLUSIONS)), ]
  check(nrow(data) == 630L && all(vapply(names(GROUP_COUNTS), function(g) {
    length(unique(data$participant[data$group == g])) == GROUP_COUNTS[[g]]
  }, logical(1))), "Unexpected final cohort.")
  check(POWER_SCALE %in% c("linear", "log10"), "Invalid POWER_SCALE.")
  data$power <- if (POWER_SCALE == "log10") log10(data$mean_power_uv2) else data$mean_power_uv2
  data$condition <- factor(data$condition, levels = CONDITIONS)
  data$zone <- factor(data$zone, levels = ZONES)
  data$participant <- factor(data$participant)
  data <- data[order(data$participant, data$condition, data$zone, data$band), ]
  exclusions <- behavior[behavior$participant %in% names(EXCLUSIONS), c("participant", "group")]
  exclusions$reason <- unname(EXCLUSIONS[exclusions$participant])
  list(data = data, exclusions = exclusions[order(exclusions$participant), ])
}

# Input: N x 15 rows, fixed-effect formula and "ML"/"REML". Output: fitted lme
# object and warning text. A fresh varIdent object is fitted for every model.
fit_model <- function(data, fixed, method) {
  warnings <- character()
  model <- withCallingHandlers(
    nlme::lme(fixed = fixed, data = data, random = ~1 | participant,
              weights = nlme::varIdent(form = ~1 | zone), method = method,
              na.action = na.fail,
              control = nlme::lmeControl(maxIter = 100L, msMaxIter = 200L,
                                         returnObject = FALSE)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  check(is.finite(as.numeric(logLik(model))), "Nonfinite model likelihood.")
  list(model = model, warnings = paste(unique(warnings), collapse = "; "))
}

# Input: nested ML fits (same observations/covariance structure) and effect name.
# Output: one omnibus likelihood-ratio row, using asymptotic chi-square inference.
likelihood_test <- function(full, reduced, effect) {
  ll_full <- logLik(full)
  ll_reduced <- logLik(reduced)
  df <- attr(ll_full, "df") - attr(ll_reduced, "df")
  lr <- 2 * (as.numeric(ll_full) - as.numeric(ll_reduced))
  check(df == (if (effect == "condition") 2L else 4L), "Unexpected LRT df.")
  check(is.finite(lr) && lr >= -1e-6, "Reduced model has higher likelihood; review optimization.")
  lr <- max(0, lr)
  data.frame(effect = effect, method = "ML likelihood ratio", statistic = lr,
             df = df, p_raw = pchisq(lr, df, lower.tail = FALSE),
             logLik_full = as.numeric(ll_full), logLik_reduced = as.numeric(ll_reduced))
}

# Input: one REML lme, factor name, its K levels. Output: K equal-weight EMMs
# and K(K-1)/2 two-sided contrasts with unadjusted confidence intervals/p values.
model_marginals <- function(model, factor_name, levels) {
  emm <- emmeans::emmeans(model, specs = factor_name, weights = "equal",
                          mode = "containment", data = model$data)
  means <- as.data.frame(summary(emm, infer = c(TRUE, FALSE), level = 0.95,
                                 adjust = "none"))
  check(identical(as.character(means[[factor_name]]), levels), "Unexpected EMM level order.")
  means <- data.frame(factor = factor_name, level = levels, estimate = means$emmean,
                      se = means$SE, df = means$df, lower_ci = means$lower.CL,
                      upper_ci = means$upper.CL)
  indices <- combn(seq_along(levels), 2L)
  contrast_names <- paste(levels[indices[1, ]], levels[indices[2, ]], sep = " - ")
  coefficients <- lapply(seq_len(ncol(indices)), function(i) {
    w <- rep(0, length(levels)); w[indices[1, i]] <- 1; w[indices[2, i]] <- -1; w
  })
  names(coefficients) <- contrast_names
  contrasts <- as.data.frame(summary(emmeans::contrast(emm, method = coefficients,
                                                        adjust = "none"),
                                     infer = c(TRUE, TRUE), level = 0.95, adjust = "none"))
  check(identical(as.character(contrasts$contrast), contrast_names), "Unexpected contrast order.")
  contrasts <- data.frame(factor = factor_name, level_A = levels[indices[1, ]],
                          level_B = levels[indices[2, ]], estimate_A_minus_B = contrasts$estimate,
                          se = contrasts$SE, df = contrasts$df, lower_ci = contrasts$lower.CL,
                          upper_ci = contrasts$upper.CL, statistic = contrasts$t.ratio,
                          p_raw = contrasts$p.value, method = "EMM t contrast (containment df)")
  check(all(is.finite(means$estimate)) && all(is.finite(contrasts$p_raw)), "Invalid marginal inference.")
  list(emmeans = means, comparisons = contrasts)
}

# Input: N x 15 observations. Output: N x 8 observed subject marginal means
# (three condition levels and five zone levels), and eight descriptive rows.
# These are arithmetic averages on the selected model scale, not fitted EMMs.
observed_marginals <- function(data) {
  values <- do.call(rbind, lapply(c("condition", "zone"), function(factor_name) {
    d <- aggregate(data$power, by = list(participant = data$participant,
                                       level = data[[factor_name]]), FUN = mean)
    data.frame(participant = as.character(d$participant), factor = factor_name,
               level = as.character(d$level), power = d$x)
  }))
  descriptions <- do.call(rbind, lapply(c("condition", "zone"), function(factor_name) {
    levels <- if (factor_name == "condition") CONDITIONS else ZONES
    do.call(rbind, lapply(levels, function(level) {
      x <- values$power[values$factor == factor_name & values$level == level]
      data.frame(factor = factor_name, level = level, n = length(x), mean = mean(x),
                 sd = sd(x), sem = sd(x) / sqrt(length(x)))
    }))
  }))
  list(participant_marginals = values, descriptives = descriptions)
}

# Input: one numeric diagnostic vector. Output: Shapiro-Wilk W and p, or NA.
shapiro_diagnostic <- function(x) {
  if (length(x) < 3L || length(x) > 5000L || any(!is.finite(x)) || diff(range(x)) == 0) {
    return(c(W = NA_real_, p = NA_real_))
  }
  test <- shapiro.test(x)
  c(W = unname(test$statistic), p = test$p.value)
}

# Input: REML fit, original N x 15 data and captured warnings. Output: one
# diagnostic row, N x 15 residual rows, N random intercepts and five variances.
# Residual/BLUP normality and variance diagnostics are descriptive screening:
# their p values are approximate because fitted residuals are not independent.
diagnose_model <- function(model, data, warnings) {
  residual <- as.numeric(residuals(model, level = 1, type = "response"))
  normalized <- as.numeric(residuals(model, level = 1, type = "normalized"))
  fitted_values <- as.numeric(fitted(model, level = 1))
  check(length(normalized) == nrow(data) && all(is.finite(normalized)) &&
          all(is.finite(fitted_values)), "Invalid residuals or fitted values.")
  re <- nlme::ranef(model)
  sd_ratio <- coef(model$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE)
  check(setequal(names(sd_ratio), ZONES) && all(is.finite(sd_ratio)) && all(sd_ratio > 0),
        "Missing or invalid zone variance coefficients.")
  re_var <- as.numeric(nlme::VarCorr(model)[1, "Variance"])
  variances <- data.frame(zone = ZONES, residual_sd_ratio = unname(sd_ratio[ZONES]),
                          estimated_residual_sd = model$sigma * unname(sd_ratio[ZONES]),
                          estimated_residual_variance = (model$sigma * unname(sd_ratio[ZONES]))^2,
                          observed_normalized_residual_sd = as.numeric(tapply(normalized, data$zone, sd)[ZONES]))
  r_test <- shapiro_diagnostic(normalized)
  b_test <- shapiro_diagnostic(re[[1]])
  # Median-centered Levene-style diagnostic on normalized conditional residuals.
  abs_dev <- abs(normalized - ave(normalized, data$zone, FUN = median))
  variance_p <- anova(lm(abs_dev ~ data$zone))[1, "Pr(>F)"]
  covariance_review <- is.character(model$apVar)
  boundary_review <- !is.finite(re_var) || re_var <= 1e-6 * model$sigma^2
  diagnostic_p <- c(r_test["p"], b_test["p"], variance_p)
  review <- any(!is.finite(diagnostic_p) | diagnostic_p < ALPHA) ||
    nzchar(warnings) || covariance_review || boundary_review
  diag <- data.frame(residual_shapiro_W = r_test[["W"]], residual_shapiro_p = r_test[["p"]],
                     random_intercept_shapiro_W = b_test[["W"]], random_intercept_shapiro_p = b_test[["p"]],
                     normalized_residual_levene_p_approx = variance_p,
                     random_intercept_variance = re_var, reference_residual_sd = model$sigma,
                     covariance_review = covariance_review, boundary_review = boundary_review,
                     warnings = warnings, assumptions_flag = if (review) "review" else "not_rejected")
  list(diagnostics = diag, residuals = data.frame(participant = as.character(data$participant),
       condition = as.character(data$condition), zone = as.character(data$zone),
       power = data$power, fitted = fitted_values, residual = residual,
       normalized_residual = normalized), random_intercepts = data.frame(
       participant = rownames(re), random_intercept = re[[1]]), zone_variances = variances)
}

# Input: one group/band subset (N x 15). Output: named list of result tables.
# REML provides the estimates; nested ML fits test both main effects.
analyze_model <- function(data, group, band) {
  data <- droplevels(data)
  n <- length(unique(data$participant))
  check(n == GROUP_COUNTS[[group]] && nrow(data) == n * 15L, "Unexpected model dimensions.")
  reml <- fit_model(data, power ~ condition + zone, "REML")
  full <- fit_model(data, power ~ condition + zone, "ML")
  no_condition <- fit_model(data, power ~ zone, "ML")
  no_zone <- fit_model(data, power ~ condition, "ML")
  effects <- rbind(likelihood_test(full$model, no_condition$model, "condition"),
                   likelihood_test(full$model, no_zone$model, "zone"))
  cm <- model_marginals(reml$model, "condition", CONDITIONS)
  zm <- model_marginals(reml$model, "zone", ZONES)
  fixed <- summary(reml$model)$tTable
  fixed <- data.frame(term = rownames(fixed), estimate = fixed[, "Value"],
                      se = fixed[, "Std.Error"], df = fixed[, "DF"],
                      statistic = fixed[, "t-value"], p_raw = fixed[, "p-value"])
  warnings <- paste(Filter(nzchar, c(reml$warnings, full$warnings, no_condition$warnings,
                                     no_zone$warnings)), collapse = "; ")
  diagnostics <- diagnose_model(reml$model, data, warnings)
  observed <- observed_marginals(data)
  info <- data.frame(n_participants = n, n_observations = nrow(data),
                     logLik_REML = as.numeric(logLik(reml$model)), AIC_REML = AIC(reml$model),
                     BIC_REML = BIC(reml$model), converged = TRUE,
                     random_effect = "participant intercept", residual_structure = "varIdent by zone")
  tables <- c(list(models = info, effects = effects, fixed_effects = fixed,
                   emmeans = rbind(cm$emmeans, zm$emmeans),
                   comparisons = rbind(cm$comparisons, zm$comparisons)), diagnostics, observed)
  lapply(tables, function(d) data.frame(scale = POWER_SCALE, group = group, band = band,
                                       d, row.names = NULL))
}

# Input: combined named tables plus four exclusions and local metadata. Output:
# stable CSVs, session information and a last-written MD5 manifest for Python.
# Stage all files before replacing outputs; a partial copy fails manifest checks.
write_outputs <- function(tables) {
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  stage <- tempfile("mixed-stage-", tmpdir = OUTPUT_DIR)
  dir.create(stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  for (name in names(tables)) {
    write.csv(tables[[name]], file.path(stage, paste0(name, ".csv")),
              row.names = FALSE, fileEncoding = "UTF-8", na = "")
  }
  writeLines(capture.output(sessionInfo()), file.path(stage, "session_info.txt"), useBytes = TRUE)
  files <- list.files(stage, full.names = TRUE)
  manifest <- data.frame(filename = basename(files), md5 = unname(tools::md5sum(files)))
  write.csv(manifest, file.path(stage, "manifest.csv"), row.names = FALSE)
  check(all(file.copy(files, OUTPUT_DIR, overwrite = TRUE)), "Failed to replace result tables.")
  check(file.copy(file.path(stage, "manifest.csv"), OUTPUT_DIR, overwrite = TRUE),
        "Failed to write output manifest.")
}

# Input: local files/settings above. Output: all four fitted models and tables
# written locally. The Python companion must be run afterwards to refresh PNGs.
main <- function() {
  missing <- PACKAGES[!vapply(PACKAGES, requireNamespace, logical(1), quietly = TRUE)]
  check(length(missing) == 0L, paste("Install R packages:", paste(missing, collapse = ", ")))
  input <- load_data(POWER_FILE, BEHAVIOR_FILE)
  data <- input$data
  models <- list()
  for (group in names(GROUP_COUNTS)) {
    for (band in BANDS) {
      cat("Fitting", group, band, "(", POWER_SCALE, ")\n")
      models[[length(models) + 1L]] <- analyze_model(data[data$group == group & data$band == band, ],
                                                     group, band)
    }
  }
  tables <- setNames(lapply(names(models[[1]]), function(name) {
    do.call(rbind, lapply(models, `[[`, name))
  }), names(models[[1]]))
  expected <- c(models = 4L, effects = 8L, fixed_effects = 28L, emmeans = 32L, comparisons = 52L,
                diagnostics = 4L, residuals = 630L, random_intercepts = 42L, zone_variances = 20L,
                participant_marginals = 336L, descriptives = 32L)
  check(identical(as.integer(vapply(tables[names(expected)], nrow, integer(1))), unname(expected)),
        "Unexpected output table dimensions.")
  tables$exclusions <- input$exclusions
  tables$versions <- data.frame(component = c("R", PACKAGES),
                                version = c(as.character(getRversion()),
                                  vapply(PACKAGES, function(p) as.character(packageVersion(p)), character(1))))
  tables$run_info <- data.frame(key = c("scale", "model", "alpha", "power_input", "power_md5",
                                       "behavior_input", "behavior_md5", "script_md5", "utc_time"),
                                 value = c(POWER_SCALE, "power ~ condition + zone; random intercept; varIdent zone",
                                   ALPHA, POWER_FILE, unname(tools::md5sum(POWER_FILE)), BEHAVIOR_FILE,
                                   unname(tools::md5sum(BEHAVIOR_FILE)), unname(tools::md5sum(SCRIPT_FILE)),
                                   format(Sys.time(), tz = "UTC", usetz = TRUE)))
  write_outputs(tables)
  print(tables$effects[, c("scale", "group", "band", "effect", "statistic", "df", "p_raw")],
        row.names = FALSE)
  print(tables$diagnostics[, c("group", "band", "assumptions_flag")], row.names = FALSE)
  cat("Results saved to", OUTPUT_DIR, "\nRun plot_theta_alpha_mixed_additive.py next.\n")
}

main()
