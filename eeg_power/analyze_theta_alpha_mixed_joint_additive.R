# Protocol 2023: joint additive group, condition and zone mixed model for EEG band power.
# COMPANION SCRIPT: plot_theta_alpha_mixed_joint_additive.py (run after this script).
# Same cohort and power input as the preceding mixed models; no EEG reprocessing.
# Primary: participant AND nested participant-condition random intercepts.
# Sensitivity: participant intercept only. Both use varIdent by zone.
# Selected M1 fixed structure; ML fit comparison and REML inference.
# See MIXED_JOINT_ADDITIVE.md for input/output dimensions and the full contrast plan.

BASE_DIR <- "D:/Doctorado/protocol2023/analisisFinal"
POWER_SCALE <- "log10" # "linear" or "log10"; Python reads this from the export.
RUN_SENSITIVITY <- TRUE # Also fit the simpler participant-only intercept.
POWER_DIR <- file.path(BASE_DIR, "Resultados", "EEG", "PotenciaBandas")
POWER_FILE <- file.path(POWER_DIR, "power_subject_condition_zone.csv")
BEHAVIOR_FILE <- file.path(BASE_DIR, "Protocolo2023_conducta.xlsx")
OUTPUT_DIR <- file.path(POWER_DIR, "Estadistica_Mixto_Aditivo_Conjunto")
SCRIPT_FILE <- file.path(BASE_DIR, "Scripts", "eeg_power", "analyze_theta_alpha_mixed_joint_additive.R")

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
  data$group <- factor(data$group, levels = names(GROUP_COUNTS))
  data$condition <- factor(data$condition, levels = CONDITIONS)
  data$zone <- factor(data$zone, levels = ZONES)
  data$participant <- factor(data$participant)
  data <- data[order(data$participant, data$condition, data$zone, data$band), ]
  exclusions <- behavior[behavior$participant %in% names(EXCLUSIONS), c("participant", "group")]
  exclusions$reason <- unname(EXCLUSIONS[exclusions$participant])
  list(data = data, exclusions = exclusions[order(exclusions$participant), ])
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


# Input: 315 observations, covariance variant, fixed formula and ML/REML.
# Output: one fitted lme object and captured warnings.
fit_model <- function(data, variant, fixed, method) {
  warnings <- character()
  random <- if (variant == "primary") ~1 | participant/condition else ~1 | participant
  model <- withCallingHandlers(
    nlme::lme(fixed = fixed, data = data, random = random,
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

# Input: one diagnostic vector. Output: W and p, or NA for undefined tests.
shapiro_diagnostic <- function(x) {
  if (length(x) < 3L || any(!is.finite(x)) || diff(range(x)) == 0) return(c(W = NA_real_, p = NA_real_))
  t <- shapiro.test(x)
  c(W = unname(t$statistic), p = t$p.value)
}

# Input: one fitted model, 315 original rows, variant and warnings. Output:
# one diagnostic row, 315 residuals, 21 subject intercepts and 5 zone variances.
# Diagnostic p values are descriptive screening because residuals/BLUPs depend
# on estimated parameters and within-subject observations are correlated.
diagnose_model <- function(model, data, variant, warnings) {
  level <- if (variant == "primary") 2L else 1L
  residual <- as.numeric(residuals(model, level = level, type = "response"))
  normalized <- as.numeric(residuals(model, level = level, type = "normalized"))
  fitted_values <- as.numeric(fitted(model, level = level))
  check(length(normalized) == nrow(data) && all(is.finite(normalized)) &&
          all(is.finite(fitted_values)), "Invalid residuals or fitted values.")
  re <- nlme::ranef(model, level = 1)
  check(nrow(re) == 21L && all(is.finite(re[[1]])), "Invalid subject random intercepts.")
  sd_ratio <- coef(model$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE)
  check(setequal(names(sd_ratio), ZONES) && all(is.finite(sd_ratio)) && all(sd_ratio > 0),
        "Missing or invalid zone variance coefficients.")
  vc <- nlme::VarCorr(model)
  re_var <- as.numeric(vc[rownames(vc) == "(Intercept)", "Variance"])
  check(length(re_var) == level && all(is.finite(re_var)), "Invalid random variance estimates.")
  variances <- data.frame(zone = ZONES, residual_sd_ratio = unname(sd_ratio[ZONES]),
                          estimated_residual_sd = model$sigma * unname(sd_ratio[ZONES]),
                          estimated_residual_variance = (model$sigma * unname(sd_ratio[ZONES]))^2,
                          observed_normalized_residual_sd = as.numeric(tapply(normalized, data$zone, sd)[ZONES]))
  r_test <- shapiro_diagnostic(normalized)
  b_test <- shapiro_diagnostic(re[[1]])
  abs_dev <- abs(normalized - ave(normalized, data$zone, FUN = median))
  variance_p <- anova(lm(abs_dev ~ data$zone))[1, "Pr(>F)"]
  covariance_review <- is.character(model$apVar)
  boundary_review <- any(re_var <= 1e-6 * model$sigma^2)
  diagnostic_p <- c(r_test["p"], b_test["p"], variance_p)
  review <- any(!is.finite(diagnostic_p) | diagnostic_p < ALPHA) ||
    nzchar(warnings) || covariance_review || boundary_review
  diag <- data.frame(residual_shapiro_W = r_test[["W"]], residual_shapiro_p = r_test[["p"]],
                     random_intercept_shapiro_W = b_test[["W"]], random_intercept_shapiro_p = b_test[["p"]],
                     normalized_residual_levene_p_approx = variance_p,
                     random_intercept_variance = re_var[1],
                     participant_condition_variance = if (level == 2L) re_var[2] else NA_real_,
                     reference_residual_sd = model$sigma,
                     covariance_review = covariance_review, boundary_review = boundary_review,
                     warnings = warnings, assumptions_flag = if (review) "review" else "not_rejected")
  list(diagnostics = diag, residuals = data.frame(participant = as.character(data$participant),
       group = as.character(data$group), condition = as.character(data$condition), zone = as.character(data$zone),
       power = data$power, fitted = fitted_values, residual = residual, normalized_residual = normalized),
       random_intercepts = data.frame(participant = rownames(re), random_intercept = re[[1]]),
       zone_variances = variances)
}

# Fixed effects selected after the previous full factorial model comparison.
FIXED_FORMULA <- power ~ group + condition + zone
LEVELS <- list(group = names(GROUP_COUNTS), condition = CONDITIONS, zone = ZONES)
# Only the three single-factor scopes support inferential comparisons here.
# The two additional scopes are descriptive profiles by experimental group.
SCOPES <- list(c("group"), c("condition"), c("zone"), c("group", "condition"),
               c("group", "zone"))

# Input: lme model and its original 315 observations. Output: marginal and
# conditional variance-explained measures on the selected model scale.
# With random intercepts only, each intercept variance contributes equally to
# every row. Residual variance is averaged over the observed zone frequencies.
fit_quality <- function(model, data) {
  vc <- nlme::VarCorr(model)
  random_var <- sum(as.numeric(vc[rownames(vc) == "(Intercept)", "Variance"]))
  ratio <- coef(model$modelStruct$varStruct, unconstrained = FALSE, allCoef = TRUE)
  residual_var <- mean((model$sigma * unname(ratio[as.character(data$zone)]))^2)
  fixed_var <- var(as.numeric(fitted(model, level = 0)))
  total <- fixed_var + random_var + residual_var
  check(is.finite(total) && total > 0 && all(c(fixed_var, random_var, residual_var) >= 0),
        "Invalid variance components for R2.")
  data.frame(logLik = as.numeric(logLik(model)), AIC = AIC(model), BIC = BIC(model),
             n_parameters = attr(logLik(model), "df"), fixed_variance = fixed_var,
             random_variance = random_var, residual_variance_mean = residual_var,
             R2_marginal = fixed_var / total, R2_conditional = (fixed_var + random_var) / total)
}

# Input: coefficient vectors and metadata with one row per vector. Output:
# estimates, SE, containment df, raw two-sided p and unadjusted 95% CI.
contrast_table <- function(emm, vectors, meta) {
  names(vectors) <- paste0("C", seq_along(vectors))
  out <- as.data.frame(summary(emmeans::contrast(emm, method = vectors, adjust = "none"),
                               infer = c(TRUE, TRUE), level = 0.95, adjust = "none"))
  check(identical(as.character(out$contrast), names(vectors)) && all(is.finite(out$p.value)),
        "Invalid EMM contrast estimates or order.")
  data.frame(meta, estimate = out$estimate, se = out$SE, df = out$df,
             lower_ci = out$lower.CL, upper_ci = out$upper.CL,
             statistic = out$t.ratio, p_raw = out$p.value, row.names = NULL)
}

# Input: one EMM grid, factor and ordered A/B level pairs.
# Output: one contrast vector per pair (A minus B), following EMM row order.
pair_weights <- function(grid, factor, pairs) {
  lapply(seq_len(ncol(pairs)), function(j) {
    as.numeric(grid[[factor]] == pairs[1, j]) - as.numeric(grid[[factor]] == pairs[2, j])
  })
}

# Input: fitted M1 REML model. Output: 3 joint Wald F tests, 10 EMM rows
# and 14 pairwise contrasts, with containment df and unadjusted p and 95% CI.
# In an additive model, estimated differences do not vary with other factors.
model_inference <- function(model) {
  effects <- means <- comparisons <- list()
  for (factor in names(LEVELS)) {
    levels <- LEVELS[[factor]]
    emm <- emmeans::emmeans(model, specs = as.formula(paste("~", factor)),
                            weights = "equal", mode = "containment", data = model$data)
    grid <- as.data.frame(summary(emm, infer = c(TRUE, FALSE), level = 0.95, adjust = "none"))
    check(nrow(grid) == length(levels) && setequal(as.character(grid[[factor]]), levels) &&
          !anyDuplicated(grid[[factor]]) && all(is.finite(grid$emmean)), "Invalid EMM grid.")
    basis <- pair_weights(grid, factor, rbind(rep(levels[1], length(levels)-1L), levels[-1]))
    names(basis) <- paste0("B", seq_along(basis))
    joint <- as.data.frame(emmeans::test(emmeans::contrast(emm, method = basis, adjust = "none"), joint = TRUE))
    check(nrow(joint) == 1L && joint$df1 == length(basis) && is.finite(joint$p.value), "Invalid joint F test.")
    effects[[factor]] <- data.frame(effect = factor, statistic = joint$F.ratio,
      df1 = joint$df1, df2 = joint$df2, p_raw = joint$p.value,
      method = "Joint EMM Wald F (containment df)")
    labels <- lapply(names(LEVELS), function(f) if (f == factor) as.character(grid[[f]]) else rep("All", nrow(grid)))
    means[[factor]] <- data.frame(scope = factor, group = labels[[1]], condition = labels[[2]], zone = labels[[3]],
      estimate = grid$emmean, se = grid$SE, df = grid$df, lower_ci = grid$lower.CL, upper_ci = grid$upper.CL)
    pairs <- combn(levels, 2L)
    meta <- data.frame(scope = factor, target = factor, group = "All", condition = "All", zone = "All",
      level_A = pairs[1, ], level_B = pairs[2, ], comparison = paste(pairs[1, ], pairs[2, ], sep = " - "))
    comparisons[[factor]] <- contrast_table(emm, pair_weights(grid, factor, pairs), meta)
  }
  list(effects = do.call(rbind, effects), emmeans = do.call(rbind, means),
       comparisons = do.call(rbind, comparisons))
}

# Input: 315 band observations. Output: 357 observed participant means across
# five scopes plus 26 descriptives. All missing factor labels are "All".
observed_marginals <- function(data) {
  vals <- do.call(rbind, lapply(SCOPES, function(factors) {
    keys <- unique(c("participant", "group", factors))
    d <- aggregate(data$power, by = data[keys], FUN = mean)
    data.frame(scope = paste(factors, collapse = ":"), participant = as.character(d$participant),
      participant_group = as.character(d$group),
      group = if ("group" %in% factors) as.character(d$group) else "All",
      condition = if ("condition" %in% factors) as.character(d$condition) else "All",
      zone = if ("zone" %in% factors) as.character(d$zone) else "All", power = d$x)
  }))
  desc <- do.call(rbind, lapply(split(vals, vals[c("scope", "group", "condition", "zone")], drop = TRUE), function(d) {
    data.frame(d[1, c("scope", "group", "condition", "zone")], n = nrow(d), mean = mean(d$power),
               sd = sd(d$power), sem = sd(d$power)/sqrt(nrow(d)))
  }))
  list(participant_marginals = vals, descriptives = desc)
}

# Input: 315 observations, band and covariance variant. Output: one ML fit
# quality row and the REML model estimates, effects, contrasts and diagnostics.
analyze_model <- function(data, band, variant) {
  check(nrow(data) == 315L, "Unexpected band dimensions.")
  cat("Fitting", band, variant, "additive M1 (ML and REML)\n")
  ml <- fit_model(data, variant, FIXED_FORMULA, "ML")
  fit <- fit_model(data, variant, FIXED_FORMULA, "REML")
  m <- fit$model
  random_label <- if (variant == "primary") "participant + participant:condition" else "participant"
  info <- data.frame(n_participants = 21L, n_observations = 315L, method = "REML",
    random_effect = random_label, residual_structure = "varIdent by zone",
    converged = TRUE, fit_quality(m, data))
  ml_info <- data.frame(n_participants = 21L, n_observations = 315L, method = "ML",
    random_effect = random_label, residual_structure = "varIdent by zone",
    converged = TRUE, warnings = ml$warnings, fit_quality(ml$model, data))
  fixed <- summary(m)$tTable
  fixed <- data.frame(term = rownames(fixed), estimate = fixed[, "Value"], se = fixed[, "Std.Error"],
                       df = fixed[, "DF"], statistic = fixed[, "t-value"], p_raw = fixed[, "p-value"])
  tables <- c(list(models = info, model_fit_ml = ml_info, fixed_effects = fixed), model_inference(m),
              diagnose_model(m, data, variant, fit$warnings))
  lapply(tables, function(d) data.frame(scale = POWER_SCALE, band = band, variant = variant, d, row.names = NULL))
}

# Input: settings and local inputs. Output: complete stable tables/provenance.
main <- function() {
  missing <- PACKAGES[!vapply(PACKAGES, requireNamespace, logical(1), quietly = TRUE)]
  check(length(missing) == 0L, paste("Install R packages:", paste(missing, collapse = ", ")))
  input <- load_data(POWER_FILE, BEHAVIOR_FILE)
  models <- observed <- status <- list()
  for (band in BANDS) {
    d <- droplevels(input$data[input$data$band == band, ])
    models[[paste(band, "primary")]] <- analyze_model(d, band, "primary")
    observed[[band]] <- lapply(observed_marginals(d), function(t) data.frame(scale = POWER_SCALE, band = band, t))
    result <- if (RUN_SENSITIVITY) tryCatch(analyze_model(d, band, "sensitivity"), error = function(e) e) else NULL
    if (is.null(result)) status[[band]] <- data.frame(band = band, status = "disabled", message = "")
    else if (inherits(result, "error")) {
      status[[band]] <- data.frame(band = band, status = "failed", message = conditionMessage(result))
      warning(paste(band, "sensitivity failed:", conditionMessage(result)), call. = FALSE)
    } else {
      models[[paste(band, "sensitivity")]] <- result
      status[[band]] <- data.frame(band = band, status = "completed", message = "")
    }
  }
  combine <- function(items) setNames(lapply(names(items[[1]]), function(name) {
    do.call(rbind, lapply(items, `[[`, name))
  }), names(items[[1]]))
  tables <- c(combine(models), combine(observed))
  expected <- c(models = 1L, model_fit_ml = 1L, fixed_effects = 8L,
    effects = 3L, emmeans = 10L, comparisons = 14L,
    diagnostics = 1L, residuals = 315L, random_intercepts = 21L, zone_variances = 5L) * length(models)
  expected <- c(expected, participant_marginals = 714L, descriptives = 52L)
  check(identical(as.integer(vapply(tables[names(expected)], nrow, integer(1))), unname(expected)), "Unexpected table dimensions.")
  tables$sensitivity_status <- do.call(rbind, status)
  tables$exclusions <- input$exclusions
  tables$versions <- data.frame(component = c("R", PACKAGES), version = c(as.character(getRversion()),
    vapply(PACKAGES, function(p) as.character(packageVersion(p)), character(1))))
  tables$run_info <- data.frame(key = c("scale", "model", "alpha", "power_input", "power_md5", "behavior_input",
    "behavior_md5", "script_md5", "utc_time", "run_sensitivity"),
    value = c(POWER_SCALE, "power ~ group + condition + zone; primary participant/condition; varIdent zone", ALPHA,
      POWER_FILE, unname(tools::md5sum(POWER_FILE)), BEHAVIOR_FILE,
      unname(tools::md5sum(BEHAVIOR_FILE)), unname(tools::md5sum(SCRIPT_FILE)),
      format(Sys.time(), tz = "UTC", usetz = TRUE), RUN_SENSITIVITY))
  for (metric in c("AIC", "BIC")) {
    x <- tables$model_fit_ml[[metric]]
    tables$model_fit_ml[[paste0("delta_", metric)]] <- x - ave(x, tables$model_fit_ml$band, FUN = min)
  }
  write_outputs(tables)
  print(tables$model_fit_ml[, c("band", "variant", "AIC", "BIC", "R2_marginal", "R2_conditional")], row.names = FALSE)
  print(tables$effects, row.names = FALSE)
  print(tables$diagnostics[, c("band", "variant", "assumptions_flag")], row.names = FALSE)
  cat("Saved results to", OUTPUT_DIR, "\nRun plot_theta_alpha_mixed_joint_additive.py next.\n")
}
main()
