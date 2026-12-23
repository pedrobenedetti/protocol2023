# Protocol 2023: between-group linear mixed models for theta and alpha power.
# COMPANION SCRIPT: plot_theta_alpha_mixed_groups.py (same directory).
# Run R first, then Python. See MIXED_GROUPS.md for the workflow and dimensions.
# Inputs: 690 extracted power rows and 25 behavioral rows; retain 630 rows.
# Two primary models (one per band), with a nested condition random-intercept
# sensitivity model per band. Group and condition interact; zone is additive.
# No EEG processing, additional exclusions or automatic model selection.

BASE_DIR <- "D:/Doctorado/protocol2023/analisisFinal"
POWER_SCALE <- "log10" # "linear" or "log10"; Python reads this from the export.
RUN_SENSITIVITY <- TRUE # Also fit a participant-by-condition random intercept.
POWER_DIR <- file.path(BASE_DIR, "Resultados", "EEG", "PotenciaBandas")
POWER_FILE <- file.path(POWER_DIR, "power_subject_condition_zone.csv")
BEHAVIOR_FILE <- file.path(BASE_DIR, "Protocolo2023_conducta.xlsx")
OUTPUT_DIR <- file.path(POWER_DIR, "Estadistica_Mixto_Grupos")
SCRIPT_FILE <- file.path(BASE_DIR, "Scripts", "eeg_power", "analyze_theta_alpha_mixed_groups.R")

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

# Input: 315 observations in one band and model variant. Output: a REML lme
# fit plus warnings. Sensitivity adds correlated measurements within a subject
# and condition, using only one extra variance parameter (no free slope matrix).
fit_model <- function(data, variant) {
  warnings <- character()
  random <- if (variant == "primary") ~1 | participant else ~1 | participant/condition
  model <- withCallingHandlers(
    nlme::lme(power ~ group * condition + zone, data = data, random = random,
              weights = nlme::varIdent(form = ~1 | zone), method = "REML",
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

# Input: EMM object and named list of K-length contrast vectors. Output:
# one row per contrast, with two-sided raw p and unadjusted 95% CI.
contrast_rows <- function(emm, weights, scope) {
  out <- as.data.frame(summary(emmeans::contrast(emm, method = weights, adjust = "none"),
                               infer = c(TRUE, TRUE), level = 0.95, adjust = "none"))
  check(identical(as.character(out$contrast), names(weights)), "Unexpected contrast order.")
  check(all(is.finite(out$p.value)), "Nonfinite contrast p value.")
  data.frame(scope = scope, comparison = as.character(out$contrast),
             estimate = out$estimate, se = out$SE, df = out$df,
             lower_ci = out$lower.CL, upper_ci = out$upper.CL,
             statistic = out$t.ratio, p_raw = out$p.value,
             method = "EMM t contrast (containment df)")
}

# Input: EMM object and linearly independent named contrast vectors. Output:
# one joint Wald F test, using the containment degrees of freedom from emmeans.
joint_effect <- function(emm, weights, effect) {
  out <- as.data.frame(emmeans::test(emmeans::contrast(emm, method = weights,
                                                      adjust = "none"), joint = TRUE))
  check(nrow(out) == 1L && out$df1 == length(weights) && is.finite(out$p.value),
        paste("Invalid joint effect:", effect))
  data.frame(effect = effect, statistic = out$F.ratio, df1 = out$df1,
             df2 = out$df2, p_raw = out$p.value, method = "Joint EMM Wald F (containment df)")
}

# Input: K levels. Output: K(K-1)/2 vectors testing A minus B in level order.
pair_weights <- function(levels) {
  indices <- combn(seq_along(levels), 2L)
  weights <- lapply(seq_len(ncol(indices)), function(i) {
    w <- numeric(length(levels)); w[indices[1, i]] <- 1; w[indices[2, i]] <- -1; w
  })
  names(weights) <- paste(levels[indices[1, ]], levels[indices[2, ]], sep = " - ")
  weights
}

# Input: EMM object, scope and K labels. Output: K EMMs with SE, df, 95% CI.
mean_rows <- function(emm, scope, labels) {
  out <- as.data.frame(summary(emm, infer = c(TRUE, FALSE), level = 0.95, adjust = "none"))
  check(nrow(out) == length(labels) && all(is.finite(out$emmean)), "Invalid EMMs.")
  data.frame(scope = scope, level = labels, estimate = out$emmean, se = out$SE,
             df = out$df, lower_ci = out$lower.CL, upper_ci = out$upper.CL)
}

# Input: one REML model. Output: 4 omnibus effects, 16 EMMs and 20 t contrasts.
# Main effects average equally over the other factors, including both groups.
# Group differences are always Novelty minus Habituation; change contrasts use
# (Novelty change) minus (Habituation change), even for the log10 scale.
model_inference <- function(model) {
  get_emm <- function(specs) emmeans::emmeans(model, specs = specs, weights = "equal",
                                             mode = "containment", data = model$data)
  g <- get_emm(~ group)
  cm <- get_emm(~ condition)
  z <- get_emm(~ zone)
  gc <- get_emm(~ group * condition)
  groups <- names(GROUP_COUNTS)
  grid <- as.data.frame(gc)
  check(identical(as.character(as.data.frame(g)$group), groups) &&
          identical(as.character(as.data.frame(cm)$condition), CONDITIONS) &&
          identical(as.character(as.data.frame(z)$zone), ZONES) &&
          nrow(grid) == 6L && !anyDuplicated(grid[c("group", "condition")]),
        "Unexpected EMM ordering or grid.")
  gw <- pair_weights(groups)
  cw <- pair_weights(CONDITIONS)
  zw <- pair_weights(ZONES)
  # Match coefficients to actual EMM grid rows instead of assuming its order.
  group_w <- setNames(lapply(CONDITIONS, function(cond) {
    as.numeric(grid$condition == cond) * ifelse(grid$group == groups[1], 1, -1)
  }), CONDITIONS)
  delta_w <- list("REY - Resting" = group_w$REY - group_w$Resting,
                  "AUT - Resting" = group_w$AUT - group_w$Resting,
                  "AUT - REY" = group_w$AUT - group_w$REY)
  effects <- rbind(joint_effect(g, gw, "group"),
                   joint_effect(cm, cw[1:2], "condition"),
                   joint_effect(z, zw[1:4], "zone"),
                   joint_effect(gc, delta_w[1:2], "group:condition"))
  comparisons <- rbind(contrast_rows(g, gw, "group"),
                       contrast_rows(cm, cw, "condition"),
                       contrast_rows(z, zw, "zone"),
                       contrast_rows(gc, group_w, "group_condition"),
                       contrast_rows(gc, delta_w, "group_delta"))
  means <- rbind(mean_rows(g, "group", groups),
                 mean_rows(cm, "condition", CONDITIONS),
                 mean_rows(z, "zone", ZONES),
                 mean_rows(gc, "group_condition", paste(grid$group, grid$condition, sep = " | ")))
  list(effects = effects, comparisons = comparisons, emmeans = means)
}

# Input: 315 band observations. Output: 315 observed participant marginal rows
# (21 x 15) and 22 observed mean/SD/SEM rows. Pooled condition/zone plots use
# equally weighted participants; their sample-weighted means differ from equal-
# group-weight EMMs. All three changes preserve within-subject pairing.
observed_marginals <- function(data) {
  group <- aggregate(power ~ participant + group, data, mean)
  cond <- aggregate(power ~ participant + group + condition, data, mean)
  zone <- aggregate(power ~ participant + group + zone, data, mean)
  row <- function(d, scope, level, group_label) data.frame(
    participant = as.character(d$participant), group = as.character(d$group),
    scope = scope, level = as.character(level), plot_group = group_label, power = d$power)
  wide <- reshape(cond, idvar = c("participant", "group"), timevar = "condition", direction = "wide")
  delta <- do.call(rbind, lapply(list(c("REY", "Resting"), c("AUT", "Resting"), c("AUT", "REY")), function(pair) {
    d <- wide
    d$power <- d[[paste0("power.", pair[1])]] - d[[paste0("power.", pair[2])]]
    row(d, "group_delta", paste(pair, collapse = " - "), as.character(d$group))
  }))
  vals <- rbind(row(group, "group", "Overall", as.character(group$group)),
                row(cond, "condition", cond$condition, "Pooled"),
                row(zone, "zone", zone$zone, "Pooled"),
                row(cond, "group_condition", cond$condition, as.character(cond$group)), delta)
  check(nrow(vals) == 315L && all(is.finite(vals$power)), "Invalid observed margins.")
  descriptions <- do.call(rbind, lapply(split(vals, list(vals$scope, vals$level, vals$plot_group), drop = TRUE), function(d) {
    data.frame(scope = d$scope[1], level = d$level[1], plot_group = d$plot_group[1],
               n = nrow(d), mean = mean(d$power), sd = sd(d$power), sem = sd(d$power)/sqrt(nrow(d)))
  }))
  list(participant_marginals = vals, descriptives = descriptions)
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
  level <- if (variant == "primary") 1L else 2L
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

# Input: 315 band observations, band name and variant. Output: named model tables.
analyze_model <- function(data, band, variant) {
  check(nrow(data) == 315L && length(unique(data$participant)) == 21L, "Unexpected band dimensions.")
  fit <- fit_model(data, variant)
  model <- fit$model
  inference <- model_inference(model)
  fixed <- summary(model)$tTable
  fixed <- data.frame(term = rownames(fixed), estimate = fixed[, "Value"], se = fixed[, "Std.Error"],
                      df = fixed[, "DF"], statistic = fixed[, "t-value"], p_raw = fixed[, "p-value"])
  info <- data.frame(n_participants = 21L, n_observations = 315L,
                     logLik_REML = as.numeric(logLik(model)), AIC_REML = AIC(model), BIC_REML = BIC(model),
                     converged = TRUE, random_effect = if (variant == "primary") "participant intercept"
                       else "participant and nested participant-condition intercepts", residual_structure = "varIdent by zone")
  tables <- c(list(models = info, fixed_effects = fixed), inference,
              diagnose_model(model, data, variant, fit$warnings))
  lapply(tables, function(d) data.frame(scale = POWER_SCALE, band = band, variant = variant, d, row.names = NULL))
}

# Input: local settings, two input files. Output: primary and sensitivity model
# tables, one set of observed margins and run metadata. If a sensitivity fit
# fails, retain the primary results and explicitly record the failure message.
main <- function() {
  missing <- PACKAGES[!vapply(PACKAGES, requireNamespace, logical(1), quietly = TRUE)]
  check(length(missing) == 0L, paste("Install R packages:", paste(missing, collapse = ", ")))
  input <- load_data(POWER_FILE, BEHAVIOR_FILE)
  data <- input$data
  models <- list(); observed <- list(); status <- list()
  for (band in BANDS) {
    d <- droplevels(data[data$band == band, ])
    cat("Fitting", band, "primary model (", POWER_SCALE, ")\n")
    models[[paste(band, "primary")]] <- analyze_model(d, band, "primary")
    observed[[band]] <- lapply(observed_marginals(d), function(t) data.frame(scale = POWER_SCALE, band = band, t))
    if (RUN_SENSITIVITY) {
      cat("Fitting", band, "sensitivity model\n")
      result <- tryCatch(analyze_model(d, band, "sensitivity"), error = function(e) e)
      if (inherits(result, "error")) {
        status[[band]] <- data.frame(band = band, status = "failed", message = conditionMessage(result))
        warning(paste(band, "sensitivity failed:", conditionMessage(result)), call. = FALSE)
      } else {
        models[[paste(band, "sensitivity")]] <- result
        status[[band]] <- data.frame(band = band, status = "completed", message = "")
      }
    } else status[[band]] <- data.frame(band = band, status = "disabled", message = "")
  }
  combine <- function(items) setNames(lapply(names(items[[1]]), function(name) {
    do.call(rbind, lapply(items, `[[`, name))
  }), names(items[[1]]))
  tables <- c(combine(models), combine(observed))
  nfits <- length(models)
  expected <- c(models = 1L, effects = 4L, fixed_effects = 10L, emmeans = 16L,
                comparisons = 20L, diagnostics = 1L, residuals = 315L,
                random_intercepts = 21L, zone_variances = 5L) * nfits
  expected <- c(expected, participant_marginals = 630L, descriptives = 44L)
  check(identical(as.integer(vapply(tables[names(expected)], nrow, integer(1))), unname(expected)),
        "Unexpected output table dimensions.")
  tables$sensitivity_status <- do.call(rbind, status)
  tables$exclusions <- input$exclusions
  tables$versions <- data.frame(component = c("R", PACKAGES), version = c(as.character(getRversion()),
                                vapply(PACKAGES, function(p) as.character(packageVersion(p)), character(1))))
  tables$run_info <- data.frame(key = c("scale", "model", "alpha", "power_input", "power_md5",
                                       "behavior_input", "behavior_md5", "script_md5", "utc_time", "run_sensitivity"),
                                value = c(POWER_SCALE, "power ~ group * condition + zone; random intercept; varIdent zone",
                                          ALPHA, POWER_FILE, unname(tools::md5sum(POWER_FILE)), BEHAVIOR_FILE,
                                          unname(tools::md5sum(BEHAVIOR_FILE)), unname(tools::md5sum(SCRIPT_FILE)),
                                          format(Sys.time(), tz = "UTC", usetz = TRUE), RUN_SENSITIVITY))
  write_outputs(tables)
  print(tables$effects, row.names = FALSE)
  print(tables$comparisons[tables$comparisons$scope %in% c("group", "group_condition", "group_delta"), ], row.names = FALSE)
  print(tables$diagnostics[, c("band", "variant", "assumptions_flag")], row.names = FALSE)
  print(tables$sensitivity_status, row.names = FALSE)
  cat("Results saved to", OUTPUT_DIR, "\nRun plot_theta_alpha_mixed_groups.py next.\n")
}

main()
