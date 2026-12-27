# Survival and multi-state analysis of a phase 3 lung cancer trial.
#
#   Rscript run_analysis.R data/Survival.rds   # trial data -> results/, figures/
#   Rscript run_analysis.R --synthetic         # invented data -> output/synthetic/

suppressPackageStartupMessages({
  library(survival)
  library(mstate)
})
source("R/prepare_data.R")
source("R/simulate_data.R")
source("R/plots.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript run_analysis.R <data.rds> | --synthetic")
synthetic <- args[1] == "--synthetic"
results_dir <- if (synthetic) "output/synthetic/results" else "results"
figures_dir <- if (synthetic) "output/synthetic/figures" else "figures"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

save_table <- function(x, name) {
  numeric_columns <- vapply(x, is.numeric, logical(1))
  x[numeric_columns] <- lapply(x[numeric_columns], signif, 4)
  write.csv(x, file.path(results_dir, name), row.names = FALSE)
  cat("\n##", name, "\n")
  print(x, row.names = FALSE)
}
save_figure <- function(plot, name, width, height) {
  if (synthetic) plot <- plot + ggplot2::labs(caption = "Simulated data, not real patients")
  ggplot2::ggsave(file.path(figures_dir, name), plot, width = width, height = height,
                  dpi = 200, bg = "white")
}

df <- prepare_data(if (synthetic) simulate_trial() else readRDS(args[1]))

# PFS counts progression or death. "Progression only" censors deaths without
# progression, so it describes the progression hazard rather than PFS.
ENDPOINTS <- list(
  "Overall survival" = c("os", "oscens"),
  "Progression-free survival" = c("pfs", "pfs_event"),
  "Progression only" = c("pfs", "pfscens")
)
endpoint_formula <- function(endpoint, terms) {
  e <- ENDPOINTS[[endpoint]]
  as.formula(sprintf("Surv(%s, %s) ~ %s", e[1], e[2], paste(terms, collapse = " + ")))
}
km_fit <- function(endpoint, group) {
  # do.call stores the formula itself in the fit, not the expression that built it
  do.call(survfit, list(endpoint_formula(endpoint, group), data = df))
}

# ---- 1. What happened to the patients ----------------------------------------
outcome <- with(df, ifelse(pfscens == 1,
                           ifelse(oscens == 1, "Progression, then death", "Progression, alive"),
                           ifelse(oscens == 1, "Death without progression", "Neither")))
save_table(as.data.frame(table(outcome = outcome, treat = df$treat), responseName = "patients"),
           "patient_outcomes.csv")

# ---- 2. Kaplan-Meier ----------------------------------------------------------
median_table <- function(endpoint, group) {
  s <- summary(km_fit(endpoint, group))$table
  data.frame(endpoint = endpoint, variable = group, level = sub("^[^=]*=", "", rownames(s)),
             patients = s[, "records"], events = s[, "events"], median = s[, "median"],
             lower = s[, "0.95LCL"], upper = s[, "0.95UCL"])
}
medians <- do.call(rbind, unlist(lapply(names(ENDPOINTS)[1:2], function(endpoint) {
  lapply(c("treat", "sex", "hist", "ecog", "tobhx"), median_table, endpoint = endpoint)
}), recursive = FALSE))
save_table(medians, "median_survival_months.csv")

km_curves <- do.call(rbind, lapply(names(ENDPOINTS)[1:2], function(endpoint) {
  s <- summary(km_fit(endpoint, "treat"), censored = TRUE)
  curves <- data.frame(time = s$time, estimate = s$surv, lower = s$lower, upper = s$upper,
                       treat = sub("treat=", "", s$strata))
  start <- data.frame(time = 0, estimate = 1, lower = 1, upper = 1, treat = levels(df$treat))
  cbind(rbind(start, curves), panel = endpoint)
}))
km_curves$panel <- factor(km_curves$panel, levels = names(ENDPOINTS)[1:2])
save_figure(
  plot_curves(km_curves, "Survival by treatment arm",
              "Kaplan-Meier estimates with 95% confidence bands", "Patients event-free"),
  "kaplan_meier.png", 8, 4
)

# ---- 3. Cox models ------------------------------------------------------------
hazard_ratios <- function(fit) {
  s <- summary(fit)
  data.frame(term = rownames(s$conf.int), hazard_ratio = s$conf.int[, 1],
             lower = s$conf.int[, 3], upper = s$conf.int[, 4],
             p_value = s$coefficients[, "Pr(>|z|)"])
}
# Schoenfeld residual test: small p-values mean the hazard ratio changes over time
ph_test <- function(fit) {
  z <- cox.zph(fit)$table
  data.frame(term = rownames(z), chisq = z[, "chisq"], df = z[, "df"], p_value = z[, "p"])
}
cox_fits <- lapply(setNames(nm = names(ENDPOINTS)), function(endpoint) {
  coxph(endpoint_formula(endpoint, c("treat", COVARIATES)), data = df)
})
stack_tables <- function(fits, f, label) {
  do.call(rbind, lapply(names(fits), function(n) {
    cbind(setNames(data.frame(n), label), f(fits[[n]]))
  }))
}
save_table(stack_tables(cox_fits, hazard_ratios, "endpoint"), "cox_hazard_ratios.csv")
save_table(stack_tables(cox_fits, ph_test, "endpoint"), "cox_proportional_hazards_tests.csv")

# ---- 4. Weibull models --------------------------------------------------------
# survreg models log time: exp(coef) is a time ratio, exp(-coef / scale) a hazard ratio
weibull_fits <- lapply(setNames(nm = names(ENDPOINTS)[1:2]), function(endpoint) {
  survreg(endpoint_formula(endpoint, c("treat", COVARIATES)), data = df, dist = "weibull")
})
weibull_table <- function(fit) {
  estimates <- summary(fit)$table
  terms <- setdiff(rownames(estimates), c("(Intercept)", "Log(scale)"))
  data.frame(term = terms, time_ratio = exp(estimates[terms, "Value"]),
             hazard_ratio = exp(-estimates[terms, "Value"] / fit$scale),
             p_value = estimates[terms, "p"], scale = fit$scale)
}
save_table(stack_tables(weibull_fits, weibull_table, "endpoint"), "weibull_models.csv")

# ---- 5. Multi-state model -----------------------------------------------------
long <- to_multistate(df)

# Treatment effect on each transition, adjusted for the same covariates
transition_fits <- lapply(setNames(1:3, TRANSITION_LABELS), function(k) {
  coxph(as.formula(paste("Surv(Tstart, Tstop, status) ~",
                         paste(c("treat", COVARIATES), collapse = " + "))),
        data = long[long$trans == k, ])
})
transition_table <- function(fit) cbind(events = fit$nevent, hazard_ratios(fit))
save_table(stack_tables(transition_fits, transition_table, "transition"),
           "transition_hazard_ratios.csv")
save_table(stack_tables(transition_fits, ph_test, "transition"),
           "transition_proportional_hazards_tests.csv")

# Non-parametric (Aalen-Johansen) probability of being in each state, per arm
state_probabilities <- function(arm) {
  fit <- coxph(Surv(Tstart, Tstop, status) ~ strata(trans),
               data = long[long$treat == arm, ], method = "breslow")
  hazards <- msfit(fit, vartype = "greenwood", trans = TRANSITIONS)
  # Estimates past 24 months rest on very few patients
  hazards$Haz <- hazards$Haz[hazards$Haz$time <= 24, ]
  hazards$varHaz <- hazards$varHaz[hazards$varHaz$time <= 24, ]
  p <- probtrans(hazards, predt = 0, method = "greenwood")[[1]]
  do.call(rbind, lapply(1:3, function(state) {
    estimate <- p[[paste0("pstate", state)]]
    margin <- 1.96 * p[[paste0("se", state)]]
    data.frame(time = p$time, estimate = estimate, lower = pmax(estimate - margin, 0),
               upper = pmin(estimate + margin, 1), treat = arm,
               panel = c("On study, no progression", "Alive after progression", "Dead")[state])
  }))
}
probabilities <- do.call(rbind, lapply(levels(df$treat), state_probabilities))
probabilities$panel <- factor(probabilities$panel, levels = unique(probabilities$panel))

at_times <- do.call(rbind, lapply(c(6, 12, 18), function(month) {
  do.call(rbind, lapply(
    split(probabilities, list(probabilities$treat, probabilities$panel), drop = TRUE),
    function(d) {
      last <- d[max(which(d$time <= month)), ]
      data.frame(month = month, treat = last$treat, state = as.character(last$panel),
                 probability = last$estimate, lower = last$lower, upper = last$upper)
    }
  ))
}))
save_table(at_times, "state_probabilities.csv")
save_figure(
  plot_curves(probabilities, "Where patients are over time",
              "Multi-state model: probability of being in each state, with 95% confidence bands",
              "Probability"),
  "state_probabilities.png", 9, 4
)
