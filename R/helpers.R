# Turn fitted models into small tables.

format_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p))

# Median survival (months) with 95% confidence interval, one row per group
median_table <- function(fit) {
  s <- summary(fit)$table
  data.frame(group = rownames(s), patients = s[, "records"], events = s[, "events"],
             median = round(s[, "median"], 1), lower = round(s[, "0.95LCL"], 1),
             upper = round(s[, "0.95UCL"], 1), row.names = NULL)
}

hazard_ratios <- function(fit) {
  s <- summary(fit)
  data.frame(term = rownames(s$conf.int), hazard_ratio = round(s$conf.int[, 1], 2),
             lower = round(s$conf.int[, 3], 2), upper = round(s$conf.int[, 4], 2),
             p_value = format_p(s$coefficients[, "Pr(>|z|)"]), row.names = NULL)
}

# Schoenfeld residual test: small p-values mean the hazard ratio changes over time
ph_test <- function(fit) {
  z <- cox.zph(fit)$table
  data.frame(term = rownames(z), chisq = round(z[, "chisq"], 2), df = z[, "df"],
             p_value = format_p(z[, "p"]), row.names = NULL)
}

# survreg models log time: exp(coef) is a time ratio, exp(-coef / scale) a hazard ratio
weibull_table <- function(fit) {
  estimates <- summary(fit)$table
  terms <- setdiff(rownames(estimates), c("(Intercept)", "Log(scale)"))
  data.frame(term = terms, time_ratio = round(exp(estimates[terms, "Value"]), 2),
             hazard_ratio = round(exp(-estimates[terms, "Value"] / fit$scale), 2),
             p_value = format_p(estimates[terms, "p"]), row.names = NULL)
}

# Kaplan-Meier curves by treatment, in the format plot_curves() needs
km_curves <- function(fit, panel) {
  s <- summary(fit, censored = TRUE)
  curves <- data.frame(time = s$time, estimate = s$surv, lower = s$lower, upper = s$upper,
                       treat = sub("treat=", "", s$strata))
  start <- data.frame(time = 0, estimate = 1, lower = 1, upper = 1,
                      treat = unique(curves$treat))
  cbind(rbind(start, curves), panel = panel)
}

# Aalen-Johansen probability of being in each state, for one treatment arm
state_probabilities <- function(long, arm, max_time = 24) {
  fit <- coxph(Surv(Tstart, Tstop, status) ~ strata(trans),
               data = long[long$treat == arm, ], method = "breslow")
  hazards <- msfit(fit, vartype = "greenwood", trans = TRANSITIONS)
  # Later estimates rest on very few patients
  hazards$Haz <- hazards$Haz[hazards$Haz$time <= max_time, ]
  hazards$varHaz <- hazards$varHaz[hazards$varHaz$time <= max_time, ]
  p <- probtrans(hazards, predt = 0, method = "greenwood")[[1]]
  states <- c("On study, no progression", "Alive after progression", "Dead")
  do.call(rbind, lapply(1:3, function(k) {
    estimate <- p[[paste0("pstate", k)]]
    margin <- 1.96 * p[[paste0("se", k)]]
    data.frame(time = p$time, estimate = estimate, lower = pmax(estimate - margin, 0),
               upper = pmin(estimate + margin, 1), treat = arm,
               panel = factor(states[k], levels = states))
  }))
}

# State probabilities at chosen months, one row per state and arm
probabilities_at <- function(probabilities, months) {
  groups <- split(probabilities, list(probabilities$treat, probabilities$panel), drop = TRUE)
  do.call(rbind, lapply(months, function(month) {
    do.call(rbind, unname(lapply(groups, function(d) {
      last <- d[max(which(d$time <= month)), ]
      data.frame(month = month, state = last$panel, treat = last$treat,
                 probability = round(last$estimate, 2), lower = round(last$lower, 2),
                 upper = round(last$upper, 2))
    })))
  }))
}
