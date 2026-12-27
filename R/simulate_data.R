# Invented patients with the same columns as the trial data, to try the code.
# Rates are round numbers chosen by hand; nothing is fitted to real patients.

simulate_trial <- function(n = 600, seed = 1) {
  set.seed(seed)
  df <- data.frame(
    ptid = seq_len(n),
    age = round(rnorm(n, 62, 9)),
    sex = sample(c("Female", "Male"), n, TRUE, c(0.4, 0.6)),
    hist = sample(c("Non-squamous", "Squamous"), n, TRUE, c(0.75, 0.25)),
    ecog = rbinom(n, 1, 0.6),
    tobhx = sample(c("Never", "Current", "Previous"), n, TRUE, c(0.2, 0.15, 0.65)),
    metsites = 1 + rpois(n, 2),
    treat = rep(c("Docetaxel", "Atezolizumab"), length.out = n)
  )

  risk <- exp(0.4 * df$ecog + 0.1 * (df$metsites - 3))
  on_atezolizumab <- df$treat == "Atezolizumab"
  progression <- rexp(n, 0.13 * risk)
  death_before <- rexp(n, 0.03 * risk * ifelse(on_atezolizumab, 0.5, 1))
  death_after <- progression + rexp(n, 0.07 * risk * ifelse(on_atezolizumab, 0.8, 1))
  censoring <- runif(n, 12, 27)

  progressed <- progression < death_before
  death <- ifelse(progressed, death_after, death_before)
  df$os <- pmin(death, censoring)
  df$oscens <- as.integer(death <= censoring)
  df$pfs <- pmin(progression, df$os)
  df$pfscens <- as.integer(progressed & progression <= censoring)
  df
}
