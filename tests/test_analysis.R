# Checks on invented data: Rscript tests/test_analysis.R (from the repository root)
suppressPackageStartupMessages({
  library(survival)
  library(mstate)
})
source("R/prepare_data.R")
source("R/simulate_data.R")

fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

# Four invented patients, one for each possible course
toy <- data.frame(
  ptid = 1:4,
  pfs = c(2, 3, 4, 5), pfscens = c(1, 0, 1, 0),
  os = c(6, 3, 4, 5), oscens = c(1, 1, 0, 0),
  age = 60, sex = "Male", hist = "Squamous", ecog = 0, tobhx = "Never",
  metsites = 1, treat = c("Docetaxel", "Atezolizumab")
)

# PFS counts deaths without progression, but not patients alive without progression
prepared <- prepare_data(toy)
stopifnot(identical(prepared$pfs_event, c(1L, 1L, 1L, 0L)))

# Transition numbers point to the states their labels name
stopifnot(TRANSITIONS["On study", "Progression"] == 1,
          TRANSITIONS["On study", "Death"] == 2,
          TRANSITIONS["Progression", "Death"] == 3)
long <- to_multistate(prepared)
events <- with(long[long$status == 1, ], paste(id, trans))
stopifnot(setequal(events, c("1 1", "1 3", "2 2", "3 1")))
stopifnot(all(long$Tstop > long$Tstart))

# Invalid input is rejected
stopifnot(fails(check_data(toy[-2])),
          fails(check_data(transform(toy, pfs = os + 1))),
          fails(check_data(rbind(toy, toy))),
          fails(prepare_data(transform(toy, treat = "Placebo"))))

# Multi-state events agree with the original indicators
sim <- prepare_data(simulate_trial())
long <- to_multistate(sim)
counts <- tapply(long$status, long$trans, sum)
stopifnot(counts[["1"]] == sum(sim$pfscens),
          counts[["2"]] == sum(sim$pfscens == 0 & sim$oscens == 1),
          counts[["3"]] == sum(sim$pfscens == 1 & sim$oscens == 1))

cat("All tests passed\n")
