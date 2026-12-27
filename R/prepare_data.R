# Load, check and reshape the trial data.

REQUIRED_COLUMNS <- c("ptid", "pfs", "pfscens", "os", "oscens", "age", "sex",
                      "hist", "ecog", "tobhx", "metsites", "treat")

COVARIATES <- c("age", "sex", "hist", "ecog", "tobhx", "metsites")

# Stop early if the data do not have the structure the analysis relies on.
check_data <- function(df) {
  missing_columns <- setdiff(REQUIRED_COLUMNS, names(df))
  if (length(missing_columns) > 0) {
    stop("Missing columns: ", paste(missing_columns, collapse = ", "))
  }
  if (anyNA(df[REQUIRED_COLUMNS])) stop("Missing values are not supported")
  if (anyDuplicated(df$ptid)) stop("Each patient must appear once")
  if (!all(df$pfscens %in% 0:1, df$oscens %in% 0:1)) stop("Indicators must be 0 or 1")
  if (any(df$pfs > df$os)) stop("PFS cannot be longer than OS")
  invisible(df)
}

prepare_data <- function(df) {
  df <- as.data.frame(df)
  check_data(df)

  # Drop the "labelled" class that some imports add to every column
  for (column in c("pfs", "pfscens", "os", "oscens", "age", "ecog", "metsites")) {
    df[[column]] <- as.numeric(df[[column]])
  }
  df$treat <- factor(as.character(df$treat), levels = c("Docetaxel", "Atezolizumab"))
  df$sex <- factor(as.character(df$sex), levels = c("Female", "Male"))
  df$hist <- factor(as.character(df$hist), levels = c("Non-squamous", "Squamous"))
  df$tobhx <- factor(as.character(df$tobhx), levels = c("Never", "Current", "Previous"))
  if (anyNA(df[c("treat", "sex", "hist", "tobhx")])) stop("Unexpected factor level")

  # pfscens marks progression only: patients who died without progression have
  # pfscens = 0. The standard PFS endpoint counts those deaths as events.
  df$pfs_event <- as.integer(df$pfscens == 1 | (df$oscens == 1 & df$pfs == df$os))
  df
}

# States: 1 = on study (randomized, no progression), 2 = progression, 3 = death.
# Transition numbers: 1 = 1->2, 2 = 1->3 (death without progression), 3 = 2->3.
TRANSITIONS <- mstate::transMat(
  x = list(c(2, 3), 3, c()),
  names = c("On study", "Progression", "Death")
)

TRANSITION_LABELS <- c("On study -> Progression",
                       "On study -> Death",
                       "Progression -> Death")

# One row per patient and transition at risk.
to_multistate <- function(df) {
  long <- mstate::msprep(
    data = df, trans = TRANSITIONS,
    time = c(NA, "pfs", "os"),
    status = c(NA, "pfscens", "oscens"),
    keep = c("treat", COVARIATES)
  )
  # Patients censored on the day of progression add no time at risk after it
  long[long$Tstop > long$Tstart, ]
}
