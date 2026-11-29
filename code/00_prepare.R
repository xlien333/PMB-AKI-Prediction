predictors <- c("AUCss24", "ALB", "AGE", "Vasopressor", "eGFR")
required <- c("AKI", predictors)
seed <- 20260909L

n_bootstrap <- suppressWarnings(as.integer(Sys.getenv("BOOTSTRAP_REPS", "1000")))
if (is.na(n_bootstrap) || n_bootstrap < 1L) {
  stop("BOOTSTRAP_REPS must be a positive integer.", call. = FALSE)
}

read_cohort <- function(path) {
  cohort <- utils::read.csv(path, fileEncoding = "UTF-8-BOM")
  missing_columns <- setdiff(required, names(cohort))
  if (length(missing_columns)) {
    stop(path, " is missing columns: ", paste(missing_columns, collapse = ", "), call. = FALSE)
  }

  cohort <- cohort[required]
  if (anyNA(cohort)) {
    stop(path, " contains missing values in the model columns.", call. = FALSE)
  }
  if (!setequal(unique(cohort$AKI), c(0, 1))) {
    stop(path, " must contain both AKI classes, coded as 0 and 1.", call. = FALSE)
  }

  valid_predictor <- vapply(cohort[predictors], function(column) {
    is.numeric(column) && all(is.finite(column))
  }, logical(1))
  if (!all(valid_predictor)) {
    stop(path, " requires finite numeric values in: ",
         paste(predictors[!valid_predictor], collapse = ", "), call. = FALSE)
  }
  if (any(!cohort$Vasopressor %in% c(0, 1))) {
    stop(path, " must code Vasopressor as 0 or 1.", call. = FALSE)
  }

  cohort$AKI <- factor(cohort$AKI, levels = c(0, 1))
  cohort
}

development <- read_cohort("data/develop.csv")
validation <- read_cohort("data/validate.csv")
if (nrow(development) < 10L || nrow(validation) < 2L) {
  stop("Use at least 10 development rows and two validation rows.", call. = FALSE)
}

set.seed(seed + 700L)
development_draws <- replicate(
  n_bootstrap, sample.int(nrow(development), replace = TRUE), simplify = FALSE
)
set.seed(seed + 9910L)
validation_draws <- replicate(
  n_bootstrap, sample.int(nrow(validation), replace = TRUE), simplify = FALSE
)

dir.create("prep", showWarnings = FALSE)
message(sprintf("Development: %d rows. Temporal validation: %d rows. Bootstrap draws: %d.",
                nrow(development), nrow(validation), n_bootstrap))
saveRDS(
  list(
    vars = predictors, dev = development, temporal = validation,
    draws = development_draws, temporal_draws = validation_draws
  ),
  "prep/prepared.rds"
)
