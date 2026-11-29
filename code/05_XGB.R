library(mlr3)
library(mlr3learners)
library(mlr3pipelines)
library(tidyr)
library(ggplot2)

model <- "XGB"
label <- "XGBoost"
colour <- "#E69F00"
full_seed <- 20260909L + 5000L
bootstrap_seed <- 20260909L + 500000L

prepared <- readRDS("prep/prepared.rds")
development <- prepared$dev
validation <- prepared$temporal
predictors <- prepared$vars
bootstrap_draws <- prepared$draws

tuning_grid <- crossing(
  min_child_weight = c(1.20, 1.35, 1.50),
  subsample = c(0.55, 0.65, 0.75),
  lambda = c(1.0, 1.5, 2.0),
  nrounds = c(20L, 40L, 60L)
)

xgb_features <- function(data) {
  setNames(data[predictors], sprintf("x%02d_%s", seq_along(predictors), predictors))
}

score_xgb_grid <- function(features, truth, folds, grid, fixed_params) {
  features <- as.matrix(features)
  tree_params <- grid[setdiff(names(grid), "nrounds")]
  candidate_groups <- split(seq_len(nrow(grid)), as.list(tree_params), drop = TRUE)

  fold_scores <- lapply(folds$splits, function(fold) {
    analysis <- as.integer(fold, data = "analysis")
    assessment <- as.integer(fold, data = "assessment")
    analysis_features <- features[analysis, , drop = FALSE]

    keep <- apply(analysis_features, 2L, function(column) any(column != column[1L]))
    keep[1L] <- TRUE
    dtrain <- xgboost::xgb.DMatrix(
      analysis_features[, keep, drop = FALSE],
      label = as.integer(truth[analysis] == "0"), nthread = 1L
    )
    dtest <- xgboost::xgb.DMatrix(features[assessment, keep, drop = FALSE], nthread = 1L)
    observed <- truth[assessment]
    scores <- matrix(NA_real_, nrow(grid), 3L)

    for (rows in candidate_groups) {
      params <- utils::modifyList(fixed_params, as.list(tree_params[rows[1L], ]))
      booster <- xgboost::xgb.train(
        params, data = dtrain, nrounds = max(grid$nrounds[rows]), verbose = 0L
      )
      for (row in rows) {
        prob_no_aki <- stats::predict(booster, dtest, iterationrange = c(1L, grid$nrounds[row]))
        scores[row, ] <- c(
          mlr3measures::auc(observed, prob_no_aki, positive = "0"),
          mlr3measures::bbrier(observed, prob_no_aki, positive = "0"),
          mlr3measures::logloss(observed, cbind("0" = prob_no_aki, "1" = 1 - prob_no_aki))
        )
      }
    }
    scores
  })
  mean_scores <- apply(simplify2array(fold_scores), c(1L, 2L), mean)
  tibble::add_column(
    grid, mean_cv_roc_auc = mean_scores[, 1L], mean_cv_brier = mean_scores[, 2L],
    mean_cv_logloss = mean_scores[, 3L]
  )
}

fit_model <- function(train, seed, sample_index = NULL) {
  set.seed(seed)
  folds <- if (is.null(sample_index)) {
    rsample::vfold_cv(train, v = 5L, repeats = 5L, strata = AKI)
  } else {
    resample_data <- data.frame(AKI = train$AKI, sample_index = sample_index)
    rsample::group_vfold_cv(
      resample_data, group = sample_index, v = 5L, repeats = 5L, strata = AKI,
      balance = "groups"
    )
  }

  features <- xgb_features(train)
  task <- as_task_classif(
    dplyr::bind_cols(tibble::tibble(AKI = train$AKI), features),
    target = "AKI", positive = "0"
  )

  booster <- lrn(
    "classif.xgboost", id = "xgb", predict_type = "prob", booster = "gbtree",
    objective = "binary:logistic", eta = 0.206, max_depth = 4L,
    monotone_constraints = -1L, gamma = 0,
    colsample_bynode = 0.2, colsample_bytree = 1, colsample_bylevel = 1,
    alpha = 0.05, max_delta_step = 0, num_parallel_tree = 1L,
    tree_method = "hist", device = "cpu", max_bin = 256L, grow_policy = "depthwise",
    sampling_method = "uniform", scale_pos_weight = 1,
    seed = 42L, nthread = 1L, verbosity = 0L
  )
  other_features <- selector_name(names(features)[-1L])
  exposure <- selector_name(names(features)[1L])
  learner <- as_learner(
    po("removeconstants", rel_tol = 0, abs_tol = 0, affect_columns = other_features) %>>%
      po("colapply", applicator = identity, affect_columns = exposure) %>>%
      booster
  )

  scored_grid <- score_xgb_grid(features, train$AKI, folds, tuning_grid, booster$param_set$values)
  cv_fields <- c("mean_cv_roc_auc", "mean_cv_brier", "mean_cv_logloss")
  if (!all(is.finite(as.matrix(scored_grid[cv_fields])))) {
    stop("Cross-validation did not produce finite scores for every XGBoost candidate.")
  }

  best_index <- which.max(scored_grid$mean_cv_roc_auc)
  best <- tuning_grid[best_index, , drop = FALSE]
  selected_cv <- scored_grid[best_index, cv_fields, drop = FALSE]
  parameter_ids <- paste0("xgb.", names(tuning_grid))

  set.seed(seed + 2L)
  learner$param_set$values <- utils::modifyList(
    learner$param_set$values, setNames(as.list(best), parameter_ids)
  )
  learner$train(task)
  list(fit = learner, best = best, cv = selected_cv)
}

predict_risk <- function(fit, data) {
  fit$predict_newdata(xgb_features(data))$prob[, "1"]
}

curve_grid <- seq(0, 1, by = 0.01)
dca_thresholds <- seq(0.01, 0.80, by = 0.01)

performance <- function(truth, risk) {
  outcome <- as.integer(truth == "1")
  probability <- pmin(pmax(risk, 1e-7), 1 - 1e-7)
  log_odds <- stats::qlogis(probability)

  discrimination <- c(ROC_AUC = NA_real_, PR_AUC = NA_real_)
  calibration <- c(Cal_intercept = NA_real_, Cal_slope = NA_real_)
  if (length(unique(outcome)) == 2L) {
    discrimination <- c(
      ROC_AUC = yardstick::roc_auc_vec(truth, probability, event_level = "second"),
      PR_AUC = yardstick::pr_auc_vec(truth, probability, event_level = "second")
    )
    calibration[] <- suppressWarnings(c(
      stats::coef(stats::glm(outcome ~ offset(log_odds), family = stats::binomial()))[1L],
      stats::coef(stats::glm(outcome ~ log_odds, family = stats::binomial()))[2L]
    ))
  }

  c(
    discrimination,
    Brier = mean((outcome - probability)^2),
    LogLoss = -mean(outcome * log(probability) + (1 - outcome) * log(1 - probability)),
    calibration
  )
}

net_benefit <- function(truth, risk) {
  event <- truth == "1"
  vapply(dca_thresholds, function(threshold) {
    treated <- risk >= threshold
    mean(treated & event) - mean(treated & !event) * threshold / (1 - threshold)
  }, numeric(1))
}

roc_points <- function(truth, risk) {
  roc <- pROC::roc(truth, risk, levels = c("0", "1"), direction = "<", quiet = TRUE)
  tibble::tibble(x = 1 - roc$specificities, y = roc$sensitivities)
}

pr_points <- function(truth, risk) {
  event <- (truth == "1")[order(risk, decreasing = TRUE)]
  true_positives <- cumsum(event)
  tibble::tibble(
    x = c(0, true_positives / sum(event)),
    y = c(1, true_positives / seq_along(event))
  )
}

on_curve_grid <- function(points) {
  stats::approx(points$x, points$y, xout = curve_grid, ties = max, rule = 2)$y
}

calibration_grid <- function(risk) {
  ordered <- sort(risk)
  seq(ordered[5L], ordered[length(ordered) - 4L], length.out = 50L)
}

calibration_at <- function(truth, risk, at) {
  probability <- pmin(pmax(risk, 1e-6), 1 - 1e-6)
  observed <- as.integer(truth == "1")
  if (length(unique(probability)) == 1L) {
    return(ifelse(at == probability[1L], mean(observed), NA_real_))
  }
  curve <- stats::lowess(probability, observed, iter = 0L)
  stats::approx(curve, xout = at, ties = function(values) values[1L])$y
}

fixed_prediction_ci <- function(model, truth, risk, draws) {
  estimate <- performance(truth, risk)
  estimates <- vapply(draws, function(index) {
    performance(truth[index], risk[index])
  }, estimate)

  tibble::tibble(
    model, metric = names(estimate), estimate,
    lower = apply(estimates, 1L, stats::quantile, probs = 0.025, na.rm = TRUE),
    upper = apply(estimates, 1L, stats::quantile, probs = 0.975, na.rm = TRUE)
  )
}

evaluate_bootstrap <- function(inbag_truth, inbag_risk, development_truth,
                               development_risk, cal_grid) {
  list(
    inbag = performance(inbag_truth, inbag_risk),
    test = performance(development_truth, development_risk),
    nb_in = net_benefit(inbag_truth, inbag_risk),
    nb_out = net_benefit(development_truth, development_risk),
    cal_in = calibration_at(inbag_truth, inbag_risk, cal_grid),
    cal_out = calibration_at(development_truth, development_risk, cal_grid),
    roc = on_curve_grid(roc_points(development_truth, development_risk)),
    pr = on_curve_grid(pr_points(development_truth, development_risk))
  )
}

summarize_bootstrap <- function(model, truth, risk, cal_grid, replicates) {
  stack <- function(field) do.call(rbind, lapply(replicates, `[[`, field))

  apparent <- performance(truth, risk)
  inbag <- stack("inbag")
  test <- stack("test")
  optimism <- colMeans(inbag - test)
  benefit <- net_benefit(truth, risk)
  calibration <- calibration_at(truth, risk, cal_grid)

  list(
    corrected = tibble::tibble(
      model, metric = names(apparent), apparent, optimism, corrected = apparent - optimism
    ),
    net_benefit = tibble::tibble(
      model, threshold = dca_thresholds, apparent = benefit,
      corrected = benefit - colMeans(stack("nb_in") - stack("nb_out"))
    ),
    calibration = tibble::tibble(
      model, p = cal_grid, apparent = calibration,
      corrected = calibration - colMeans(stack("cal_in") - stack("cal_out"), na.rm = TRUE)
    ),
    boot_metrics = tibble::tibble(
      model, bootstrap = rep(seq_along(replicates), each = length(apparent)),
      metric = rep(names(apparent), length(replicates)), inbag = c(t(inbag)), test = c(t(test))
    ),
    roc = stack("roc"),
    pr = stack("pr")
  )
}

ci_text <- function(intervals, metric_id, label) {
  row <- intervals[intervals$metric == metric_id, ]
  sprintf("%s = %.3f (95%% CI %.3f-%.3f)", label, row$estimate, row$lower, row$upper)
}

curve_plot <- function(points, annotation, label, colour, reference, x_label, y_label,
                       bootstrap = NULL) {
  plot <- ggplot(points, aes(x, y)) + reference
  if (!is.null(bootstrap)) {
    curves <- tibble::tibble(
      replicate = rep(seq_len(nrow(bootstrap)), each = ncol(bootstrap)),
      x = rep(curve_grid, nrow(bootstrap)), y = c(t(bootstrap))
    )
    plot <- plot + geom_line(aes(group = replicate), curves, colour = "#B5C4C9", linewidth = 0.8)
  }
  plot +
    geom_path(colour = colour, linewidth = 1.2) +
    annotate("text", x = 1, y = 0.02, label = annotation, hjust = 1, vjust = 0, size = 3.2) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = label, x = x_label, y = y_label) +
    theme_bw()
}

roc_plot <- function(truth, risk, annotation, label, colour, bootstrap = NULL) {
  reference <- if (is.null(bootstrap)) {
    geom_abline(linetype = "dotted", colour = "grey55", linewidth = 0.5)
  } else {
    geom_abline(colour = "#B5C4C9", linewidth = 0.25)
  }
  curve_plot(roc_points(truth, risk), annotation, label, colour, reference,
             "1 - Specificity", "Sensitivity", bootstrap)
}

pr_plot <- function(truth, risk, annotation, label, colour, bootstrap = NULL) {
  reference <- geom_hline(yintercept = mean(truth == "1"), linetype = "dotted", colour = "grey55")
  curve_plot(pr_points(truth, risk), annotation, label, colour, reference,
             "Recall", "Precision", bootstrap)
}

calibration_plot <- function(truth, risk, label, corrected = NULL) {
  plot <- CalibrationCurves::valProbggplot(
    p = pmin(pmax(risk, 1e-6), 1 - 1e-6), y = as.integer(truth == "1"),
    smooth = "loess", CL.smooth = if (is.null(corrected)) "fill" else FALSE,
    col.smooth = "#1F77B4", lty.smooth = 1, lwd.smooth = 1.2, logistic.cal = FALSE,
    xlab = "Predicted probability", ylab = "Observed probability",
    xlim = c(0, 1), ylim = c(-0.15, 1), legendloc = FALSE, dostats = FALSE, statloc = FALSE,
    riskdist = "predicted", line.bins = -0.05, dist.label2 = 0.04, size.d01 = 3,
    roundstats = 3, size = 2.7, size.leg = 4
  )$ggPlot
  plot$layers <- Filter(function(layer) {
    !inherits(layer$geom, c("GeomText", "GeomLabel"))
  }, plot$layers)
  ribbons <- Filter(function(layer) inherits(layer$geom, "GeomRibbon"), plot$layers)
  for (layer in ribbons) {
    layer$aes_params$fill <- "#9ECAE1"
    layer$aes_params$alpha <- 0.35
  }

  if (!is.null(corrected)) {
    corrected <- corrected[is.finite(corrected$corrected), ]
    plot <- plot +
      geom_line(
        aes(p, corrected, colour = "Bootstrap optimism-corrected"), corrected,
        inherit.aes = FALSE, linewidth = 1.2, linetype = "longdash"
      ) +
      scale_colour_manual(
        values = c(Ideal = "red", `Flexible calibration (Loess)` = "#1F77B4",
                   `Bootstrap optimism-corrected` = "#6A3D9A"),
        breaks = c("Ideal", "Flexible calibration (Loess)", "Bootstrap optimism-corrected")
      ) +
      guides(colour = guide_legend(nrow = 2, override.aes = list(
        linetype = c("solid", "solid", "longdash"), shape = NA, linewidth = c(0.5, 1.2, 1.2)
      )))
  }

  axes <- list(
    breaks = seq(0, 1, 0.2), labels = scales::label_number(accuracy = 0.1),
    expand = expansion(mult = 0.025)
  )
  plot + do.call(scale_x_continuous, axes) + do.call(scale_y_continuous, axes) +
    coord_fixed(xlim = c(0, 1), ylim = c(-0.15, 1), clip = "off") +
    labs(title = label, subtitle = NULL, colour = NULL) +
    theme_bw() +
    theme(panel.grid = element_blank(), legend.position = "bottom")
}

make_dca <- function(truth, risk) {
  rmda::decision_curve(
    y ~ risk, data = data.frame(y = as.integer(truth == "1"), risk),
    family = stats::binomial(link = "logit"), thresholds = seq(0, 0.80, by = 0.01),
    confidence.intervals = "none", study.design = "cohort",
    policy = "opt-in", fitted.risk = TRUE
  )
}

base_grob <- function(draw, width, height) {
  grDevices::pdf(NULL, width = width, height = height)
  on.exit(grDevices::dev.off())
  grid::grid.grabExpr(
    gridGraphics::grid.echo(draw), wrap = TRUE, wrap.grobs = TRUE,
    width = width, height = height
  )
}

dca_plot <- function(dca, label, colour) {
  net_benefit <- dca$derived.data$NB
  y_max <- max(0.05, max(net_benefit) * 1.08)
  colours <- c(colour, "grey40", "grey70")
  x_breaks <- seq(0, 0.8, 0.2)

  patchwork::wrap_elements(full = base_grob(function() {
    graphics::layout(matrix(1:2), heights = c(1, 0.12))
    graphics::par(mar = c(3.4, 3.8, 2.0, 0.8), mgp = c(2.3, 0.65, 0), ps = 10)
    rmda::plot_decision_curve(
      dca, curve.names = label, cost.benefit.axis = FALSE, standardize = FALSE,
      confidence.intervals = FALSE, col = colours, lty = 1:3, lwd = c(2.2, 1.2, 1.2),
      xlim = c(-0.01, 0.81), ylim = c(-0.02, y_max), xlab = "Threshold probability",
      ylab = "Net benefit", legend.position = "none", main = label, xaxt = "n",
      cex.main = 0.9, cex.axis = 0.65, cex.lab = 0.75
    )
    graphics::axis(1, at = x_breaks, labels = sprintf("%.1f", x_breaks), cex.axis = 0.65)
    graphics::par(mar = rep(0, 4))
    graphics::plot.new()
    graphics::legend(
      "center", legend = c(label, "Treat all", "Treat none"), col = colours, lty = 1:3,
      lwd = c(2.2, 1.2, 1.2), ncol = 3, bty = "n", cex = 0.65, seg.len = 2.2
    )
  }, width = 4.6, height = 4.6))
}

performance_plots <- function(label, colour, development, validation,
                              dev_risk, val_risk, dev_ci, val_ci, internal, dca) {
  metric_label <- function(metric, name) {
    estimate <- internal$corrected$corrected[internal$corrected$metric == metric]
    paste0(ci_text(dev_ci, metric, name), sprintf("\nCorrected %s = %.3f", name, estimate))
  }
  list(
    dev_roc = roc_plot(development$AKI, dev_risk, metric_label("ROC_AUC", "AUC"),
                       label, colour, internal$roc),
    dev_pr = pr_plot(development$AKI, dev_risk, metric_label("PR_AUC", "AUPRC"),
                     label, colour, internal$pr),
    dev_cal = calibration_plot(development$AKI, dev_risk, label, internal$calibration),
    dev_dca = dca_plot(dca$development, label, colour),
    tmp_roc = roc_plot(validation$AKI, val_risk, ci_text(val_ci, "ROC_AUC", "AUC"), label, colour),
    tmp_pr = pr_plot(validation$AKI, val_risk, ci_text(val_ci, "PR_AUC", "AUPRC"), label, colour),
    tmp_cal = calibration_plot(validation$AKI, val_risk, label),
    tmp_dca = dca_plot(dca$temporal, label, colour)
  )
}

preview_plots <- function(plots, label, n_bootstrap) {
  if (interactive()) {
    print(patchwork::wrap_plots(plots[1:4], ncol = 2) + patchwork::plot_annotation(
      title = sprintf("%s - development (%d bootstrap refits)", label, n_bootstrap)
    ))
    print(patchwork::wrap_plots(plots[5:8], ncol = 2) + patchwork::plot_annotation(
      title = paste(label, "- temporal validation")
    ))
    print(plots$shap_bar)
    print(plots$shap_bee)
  }
}

bootstrap_workers <- function() {
  default_workers <- min(6L, future::availableCores())
  workers <- suppressWarnings(as.integer(Sys.getenv("BOOTSTRAP_WORKERS", default_workers)))
  if (is.na(workers) || workers < 1L) {
    stop("BOOTSTRAP_WORKERS must be a positive integer.", call. = FALSE)
  }
  workers
}

bootstrap_with_progress <- function(indices, model_label, fit_one, ...) {
  total <- length(indices)
  previous_plan <- future::plan(future::multisession, workers = bootstrap_workers())
  on.exit(future::plan(previous_plan), add = TRUE)

  handler <- progressr::make_progression_handler(
    "bootstrap_completion",
    reporter = list(update = function(state, progression, ...) {
      message(sprintf("[%s] Bootstrap %s completed (%d/%d).",
                      model_label, progression$message, state$step, total))
    }),
    enable = TRUE, interval = 0, times = Inf, enable_after = 0
  )
  progressr::with_progress({
    completed <- progressr::progressor(steps = total, on_exit = FALSE)
    future.apply::future_lapply(indices, function(index) {
      result <- fit_one(index)
      completed(message = as.character(index))
      result
    }, ...)
  }, handlers = handler, enable = TRUE, interval = 0)
}

full <- fit_model(development, full_seed)
dev_risk <- predict_risk(full$fit, development)
val_risk <- predict_risk(full$fit, validation)
cal_grid <- calibration_grid(dev_risk)

replicates <- bootstrap_with_progress(
  seq_along(bootstrap_draws), label,
  function(index) {
    draw <- bootstrap_draws[[index]]
    train <- development[draw, , drop = FALSE]
    refit <- fit_model(train, bootstrap_seed + index, sample_index = draw)
    evaluate_bootstrap(
      train$AKI, predict_risk(refit$fit, train),
      development$AKI, predict_risk(refit$fit, development), cal_grid
    )
  },
  future.seed = NULL,
  future.packages = c("mlr3", "mlr3learners", "mlr3pipelines")
)

internal <- summarize_bootstrap(model, development$AKI, dev_risk, cal_grid, replicates)
dev_ci <- fixed_prediction_ci(model, development$AKI, dev_risk, bootstrap_draws)
val_ci <- fixed_prediction_ci(model, validation$AKI, val_risk, prepared$temporal_draws)
dca <- list(
  development = make_dca(development$AKI, dev_risk),
  temporal = make_dca(validation$AKI, val_risk)
)
plots <- performance_plots(
  label, colour, development, validation, dev_risk, val_risk, dev_ci, val_ci, internal, dca
)

features <- development[predictors]
set.seed(20260929L)
background_rows <- sort(sample.int(nrow(features), min(80L, nrow(features))))
shap_values <- kernelshap::kernelshap(
  full$fit, features, bg_X = features[background_rows, , drop = FALSE],
  pred_fun = predict_risk, verbose = FALSE
)
shap <- shapviz::shapviz(shap_values)
plots$shap_bar <- shapviz::sv_importance(shap, kind = "bar") + labs(title = label) + theme_bw()
plots$shap_bee <- shapviz::sv_importance(shap, kind = "beeswarm") + labs(title = label) + theme_bw()

print(full$best)
print(full$cv)
print(internal$corrected)
print(dev_ci)
print(val_ci)
preview_plots(plots, label, length(bootstrap_draws))

predictions <- dplyr::bind_rows(
  tibble::tibble(model, set = "development", AKI = development$AKI, risk = dev_risk),
  tibble::tibble(model, set = "temporal", AKI = validation$AKI, risk = val_risk)
)

dir.create("results", showWarnings = FALSE)
saveRDS(
  list(
    model = model, label = label, colour = colour, vars = predictors, best = full$best,
    selected_cv = full$cv,
    corrected = internal$corrected, dev_ci = dev_ci, tmp_ci = val_ci,
    net_benefit = internal$net_benefit, calibration = internal$calibration,
    boot_metrics = internal$boot_metrics, predictions = predictions,
    dca = dca, shap = shap, plots = plots
  ),
  file.path("results", paste0(model, ".rds"))
)
