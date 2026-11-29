library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(ggplot2)
library(patchwork)
library(shapviz)

models <- c("LR", "SVM", "KNN", "RF", "XGB", "MLP")
paths <- set_names(file.path("results", paste0(models, ".rds")), models)
missing <- paths[!file.exists(paths)]
if (length(missing)) {
  stop("Run the model scripts before summarising: ", paste(missing, collapse = ", "), call. = FALSE)
}
res <- map(paths, readRDS)
labels <- map_chr(res, "label")
colours <- set_names(map_chr(res, "colour"), labels)

tab_dir <- "output/tables"
fig_dir <- set_names(file.path("output/figures", c("single", "combined", "overlay")),
                     c("single", "combined", "overlay"))
walk(c(tab_dir, fig_dir), dir.create, recursive = TRUE, showWarnings = FALSE)

save_table <- function(x, name) write_csv(x, file.path(tab_dir, paste0(name, ".csv")))
save_fig <- function(plot, dir, name, width = 5.4, height = 5) {
  ggsave(file.path(dir, paste0(name, ".png")), plot,
         width = width, height = height, dpi = 300, bg = "white")
  ggsave(file.path(dir, paste0(name, "_600dpi_LZW.tiff")), plot,
         width = width, height = height, dpi = 600, compression = "lzw", bg = "white")
}
collect <- function(key) list_rbind(map(res, key))

dev_ci <- collect("dev_ci")
tmp_ci <- collect("tmp_ci")
corrected <- collect("corrected")

fmt_ci <- function(est, lo, hi) sprintf("%.3f (%.3f-%.3f)", est, lo, hi)
summary_table <- bind_rows(
  mutate(dev_ci, set = "Development (apparent)", value = fmt_ci(estimate, lower, upper)),
  mutate(corrected, set = "Development (optimism-corrected)", value = sprintf("%.3f", corrected)),
  mutate(tmp_ci, set = "Temporal validation", value = fmt_ci(estimate, lower, upper))
) |>
  mutate(model = labels[model]) |>
  select(set, model, metric, value) |>
  pivot_wider(names_from = metric, values_from = value)

hyperparameters <- map_dfr(res, ~ tibble(
  model = .x$model,
  hyperparameters = if (is.null(.x$best)) "-" else
    paste(names(.x$best), unlist(.x$best), sep = " = ", collapse = "; ")
))

shap_importance <- map_dfr(res, ~ tibble(
  model = .x$model,
  feature = colnames(.x$shap),
  mean_abs_shap = colMeans(abs(get_shap_values(.x$shap)))
)) |>
  arrange(model, desc(mean_abs_shap))

save_table(summary_table, "summary_table")
save_table(dev_ci, "development_apparent_metrics_CI")
save_table(corrected, "development_optimism_corrected_metrics")
save_table(tmp_ci, "temporal_validation_metrics_CI")
save_table(collect("net_benefit"), "development_net_benefit_corrected")
save_table(collect("calibration"), "development_calibration_corrected_curve")
save_table(collect("boot_metrics"), "bootstrap_replicate_metrics")
save_table(collect("predictions"), "predictions")
save_table(hyperparameters, "selected_hyperparameters")
save_table(shap_importance, "shap_mean_abs_importance")
print(summary_table, width = Inf)

plot_size <- list(shap_bar = c(7, 4), shap_bee = c(7, 4))
for (m in models) {
  for (p in names(res[[m]]$plots)) {
    size <- plot_size[[p]] %||% c(5.4, 5)
    save_fig(res[[m]]$plots[[p]], fig_dir[["single"]], paste(m, p, sep = "_"), size[1], size[2])
  }
  for (set in c("dev", "tmp")) {
    four <- wrap_plots(res[[m]]$plots[paste(set, c("roc", "pr", "cal", "dca"), sep = "_")],
                       ncol = 2) + plot_annotation(tag_levels = "A")
    save_fig(four, fig_dir[["combined"]], paste(m, set, "four_panel", sep = "_"), 10, 10)
  }
}

for (p in names(res[[1]]$plots)) {
  six <- wrap_plots(map(res, ~ .x$plots[[p]]), ncol = 3) + plot_annotation(tag_levels = "A")
  if (endsWith(p, "cal")) six <- six + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  height <- if (startsWith(p, "shap")) 8 else 10
  save_fig(six, fig_dir[["combined"]], paste0("Six_models_", p), 15, height)
}

pred <- collect("predictions") |> mutate(label = factor(labels[model], labels))

roc_overlay <- function(s, ci) {
  d <- filter(pred, set == s) |>
    group_by(label) |>
    group_modify(~ {
      r <- pROC::roc(.x$AKI, .x$risk, levels = c("0", "1"), direction = "<", quiet = TRUE)
      tibble(x = 1 - r$specificities, y = r$sensitivities)
    })
  auc <- filter(ci, metric == "ROC_AUC")
  ggplot(d, aes(x, y, colour = label)) +
    geom_abline(linetype = "dotted", colour = "grey55") +
    geom_path(linewidth = 0.9) +
    scale_colour_manual(values = colours,
                        labels = sprintf("%s (AUC = %.3f)", labels[auc$model], auc$estimate)) +
    coord_equal() +
    labs(x = "1 - Specificity", y = "Sensitivity", colour = NULL) +
    theme_bw() +
    theme(legend.position = "inside", legend.position.inside = c(0.98, 0.02),
          legend.justification = c(1, 0))
}

base_grob <- function(draw, width = 5.4, height = 5) {
  grDevices::pdf(NULL, width = width, height = height)
  on.exit(grDevices::dev.off())
  grid::grid.grabExpr(gridGraphics::grid.echo(draw), wrap = TRUE, wrap.grobs = TRUE,
                      width = width, height = height)
}

dca_overlay <- function(s) {
  objs <- unname(map(res, ~ .x$dca[[s]]))
  nb <- unlist(map(objs, ~ .x$derived.data$NB))
  ymax <- max(0.05, max(nb[nb >= 0]) * 1.08)
  cols <- c(unname(colours), "grey40", "grey70")
  ltys <- c(rep(1, length(objs)), 2, 3)
  lwds <- c(rep(2, length(objs)), 1.2, 1.2)
  wrap_elements(full = base_grob(function() {
    layout(matrix(1:2), heights = c(1, 0.16))
    par(mar = c(4.5, 4.7, 1.2, 1.2), mgp = c(2.6, 0.8, 0))
    rmda::plot_decision_curve(
      objs, curve.names = unname(labels), cost.benefit.axis = FALSE, standardize = FALSE,
      confidence.intervals = FALSE, col = cols, lty = ltys, lwd = lwds,
      xlim = c(-0.01, 0.81), ylim = c(-0.02, ymax), xlab = "Threshold probability",
      ylab = "Net benefit", legend.position = "none", main = "", xaxt = "n"
    )
    axis(1, at = seq(0, 0.8, 0.2), labels = sprintf("%.1f", seq(0, 0.8, 0.2)))
    par(mar = rep(0, 4))
    plot.new()
    legend("center", legend = c(labels, "Treat all", "Treat none"), col = cols, lty = ltys,
           lwd = lwds, ncol = 4, bty = "n", cex = 0.78, seg.len = 2.4)
  }, width = 12, height = 6.5))
}

save_fig(roc_overlay("development", dev_ci), fig_dir[["overlay"]], "Six_models_dev_ROC", 6, 6)
save_fig(roc_overlay("temporal", tmp_ci), fig_dir[["overlay"]], "Six_models_tmp_ROC", 6, 6)
save_fig(dca_overlay("development"), fig_dir[["overlay"]], "Six_models_dev_DCA", 12, 6.5)
save_fig(dca_overlay("temporal"), fig_dir[["overlay"]], "Six_models_tmp_DCA", 12, 6.5)

message("Tables and figures written to ", normalizePath("output"))
