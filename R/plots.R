plot_burden <- function(x, out, mode) {
  pdf(file.path(out, "burden.pdf"))
  on.exit(dev.off())
  colors <- c("#af4044", "#bf821e", "#087e86")
  plot(x$pc1, x$pc2, col = colors[x$pam_k3], pch = 19, cex = 1.4,
       xlab = "PC 1", ylab = "PC 2", main = paste("Burden profiles |", toupper(mode)))
  legend("topright", c("Higher", "Intermediate", "Lower"), pch = 19, col = colors, bty = "n")
}
plot_lags <- function(x, out, mode) {
  pdf(file.path(out, "lags.pdf"), width = 10)
  on.exit(dev.off())
  ids <- unique(x$patient_id)
  mat <- matrix(NA_real_, max(x$lag_days), length(ids))
  mat[cbind(x$lag_days, match(x$patient_id, ids))] <- x$autocorrelation
  image(seq_len(nrow(mat)), seq_along(ids), mat, col = hcl.colors(101, "Blue-Red 3", rev = TRUE),
        zlim = c(-1, 1), yaxt = "n", xlab = "Lag (days)", ylab = "",
        main = paste("Daily autocorrelation |", toupper(mode)),
        sub = "Blue = negative    White = zero    Red = positive    Range -1 to 1")
  axis(2, at = seq_along(ids), labels = ids, las = 2, cex.axis = .7)
}

plot_changes <- function(x, out, mode) {
  pdf(file.path(out, "segments.pdf"), width = 10)
  on.exit(dev.off())
  for (id in unique(x$patient_id)) {
    s <- x[x$patient_id == id, ]
    plot(range(s$segment_start_date, s$segment_end_date + 1), c(0, max(s$rate_per_28_days)),
         type = "n", xlab = "Observation date", ylab = "Events per 28 days",
         main = paste(id, "| Selected rate segments |", toupper(mode)),
         sub = "Boundaries show model selection. See change_points for adjusted tests.")
    segments(s$segment_start_date, s$rate_per_28_days, s$segment_end_date + 1,
             s$rate_per_28_days, col = "#087e86", lwd = 3)
  }
}

plot_recurrence <- function(x, out, mode) {
  pdf(file.path(out, "recurrence.pdf"), width = 9)
  on.exit(dev.off())
  limits <- with(POST_SEIZURE_WINDOWS, paste(lag_start_days, lag_end_days, sep = "-"))
  plot(c(.5, length(limits) + .5), c(-1, 1), type = "n", xaxt = "n", xlab = "Preceding lag (days)",
       ylab = "Exposed minus unexposed risk", main = paste("Seizure-day recurrence |", toupper(mode)))
  axis(1, seq_along(limits), limits)
  abline(h = 0, col = "grey75")
  points(match(x$window, POST_SEIZURE_WINDOWS$window), x$risk_difference, pch = 1, col = "#087e86")
}

plot_accuracy <- function(x, out, mode) {
  pdf(file.path(out, "classification.pdf"), width = 9)
  on.exit(dev.off())
  z <- xtabs(accuracy ~ model + horizon_weeks, x)
  barplot(z, beside = TRUE, col = c("#087e86", "#bf821e", "#334861"), ylim = c(0, 1.22),
          legend.text = TRUE, args.legend = list(horiz = TRUE, bty = "n"),
          xlab = "Rolling window length (weeks)", ylab = "Accuracy",
          main = paste("Participant accuracy after averaging windows |", toupper(mode)))
}

plot_reference <- function(x, out, mode) {
  pdf(file.path(out, "variation.pdf"), width = 9)
  on.exit(dev.off())
  values <- x$reference_absolute_change_threshold_per_28d
  barplot(values, names.arg = paste("Group", x$pam_k3), col = "#087e86",
          ylab = "Absolute difference in events per 28 days",
          main = paste("Stable-rate maximum split differences |", toupper(mode)),
          sub = paste("Pooled quantile", THRESHOLD_PROBABILITY, "within group. Missing bars indicate no eligible records."))
}

plot_clumps <- function(x, out, mode) {
  pdf(file.path(out, "episodicity.pdf"), width = 9)
  on.exit(dev.off())
  x <- filter(x, seizure_scope == "all", primary_tau, observed_seizure_events >= 2)
  if (!nrow(x)) {
    plot.new()
    title(paste("No evaluable clumps |", toupper(mode)))
    return(invisible(NULL))
  }
  plot(x$null_max_clump_events_mean, x$max_clump_events, pch = 19, col = "#087e86",
       xlab = "Mean maximum events per clump under permutation",
       ylab = "Observed maximum events per clump",
       main = paste("Clump concentration |", toupper(mode)),
       sub = paste("Maximum gap", PRIMARY_TAU_DAYS, "day(s). Diagonal indicates equality."))
  abline(0, 1, col = "grey55", lty = 2)
}
