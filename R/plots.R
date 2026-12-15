plot_coefficients <- function(fit, terms = NULL) {
  df <- stats::coef(fit)
  if (!is.null(terms)) df <- df[df$term %in% terms, , drop = FALSE]
  if (nrow(df) == 0L) stop("No coefficients to plot.", call. = FALSE)

  old <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(old), add = TRUE)
  graphics::par(mar = c(5, 8, 3, 1))
  labels <- paste0(df$term, " | cause ", df$cause)
  yy <- seq_len(nrow(df))
  graphics::plot(
    df$mean, yy,
    xlim = range(c(df$q025, df$q975), finite = TRUE),
    yaxt = "n",
    ylab = "",
    xlab = "Coefficient",
    pch = 19
  )
  graphics::segments(df$q025, yy, df$q975, yy)
  graphics::axis(2, at = yy, labels = labels, las = 2, cex.axis = 0.8)
  graphics::abline(v = 0, lty = 2, col = "gray60")
  invisible(df)
}

plot_baseline <- function(fit, cause = fit$causes[1]) {
  df <- baseline(fit)
  df <- df[df$cause == cause, , drop = FALSE]
  if (nrow(df) == 0L) stop("No baseline summaries for selected cause.", call. = FALSE)

  graphics::plot(
    fit$breaks, c(df$mean[1L], df$mean),
    type = "S",
    ylim = range(c(df$q025, df$q975), finite = TRUE),
    xlab = "Time",
    ylab = "Baseline hazard",
    main = paste("Cause", cause)
  )
  graphics::lines(fit$breaks, c(df$q025[1L], df$q025), type = "S", lty = 2)
  graphics::lines(fit$breaks, c(df$q975[1L], df$q975), type = "S", lty = 2)
  invisible(df)
}

plot_cif <- function(fit,
                     newdata,
                     times = seq(0, utils::tail(fit$breaks, 1L), length.out = 50),
                     cause = NULL) {
  if (nrow(newdata) != 1L) stop("plot_cif() expects one row in newdata.", call. = FALSE)
  pred <- stats::predict(fit, newdata = newdata, times = times, type = "cif")
  if (!is.null(cause)) pred <- pred[pred$cause == cause, , drop = FALSE]
  if (nrow(pred) == 0L) stop("No CIF predictions to plot.", call. = FALSE)

  causes <- unique(pred$cause)
  graphics::plot(
    range(pred$time), range(c(pred$q025, pred$q975), finite = TRUE),
    type = "n",
    xlab = "Time",
    ylab = "Cumulative incidence"
  )
  cols <- seq_along(causes)
  for (ii in seq_along(causes)) {
    sub <- pred[pred$cause == causes[ii], , drop = FALSE]
    graphics::lines(sub$time, sub$mean, col = cols[ii], lwd = 2)
    graphics::lines(sub$time, sub$q025, col = cols[ii], lty = 2)
    graphics::lines(sub$time, sub$q975, col = cols[ii], lty = 2)
  }
  graphics::legend("topleft", legend = paste("Cause", causes), col = cols, lwd = 2, bty = "n")
  invisible(pred)
}
