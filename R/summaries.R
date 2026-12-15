.coef_summary <- function(object) {
  .require_draws(object)
  beta <- object$draws$beta
  cn <- object$design$colnames
  causes <- object$causes
  K <- dim(beta)[2]
  P <- dim(beta)[3]
  if (P == 0L) {
    return(data.frame())
  }
  rows <- list()
  rr <- 1L
  for (k in seq_len(K)) {
    for (p in seq_len(P)) {
      sm <- .summary_row(beta[, k, p])
      rows[[rr]] <- data.frame(
        cause = causes[k],
        term = cn[p],
        mean = sm["mean"],
        q025 = sm["q025"],
        median = sm["median"],
        q975 = sm["q975"],
        stringsAsFactors = FALSE
      )
      rr <- rr + 1L
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

coef.bpecsh_fit <- function(object, ...) {
  .coef_summary(object)
}

baseline <- function(object) {
  .require_draws(object)
  lambda0 <- object$draws$lambda0
  causes <- object$causes
  breaks <- object$breaks
  K <- dim(lambda0)[2]
  M <- dim(lambda0)[3]
  rows <- list()
  rr <- 1L
  for (k in seq_len(K)) {
    for (m in seq_len(M)) {
      sm <- .summary_row(lambda0[, k, m])
      rows[[rr]] <- data.frame(
        cause = causes[k],
        interval = m,
        start = breaks[m],
        end = breaks[m + 1L],
        mean = sm["mean"],
        q025 = sm["q025"],
        median = sm["median"],
        q975 = sm["q975"],
        stringsAsFactors = FALSE
      )
      rr <- rr + 1L
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

hyperparameters <- function(object) {
  .require_draws(object)
  if (is.null(object$draws$mu_beta) && is.null(object$draws$omega_beta)) {
    return(data.frame())
  }
  cn <- object$design$colnames
  rows <- list()
  rr <- 1L
  if (!is.null(object$draws$mu_beta)) {
    for (p in seq_len(ncol(object$draws$mu_beta))) {
      sm <- .summary_row(object$draws$mu_beta[, p])
      rows[[rr]] <- data.frame(
        parameter = "mu_beta",
        term = cn[p],
        mean = sm["mean"],
        q025 = sm["q025"],
        median = sm["median"],
        q975 = sm["q975"],
        stringsAsFactors = FALSE
      )
      rr <- rr + 1L
    }
  }
  if (!is.null(object$draws$omega_beta)) {
    for (p in seq_len(ncol(object$draws$omega_beta))) {
      sm <- .summary_row(object$draws$omega_beta[, p])
      rows[[rr]] <- data.frame(
        parameter = "omega_beta",
        term = cn[p],
        mean = sm["mean"],
        q025 = sm["q025"],
        median = sm["median"],
        q975 = sm["q975"],
        stringsAsFactors = FALSE
      )
      rr <- rr + 1L
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

pooling_summary <- function(object) {
  co <- stats::coef(object)
  hp <- hyperparameters(object)
  if (nrow(hp) == 0L) {
    stop("pooling_summary() is only available for hierarchical fits.", call. = FALSE)
  }
  mu <- hp[hp$parameter == "mu_beta", c("term", "mean")]
  names(mu)[2] <- "shared_mean"
  omega <- hp[hp$parameter == "omega_beta", c("term", "mean")]
  names(omega)[2] <- "between_cause_sd"
  out <- merge(co, mu, by = "term", all.x = TRUE, sort = FALSE)
  out <- merge(out, omega, by = "term", all.x = TRUE, sort = FALSE)
  out$deviation_from_shared <- out$mean - out$shared_mean
  out
}

summary.bpecsh_fit <- function(object, ...) {
  out <- list(
    model = object$model,
    causes = object$causes,
    breaks = object$breaks,
    coefficients = stats::coef(object),
    baseline = baseline(object)
  )
  hp <- hyperparameters(object)
  if (nrow(hp) > 0L) out$hyperparameters <- hp
  class(out) <- c("summary.bpecsh_fit", "list")
  out
}

print.summary.bpecsh_fit <- function(x, ...) {
  cat(x$model, "summary\n", sep = "")
  cat("Causes: ", paste(x$causes, collapse = ", "), "\n", sep = "")
  cat("Intervals: ", length(x$breaks) - 1L, "\n\n", sep = "")
  cat("Coefficient summaries:\n")
  print(utils::head(x$coefficients, 12))
  invisible(x)
}
