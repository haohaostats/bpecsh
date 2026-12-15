.require_draws <- function(object) {
  if (is.null(object$draws)) {
    stop("Posterior draws were not retained. Refit with keep_draws = TRUE.", call. = FALSE)
  }
  invisible(TRUE)
}

.summary_row <- function(x) {
  qs <- stats::quantile(x, probs = c(0.025, 0.5, 0.975), na.rm = TRUE, names = FALSE)
  c(mean = mean(x, na.rm = TRUE), q025 = qs[1], median = qs[2], q975 = qs[3])
}

.newdata_matrix <- function(object, newdata) {
  rhs <- .rhs_only(object$formula)
  mm <- .make_mm(newdata, rhs, terms_obj = object$design$terms,
                 xlev = object$design$xlev, contrasts = object$design$contrasts)
  .match_mm_cols(mm$X, object$design$colnames)
}

.baseline_interval <- function(t, breaks) {
  .interval_index(t, breaks)
}

.cumhaz_base <- function(lambda0, breaks, t) {
  drop(lambda0 %*% .w_m(t, breaks))
}

.cif_from_rates <- function(rates, breaks, t) {
  K <- nrow(rates)
  M <- ncol(rates)
  cif <- numeric(K)
  surv_start <- 1
  t <- max(0, min(t, utils::tail(breaks, 1L)))

  for (m in seq_len(M)) {
    left <- breaks[m]
    right <- breaks[m + 1L]
    dt <- max(0, min(t, right) - left)
    if (dt <= 0) next

    total_rate <- sum(rates[, m])
    if (total_rate > 0) {
      event_prob <- -expm1(-total_rate * dt)
      cif <- cif + surv_start * event_prob * rates[, m] / total_rate
      surv_start <- surv_start * exp(-total_rate * dt)
    }
    if (t <= right) break
  }
  cif
}

predict.bpecsh_fit <- function(object,
                               newdata,
                               times = utils::tail(object$breaks, 1L),
                               type = c("risk", "cif", "survival", "hazard", "cumhaz"),
                               draws = FALSE,
                               ...) {
  .require_draws(object)
  type <- match.arg(type)
  if (type == "risk") type <- "cif"
  if (!is.data.frame(newdata)) stop("newdata must be a data.frame.", call. = FALSE)
  if (!nrow(newdata)) stop("newdata must contain observations.", call. = FALSE)
  if (!is.numeric(times) || !length(times) ||
      any(!is.finite(times) | times < 0 | times > utils::tail(object$breaks, 1L))) {
    stop("times must be finite and within the fitted horizon.", call. = FALSE)
  }

  X <- .newdata_matrix(object, newdata)
  beta <- object$draws$beta
  lambda0 <- object$draws$lambda0
  breaks <- object$breaks
  causes <- object$causes

  S <- dim(beta)[1]
  K <- dim(beta)[2]
  P <- dim(beta)[3]
  n <- nrow(newdata)
  rows <- list()
  rr <- 1L

  for (i in seq_len(n)) {
    x <- if (P == 0L) numeric(0) else as.numeric(X[i, ])
    lp <- matrix(0, nrow = S, ncol = K)
    if (P > 0L) {
      for (k in seq_len(K)) {
        beta_sk <- beta[, k, , drop = FALSE]
        dim(beta_sk) <- c(S, P)
        lp[, k] <- drop(beta_sk %*% x)
      }
    }

    for (tt in times) {
      if (type == "survival") {
        vals <- numeric(S)
        for (s in seq_len(S)) {
          total_H <- 0
          for (k in seq_len(K)) {
            total_H <- total_H + exp(lp[s, k]) * sum(lambda0[s, k, ] * .w_m(tt, breaks))
          }
          vals[s] <- exp(-total_H)
        }
        sm <- .summary_row(vals)
        rows[[rr]] <- data.frame(
          row = i,
          time = tt,
          quantity = "survival",
          mean = sm["mean"],
          q025 = sm["q025"],
          median = sm["median"],
          q975 = sm["q975"],
          stringsAsFactors = FALSE
        )
        if (isTRUE(draws)) rows[[rr]]$draws <- I(list(vals))
        rr <- rr + 1L
      } else {
        values_by_cause <- matrix(NA_real_, nrow = S, ncol = K)
        for (s in seq_len(S)) {
          if (type %in% c("hazard", "cumhaz")) {
            m <- .baseline_interval(tt, breaks)
            for (k in seq_len(K)) {
              if (type == "hazard") {
                values_by_cause[s, k] <- exp(lp[s, k]) * lambda0[s, k, m]
              } else {
                values_by_cause[s, k] <- exp(lp[s, k]) * sum(lambda0[s, k, ] * .w_m(tt, breaks))
              }
            }
          } else if (type == "cif") {
            rates <- matrix(0, nrow = K, ncol = length(breaks) - 1L)
            for (k in seq_len(K)) rates[k, ] <- exp(lp[s, k]) * lambda0[s, k, ]
            values_by_cause[s, ] <- .cif_from_rates(rates, breaks, tt)
          }
        }

        for (k in seq_len(K)) {
          vals <- values_by_cause[, k]
          sm <- .summary_row(vals)
          rows[[rr]] <- data.frame(
            row = i,
            cause = causes[k],
            time = tt,
            quantity = type,
            mean = sm["mean"],
            q025 = sm["q025"],
            median = sm["median"],
            q975 = sm["q975"],
            stringsAsFactors = FALSE
          )
          if (isTRUE(draws)) rows[[rr]]$draws <- I(list(vals))
          rr <- rr + 1L
        }
      }
    }
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
