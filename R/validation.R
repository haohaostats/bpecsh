.logmeanexp <- function(x) {
  m <- max(x)
  if (!is.finite(m)) return(m)
  m + log(mean(exp(x - m)))
}

.posterior_predictive_score <- function(loglik_mat) {
  apply(loglik_mat, 2L, .logmeanexp)
}

.loglik_bpecsh_draws <- function(object, data,
                                 time = object$time,
                                 status = object$status) {
  .require_draws(object)
  check_bpecsh_data(
    data = data,
    time = time,
    status = status,
    causes = object$causes,
    breaks = object$breaks
  )

  X <- .newdata_matrix(object, data)
  tt <- as.numeric(data[[time]])
  st <- as.integer(data[[status]])
  causes <- object$causes
  status_internal <- match(st, causes)
  status_internal[st == 0L] <- 0L

  beta <- object$draws$beta
  lambda0 <- object$draws$lambda0
  S <- dim(beta)[1]
  K <- dim(beta)[2]
  P <- dim(beta)[3]
  M <- dim(lambda0)[3]
  n <- nrow(data)
  breaks <- object$breaks
  out <- matrix(NA_real_, nrow = S, ncol = n)

  for (i in seq_len(n)) {
    x <- if (P == 0L) numeric(0) else as.numeric(X[i, ])
    wm <- .w_m(tt[i], breaks)
    d0 <- status_internal[i]
    m_event <- .interval_index(tt[i], breaks)
    ll_i <- numeric(S)

    for (k in seq_len(K)) {
      lam_sk <- lambda0[, k, , drop = FALSE]
      dim(lam_sk) <- c(S, M)
      H0_sk <- drop(lam_sk %*% wm)

      if (P == 0L) {
        lp_sk <- rep(0, S)
      } else {
        beta_sk <- beta[, k, , drop = FALSE]
        dim(beta_sk) <- c(S, P)
        lp_sk <- drop(beta_sk %*% x)
      }

      risk_sk <- exp(lp_sk)
      ll_i <- ll_i - risk_sk * H0_sk
      if (d0 == k) {
        log_rate <- if (is.null(object$draws$eta)) {
          log(lam_sk[, m_event])
        } else {
          object$draws$eta[, k, m_event]
        }
        ll_i <- ll_i + (log_rate + lp_sk)
      }
    }

    out[, i] <- ll_i
  }
  out
}

validate_bpecsh <- function(fit,
                            newdata,
                            time = fit$time,
                            status = fit$status,
                            return_draws = FALSE) {
  loglik <- .loglik_bpecsh_draws(fit, newdata, time = time, status = status)
  scores <- .posterior_predictive_score(loglik)
  out <- list(
    model = fit$model,
    n = nrow(newdata),
    total_score = sum(scores),
    mean_score = mean(scores),
    scores = scores,
    scoring = "posterior_predictive_csh_log_score"
  )
  if (isTRUE(return_draws)) out$loglik_draws <- loglik
  class(out) <- c("bpecsh_validation", "list")
  out
}

print.bpecsh_validation <- function(x, digits = 4, ...) {
  cat("B-PE-CSH posterior predictive validation\n")
  cat("Model: ", x$model, "\n", sep = "")
  cat("n: ", x$n, "\n", sep = "")
  cat("Mean score: ", format(round(x$mean_score, digits), nsmall = digits), "\n", sep = "")
  cat("Total score: ", format(round(x$total_score, digits), nsmall = digits), "\n", sep = "")
  invisible(x)
}

loo_bpecsh <- function(fit,
                       data,
                       time = fit$time,
                       status = fit$status,
                       loo_control = list()) {
  .assert_pkg("loo")
  loglik <- .loglik_bpecsh_draws(fit, data, time = time, status = status)
  if (any(!is.finite(loglik))) stop("Non-finite log-likelihood in LOO.", call. = FALSE)
  scaled <- sweep(loglik, 2L, apply(loglik, 2L, max), "-")
  r_eff <- tryCatch(
    loo::relative_eff(exp(scaled), chain_id = fit$draws$chain_id),
    error = function(e) {
      warning("Cannot estimate relative efficiency. Using 1. ", conditionMessage(e),
              call. = FALSE)
      1
    }
  )
  loo_fit <- loo::loo(
    loglik,
    r_eff = r_eff,
    save_psis = isTRUE(loo_control$save_psis),
    cores = as.integer(loo_control$cores %||% 1L),
    is_method = loo_control$is_method %||% "psis"
  )
  pointwise <- as.numeric(loo_fit$pointwise[, "elpd_loo"])
  n <- nrow(data)
  out <- list(
    model = fit$model,
    n = n,
    total_score = sum(pointwise),
    mean_score = mean(pointwise),
    se = as.numeric(loo_fit$estimates["elpd_loo", "SE"]) / n,
    pointwise = pointwise,
    pareto_k = as.numeric(loo::pareto_k_values(loo_fit)),
    loo = loo_fit,
    scoring = "psis_loo_csh_log_score"
  )
  class(out) <- c("bpecsh_loo", "list")
  out
}

print.bpecsh_loo <- function(x, digits = 4, ...) {
  cat("PSIS-LOO validation\n")
  cat("Model: ", x$model, "\n", sep = "")
  cat("n: ", x$n, "\n", sep = "")
  cat("Mean score: ", format(round(x$mean_score, digits), nsmall = digits), "\n", sep = "")
  if (length(x$pareto_k)) cat("Maximum Pareto k: ", round(max(x$pareto_k), digits), "\n", sep = "")
  cat("SE: ", format(round(x$se, digits), nsmall = digits), "\n", sep = "")
  invisible(x)
}
