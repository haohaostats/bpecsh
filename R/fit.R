.stan_file <- function(name) {
  candidates <- c(
    system.file("stan", name, package = "bpecsh", mustWork = FALSE),
    file.path("inst", "stan", name),
    file.path("stan", name)
  )
  path <- candidates[nzchar(candidates) & file.exists(candidates)][1]
  if (is.na(path) || !nzchar(path)) {
    stop("Stan file not found: ", name, call. = FALSE)
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

.prepare_csh_piecewise_stan_data <- function(train_df,
                                             formula,
                                             breaks,
                                             time = "time",
                                             status = "status",
                                             causes = NULL,
                                             prior = list()) {
  rhs <- .rhs_only(formula)
  st <- as.integer(train_df[[status]])
  tt <- as.numeric(train_df[[time]])

  if (is.null(causes)) causes <- sort(unique(st[st > 0]))
  causes <- sort(as.integer(causes))
  K <- length(causes)
  if (K < 1L) stop("No event causes supplied.", call. = FALSE)

  cause_map <- stats::setNames(seq_along(causes), causes)
  event_cause <- integer(nrow(train_df))
  pos <- st > 0 & (as.character(st) %in% names(cause_map))
  event_cause[pos] <- unname(cause_map[as.character(st[pos])])
  event_interval <- ifelse(event_cause > 0,
                           vapply(tt, .interval_index, integer(1), breaks = breaks),
                           0L)

  predictors <- train_df[, setdiff(names(train_df), c(time, status)), drop = FALSE]
  mm_obj <- .make_mm(predictors, rhs)
  X <- mm_obj$X
  N <- nrow(train_df)
  P <- ncol(X)
  M <- length(breaks) - 1L

  if (P == 0L) {
    X_stan <- matrix(0, nrow = N, ncol = 1)
    P_stan <- 1L
    has_predictors <- 0L
  } else {
    X_stan <- X
    P_stan <- P
    has_predictors <- 1L
  }

  stan_data <- list(
    N = as.integer(N),
    P = as.integer(P_stan),
    K = as.integer(K),
    M = as.integer(M),
    X = X_stan,
    has_predictors = as.integer(has_predictors),
    Yexp = .exposure_matrix(tt, breaks),
    event_cause = as.integer(event_cause),
    event_interval = as.integer(event_interval),
    sigma_beta = as.numeric(prior$sigma_beta %||% 1.5),
    sigma_mu = as.numeric(prior$sigma_mu %||% 1.5),
    scale_omega = as.numeric(prior$scale_omega %||% 0.5),
    sigma_a0 = as.numeric(prior$sigma_a0 %||% 1.5),
    scale_sigma0 = as.numeric(prior$scale_sigma0 %||% 0.5)
  )

  list(
    stan_data = stan_data,
    design = list(
      terms = mm_obj$terms,
      xlev = mm_obj$xlev,
      contrasts = mm_obj$contrasts,
      colnames = mm_obj$colnames,
      causes = causes,
      breaks = breaks,
      P_true = P
    )
  )
}

.stan_model_cache <- new.env(parent = emptyenv())

.compile_stan_model <- function(model = c("bh", "bnh"), force_recompile = FALSE) {
  model <- match.arg(model)
  .assert_pkg("cmdstanr")
  sf <- if (model == "bh") .stan_file("bh_csh_piecewise.stan") else .stan_file("bnh_csh_piecewise.stan")
  cache_key <- paste0(model, "::", sf)
  if (!isTRUE(force_recompile) && exists(cache_key, envir = .stan_model_cache, inherits = FALSE)) {
    return(get(cache_key, envir = .stan_model_cache, inherits = FALSE))
  }
  mod <- cmdstanr::cmdstan_model(stan_file = sf, force_recompile = force_recompile)
  assign(cache_key, mod, envir = .stan_model_cache)
  mod
}

.fit_bpecsh_stan <- function(stan_data,
                             model = c("bh", "bnh"),
                             seed = 1,
                             chains = 4,
                             iter_warmup = 500,
                             iter_sampling = 500,
                             parallel_chains = chains,
                             adapt_delta = 0.9,
                             max_treedepth = 12,
                             refresh = 0,
                             force_recompile = FALSE) {
  model <- match.arg(model)
  mod <- .compile_stan_model(model = model, force_recompile = force_recompile)
  mod$sample(
    data = stan_data,
    seed = seed,
    chains = chains,
    parallel_chains = parallel_chains,
    iter_warmup = iter_warmup,
    iter_sampling = iter_sampling,
    refresh = refresh,
    adapt_delta = adapt_delta,
    max_treedepth = max_treedepth
  )
}

.posterior_draws_from_cmdstanr <- function(fit, K, M, P_true,
                                           max_draws = NULL,
                                           seed = NULL) {
  .assert_pkg("posterior")
  da <- fit$draws(format = "draws_array")
  d <- dim(da)
  iter <- d[1]
  chains <- d[2]
  S_full <- iter * chains
  var_names <- dimnames(da)[[3]]
  chain_id <- rep(seq_len(chains), each = iter)

  beta_draws <- array(0, dim = c(S_full, K, P_true))
  eta_draws <- array(0, dim = c(S_full, K, M))
  mu_beta <- omega_beta <- NULL
  a0 <- sigma0 <- NULL

  has_mu <- any(grepl("^mu_beta\\[", var_names))
  has_omega <- any(grepl("^omega_beta\\[", var_names))
  has_a0 <- any(grepl("^a0\\[", var_names))
  has_sigma0 <- any(grepl("^sigma0\\[", var_names))
  if (has_mu) mu_beta <- matrix(NA_real_, nrow = S_full, ncol = P_true)
  if (has_omega) omega_beta <- matrix(NA_real_, nrow = S_full, ncol = P_true)
  if (has_a0) a0 <- matrix(NA_real_, nrow = S_full, ncol = K)
  if (has_sigma0) sigma0 <- matrix(NA_real_, nrow = S_full, ncol = K)

  for (v in seq_along(var_names)) {
    nm <- var_names[v]
    vv <- as.vector(da[, , v, drop = TRUE])
    if (grepl("^beta\\[", nm)) {
      idx <- as.integer(unlist(strsplit(gsub("beta\\[|\\]", "", nm), ",")))
      if (length(idx) == 2L && idx[2] <= P_true) beta_draws[, idx[1], idx[2]] <- vv
    } else if (grepl("^eta\\[", nm)) {
      idx <- as.integer(unlist(strsplit(gsub("eta\\[|\\]", "", nm), ",")))
      if (length(idx) == 2L) eta_draws[, idx[1], idx[2]] <- vv
    } else if (grepl("^mu_beta\\[", nm)) {
      idx <- as.integer(gsub("mu_beta\\[|\\]", "", nm))
      if (idx <= P_true) mu_beta[, idx] <- vv
    } else if (grepl("^omega_beta\\[", nm)) {
      idx <- as.integer(gsub("omega_beta\\[|\\]", "", nm))
      if (idx <= P_true) omega_beta[, idx] <- vv
    } else if (grepl("^a0\\[", nm)) {
      idx <- as.integer(gsub("a0\\[|\\]", "", nm))
      a0[, idx] <- vv
    } else if (grepl("^sigma0\\[", nm)) {
      idx <- as.integer(gsub("sigma0\\[|\\]", "", nm))
      sigma0[, idx] <- vv
    }
  }

  if (!is.null(max_draws) && is.finite(max_draws) && S_full > max_draws) {
    if (!is.null(seed)) set.seed(seed)
    keep <- sort(sample.int(S_full, size = as.integer(max_draws), replace = FALSE))
    beta_draws <- beta_draws[keep, , , drop = FALSE]
    eta_draws <- eta_draws[keep, , , drop = FALSE]
    chain_id <- chain_id[keep]
    if (!is.null(mu_beta)) mu_beta <- mu_beta[keep, , drop = FALSE]
    if (!is.null(omega_beta)) omega_beta <- omega_beta[keep, , drop = FALSE]
    if (!is.null(a0)) a0 <- a0[keep, , drop = FALSE]
    if (!is.null(sigma0)) sigma0 <- sigma0[keep, , drop = FALSE]
  }

  out <- list(
    beta = beta_draws,
    eta = eta_draws,
    lambda0 = exp(eta_draws),
    chain_id = chain_id
  )
  if (!is.null(mu_beta)) out$mu_beta <- mu_beta
  if (!is.null(omega_beta)) out$omega_beta <- omega_beta
  if (!is.null(a0)) out$a0 <- a0
  if (!is.null(sigma0)) out$sigma0 <- sigma0
  out
}

.summarise_vector <- function(x, probs = c(0.025, 0.5, 0.975)) {
  qs <- stats::quantile(x, probs = probs, na.rm = TRUE, names = FALSE)
  c(mean = mean(x, na.rm = TRUE), q025 = qs[1], median = qs[2], q975 = qs[3])
}

.fit_bpecsh <- function(data, formula, breaks,
                        model = c("bnh", "bh"),
                        time = "time",
                        status = "status",
                        causes = NULL,
                        prior = list(),
                        stan_control = list(),
                        keep_draws = TRUE,
                        max_draws = NULL,
                        draws_seed = NULL) {
  model <- match.arg(model)
  check_bpecsh_data(data, time = time, status = status, causes = causes, breaks = breaks)
  if (is.null(causes)) {
    causes <- sort(unique(as.integer(data[[status]])[as.integer(data[[status]]) > 0]))
  } else {
    causes <- sort(as.integer(causes))
  }

  prep <- .prepare_csh_piecewise_stan_data(
    train_df = data,
    formula = formula,
    breaks = breaks,
    time = time,
    status = status,
    causes = causes,
    prior = prior
  )
  fit <- do.call(.fit_bpecsh_stan, c(
    list(stan_data = prep$stan_data, model = model),
    stan_control
  ))
  draws <- .posterior_draws_from_cmdstanr(
    fit = fit,
    K = prep$stan_data$K,
    M = prep$stan_data$M,
    P_true = prep$design$P_true,
    max_draws = max_draws,
    seed = draws_seed %||% stan_control$seed %||% 1L
  )
  out <- list(
    model = if (model == "bh") "BH-PE-CSH" else "B-PE-CSH",
    formula = formula,
    time = time,
    status = status,
    causes = causes,
    breaks = breaks,
    design = prep$design,
    prior = prior,
    stan_control = stan_control,
    fit = fit,
    draws = if (isTRUE(keep_draws)) draws else NULL
  )
  class(out) <- c("bpecsh_fit", "list")
  out
}

fit_bpecsh <- function(data, formula, breaks,
                       time = "time",
                       status = "status",
                       causes = NULL,
                       prior = list(),
                       stan_control = list(),
                       keep_draws = TRUE,
                       max_draws = NULL,
                       draws_seed = NULL) {
  .fit_bpecsh(
    data = data,
    formula = formula,
    breaks = breaks,
    model = "bnh",
    time = time,
    status = status,
    causes = causes,
    prior = prior,
    stan_control = stan_control,
    keep_draws = keep_draws,
    max_draws = max_draws,
    draws_seed = draws_seed
  )
}

fit_bhpecsh <- function(data, formula, breaks,
                        time = "time",
                        status = "status",
                        causes = NULL,
                        prior = list(),
                        stan_control = list(),
                        keep_draws = TRUE,
                        max_draws = NULL,
                        draws_seed = NULL) {
  .fit_bpecsh(
    data = data,
    formula = formula,
    breaks = breaks,
    model = "bh",
    time = time,
    status = status,
    causes = causes,
    prior = prior,
    stan_control = stan_control,
    keep_draws = keep_draws,
    max_draws = max_draws,
    draws_seed = draws_seed
  )
}

print.bpecsh_fit <- function(x, ...) {
  cat(x$model, "fit\n", sep = "")
  cat("Causes: ", paste(x$causes, collapse = ", "), "\n", sep = "")
  cat("Intervals: ", length(x$breaks) - 1L, "\n", sep = "")
  cat("Predictors: ", paste(x$design$colnames, collapse = ", "), "\n", sep = "")
  invisible(x)
}
