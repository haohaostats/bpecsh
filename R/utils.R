`%||%` <- function(a, b) if (is.null(a)) b else a

.assert_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is required but not installed.", call. = FALSE)
  }
}

.rhs_only <- function(formula) {
  if (!inherits(formula, "formula")) stop("formula must be a formula object.", call. = FALSE)
  if (length(formula) == 2L) return(formula)
  if (length(formula) == 3L) return(stats::as.formula(call("~", formula[[3L]]), env = environment(formula)))
  stop("Unsupported formula format.", call. = FALSE)
}

make_breaks <- function(tau,
                        M = 10L,
                        type = c("equal", "quantile"),
                        data_time = NULL) {
  type <- match.arg(type)
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0) stop("tau must be positive.", call. = FALSE)
  if (!.integer_codes(M) || length(M) != 1L || M < 1L) stop("M must be a positive integer.", call. = FALSE)

  if (type == "equal") {
    return(seq(0, tau, length.out = M + 1L))
  }

  if (is.null(data_time)) stop("data_time is required for quantile breaks.", call. = FALSE)
  if (!is.numeric(data_time) || any(!is.finite(data_time) | data_time < 0 | data_time > tau)) {
    stop("data_time must be numeric and within [0, tau].", call. = FALSE)
  }
  tt <- data_time[data_time > 0]
  if (length(tt) < 2L) return(seq(0, tau, length.out = M + 1L))
  qs <- stats::quantile(tt, probs = seq(0, 1, length.out = M + 1L),
                        na.rm = TRUE, names = FALSE)
  qs[1] <- 0
  qs[length(qs)] <- tau
  qs <- unique(qs)
  if (length(qs) < 2L) qs <- seq(0, tau, length.out = M + 1L)
  if (utils::tail(qs, 1L) < tau) qs[length(qs)] <- tau
  qs
}

.interval_index <- function(t, breaks) {
  M <- length(breaks) - 1L
  if (!is.finite(t) || t <= 0) return(1L)
  m <- findInterval(t, breaks, left.open = TRUE)
  as.integer(max(1L, min(M, m)))
}

.w_m <- function(t, breaks) {
  M <- length(breaks) - 1L
  t <- max(0, min(as.numeric(t), utils::tail(breaks, 1L)))
  out <- numeric(M)
  for (m in seq_len(M)) {
    out[m] <- max(0, min(t, breaks[m + 1L]) - breaks[m])
  }
  out
}

.exposure_matrix <- function(time, breaks) {
  n <- length(time)
  M <- length(breaks) - 1L
  Y <- matrix(0, nrow = n, ncol = M)
  for (i in seq_len(n)) Y[i, ] <- .w_m(time[i], breaks)
  Y
}

.make_mm <- function(data, formula, terms_obj = NULL, xlev = NULL, contrasts = NULL) {
  if (is.null(terms_obj)) terms_obj <- stats::terms(.rhs_only(formula), data = data)
  mf <- stats::model.frame(terms_obj, data, na.action = stats::na.fail, xlev = xlev)
  terms_obj <- attr(mf, "terms")
  mm <- stats::model.matrix(terms_obj, mf, contrasts.arg = contrasts)
  if (nrow(mm) != nrow(data) || any(!is.finite(mm))) {
    stop("Invalid predictor matrix. Check missing or non-finite values.", call. = FALSE)
  }
  coding <- attr(mm, "contrasts")
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  list(X = mm, terms = terms_obj, xlev = stats::.getXlevels(terms_obj, mf),
       contrasts = coding, colnames = colnames(mm))
}

.match_mm_cols <- function(mm, template_colnames) {
  if (!setequal(colnames(mm), template_colnames)) {
    stop("Predictor columns differ from training. Check factor levels or refit.", call. = FALSE)
  }
  mm[, match(template_colnames, colnames(mm)), drop = FALSE]
}

.as_numeric_matrix <- function(x, nrow = NULL, ncol = NULL) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  if (!is.null(nrow) && nrow(x) != nrow) stop("Matrix row mismatch.", call. = FALSE)
  if (!is.null(ncol) && ncol(x) != ncol) stop("Matrix col mismatch.", call. = FALSE)
  x
}
