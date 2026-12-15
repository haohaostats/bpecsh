check_bpecsh_data <- function(data,
                              time = "time",
                              status = "status",
                              causes = NULL,
                              breaks = NULL) {
  if (!is.data.frame(data)) stop("data must be a data.frame.", call. = FALSE)
  if (!time %in% names(data)) stop("time column not found: ", time, call. = FALSE)
  if (!status %in% names(data)) stop("status column not found: ", status, call. = FALSE)

  if (!nrow(data)) stop("data must contain observations.", call. = FALSE)
  tt <- data[[time]]
  st <- data[[status]]
  if (!is.numeric(tt) || !is.null(dim(tt))) stop("time must be numeric.", call. = FALSE)
  if (!.integer_codes(st)) stop("status must contain numeric integer codes.", call. = FALSE)
  if (any(tt == 0 & st > 0, na.rm = TRUE)) {
    stop("Event times must be positive.", call. = FALSE)
  }
  if (any(!is.finite(tt) | tt < 0)) {
    stop("time values must be finite and non-negative.", call. = FALSE)
  }
  if (any(st < 0)) stop("status values must be non-negative.", call. = FALSE)

  if (is.null(causes)) {
    causes <- sort(unique(st[st > 0]))
  } else {
    if (!.integer_codes(causes) || any(causes <= 0) || anyDuplicated(causes)) {
      stop("causes must be distinct positive integer codes.", call. = FALSE)
    }
  }
  if (length(causes) < 1L) stop("At least one positive event cause is required.", call. = FALSE)
  unknown <- setdiff(unique(st[st > 0]), causes)
  if (length(unknown) > 0L) {
    stop("status includes causes not listed in causes: ",
         paste(unknown, collapse = ", "), call. = FALSE)
  }

  if (!is.null(breaks)) {
    if (!is.numeric(breaks) || !is.null(dim(breaks)) || any(!is.finite(breaks))) {
      stop("breaks must be a finite numeric vector.", call. = FALSE)
    }
    if (length(breaks) < 2L) stop("breaks must contain at least two values.", call. = FALSE)
    if (breaks[1] != 0) stop("breaks must start at 0.", call. = FALSE)
    if (any(diff(breaks) <= 0)) stop("breaks must be strictly increasing.", call. = FALSE)
    if (max(tt, na.rm = TRUE) > utils::tail(breaks, 1L)) {
      stop("Observed times exceed the final break/horizon.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

.integer_codes <- function(x) {
  is.numeric(x) && is.null(dim(x)) && all(is.finite(x)) &&
    all(abs(x) <= .Machine$integer.max & x == trunc(x))
}
