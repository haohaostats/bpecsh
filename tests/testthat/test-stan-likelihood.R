test_that("Stan likelihood and gradients agree with scalar event and exposure sums", {
  bin <- Sys.getenv("BPECSH_STAN_EXE_DIR")
  skip_if(!nzchar(bin), "Set BPECSH_STAN_EXE_DIR for compiled-model checks")
  skip_if_not_installed("cmdstanr")
  d <- data.frame(time = c(0, .5, 1, 1.5, 2), status = c(0, 2, 2, 0, 7),
                  x = c(0, -1, 1, .5, 2))
  for (model in c("bh", "bnh")) {
    exe <- file.path(bin, paste0(model, "_csh_piecewise",
                                if (.Platform$OS.type == "windows") ".exe" else ""))
    eval_stan <- function(dat, u) {
      if (.Platform$OS.type == "windows" && !nzchar(Sys.which("tbb.dll"))) {
        root <- tryCatch(cmdstanr::cmdstan_path(), error = function(e) "")
        tbb <- file.path(root, "stan", "lib", "stan_math", "lib", "tbb")
        if (nzchar(root) && file.exists(file.path(tbb, "tbb.dll"))) {
          old_path <- Sys.getenv("PATH")
          on.exit(Sys.setenv(PATH = old_path), add = TRUE)
          Sys.setenv(PATH = paste(tbb, old_path, sep = .Platform$path.sep))
        }
      }
      data_file <- tempfile(fileext = ".json")
      param_file <- tempfile(fileext = ".json")
      out <- tempfile(fileext = ".csv")
      on.exit(unlink(c(data_file, param_file, out)), add = TRUE)
      cmdstanr::write_stan_json(dat, data_file)
      cmdstanr::write_stan_json(list(params_r = u), param_file)
      arg <- function(key, value) shQuote(paste0(key, "=", value))
      status <- system2(exe, c("log_prob", arg("unconstrained_params", param_file),
                               "data", arg("file", data_file), "output",
                               arg("file", out), "sig_figs=17"), stdout = TRUE, stderr = TRUE)
      if (!is.null(attr(status, "status"))) stop(paste(status, collapse = "\n"))
      utils::read.csv(out, comment.char = "#")
    }
    for (scenario in c("regular", "baseline", "extreme")) {
      z <- d
      if (scenario == "extreme") z$x <- 1
      f <- if (scenario == "baseline") ~ 1 else ~ x
      dat <- .prepare_csh_piecewise_stan_data(z, f, 0:2)$stan_data
      b <- if (scenario == "extreme") c(800, 800) else c(.3, -.2)
      eta <- if (scenario == "extreme") matrix(-800, 2, 2) else
        matrix(c(-1, -2, -.2, -.5), 2, 2)
      u <- c(b, if (model == "bh") c(0, 0), as.vector(eta), rep(0, 4))
      empty <- dat
      empty$Yexp[] <- 0
      empty$event_cause[] <- empty$event_interval[] <- 0L
      diff <- eval_stan(dat, u) - eval_stan(empty, u)
      ll <- 0
      grad <- matrix(0, 2, 2)
      db <- numeric(2)
      for (i in seq_len(nrow(z))) for (k in 1:2) for (m in 1:2) {
        x <- if (scenario == "baseline") 0 else z$x[i]
        log_rate <- eta[k, m] + x * b[k]
        event <- z$status[i] == c(2, 7)[k] && ceiling(z$time[i]) == m
        H <- max(0, min(z$time[i], m) - m + 1) * exp(log_rate)
        ll <- ll + event * log_rate - H
        grad[k, m] <- grad[k, m] + event - H
        db[k] <- db[k] + x * (event - H)
      }
      expect_equal(diff$lp__, ll, tolerance = 1e-8)
      expect_equal(as.numeric(diff[1, 2:3]), db, tolerance = 1e-8)
      expect_equal(as.numeric(diff[1, grep("^g_eta_raw", names(diff))]),
                   as.vector(grad), tolerance = 1e-8)
    }
  }
})
