# Rscript gsd_ahr.R events=120,240 rates=5,20 months=3,18 median=12 hr=1,.7 cuts=3 dropout=.001 alpha=.025 spend=LDOF
# Months from first enrollment for analysis times; from randomization for cuts.
# Omit cuts for constant HR. Supply one control median, or one per HR interval
# (piecewise hazards log(2)/median). Omit alpha and spend for timing alone.
# For power, pair alpha with either spend (HSD also needs gamma) or upper=Z1,Z2,...
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "lib", "cli.R"))

x <- read_args(c("events", "rates", "months", "median", "hr", "dropout"),
               c("cuts", "alpha", "spend", "gamma", "upper"))
check_events(x$events)
k <- length(x$events)
n <- sum(x$rates * x$months)
periods <- length(x$hr)
stopifnot(length(x$rates) == length(x$months), all(x$rates >= 0), all(x$months > 0),
          is.finite(n), n > x$events[k], length(x$dropout) == 1, x$dropout >= 0,
          all(x$hr > 0), all(x$median > 0), length(x$median) %in% c(1, periods),
          length(x$cuts) == periods - 1, all(diff(c(0, x$cuts)) > 0))

enroll <- gsDesign2::define_enroll_rate(duration = x$months, rate = x$rates)
failure <- gsDesign2::define_fail_rate(duration = c(diff(c(0, x$cuts)), Inf),
    fail_rate = rep_len(log(2) / x$median, periods), hr = x$hr,
    dropout_rate = rep(x$dropout, periods))
window <- c(.01, 1000)
looks <- do.call(rbind, lapply(x$events, function(d) {
  y <- gsDesign2::expected_time(enroll_rate = enroll, fail_rate = failure,
                                target_event = d, interval = window)
  stopifnot(nrow(y) == 1, abs(y$event - d) < .01, is.finite(y$ahr), y$ahr > 0)
  data.frame(events = d, time = y$time, ahr = y$ahr)
}))
stopifnot(all(is.finite(looks$time)), all(diff(looks$time) > 0))
result <- list(n = n, ahr = looks$ahr[k])
if (is.null(x$alpha)) {
  stopifnot(is.null(x$upper), is.null(x$spend), is.null(x$gamma))
} else {
  if (is.null(x$upper)) {
    stopifnot(!is.null(x$spend))
    points <- spending_points(x, x$events[-k] / x$events[k])
    looks$z <- upper_z(x$events, x$alpha, points)
  } else {
    stopifnot(length(x$upper) == k, is.null(x$spend), is.null(x$gamma))
    looks$z <- x$upper
  }
  fit <- gsDesign2::gs_power_ahr(enroll_rate = enroll, fail_rate = failure,
      event = x$events, interval = window, upper = gsDesign2::gs_b,
      upar = looks$z, test_lower = FALSE)
  u <- subset(fit$bound, bound == "upper")
  stopifnot(nrow(u) == k, all(u$analysis == seq_len(k)), all(u$z == looks$z),
            all(diff(u$probability) >= 0), all(u$probability >= 0 & u$probability <= 1))
  # Both gsDesign2 columns are cumulative. Expose only trial-level probabilities.
  result$power <- u$probability[k]
  result$achieved_alpha <- u$probability0[k]
  stopifnot(length(result$achieved_alpha) == 1, abs(result$achieved_alpha - x$alpha) < 1e-4)
}
result$looks <- looks
emit(result)
