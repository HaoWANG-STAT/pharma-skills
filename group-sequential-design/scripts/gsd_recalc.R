# Rscript gsd_recalc.R plan=200,400 observed=215,390 alpha=.025 spend=LDOF
# Efficacy only. Observed counts replace a prefix of the planned cumulative
# targets; any later rows are projections. Also accepts LDPocock or HSD gamma=-4.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(script)), "lib", "cli.R"))

x <- read_args(c("plan", "observed", "alpha", "spend"), "gamma")
check_events(x$plan)
check_events(x$observed)
k <- length(x$plan)
m <- length(x$observed)
stopifnot(k >= 2, m <= k)
d <- x$plan
d[seq_len(m)] <- x$observed
# Keep the planned spending clock for every interim, including earlier locks.
times <- c(d[-k] / x$plan[k], 1)
points <- spending_points(x, times[-k])
check_events(d)  # an overrun can invalidate the remaining planned schedule
z <- upper_z(d, x$alpha, points)
planned_z <- upper_z(x$plan, x$alpha, spending_points(x, x$plan[-k] / x$plan[k]))

# Independent-increment covariance uses actual information, not spending times.
# gsProbability supplies unconditional first-crossing increments under H0.
p <- gsDesign::gsProbability(k = k, theta = 0, n.I = d, a = rep(-Inf, k),
                             b = z)$upper$prob[, 1]
stopifnot(length(p) == k, all(p >= 0), all(abs(cumsum(p) - x$alpha * points) < 1e-6))
looks <- data.frame(planned = x$plan, planned_z = planned_z, events = d,
                    projected = seq_len(k) > m, spending_time = times, z = z,
                    hr = exp(-2 * z / sqrt(d)), p = p, cumulative = cumsum(p))
emit(list(ia_den = x$plan[k], fa_den = d[k], corr_den = d[k], sfupar = points,
          achieved_alpha = sum(p), looks = looks))
