# EDIT HERE: PH; size for power or set cumulative events to evaluate a fixed design.
hr <- .75
ratio <- 1                         # experimental : control
alpha <- .025                      # total across the specified tails
sides <- 1                         # 1 = efficacy only; 2 = symmetric, stop either way
power <- .90                       # crossing in the beneficial direction
timing <- c(.50, .75, 1)
spend <- gsDesign::sfLDOF          # or sfLDPocock, sfHSD, "OF" (classical)
gamma <- -4                        # for sfHSD
events <- NULL                     # e.g. c(240, 360, 480); overrides timing & power

delta <- -log(hr) * sqrt(ratio) / (1 + ratio)
stopifnot(hr > 0, hr < 1, ratio > 0, alpha > 0, alpha < .5, sides %in% 1:2)
if (!is.null(events)) {
  stopifnot(all(events == floor(events)), all(diff(c(0, events)) > 0))
  timing <- events / max(events)
}
k <- length(timing)
stopifnot(k >= 2, all(diff(c(0, timing)) > 0), timing[k] == 1)
args <- list(k = k, test.type = sides, alpha = alpha / sides, sfu = spend,
             sfupar = gamma, timing = timing, delta = delta, tol = 1e-8)
if (is.null(events)) {
  args$beta <- 1 - power
} else {
  args$n.I <- events
  args$maxn.IPlan <- max(events)
}
x <- do.call(gsDesign::gsDesign, args)
z <- x$upper$bound
p <- gsDesign::gsProbability(k = k, theta = c(0, delta), n.I = x$n.I,
    a = if (sides == 2) -z else rep(-Inf, k), b = z)$upper$prob
stopifnot(abs(sides * sum(p[, 1]) - alpha) < 1e-6,
          max(abs(p - x$upper$prob)) < 1e-6)
if (is.null(events)) stopifnot(abs(sum(p[, 2]) - power) < 1e-6)
# Do not silently change information fractions by rounding the sizing design.
looks <- data.frame(events = x$n.I, z = z, nominal_p = sides * pnorm(-z),
                    alpha_spent = sides * cumsum(p[, 1]), power = cumsum(p[, 2]))
cat(jsonlite::toJSON(list(looks = looks, final_event_target = ceiling(x$n.I[k]),
    power = sum(p[, 2])), auto_unbox = TRUE, digits = NA), "\n", sep = "")
