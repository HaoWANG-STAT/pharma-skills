# EDIT HERE: one-sided, exponential PH; rates per month, times in months.
hr <- .75
alpha <- .025
power <- .90
ratio <- 1                       # experimental : control
median_control <- 12
accrual <- 20                    # total, constant
follow_up <- 12                  # minimum after enrollment ends
dropout <- .001                  # monthly hazard

# Solve accrual duration, not accrual rate. These are continuous design values.
stopifnot(hr > 0, hr < 1, ratio > 0, accrual > 0, median_control > 0,
          follow_up >= 0, dropout >= 0, alpha > 0, alpha < .5, power > .5, power < 1)
x <- gsDesign::gsSurv(k = 1, test.type = 1, alpha = alpha, beta = 1 - power,
    hr = hr, ratio = ratio, lambdaC = log(2) / median_control, eta = dropout,
    gamma = accrual, minfup = follow_up, T = NULL, method = "Schoenfeld", tol = 1e-8)
d <- gsDesign::nEvents(hr = hr, alpha = alpha, beta = 1 - power, ratio = ratio)
stopifnot(abs(x$n.I - d) < 1e-5, abs(x$N - accrual * sum(x$R)) < 1e-5,
          abs(sum(x$eDC + x$eDE) - d) < .01, abs(pnorm(-x$upper$bound) - alpha) < 1e-6)
cat(jsonlite::toJSON(list(events = ceiling(d), n_continuous = x$N,
    enrollment_months = sum(x$R), study_months = x$T, z = x$upper$bound,
    power_at_event_target = gsDesign::nEvents(hr = hr, alpha = alpha, ratio = ratio,
        n = ceiling(d))), auto_unbox = TRUE, digits = NA), "\n", sep = "")
