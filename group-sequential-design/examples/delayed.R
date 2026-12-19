# EDIT HERE: fixed PH event targets and one-sided bounds, 1:1, no futility.
events <- c(120, 240)
alpha <- .025
spend <- gsDesign::sfLDOF
rates <- c(5, 20)                 # total per month
months <- c(3, 18)                # enrollment durations
median_control <- 12
hr <- c(1, .70)
cuts <- 3                         # months since randomization; NULL for constant HR
dropout <- .001                   # monthly hazard

root <- commandArgs(TRUE)[1]
if (is.na(root)) root <- dirname(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)))))
source(file.path(root, "scripts", "lib", "run_cli.R"))
k <- length(events)
upper <- if (k == 1) qnorm(1 - alpha) else gsDesign::gsDesign(k = k, test.type = 1,
    n.I = events, maxn.IPlan = events[k], alpha = alpha, sfu = spend)$upper$bound
x <- run_cli(root, "gsd_ahr.R", events = events, rates = rates, months = months,
    median = median_control, hr = hr, cuts = cuts, dropout = dropout,
    alpha = alpha, upper = upper)
p0 <- gsDesign::gsProbability(k = k, theta = 0, n.I = events, a = rep(-Inf, k),
    b = upper)$upper$prob
stopifnot(max(abs(x$looks$z - upper)) < 1e-8, abs(sum(p0) - x$achieved_alpha) < 1e-4,
          x$ahr >= min(hr) - 1e-6, x$ahr <= max(hr) + 1e-6, x$power >= 0, x$power <= 1)
cat(jsonlite::toJSON(x, auto_unbox = TRUE, digits = NA), "\n", sep = "")
