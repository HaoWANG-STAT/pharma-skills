# EDIT HERE: 1:1 exponential PH at fixed N; times from first enrollment.
events <- c(120, 240)
rates <- c(5, 20)                 # total per month
months <- c(3, 18)                # enrollment durations
median_control <- 12
hr <- .70
dropout <- .001                   # monthly hazard

root <- commandArgs(TRUE)[1]
if (is.na(root)) root <- dirname(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)))))
source(file.path(root, "scripts", "lib", "run_cli.R"))
stopifnot(length(hr) == 1, length(median_control) == 1)
x <- run_cli(root, "gsd_ahr.R", events = events, rates = rates, months = months,
    median = median_control, hr = hr, dropout = dropout)
# Invert gsDesign2's calendar prediction with gsDesign's forward event integral.
counts <- function(t) {
  arm <- function(h) gsDesign::eEvents(lambda = log(2) / median_control * h,
      eta = dropout, gamma = rates / 2, R = months, T = t, Tfinal = max(t, sum(months)))
  a <- arm(1)
  b <- arm(hr)
  c(enrolled = sum(a$n, b$n), events = sum(a$d, b$d))
}
check <- vapply(x$looks$time, counts, numeric(2))
stopifnot(max(abs(check["events", ] - events)) < .01)
x$looks$enrolled <- check["enrolled", ]
x$looks$during_enrollment <- x$looks$time < sum(months)
cat(jsonlite::toJSON(x, auto_unbox = TRUE, digits = NA), "\n", sep = "")
