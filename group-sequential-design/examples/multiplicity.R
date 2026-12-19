# EDIT HERE: parallel 1:1 comparisons with identical marginal designs.
# Supply the contrast correlation per independent information increment;
# unequal overlap, gates or changing allocation need a different model.
corr <- matrix(c(1, .3, .3, 1), 2)
alpha <- .01                      # local total, NOT family alpha
sides <- 1                        # 2 for symmetric stopping
hr <- .75
power <- .90                      # per comparison
timing <- c(.50, .75, 1)
spend <- gsDesign::sfLDOF         # e.g. "OF" for classical O'Brien-Fleming
nsim <- 100000
seed <- 412

# Evaluate candidate local levels; NOT a guarantee of strong control.
operating <- function(local_alpha) {
  m <- nrow(corr)
  k <- length(timing)
  stopifnot(isSymmetric(corr), all(diag(corr) == 1), m > 1, sides %in% 1:2,
            hr > 0, hr < 1, k >= 2, timing[k] == 1, all(diff(c(0, timing)) > 0))
  L <- chol(corr)
  x <- gsDesign::gsDesign(k = k, timing = timing, test.type = sides, sfu = spend,
      alpha = local_alpha / sides, beta = 1 - power, delta = -log(hr) / 2)
  # Common random numbers across local levels. Simulate through all looks,
  # but record only the first exit per comparison (no family-wide stopping).
  set.seed(seed)
  score <- matrix(0, nsim, m)
  reject <- success <- stopped <- matrix(FALSE, nsim, m)
  dt <- diff(c(0, timing))
  for (i in seq_len(k)) {
    score <- score + sqrt(dt[i]) * (matrix(rnorm(nsim * m), nsim) %*% L)
    z0 <- score / sqrt(timing[i])
    z1 <- z0 + x$delta * sqrt(x$n.I[i])
    b <- x$upper$bound[i]
    reject <- reject | (if (sides == 2) abs(z0) >= b else z0 >= b)
    success <- success | (!stopped & z1 >= b)
    stopped <- success | stopped | (sides == 2 & z1 <= -b)
  }
  # Check marginal simulation against the analytic sequential crossing laws.
  check <- function(hit, p) all(abs(colMeans(hit) - p) <= 6 * sqrt(p * (1 - p) / nsim) + 1 / nsim)
  stopifnot(check(reject, sides * sum(x$upper$prob[, 1])), check(success, sum(x$upper$prob[, 2])))
  list(local_alpha = local_alpha, events = x$n.I, z = x$upper$bound,
       global_null_fwer = mean(rowSums(reject) > 0),
       all_success_power = mean(rowSums(success) == m), nsim = nsim)
}
cat(jsonlite::toJSON(operating(alpha), auto_unbox = TRUE, digits = NA), "\n", sep = "")
