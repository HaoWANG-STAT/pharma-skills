# Rscript group-sequential-design/tests/check_anchors.R
suppressPackageStartupMessages(library(gsDesign))
stopifnot(packageVersion('gsDesign') >= '4.0.0')
near <- function(x, y, tol = 1e-6) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(abs(x - y) <= tol))
}
# Fixed-event scenario, not a sample size solution. Assume second interim at 80%.
events <- 540 * c(.6, .8, 1)
near(events, c(324, 432, 540))
plan <- gsDesign(k = 3, test.type = 1, alpha = .025, sfu = sfLDOF,
                 n.I = events, maxn.IPlan = 540, delta = -log(.75) / 2)
near(plan$upper$bound, c(2.668630, 2.288719, 2.030702))
near(colSums(plan$upper$prob), c(.025, .910748))

# Exercise the shipped commands, including their argument and JSON interfaces.
path <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))
scripts <- file.path(dirname(normalizePath(path)), '..', 'scripts')
cli <- function(script, args, reject = FALSE) {
  cmd <- c('--vanilla', shQuote(file.path(scripts, script)), args)
  out <- suppressWarnings(system2(file.path(R.home('bin'), 'Rscript'), cmd,
                                  stdout = TRUE, stderr = if (reject) FALSE else ''))
  if (reject) {
    stopifnot(!is.null(attr(out, 'status')), !length(out))
    return(invisible(NULL))
  }
  stopifnot(is.null(attr(out, 'status')), length(out) == 1)
  jsonlite::fromJSON(out)
}
recalc <- function(observed, plan = '250,500', reject = FALSE) {
  cli('gsd_recalc.R', c(paste0('plan=', plan), paste0('observed=', observed),
                        'alpha=.025', 'spend=LDOF'), reject)
}
x_ia <- recalc('290')
fa <- recalc('290,540')
near(x_ia$looks$events, c(290, 500))
near(x_ia$looks$spending_time[1], .58)
stopifnot(identical(x_ia$looks$projected, c(FALSE, TRUE)), !any(fa$looks$projected))
near(fa$looks$events, c(290, 540))
near(fa$looks$spending_time[2], 1)
near(c(fa$ia_den, fa$fa_den, fa$corr_den), c(500, 540, 540))
u1_obs <- x_ia$looks$z[1]
u2_obs <- fa$looks$z[2]
near(c(u1_obs, u2_obs), c(2.72149, 1.98107), 5e-6)
near(fa$looks$z[1], u1_obs)
near(fa$sfupar, c(.003249371736 / .025, 1))
# Independently integrate the final first-crossing probability under H0.
rho <- sqrt(290 / 540)
p2 <- integrate(function(z) dnorm(z) * pnorm((rho*z - u2_obs) / sqrt(1 - rho^2)),
                -Inf, u1_obs, abs.tol = 1e-11)$value
spend <- c(pnorm(-u1_obs), p2)
near(spend, c(.003249372, .021750628))
near(sum(spend), .025)
near(fa$looks$p, spend)
near(fa$achieved_alpha, sum(spend))

# Vary observed final information without changing past spending times.
lock <- function(interims, final) {
  gsDesign(k = length(interims) + 1, test.type = 1, alpha = .025,
           n.I = c(interims, final), maxn.IPlan = final,
           sfu = sfLDOF, usTime = c(interims / 500, 1))$upper$bound
}
z <- vapply(c(460, 500, 540), function(d) lock(290, d), numeric(2))
near(z[1, ], rep(u1_obs, 3))
near(z[2, ], c(1.97438, 1.97797, 1.98107), 5e-6)
stopifnot(all(diff(z[2, ]) > 0))
near(lock(c(290, 370), 500)[2], 2.40051, 5e-6)
near(lock(c(290, 370), 540)[1:2], lock(c(290, 370), 500)[1:2])

near(recalc('290,460')$looks$z, z[, 1])
near(recalc('290,370,540', '250,400,500')$looks$z, lock(c(290, 370), 540))
recalc('500,540', reject = TRUE)
recalc('410', '250,400,500', reject = TRUE)

# Delayed-effect sensitivity at fixed PH boundaries and timing-only PH mode.
accrual <- c('rates=5,20', 'months=3,18', 'median=12', 'dropout=.001')
args <- c(accrual, 'events=120,240', 'hr=1,.7', 'cuts=3', 'alpha=.025')
a <- cli('gsd_ahr.R', c(args, 'spend=LDOF'))
near(a$looks$z, gsDesign(k = 2, test.type = 1, sfu = sfLDOF)$upper$bound)
near(a$looks$time, c(19.7649, 33.1562), .001)
near(c(a$ahr, a$power), c(.764805, .541161), 1e-5)
near(a$achieved_alpha, .025, 1e-4)
fixed <- cli('gsd_ahr.R', c(args, paste0('upper=', paste(a$looks$z, collapse = ','))))
near(fixed$power, a$power)
cli('gsd_ahr.R', c(args, 'upper=2,2'), reject = TRUE)
ph <- cli('gsd_ahr.R', c(accrual, 'events=240', 'hr=.7'))
near(ph$ahr, .7)
near(ph$looks$time, 33.80925, .001)
stopifnot(is.null(ph$power))

# Two-look inflation relative to the same design's fixed-sample information.
two_look <- gsDesign(k = 2, test.type = 4, alpha = .025, beta = .1, sfu = sfLDOF)
near(two_look$n.I[2] / two_look$n.fix, 1.03771, 5e-5)
efficacy_only <- gsDesign(k = 2, test.type = 1, alpha = .025, beta = .1, sfu = sfLDOF)
near(efficacy_only$n.I[2] / efficacy_only$n.fix, 1.00342, 5e-5)
one_look <- gsSurv(k = 1)
stopifnot(inherits(one_look, 'gsSurv'), length(one_look$n.I) == 1L)
