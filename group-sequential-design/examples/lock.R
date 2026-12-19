# EDIT HERE: 1:1, one-sided efficacy only. Supply observed locks to date.
plan <- c(250, 500)
observed <- c(290, 540)            # c(290) for interim alone
alpha <- .025
spend <- "LDOF"                    # LDOF, LDPocock or HSD
gamma <- NULL                      # set for HSD only

# A copied script takes the original skill directory as its first argument.
root <- commandArgs(TRUE)[1]
if (is.na(root)) root <- dirname(dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value = TRUE)))))
source(file.path(root, "scripts", "lib", "run_cli.R"))
x <- run_cli(root, "gsd_recalc.R", plan = plan, observed = observed,
             alpha = alpha, spend = spend, gamma = gamma)
# Independent check via gsDesign's spending clock, not sfPoints.
d <- plan
d[seq_along(observed)] <- observed
k <- length(d)
sf <- switch(spend, LDOF = gsDesign::sfLDOF, LDPocock = gsDesign::sfLDPocock,
             HSD = gsDesign::sfHSD)
fit <- gsDesign::gsDesign(k = k, test.type = 1, alpha = alpha, sfu = sf,
    sfupar = gamma, n.I = d, maxn.IPlan = d[k], usTime = c(d[-k] / plan[k], 1))
stopifnot(max(abs(x$looks$z - fit$upper$bound)) < 1e-5,
          abs(x$achieved_alpha - alpha) < 1e-6)
cat(jsonlite::toJSON(x, auto_unbox = TRUE, digits = NA), "\n", sep = "")
