# Shared by the two command-line entry points. No evaluation of input as R code.
read_args <- function(required, optional = character()) {
  args <- commandArgs(trailingOnly = TRUE)
  keys <- sub("=.*", "", args)
  if (any(!grepl("^[a-z]+=[^=]+$", args)) || anyDuplicated(keys) ||
      !all(required %in% keys) || !all(keys %in% c(required, optional))) {
    stop("Use unique key=value arguments. Required: ", paste(required, collapse = ", "),
         "; optional: ", paste(optional, collapse = ", "))
  }
  x <- as.list(setNames(sub("^[^=]+=", "", args), keys))
  for (key in setdiff(keys, "spend")) {
    v <- as.numeric(strsplit(x[[key]], ",", fixed = TRUE)[[1]])
    if (endsWith(x[[key]], ",") || !all(is.finite(v))) stop("Invalid number in ", key)
    x[[key]] <- v
  }
  if (!is.null(x$alpha)) stopifnot(length(x$alpha) == 1, x$alpha > 0, x$alpha < .5)
  x
}

check_events <- function(d) {
  if (!length(d) || any(d <= 0 | d != floor(d)) || any(diff(d) <= 0)) {
    stop("Cumulative events must be strictly increasing positive integers")
  }
}

# sfPoints takes cumulative fractions, not incremental probabilities. Append an
# exact 1: sfLDOF(alpha, 1)$spend / alpha can exceed 1 by roundoff.
spending_points <- function(x, interim_times) {
  sf <- switch(x$spend, LDOF = gsDesign::sfLDOF, LDPocock = gsDesign::sfLDPocock,
               HSD = gsDesign::sfHSD, stop("spend must be LDOF, LDPocock or HSD"))
  if (x$spend == "HSD") stopifnot(length(x$gamma) == 1) else stopifnot(is.null(x$gamma))
  if (!length(interim_times)) return(1)
  if (any(interim_times >= 1)) stop("Interim exhausts alpha; consult the trial statistician")
  points <- c(sf(x$alpha, interim_times, x$gamma)$spend / x$alpha, 1)
  stopifnot(all(diff(c(0, points)) > 0))
  points
}

upper_z <- function(d, alpha, points) {
  k <- length(d)
  if (k == 1) return(qnorm(alpha, lower.tail = FALSE))
  fit <- gsDesign::gsDesign(k = k, test.type = 1, alpha = alpha, n.I = d,
                            maxn.IPlan = d[k], sfu = gsDesign::sfPoints, sfupar = points)
  stopifnot(all(is.finite(fit$upper$bound)))
  fit$upper$bound
}

emit <- function(result) {
  cat(jsonlite::toJSON(result, auto_unbox = TRUE, digits = NA), "\n", sep = "")
}
