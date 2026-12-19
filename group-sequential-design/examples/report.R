# EDIT HERE: one-sided PH at fixed cumulative events; positive Z favors treatment.
events <- c(180, 300, 420)
hr <- .72
ratio <- 1
alpha <- .025
spend <- gsDesign::sfLDOF

k <- length(events)
stopifnot(k >= 2, all(events == floor(events)), all(diff(c(0, events)) > 0),
          hr > 0, hr < 1, ratio > 0)
x <- gsDesign::gsDesign(k = k, test.type = 1, n.I = events, maxn.IPlan = events[k],
    delta = -log(hr) * sqrt(ratio) / (1 + ratio), alpha = alpha, sfu = spend)
# Use the design object for full precision, not rounded display values.
z <- x$upper$bound
out <- data.frame(look = seq_len(k), events = events, z = z,
    hr_at_bound = gsDesign::gsHR(z, seq_len(k), x, ratio = ratio),
    nominal_p = pnorm(-z), alpha_spent = cumsum(x$upper$prob[, 1]),
    cumulative_power = cumsum(x$upper$prob[, 2]))
s <- gsDesign::gsBoundSummary(x, digits = 8)
stopifnot(sum(s$Value == "Z") == k, max(abs(s$Efficacy[s$Value == "Z"] - z)) < 1e-6,
          abs(out$alpha_spent[k] - alpha) < 1e-6,
          abs(tail(s$Efficacy, 1) - out$cumulative_power[k]) < 1e-6)
print(out, digits = 5, row.names = FALSE)
cat(jsonlite::toJSON(list(looks = out), digits = NA), "\n", sep = "")
