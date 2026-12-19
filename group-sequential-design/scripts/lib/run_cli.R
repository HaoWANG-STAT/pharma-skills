# Run a bundled CLI from an example without evaluating input as R or shell code.
run_cli <- function(root, script, ...) {
  params <- list(...)
  params <- params[lengths(params) > 0]
  args <- paste0(names(params), "=", vapply(params, paste, "", collapse = ","))
  cmd <- c("--vanilla", shQuote(file.path(root, "scripts", script)), shQuote(args))
  out <- system2(file.path(R.home("bin"), "Rscript"), cmd, stdout = TRUE, stderr = "")
  if (!is.null(attr(out, "status")) || length(out) != 1) stop(script, " failed")
  jsonlite::fromJSON(out)
}
