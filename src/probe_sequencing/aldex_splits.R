# Each request names the private directory prepared by aldex.compare.
bridge <- commandArgs(trailingOnly = TRUE)[5]
input <- file("stdin", open = "r")
home <- getwd()
repeat {
  path <- readLines(input, n = 1, warn = FALSE)
  if (!length(path)) break
  status <- tryCatch({
    setwd(path)
    sys.source(bridge, envir = new.env(parent = globalenv()))
    "OK"
  }, error = function(e) "FAILED", finally = setwd(home))
  cat("\nPROBE_SPLIT_", status, "\n", sep = "")
  flush(stdout())
}
close(input)
