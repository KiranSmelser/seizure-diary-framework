# Optional slower check. Compare all CSV outputs across two fresh runs.
source("run_analysis.R")
run <- function() {
  folder <- run_analysis("example_data", mode = "demo", output = tempfile())
  files <- list.files(folder, pattern = "[.]csv$", full.names = TRUE)
  setNames(unname(tools::md5sum(files)), basename(files))
}
first <- run()
second <- run()
stopifnot(length(first) > 0, identical(first, second))
message(length(first), " CSV files matched across two demo runs.")
