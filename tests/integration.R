# Run after source("run_example.R") or pass a full output directory.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "output/example/demo"
get_table <- function(name) {
  x <- read.csv(file.path(out, paste0(name, ".csv")))
  stopifnot(all(x$run_mode == basename(out)))
  x
}
b <- get_table("burden_all_assignments")
stopifnot(nrow(b) == 18, length(unique(b$pam_k3)) == 3)
p <- get_table("classification_participants")
stopifnot(nrow(p) == 162, all(abs(rowSums(p[grep("^prob_cluster_", names(p))]) - 1) < 1e-7))
stopifnot(nrow(get_table("classification_performance")) == 9)
s <- get_table("changes_all_segments")
stopifnot(all(tapply(s$observed_days, s$patient_id, sum) == 183), max(s$segment_id) > 1)
stopifnot(nrow(get_table("simulation_reference")) == 3, nrow(get_table("sensitivity_1_segments")) > 0)
r <- get_table("daily_recurrence")
stopifnot(nrow(r) == 72, all(is.na(r$q_value[r$observed_seizure_events == 0])))
stopifnot(nrow(get_table("daily_lags")) == 18*90, nrow(get_table("daily_episodicity")) == 18*3*3)
stopifnot(all(file.exists(file.path(out, paste0(c("classification","lags","segments","burden","recurrence","variation","episodicity"),".pdf")))))
events <- read.csv("example_data/diary.csv")
for (type in c("Focal","Tonic-clonic")) {
  labels <- get_table(paste0("burden_", make.names(type), "_assignments"))
  stopifnot(setequal(labels$patient_id, events$patient_id[events$type %in% type]))
}
message("Synthetic integration checks passed.")
