# Entirely artificial daily process. Run from the project root.
set.seed(91203)
id <- sprintf("SYN%03d", 1:18)
group <- rep(1:3, each = 6)
diary <- lapply(seq_along(id), function(i) {
  day <- 1:183
  rate <- c(0.014, 0.24, 1.85)[group[i]] * runif(1, .85, 1.15)
  if (i %in% c(9, 15)) rate <- rate * ifelse(day <= 90, .08, 2)
  if (i %in% c(8, 14)) rate <- rate * (1 + .97 * cos(2*pi*day/14))
  counts <- rnbinom(length(day), mu = rate, size = 3)
  if (i == 1) counts[] <- 0
  if (i == 10) counts[day %% 35 < 4] <- 3
  index <- rep(day, pmax(counts, 1))
  n <- length(index)
  event <- counts[index] > 0
  data.frame(patient_id = id[i], date = as.Date("2040-01-08") + index,
    count = as.integer(event),
    time = ifelse(event, sprintf("%02d:%02d:%02d", sample(0:23,n,TRUE),
                  sample(0:59,n,TRUE), sample(0:59,n,TRUE)), NA),
    type = ifelse(event, sample(c("Focal","Tonic-clonic"),n,TRUE), NA),
    duration = ifelse(event, sample(5:150,n,TRUE), NA),
    during_sleep = ifelse(event, sample(c("yes","no",NA),n,TRUE), NA))
})
predictors <- data.frame(patient_id = id, onset_months = sample(1:72,18),
  baseline_score = round(rnorm(18, group, 1),2), age_years = sample(8:30,18),
  genetic_group = sample(c("A","B"),18,TRUE))
predictors$baseline_score[3] <- NA
write.csv(do.call(rbind, diary), "example_data/diary.csv", row.names = FALSE, na = "")
write.csv(predictors, "example_data/predictors.csv", row.names = FALSE, na = "")
