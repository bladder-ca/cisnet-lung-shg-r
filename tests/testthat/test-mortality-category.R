# The mortality lookup must read the column of the person's smoking category at the current age
# (at cessation for former smokers). Each test sets one column of the mortality table to 1 at age 50
# and everything else to 0, so only persons for whom that cell is read can die, and only at age 50.

mc_data <- system.file("extdata", "2018", package = "SmokingHistoryGenerator")
mc_values <- c(3, 10, 20, 30, 40, 60) # cigarettes per day of categories 1 to 6

# Folder with the bundled smoking inputs. With five categories, the sixth is added to the fifth.
mc_folder <- function(cpd_categories = 6) {
  folder <- tempfile("mortality_category_")
  dir.create(folder)
  file.copy(list.files(file.path(mc_data, "smok"), full.names = TRUE), folder)
  if (cpd_categories == 5) {
    cpd <- utils::read.csv(file.path(folder, "cpd.csv"))
    cpd$CAT5 <- cpd$CAT5 + cpd$CAT6
    cpd$CAT6 <- NULL
    utils::write.csv(cpd, file.path(folder, "cpd.csv"), row.names = FALSE, quote = FALSE)
  }
  folder
}

# Mortality file with probability 1 in `column` ("NS" or "CS_CAT1", ...) at age 50, and 0 elsewhere
mc_write_mortality <- function(folder, column, categories = 6) {
  mortality <- utils::read.csv(file.path(mc_data, "mort", "acm.csv"))
  columns <- c("NS", paste0("CS_CAT", 1:6))
  mortality[columns] <- 0
  mortality[mortality$AGE == 50, column] <- 1
  if (categories == 5) mortality$CS_CAT6 <- NULL
  utils::write.csv(mortality, file.path(folder, "mortality.csv"), row.names = FALSE, quote = FALSE)
}

mc_run <- function(folder, n = 20000, rng = "RngStream", legacy = FALSE) {
  shg <- new(SHGInterface)
  shg$input_data_folder <- folder
  shg$initiation_filename <- "initiation.csv"
  shg$cessation_filename <- "cessation.csv"
  shg$cpd_filename <- "cpd.csv"
  shg$mortality_filename <- "mortality.csv"
  shg$rng_strategy <- rng
  if (legacy) shg$legacy_rng_streams <- TRUE
  shg$num_threads <- 1
  shg$number_of_segments <- if (rng == "MersenneTwister") 1 else 4
  out <- NULL
  utils::capture.output(out <- shg$runSimFromFixedValues(n, 0, 0, 1950))
  out
}

# Category at age 50, or at cessation for those who stopped by then; 0 before initiation and in never smokers
mc_category <- function(d) {
  start <- d$smoking_initiation_age
  stop_age <- ifelse(d$smoking_cessation_age >= 0, pmin(d$smoking_cessation_age, 50), 50)
  smoker <- start >= 0 & start <= 50
  category <- integer(nrow(d))
  cpd <- strsplit(d$cigarettes_per_day[smoker], ",")
  value <- mapply(function(x, i) as.numeric(x[i]), cpd, stop_age[smoker] - start[smoker] + 1)
  category[smoker] <- match(value, mc_values)
  category
}

mc_expect_column_read <- function(d, k) {
  category <- mc_category(d)
  current <- category > 0 & (d$smoking_cessation_age < 0 | d$smoking_cessation_age > 50)
  died <- d$age_at_death >= 0
  expect_false(anyNA(category))
  expect_gt(sum(current & category == k), 0)
  # Deaths are at age 50 and in category k only, and all current smokers of category k die
  expect_true(all(d$age_at_death[died] == 50))
  expect_true(all(category[died] == k))
  expect_true(all(died[current & category == k]))
}

test_that("each category of smokers dies at the probabilities of its own column and age", {
  skip_on_cran()
  folder <- mc_folder()
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  for (k in 1:6) {
    mc_write_mortality(folder, paste0("CS_CAT", k))
    mc_expect_column_read(mc_run(folder), k)
  }
})

test_that("the category is used with every random number strategy", {
  skip_on_cran()
  folder <- mc_folder()
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  mc_write_mortality(folder, "CS_CAT3")
  mc_expect_column_read(mc_run(folder, rng = "RngStream", legacy = TRUE), 3)
  mc_expect_column_read(mc_run(folder, rng = "MersenneTwister"), 3)
  mc_expect_column_read(mc_run(folder, rng = "Xoshiro256"), 3)
})

test_that("inputs with five smoking categories are read correctly", {
  skip_on_cran()
  folder <- mc_folder(cpd_categories = 5)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  for (k in c(1, 5)) {
    mc_write_mortality(folder, paste0("CS_CAT", k), categories = 5)
    mc_expect_column_read(mc_run(folder), k)
  }
})

test_that("mortality and CPD files with different numbers of categories are an error", {
  folder <- mc_folder()
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  mc_write_mortality(folder, "CS_CAT1", categories = 5)
  expect_error(suppressWarnings(mc_run(folder, n = 10)))

  folder5 <- mc_folder(cpd_categories = 5)
  on.exit(unlink(folder5, recursive = TRUE), add = TRUE)
  mc_write_mortality(folder5, "CS_CAT1", categories = 6)
  expect_error(suppressWarnings(mc_run(folder5, n = 10)))
})

test_that("mortality tables that end after age 99 use the last category", {
  skip_on_cran()
  folder <- mc_folder()
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  mc_write_mortality(folder, "CS_CAT1")
  mortality <- utils::read.csv(file.path(folder, "mortality.csv"))
  columns <- c("NS", paste0("CS_CAT", 1:6))
  mortality[columns] <- 0
  older <- do.call(rbind, lapply(100:110, function(age) transform(mortality[mortality$AGE == 99, ], AGE = age)))
  older[older$AGE == 110, "CS_CAT3"] <- 1
  utils::write.csv(rbind(mortality, older), file.path(folder, "mortality.csv"), row.names = FALSE, quote = FALSE)
  d <- mc_run(folder)
  never_stop <- d$smoking_initiation_age >= 0 & d$smoking_cessation_age < 0
  last <- vapply(strsplit(d$cigarettes_per_day[never_stop], ","), function(x) as.numeric(x[length(x)]), 0)
  expect_gt(sum(last == 20), 0)
  expect_identical(d$age_at_death[never_stop] == 110, last == 20)
})
