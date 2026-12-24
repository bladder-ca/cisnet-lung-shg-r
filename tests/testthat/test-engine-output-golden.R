.golden_run <- function(yob, legacy) {
  shg <- new(SHGInterface)
  shg$input_data_folder <- system.file("extdata", "2018", package = "SmokingHistoryGenerator")
  shg$rng_strategy <- "RngStream"
  shg$legacy_rng_streams <- legacy
  shg$num_threads <- 1
  shg$number_of_segments <- 1
  shg$runSimFromFixedValues(1000, 0, 0, yob)
}

test_that("legacy RngStream output is unchanged from stored golden results", {
  skip_on_cran()
  data_folder <- system.file("extdata", "2018", package = "SmokingHistoryGenerator")
  skip_if_not(nzchar(data_folder) && dir.exists(data_folder))

  # Generated with the bundled 2018 inputs, default seed, one segment and one thread,
  # using the pre-7.1 shared streams. Performance work on the engine must leave these
  # results bit-identical, and legacy_rng_streams = TRUE must keep reproducing them.
  # Ages at death were regenerated for engine 6.8.0 (mortality by smoking category).
  golden <- readRDS(test_path("fixtures", "engine-output-golden.rds"))

  expect_identical(.golden_run(1950, TRUE), golden$cohort_1950)
  expect_identical(.golden_run(2010, TRUE), golden$cohort_2010)
})

test_that("per-person (CRN) RngStream output is unchanged from stored golden results", {
  skip_on_cran()
  data_folder <- system.file("extdata", "2018", package = "SmokingHistoryGenerator")
  skip_if_not(nzchar(data_folder) && dir.exists(data_folder))

  # Same settings with the default per-person substreams (legacy_rng_streams = FALSE).
  golden <- readRDS(test_path("fixtures", "engine-output-golden-crn.rds"))

  expect_identical(.golden_run(1950, FALSE), golden$cohort_1950)
  expect_identical(.golden_run(2010, FALSE), golden$cohort_2010)
})
