# Run from the r/ folder: Rscript tests/testthat.R
testthat::test_dir("tests/testthat", stop_on_failure = TRUE)
