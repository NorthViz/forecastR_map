test_that("CHN merges Taiwan, Hong Kong and Macao", {
  region <- forecastRmap:::resolve_region("CHN")
  expect_equal(region$label, "China")
  # Taiwan extends the merged extent south-east of the mainland-only box.
  expect_lt(region$bbox[["ymin"]], 21)
  expect_gt(region$bbox[["xmax"]], 121)
  expect_false(is.null(region$admin1))
})

test_that("USA preset and global resolve", {
  usa <- forecastRmap:::resolve_region("USA")
  expect_equal(usa$preset, "usa")
  global <- forecastRmap:::resolve_region("global")
  expect_equal(global$preset, "global")
  expect_equal(unname(global$bbox[["xmin"]]), -180)
})

test_that("bbox and continent resolve, bad region errors", {
  box <- forecastRmap:::resolve_region(
    c(xmin = 70, ymin = 15, xmax = 140, ymax = 55))
  expect_equal(unname(box$bbox[["xmax"]]), 140)
  europe <- forecastRmap:::resolve_region("Europe")
  expect_equal(europe$label, "Europe")
  expect_error(forecastRmap:::resolve_region("Atlantis"), "not found")
  expect_error(forecastRmap:::resolve_region(c(1, 2, 3)), "bounding box")
})
