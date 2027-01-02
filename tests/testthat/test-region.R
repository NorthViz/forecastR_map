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

test_that("FRA/FR/NOR/NO resolve despite -99 ISO fields", {
  for (code in c("FRA", "FR", "France")) {
    region <- forecastRmap:::resolve_region(code)
    expect_equal(region$label, "France")
  }
  for (code in c("NOR", "NO", "Norway")) {
    region <- forecastRmap:::resolve_region(code)
    expect_equal(region$label, "Norway")
  }
})

test_that("state/province regions resolve by name, code and Chinese", {
  california <- forecastRmap:::resolve_region("California")
  expect_equal(
    california$label, "California, United States of America")
  expect_lt(california$bbox[["xmin"]], -120)
  expect_equal(
    forecastRmap:::resolve_region("US-CA")$label, california$label)
  shandong <- forecastRmap:::resolve_region("Shandong")
  expect_equal(shandong$label, "Shandong, China")
  expect_equal(
    forecastRmap:::resolve_region("CN-SD")$label, shandong$label)
  expect_equal(
    forecastRmap:::resolve_region("山东")$label, shandong$label)
  expect_equal(
    forecastRmap:::resolve_region("山东省")$label, shandong$label)
})

test_that("country match wins over admin-1, ambiguity errors", {
  expect_equal(forecastRmap:::resolve_region("CA")$label, "Canada")
  expect_equal(forecastRmap:::resolve_region("Georgia")$label, "Georgia")
  # SD is Sudan's alpha-2 code, so the country wins over postal codes.
  expect_equal(forecastRmap:::resolve_region("SD")$label, "Sudan")
  # WA is the postal code of several admin-1 units and no country.
  expect_error(forecastRmap:::resolve_region("WA"), "ambiguous")
  expect_error(
    forecastRmap:::resolve_region("Western"), "ambiguous")
})

test_that("France extent frames metropolitan France, not Guiana", {
  region <- forecastRmap:::resolve_region("FRA")
  expect_gt(region$bbox[["xmin"]], -10)
  expect_lt(region$bbox[["xmax"]], 15)
  expect_gt(region$bbox[["ymin"]], 38)
  expect_lt(region$bbox[["ymax"]], 54)
})
