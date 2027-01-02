test_that("resolution tiers map to GFS products", {
  medium <- forecastRmap:::gfs_resolution_spec("medium")
  expect_equal(medium$degrees, 0.5)
  expect_equal(medium$code, "0p50")
  expect_equal(medium$nomads_file, "pgrb2full.0p50")
  high <- forecastRmap:::gfs_resolution_spec("high")
  expect_equal(high$degrees, 0.25)
  expect_equal(high$nomads_file, "pgrb2.0p25")
  low <- forecastRmap:::gfs_resolution_spec("low")
  expect_equal(low$degrees, 1)
  expect_error(forecastRmap:::gfs_resolution_spec("ultra"))
  # Default of every GFS map function is the moderate tier.
  expect_equal(
    eval(formals(map_temperature)$resolution)[1], "medium")
})

test_that("NOMADS and AWS URLs carry the resolution product", {
  init <- as.POSIXct("2027-01-02 00:00:00", tz = "UTC")
  bbox <- c(xmin = -125, ymin = 24, xmax = -66, ymax = 50)
  url <- forecastRmap:::gfs_url(
    "TMP", "2_m_above_ground", 24, init, bbox, "medium")
  expect_match(url, "filter_gfs_0p50.pl", fixed = TRUE)
  expect_match(url, "gfs.t00z.pgrb2full.0p50.f024", fixed = TRUE)
  aws <- forecastRmap:::gfs_aws_url(24, init, "high")
  expect_equal(
    aws,
    paste0(
      "https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.20270102/00/",
      "atmos/gfs.t00z.pgrb2.0p25.f024"))
})

test_that("idx parsing locates fields and shortest buckets", {
  idx <- c(
    "1:0:d=2027010200:HGT:surface:24 hour fcst:",
    "2:1000:d=2027010200:TMP:2 m above ground:24 hour fcst:",
    "3:2500:d=2027010200:APCP:surface:0-1 day acc fcst:",
    "4:4000:d=2027010200:APCP:surface:18-24 hour acc fcst:",
    "5:4600:d=2027010200:DSWRF:surface:18-24 hour ave fcst:",
    "6:5200:d=2027010200:SOILW:0-0.1 m below ground:24 hour fcst:")
  tmp <- forecastRmap:::parse_gfs_idx(
    idx, "TMP", "2_m_above_ground", 24)
  expect_equal(tmp$offset, 1000)
  expect_equal(tmp$end, 2499)
  apcp <- forecastRmap:::parse_gfs_idx(idx, "APCP", "surface", 24)
  expect_equal(apcp$offset, 4000)
  expect_equal(apcp$end, 4599)
  soil <- forecastRmap:::parse_gfs_idx(
    idx, "SOILW", "0-0.1_m_below_ground", 24)
  expect_equal(soil$offset, 5200)
  expect_true(is.na(soil$end))
  expect_null(forecastRmap:::parse_gfs_idx(
    idx, "PEVPR", "surface", 24))
})

test_that("download errors classify network vs not found", {
  expect_equal(
    forecastRmap:::classify_download_error(
      "SSL connect error [nomads.ncep.noaa.gov]: TLS connect error"),
    "network")
  expect_equal(
    forecastRmap:::classify_download_error("Could not resolve host"),
    "network")
  expect_equal(
    forecastRmap:::classify_download_error("HTTP error 404"),
    "not_found")
  expect_equal(
    forecastRmap:::classify_download_error("something else"), "other")
})

test_that("progress can be silenced by argument and option", {
  expect_true(forecastRmap:::progress_enabled(TRUE))
  expect_false(forecastRmap:::progress_enabled(FALSE))
  old <- options(forecastRmap.progress = FALSE)
  on.exit(options(old))
  expect_false(forecastRmap:::progress_enabled(TRUE))
})
