test_that("VPD and heat index calculations are sane", {
  # Saturated air has zero deficit; hot dry air has a large one.
  expect_equal(forecastRmap:::vapor_pressure_deficit(25, 100), 0)
  expect_gt(forecastRmap:::vapor_pressure_deficit(35, 20), 3)
  # Heat index exceeds air temperature in hot humid conditions.
  expect_gt(forecastRmap:::heat_index_c(35, 70), 45)
  expect_lt(forecastRmap:::heat_index_c(20, 50), 22)
})

test_that("time window follows the time zone", {
  utc <- forecastRmap:::valid_window("2027-01-03", "UTC")
  shanghai <- forecastRmap:::valid_window("2027-01-03", "Asia/Shanghai")
  expect_equal(
    as.numeric(difftime(utc$start, shanghai$start, units = "hours")), 8)
  expect_error(forecastRmap:::valid_window("2027-01-03", "Mars/Olympus"))
})

test_that("soil layers map to GFS levels with surface default", {
  expect_equal(forecastRmap:::soil_level("0-10cm"),
               "0-0.1_m_below_ground")
  expect_equal(forecastRmap:::soil_level("100-200cm"),
               "1-2_m_below_ground")
  expect_error(forecastRmap:::soil_level("5-15cm"))
})

test_that("add_hillshade inserts a layer under the data", {
  grid <- expand.grid(lon = seq(100, 120, by = 2),
                      lat = seq(25, 40, by = 2))
  grid$value <- grid$lon
  plot <- map_custom(grid, region = "CHN")
  dem <- terra::rast(
    nrows = 20, ncols = 20, xmin = 73, xmax = 136,
    ymin = 18, ymax = 54, crs = "EPSG:4326")
  terra::values(dem) <- seq(0, 4000, length.out = 400)
  shaded <- suppressMessages(add_hillshade(plot, dem = dem))
  expect_equal(length(shaded$layers), length(plot$layers) + 1)
  expect_error(add_hillshade(ggplot2::ggplot()), "map_")
})
