make_grid <- function() {
  grid <- expand.grid(lon = seq(100, 120, by = 2),
                      lat = seq(25, 40, by = 2))
  grid$value <- grid$lon + grid$lat
  grid
}

test_that("map_custom draws local data frame as ggplot", {
  plot <- map_custom(make_grid(), label = "Index", region = "CHN")
  expect_s3_class(plot, "ggplot")
  expect_equal(attr(plot, "forecastRmap")$source, "User data")
})

test_that("ggplot2 overrides replace scale, guides, theme, labs", {
  plot <- map_custom(make_grid(), label = "Index", region = "CHN",
                     legend = "continuous") +
    ggplot2::scale_fill_viridis_c(name = "Mine") +
    ggplot2::guides(fill = ggplot2::guide_colourbar(title = "Mine")) +
    ggplot2::theme(legend.position = "top") +
    ggplot2::labs(title = "My title")
  built <- ggplot2::ggplot_build(plot)
  expect_equal(built$plot$labels$title, "My title")
  expect_equal(plot$theme$legend.position, "top")
})

test_that("map function with local data uses fixed scale and data_only", {
  raster <- terra::rast(
    nrows = 10, ncols = 10, xmin = 100, xmax = 120,
    ymin = 25, ymax = 40, crs = "EPSG:4326")
  terra::values(raster) <- seq(0, 30, length.out = 100)
  plot <- map_temperature(data = raster, region = "CHN")
  expect_s3_class(plot, "ggplot")
  only <- map_temperature(data = raster, region = "CHN",
                          data_only = TRUE)
  expect_s4_class(only, "SpatRaster")
})

test_that("missing CRS is an error, not a guess", {
  raster <- terra::rast(nrows = 2, ncols = 2)
  terra::values(raster) <- 1:4
  terra::crs(raster) <- ""
  expect_error(map_temperature(data = raster, region = "CHN"), "no CRS")
})

test_that("continuous legend differs from discrete", {
  discrete <- map_custom(make_grid(), region = "CHN")
  continuous <- map_custom(make_grid(), region = "CHN",
                           legend = "continuous")
  expect_false(identical(
    class(discrete$scales$scales[[1]]),
    class(continuous$scales$scales[[1]])))
})

test_that("USA preset tolerates local data without Alaska/Hawaii", {
  raster <- terra::rast(
    nrows = 13, ncols = 30, xmin = -125, xmax = -66,
    ymin = 24, ymax = 50, crs = "EPSG:4326")
  terra::values(raster) <- 20
  plot <- map_temperature(data = raster, region = "USA")
  expect_s3_class(plot, "ggplot")
})
