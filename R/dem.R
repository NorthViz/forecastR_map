# ---- DEM hillshade, added only as a deliberate second step ----

dem_raster <- function(
  dem = NULL) {
  if (!is.null(dem)) {
    raster <- if (inherits(dem, "SpatRaster")) {
      dem
    } else {
      terra::rast(dem)
    }
    if (terra::crs(raster) == "") {
      stop("The supplied DEM has no CRS.", call. = FALSE)
    }
    return(normalise_raster(raster))
  }
  # WorldClim 2.1 elevation, 5 arc-minutes (about 9 km), cached once.
  url <- paste0(
    "https://geodata.ucdavis.edu/climate/worldclim/2_1/base/",
    "wc2.1_5m_elev.zip")
  zip <- download_cached(url, "dem", "zip", min_size = 100000,
                         label = "WorldClim DEM")
  dir <- file.path(cache_dir("dem"), "wc2.1_5m_elev")
  tif <- file.path(dir, "wc2.1_5m_elev.tif")
  if (!file.exists(tif)) {
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    utils::unzip(zip, exdir = dir)
  }
  normalise_raster(terra::rast(tif))
}

#' Add a DEM hillshade underneath a finished forecast map
#'
#' Inserts shaded relief below the data layer of a map returned by one of
#' the `map_*()` functions. Hillshade is deliberately not an argument of
#' the `map_*()` functions themselves: adding it is an explicit second
#' step, so casually testing an option can never freeze rendering on a
#' large extent. The DEM is cropped to the map extent and aggregated to
#' at most `max_cells` cells before shading, and the resolution used is
#' reported in a message.
#'
#' For the US preset layout the hillshade is added to the main
#' (contiguous US) panel; the Alaska and Hawaii insets keep the house
#' style without relief.
#'
#' @param plot A ggplot object returned by a `map_*()` function.
#' @param max_cells Maximum number of DEM cells used for shading.
#' @param dem Optional user DEM: a `terra` SpatRaster or a file path.
#'   By default a cached WorldClim 2.1 5 arc-minute elevation grid is
#'   downloaded once.
#' @param alpha Opacity of the data layer above the hillshade.
#' @return The plot with a hillshade layer inserted underneath.
#' @examples
#' \dontrun{
#' add_hillshade(map_temperature())
#' }
#' @export
add_hillshade <- function(
  plot,
  max_cells = 1000000,
  dem = NULL,
  alpha = 0.78) {
  meta <- attr(plot, "forecastRmap")
  if (is.null(meta) || is.null(meta$bbox) || is.null(meta$crs)) {
    stop(
      "`plot` must be a map returned by a forecastRmap `map_*()` ",
      "function (its extent metadata is needed).",
      call. = FALSE)
  }
  bbox <- meta$bbox
  elevation <- terra::crop(
    dem_raster(dem),
    terra::ext(bbox[["xmin"]], bbox[["xmax"]],
               bbox[["ymin"]], bbox[["ymax"]]),
    snap = "out")
  cells <- terra::ncell(elevation)
  if (cells > max_cells) {
    factor <- ceiling(sqrt(cells / max_cells))
    elevation <- terra::aggregate(
      elevation, fact = factor, fun = "mean", na.rm = TRUE)
  }
  resolution_km <- terra::res(elevation)[1] * 111 *
    cos(mean(c(bbox[["ymin"]], bbox[["ymax"]])) * pi / 180)
  message(sprintf(
    "Hillshade DEM resolution: about %.1f km (%d cells).",
    resolution_km, terra::ncell(elevation)))
  slope <- terra::terrain(elevation, "slope", unit = "radians")
  aspect <- terra::terrain(elevation, "aspect", unit = "radians")
  shade <- terra::shade(slope, aspect, angle = 40, direction = 315)
  shade <- terra::project(shade, meta$crs, method = "bilinear")
  frame <- as.data.frame(shade, xy = TRUE, na.rm = FALSE)
  names(frame)[3] <- "shade"
  shade_value <- pmin(pmax(frame$shade, 0), 1) * 0.9 + 0.05
  frame$fill <- NA_character_
  frame$fill[!is.na(shade_value)] <- grDevices::grey(
    shade_value[!is.na(shade_value)])
  layer <- ggplot2::geom_raster(
    data = frame,
    ggplot2::aes(x = .data$x, y = .data$y),
    fill = frame$fill, alpha = 0.7, na.rm = TRUE)
  plot$layers <- c(list(layer), plot$layers)
  # Let the relief show through the data layer above it.
  if (length(plot$layers) >= 2) {
    plot$layers[[2]]$aes_params$alpha <- alpha
  }
  attr(plot, "forecastRmap") <- meta
  plot
}
