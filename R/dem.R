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
#' Inserts shaded relief below the data layer of a map returned by one
#' of the `map_*()` functions (including [map_custom()]).
#'
#' @details Hillshade is deliberately not an argument of the `map_*()`
#'   functions themselves, and is never added by default: adding it is
#'   an explicit second step, so casually testing an option can never
#'   freeze rendering on a large extent. The function reads the map's
#'   extent/projection metadata (`attr(plot, "forecastRmap")`), crops
#'   the DEM to the main panel extent, aggregates it to at most
#'   `max_cells` cells, computes slope/aspect shading (sun angle 40
#'   degrees, azimuth 315 degrees), inserts it as the bottom layer and
#'   makes the data layer above it semi-transparent so relief shows
#'   through. The DEM resolution actually used is reported in a
#'   message, e.g. "Hillshade DEM resolution: about 7.4 km".
#'
#'   By default the DEM is the WorldClim 2.1 elevation grid at
#'   5 arc-minutes (about 9 km), downloaded once and cached under
#'   `tools::R_user_dir("forecastRmap", "cache")`. For the United
#'   States preset the hillshade is added to the main (contiguous US)
#'   panel only; the Alaska/Hawaii insets keep the house style
#'   without relief. A plot without forecastRmap metadata (for
#'   example a plain ggplot) is an error.
#' @param plot A `ggplot` object returned by a forecastRmap `map_*()`
#'   function, e.g. `map_temperature()`.
#' @param max_cells Numeric scalar, maximum number of DEM cells used
#'   for shading. Default `1000000` (one million); smaller values
#'   render faster at coarser relief, e.g. `max_cells = 200000`.
#' @param dem `NULL` (default) downloads/caches the WorldClim DEM, or
#'   supply your own elevation data: a `terra` `SpatRaster` or a file
#'   path readable by `terra::rast()`, e.g. `dem = "srtm.tif"`. It
#'   must carry a CRS; a missing CRS is an error.
#' @param alpha Numeric scalar between 0 and 1, opacity of the data
#'   layer above the hillshade. Default `0.78`; lower values (e.g.
#'   `0.6`) show more relief, `1` hides it completely.
#' @return The same `ggplot` object with a hillshade layer inserted
#'   underneath the data layer and the metadata attribute preserved,
#'   so further ggplot2 overrides still work.
#' @seealso [map_temperature()], [map_custom()], [theme_forecast()].
#' @references Fick, S. E. and Hijmans, R. J. (2017). WorldClim 2: new
#'   1-km spatial resolution climate surfaces for global land areas.
#'   International Journal of Climatology, 37, 4302-4315,
#'   <https://doi.org/10.1002/joc.5086>. DEM data:
#'   <https://www.worldclim.org/data/worldclim21.html>.
#' @examples
#' # Offline example with a synthetic DEM:
#' grid <- expand.grid(lon = seq(-120, -70, by = 2),
#'                     lat = seq(26, 48, by = 2))
#' grid$value <- grid$lat
#' dem <- terra::rast(xmin = -125, xmax = -66, ymin = 24, ymax = 50,
#'                    resolution = 1, crs = "EPSG:4326")
#' terra::values(dem) <- seq_len(terra::ncell(dem)) %% 2000
#' p <- map_custom(grid, label = "Latitude",
#'                 region = c(xmin = -125, ymin = 24,
#'                            xmax = -66, ymax = 50))
#' add_hillshade(p, dem = dem)
#' \dontrun{
#' add_hillshade(map_temperature())
#' add_hillshade(map_precipitation(region = "CHN"), alpha = 0.65)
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
