# ---- user-supplied local data ----
# Accepted: terra SpatRaster, sf polygons/points, a data frame with
# lon/lat/value columns, or a local file path. CRS must be present for
# raster/vector input; a missing CRS is an error, never a guess.

coerce_local_data <- function(
  data,
  bbox = NULL) {
  raster <- NULL
  if (inherits(data, "SpatRaster")) {
    if (terra::crs(data) == "") {
      stop(
        "The supplied raster has no CRS. Set one first, e.g. ",
        "terra::crs(x) <- \"EPSG:4326\".",
        call. = FALSE)
    }
    raster <- data
  } else if (inherits(data, c("sf", "sfc"))) {
    if (is.na(sf::st_crs(data))) {
      stop(
        "The supplied sf object has no CRS. Set one first, e.g. ",
        "sf::st_crs(x) <- \"EPSG:4326\".",
        call. = FALSE)
    }
    raster <- sf_to_raster(sf::st_as_sf(data))
  } else if (is.data.frame(data)) {
    raster <- frame_to_raster(data)
  } else if (is.character(data) && length(data) == 1) {
    if (!file.exists(data)) {
      stop("Local data file not found: ", data, call. = FALSE)
    }
    ext <- tolower(tools::file_ext(data))
    if (ext %in% c("tif", "tiff", "nc", "grd", "grib", "grib2", "img")) {
      raster <- terra::rast(data)
      if (terra::crs(raster) == "") {
        stop(
          "The file ", data, " has no CRS. Assign one before mapping.",
          call. = FALSE)
      }
    } else if (ext %in% c("geojson", "json", "shp", "gpkg")) {
      vector <- sf::read_sf(data)
      if (is.na(sf::st_crs(vector))) {
        stop(
          "The file ", data, " has no CRS. Assign one before mapping.",
          call. = FALSE)
      }
      raster <- sf_to_raster(vector)
    } else if (ext == "csv") {
      raster <- frame_to_raster(utils::read.csv(data))
    } else {
      stop(
        "Unsupported local data file type: .", ext,
        ". Use GeoTIFF, NetCDF, GRIB, GeoJSON, shapefile, GeoPackage ",
        "or CSV with lon/lat/value columns.",
        call. = FALSE)
    }
  } else {
    stop(
      "`data` must be a SpatRaster, an sf object, a data frame with ",
      "lon/lat/value columns, or a local file path.",
      call. = FALSE)
  }
  normalise_raster(raster, bbox)
}

value_column <- function(
  frame) {
  if ("value" %in% names(frame)) {
    return("value")
  }
  numeric_cols <- names(frame)[vapply(frame, is.numeric, logical(1))]
  numeric_cols <- setdiff(numeric_cols, c("lon", "lat", "longitude",
                                          "latitude", "x", "y"))
  if (length(numeric_cols) == 0) {
    stop("No numeric value column found in the supplied data.",
         call. = FALSE)
  }
  numeric_cols[1]
}

sf_to_raster <- function(
  vector) {
  vector <- sf::st_transform(vector, "EPSG:4326")
  column <- value_column(sf::st_drop_geometry(vector))
  box <- sf::st_bbox(vector)
  span <- max(box[["xmax"]] - box[["xmin"]],
              box[["ymax"]] - box[["ymin"]])
  resolution <- max(span / 500, 0.001)
  template <- terra::rast(
    xmin = box[["xmin"]], xmax = box[["xmax"]],
    ymin = box[["ymin"]], ymax = box[["ymax"]],
    resolution = resolution, crs = "EPSG:4326")
  terra::rasterize(terra::vect(vector), template, field = column)
}

frame_to_raster <- function(
  frame) {
  lon_col <- intersect(c("lon", "longitude", "x"), names(frame))[1]
  lat_col <- intersect(c("lat", "latitude", "y"), names(frame))[1]
  if (is.na(lon_col) || is.na(lat_col)) {
    stop(
      "A data frame `data` needs lon/lat (or longitude/latitude) ",
      "columns plus a value column.",
      call. = FALSE)
  }
  column <- value_column(frame)
  points <- data.frame(
    lon = frame[[lon_col]], lat = frame[[lat_col]],
    value = frame[[column]])
  points <- points[stats::complete.cases(points), ]
  raster <- tryCatch(
    terra::rast(points, type = "xyz", crs = "EPSG:4326"),
    error = function(e) NULL)
  if (!is.null(raster) && terra::ncell(raster) > 1) {
    return(raster)
  }
  vector <- sf::st_as_sf(
    points, coords = c("lon", "lat"), crs = "EPSG:4326")
  sf_to_raster(vector)
}
