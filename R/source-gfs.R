# ---- NOAA GFS backend via the NOMADS GRIB filter ----

gfs_url <- function(
  variable,
  level,
  forecast_hour,
  init,
  bbox) {
  file <- sprintf(
    "gfs.t%02dz.pgrb2.0p25.f%03d",
    as.integer(format(init, "%H", tz = "UTC")), forecast_hour)
  dir <- sprintf(
    "%%2Fgfs.%s%%2F%02d%%2Fatmos",
    format(init, "%Y%m%d", tz = "UTC"),
    as.integer(format(init, "%H", tz = "UTC")))
  width <- bbox[["xmax"]] - bbox[["xmin"]]
  subset <- if (width >= 350) {
    ""
  } else {
    sprintf(
      "&subregion=&leftlon=%.2f&rightlon=%.2f&toplat=%.2f&bottomlat=%.2f",
      (bbox[["xmin"]] - 1) %% 360, (bbox[["xmax"]] + 1) %% 360,
      min(90, bbox[["ymax"]] + 1), max(-90, bbox[["ymin"]] - 1))
  }
  sprintf(
    paste0(
      "https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl?",
      "file=%s&var_%s=on&lev_%s=on%s&dir=%s"),
    file, variable, level, subset, dir)
}

# One GFS field at one forecast hour, cropped to the region bbox.
# Accumulation variables (APCP) carry several layers; the first is the
# shortest bucket ending at the forecast hour (6 h at 6-hourly steps).
gfs_field <- function(
  variable,
  level,
  forecast_hour,
  init,
  bbox) {
  url <- gfs_url(variable, level, forecast_hour, init, bbox)
  path <- tryCatch(
    download_cached(
      url, "gfs", "grib2", min_size = 100,
      label = paste0("GFS ", variable, " f", forecast_hour)),
    error = function(e) {
      # A just-published cycle may not have every field yet; the same
      # valid time from the previous cycle is the fallback.
      download_cached(
        gfs_url(variable, level, forecast_hour + 6,
                init - 6 * 3600, bbox),
        "gfs", "grib2", min_size = 100,
        label = paste0("GFS ", variable, " f", forecast_hour + 6,
                       " (previous cycle)"))
    })
  raster <- terra::rast(path)
  if (terra::nlyr(raster) > 1) {
    raster <- raster[[1]]
  }
  normalise_raster(raster, bbox)
}

available_hour <- function(
  hour) {
  hour <- round(hour)
  if (hour <= 120) {
    hour
  } else if (hour <= 240) {
    round(hour / 3) * 3
  } else {
    round(hour / 12) * 12
  }
}

# Daily aggregation over the 24-hour window.
# agg = "mean"/"max"/"min": instantaneous fields sampled every 3 hours.
# agg = "sum6": 6-hour accumulation buckets (APCP) summed with overlap
#   weights when the window is offset from the cycle grid.
# agg = "mean6": 6-hour mean flux fields (DSWRF, PEVPR) averaged with
#   overlap weights.
gfs_daily <- function(
  variable,
  level,
  window,
  init,
  bbox,
  agg = c("mean", "max", "min", "sum6", "mean6"),
  convert = identity) {
  agg <- match.arg(agg)
  if (agg %in% c("sum6", "mean6")) {
    start_h <- as.numeric(difftime(window$start, init, units = "hours"))
    end_h <- start_h + 24
    ends <- seq(ceiling((start_h + 0.001) / 6) * 6, end_h, by = 6)
    if (length(ends) == 0 || max(ends) < end_h - 0.001) {
      ends <- c(ends, max(ends, 0) + 6)
    }
    ends <- ends[ends >= 6]
    if (length(ends) == 0) {
      stop("The valid window starts before the GFS cycle; ",
           "choose an earlier `cycle` or `init_time`.", call. = FALSE)
    }
    weights <- pmin(ends, end_h) - pmax(ends - 6, start_h)
    weights <- weights / 6
    fields <- lapply(ends, function(hour) {
      convert(gfs_field(variable, level, hour, init, bbox))
    })
    stack <- terra::rast(fields)
    weighted <- stack * weights
    total <- terra::app(weighted, fun = sum, na.rm = TRUE)
    if (agg == "mean6") {
      total <- total / sum(weights)
    }
    return(total)
  }
  offsets <- seq(0, 21, by = 3)
  start_h <- as.numeric(difftime(window$start, init, units = "hours"))
  hours <- unique(vapply(
    start_h + offsets, available_hour, numeric(1)))
  if (any(hours < 0)) {
    stop("The valid window starts before the GFS cycle; ",
         "choose an earlier `cycle` or `init_time`.", call. = FALSE)
  }
  fields <- lapply(hours, function(hour) {
    convert(gfs_field(variable, level, hour, init, bbox))
  })
  stack <- terra::rast(fields)
  fun <- switch(agg, mean = mean, max = max, min = min)
  terra::app(stack, fun = fun, na.rm = TRUE)
}

# Temperature fields may arrive in kelvin (TSOIL) or Celsius (TMP, DPT
# are converted by GDAL); detect from the data instead of assuming.
to_celsius <- function(
  raster) {
  middle <- stats::median(terra::values(raster), na.rm = TRUE)
  if (is.finite(middle) && middle > 100) {
    raster - 273.15
  } else {
    raster
  }
}

soil_level <- function(
  layer) {
  check_choice(
    layer,
    c("0-10cm", "10-40cm", "40-100cm", "100-200cm"),
    "layer")
  switch(
    layer,
    "0-10cm" = "0-0.1_m_below_ground",
    "10-40cm" = "0.1-0.4_m_below_ground",
    "40-100cm" = "0.4-1_m_below_ground",
    "100-200cm" = "1-2_m_below_ground")
}
