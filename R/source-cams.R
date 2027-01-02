# ---- CAMS backend via the Open-Meteo air-quality API ----
# Open-Meteo is a point API, so mapping samples a grid of points. Spacing
# adapts to the extent with a cap on the total number of points, and the
# spacing used is reported in the map caption.

cams_daily <- function(
  variable,
  window,
  bbox,
  agg = c("mean", "max"),
  max_points = 2500) {
  agg <- match.arg(agg)
  today <- as.Date(Sys.time(), tz = "UTC")
  if (window$date > today + 5) {
    stop(
      "Date ", window$date, " is beyond the CAMS forecast range ",
      "(about 5 days ahead).",
      call. = FALSE)
  }
  width <- bbox[["xmax"]] - bbox[["xmin"]]
  height <- bbox[["ymax"]] - bbox[["ymin"]]
  spacing <- max(0.25, sqrt(width * height / max_points))
  spacing <- round(spacing / 0.05) * 0.05
  lons <- seq(bbox[["xmin"]] + spacing / 2, bbox[["xmax"]], by = spacing)
  lats <- seq(bbox[["ymin"]] + spacing / 2, bbox[["ymax"]], by = spacing)
  grid <- expand.grid(lon = lons, lat = lats)
  start_date <- format(window$start, "%Y-%m-%d", tz = "UTC")
  end_date <- format(window$end, "%Y-%m-%d", tz = "UTC")

  values <- numeric(nrow(grid))
  batches <- split(seq_len(nrow(grid)),
                   ceiling(seq_len(nrow(grid)) / 100))
  progress_note(sprintf(
    "Source: CAMS via Open-Meteo (%s), %.2f\u00b0 point sampling, %d points in %d batch(es).",
    variable, spacing, nrow(grid), length(batches)))
  progress_add_total(length(batches))
  for (batch in batches) {
    Sys.sleep(0.5)
    url <- sprintf(
      paste0(
        "https://air-quality-api.open-meteo.com/v1/air-quality?",
        "latitude=%s&longitude=%s&hourly=%s",
        "&start_date=%s&end_date=%s&timezone=UTC"),
      paste(sprintf("%.4f", grid$lat[batch]), collapse = ","),
      paste(sprintf("%.4f", grid$lon[batch]), collapse = ","),
      variable, start_date, end_date)
    path <- download_cached(
      url, "cams", "json", min_size = 100,
      label = paste0("CAMS ", variable))
    response <- jsonlite::fromJSON(path, simplifyVector = TRUE)
    if (!is.null(response$error)) {
      stop("Open-Meteo CAMS request failed: ", response$reason,
           call. = FALSE)
    }
    # Multi-location responses simplify to a data frame whose hourly
    # columns are lists; single-location responses nest hourly directly.
    locations <- if (is.data.frame(response) &&
                     is.data.frame(response$hourly) &&
                     is.list(response$hourly$time)) {
      lapply(seq_len(nrow(response)), function(i) {
        list(hourly = list(
          time = response$hourly$time[[i]],
          values = response$hourly[[variable]][[i]]))
      })
    } else {
      list(list(hourly = list(
        time = response$hourly$time,
        values = response$hourly[[variable]])))
    }
    for (i in seq_along(batch)) {
      hourly <- locations[[i]]$hourly
      times <- as.POSIXct(
        hourly$time, format = "%Y-%m-%dT%H:%M", tz = "UTC")
      series <- hourly$values
      inside <- times >= window$start & times < window$end &
        !is.na(series)
      values[batch[i]] <- if (any(inside)) {
        if (agg == "mean") mean(series[inside]) else max(series[inside])
      } else {
        NA_real_
      }
    }
  }
  if (all(is.na(values))) {
    stop(
      "CAMS returned no ", variable, " values for ", window$date,
      " in this region.",
      call. = FALSE)
  }
  raster <- terra::rast(
    nrows = length(lats), ncols = length(lons),
    xmin = bbox[["xmin"]], xmax = bbox[["xmin"]] + spacing * length(lons),
    ymin = bbox[["ymin"]], ymax = bbox[["ymin"]] + spacing * length(lats),
    crs = "EPSG:4326")
  # expand.grid varies lon fastest; raster cells fill row-wise from top.
  terra::values(raster) <- values[order(-grid$lat, grid$lon)]
  list(raster = raster, spacing = spacing)
}
