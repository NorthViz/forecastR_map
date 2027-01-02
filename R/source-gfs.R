# ---- NOAA GFS backend: NOMADS GRIB filter, AWS Open Data backup ----
# Primary source is the NOMADS GRIB filter, which subsets by variable,
# level and bounding box server-side. If NOMADS cannot be reached
# (network/TLS failure, common on some networks) or a field is
# missing there, the same GFS field is fetched from the AWS Open Data
# mirror (noaa-gfs-bdp-pds) using the .idx index and an HTTP range
# request for just the one GRIB message needed. The switch is
# announced in the progress messages and named in the map caption.

# Download resolution tiers. "medium" (0.5 degree) is the default: for
# a United States temperature field it downloads about a quarter of
# the bytes of "high" (0.25 degree) per forecast hour.
gfs_resolution_spec <- function(
  resolution = c("medium", "high", "low")) {
  resolution <- check_choice(
    resolution, c("medium", "high", "low"), "resolution")
  switch(
    resolution,
    low = list(
      name = "low", degrees = 1, code = "1p00",
      nomads_file = "pgrb2.1p00", filter = "filter_gfs_1p00.pl"),
    medium = list(
      name = "medium", degrees = 0.5, code = "0p50",
      nomads_file = "pgrb2full.0p50", filter = "filter_gfs_0p50.pl"),
    high = list(
      name = "high", degrees = 0.25, code = "0p25",
      nomads_file = "pgrb2.0p25", filter = "filter_gfs_0p25.pl"))
}

gfs_nomads_base <- function() {
  getOption(
    "forecastRmap.gfs_nomads_base", "https://nomads.ncep.noaa.gov")
}

gfs_aws_base <- function() {
  getOption(
    "forecastRmap.gfs_aws_base",
    "https://noaa-gfs-bdp-pds.s3.amazonaws.com")
}

# Session state: once a host proves unreachable, later fields in the
# same session skip it instead of failing one by one.
.gfs_state <- new.env(parent = emptyenv())
.gfs_state$nomads_down <- FALSE
.gfs_state$aws_down <- FALSE
.gfs_state$used_aws <- FALSE
.gfs_state$announced_aws <- FALSE

gfs_source_suffix <- function() {
  if (isTRUE(.gfs_state$used_aws)) {
    " via AWS Open Data (Plan B)"
  } else {
    " via NOMADS"
  }
}

gfs_url <- function(
  variable,
  level,
  forecast_hour,
  init,
  bbox,
  resolution = "medium") {
  spec <- gfs_resolution_spec(resolution)
  file <- sprintf(
    "gfs.t%02dz.%s.f%03d",
    as.integer(format(init, "%H", tz = "UTC")), spec$nomads_file,
    forecast_hour)
  dir <- sprintf(
    "%%2Fgfs.%s%%2F%02d%%2Fatmos",
    format(init, "%Y%m%d", tz = "UTC"),
    as.integer(format(init, "%H", tz = "UTC")))
  width <- bbox[["xmax"]] - bbox[["xmin"]]
  subset <- if (width >= 350) {
    ""
  } else {
    # NOMADS accepts negative longitudes; wrapping to 0-360 would
    # make leftlon > rightlon for regions crossing Greenwich
    # (e.g. France) and return an empty file.
    sprintf(
      "&subregion=&leftlon=%.2f&rightlon=%.2f&toplat=%.2f&bottomlat=%.2f",
      max(-180, bbox[["xmin"]] - 1), min(180, bbox[["xmax"]] + 1),
      min(90, bbox[["ymax"]] + 1), max(-90, bbox[["ymin"]] - 1))
  }
  sprintf(
    "%s/cgi-bin/%s?file=%s&var_%s=on&lev_%s=on%s&dir=%s",
    gfs_nomads_base(), spec$filter, file, variable, level, subset, dir)
}

gfs_aws_url <- function(
  forecast_hour,
  init,
  resolution = "medium") {
  spec <- gfs_resolution_spec(resolution)
  sprintf(
    "%s/gfs.%s/%02d/atmos/gfs.t%02dz.pgrb2.%s.f%03d",
    gfs_aws_base(), format(init, "%Y%m%d", tz = "UTC"),
    as.integer(format(init, "%H", tz = "UTC")),
    as.integer(format(init, "%H", tz = "UTC")), spec$code,
    forecast_hour)
}

# NOMADS level names ("2_m_above_ground") to .idx level strings
# ("2 m above ground"); soil layers ("0-0.1_m_below_ground") map the
# same way.
gfs_idx_level <- function(
  level) {
  gsub("_", " ", level, fixed = TRUE)
}

# Parse a GFS .idx index and locate the byte range of one field.
# Accumulation/average variables (APCP, DSWRF) carry several buckets;
# the shortest bucket ending at the forecast hour is chosen, matching
# the NOMADS first-layer behaviour. Returns list(offset, end) with
# end = NA for the last message in the file, or NULL if absent.
parse_gfs_idx <- function(
  lines,
  variable,
  level,
  forecast_hour) {
  fields <- strsplit(lines, ":", fixed = TRUE)
  offsets <- suppressWarnings(as.numeric(vapply(
    fields, function(x) if (length(x) >= 2) x[2] else NA_character_,
    character(1))))
  vars <- vapply(
    fields, function(x) if (length(x) >= 4) x[4] else "",
    character(1))
  levels <- vapply(
    fields, function(x) if (length(x) >= 5) x[5] else "",
    character(1))
  fcsts <- vapply(
    fields, function(x) if (length(x) >= 6) x[6] else "",
    character(1))
  rows <- which(vars == variable & levels == gfs_idx_level(level) &
                  is.finite(offsets))
  if (length(rows) == 0) {
    return(NULL)
  }
  # Bucket span in hours for "18-24 hour acc fcst" style labels;
  # instantaneous labels ("24 hour fcst", "anl") get span 0.
  span <- vapply(fcsts[rows], function(label) {
    m <- regmatches(
      label, regexec("^([0-9]+)-([0-9]+) hour (acc|ave) fcst$",
                     label))[[1]]
    if (length(m) == 4) {
      as.numeric(m[3]) - as.numeric(m[2])
    } else {
      m <- regmatches(
        label, regexec("^0-([0-9]+) day acc fcst$", label))[[1]]
      if (length(m) == 2) as.numeric(m[2]) * 24 else 0
    }
  }, numeric(1))
  # Prefer bucketed (acc/ave) entries with the shortest span; fall
  # back to the instantaneous entry.
  bucketed <- span > 0
  pick <- if (any(bucketed)) {
    rows[bucketed][which.min(span[bucketed])]
  } else {
    rows[1]
  }
  end <- if (pick < length(offsets) && is.finite(offsets[pick + 1])) {
    offsets[pick + 1] - 1
  } else {
    NA_real_
  }
  list(offset = offsets[pick], end = end)
}

gfs_field_nomads <- function(
  variable,
  level,
  forecast_hour,
  init,
  bbox,
  resolution) {
  url <- gfs_url(variable, level, forecast_hour, init, bbox, resolution)
  download_cached(
    url, "gfs", "grib2", min_size = 100,
    label = paste0("GFS ", variable, " f", forecast_hour))
}

gfs_field_aws <- function(
  variable,
  level,
  forecast_hour,
  init,
  resolution) {
  url <- gfs_aws_url(forecast_hour, init, resolution)
  idx_path <- download_cached(
    paste0(url, ".idx"), "gfs-aws", "idx", min_size = 1000,
    label = paste0("GFS index f", forecast_hour), quiet_tick = TRUE)
  located <- parse_gfs_idx(
    readLines(idx_path, warn = FALSE), variable, level, forecast_hour)
  if (is.null(located)) {
    stop(download_error(
      paste0("GFS ", variable, " f", forecast_hour), url,
      "variable/level not present in the AWS .idx index",
      kind = "not_found"))
  }
  range <- if (is.na(located$end)) {
    sprintf("%.0f-", located$offset)
  } else {
    sprintf("%.0f-%.0f", located$offset, located$end)
  }
  download_cached(
    url, "gfs-aws", "grib2", min_size = 100,
    label = paste0("GFS ", variable, " f", forecast_hour, " (AWS)"),
    range = range)
}

# One GFS field at one forecast hour, cropped to the region bbox.
# Tries NOMADS, then the AWS backup, then the same valid time from
# the previous cycle on both sources (a just-published cycle may not
# have every field yet).
gfs_field <- function(
  variable,
  level,
  forecast_hour,
  init,
  bbox,
  resolution = "medium") {
  attempts <- list(
    list(hour = forecast_hour, init = init),
    list(hour = forecast_hour + 6, init = init - 6 * 3600))
  errors <- list()
  for (attempt in attempts) {
    if (!.gfs_state$nomads_down) {
      path <- tryCatch(
        gfs_field_nomads(
          variable, level, attempt$hour, attempt$init, bbox,
          resolution),
        error = function(e) e)
      if (!inherits(path, "error")) {
        return(normalise_gfs(path, bbox))
      }
      errors[[length(errors) + 1]] <- path
      if (identical(path$kind, "network")) {
        .gfs_state$nomads_down <- TRUE
        progress_note(paste0(
          "NOMADS unreachable (network/TLS error); switching to the ",
          "AWS Open Data backup source (Plan B) for GFS fields."))
      }
    }
    if (!.gfs_state$aws_down) {
      path <- tryCatch(
        gfs_field_aws(
          variable, level, attempt$hour, attempt$init, resolution),
        error = function(e) e)
      if (!inherits(path, "error")) {
        .gfs_state$used_aws <- TRUE
        if (!.gfs_state$announced_aws) {
          .gfs_state$announced_aws <- TRUE
          progress_note(
            "GFS field obtained from AWS Open Data (Plan B).")
        }
        return(normalise_gfs(path, bbox))
      }
      errors[[length(errors) + 1]] <- path
      if (identical(path$kind, "network")) {
        .gfs_state$aws_down <- TRUE
      }
    }
  }
  kinds <- vapply(
    errors, function(e) if (is.null(e$kind)) "other" else e$kind,
    character(1))
  detail <- paste(
    vapply(errors, conditionMessage, character(1)), collapse = " | ")
  hint <- if (all(kinds == "network")) {
    paste0(
      " Both GFS sources (NOMADS and AWS Open Data) were ",
      "unreachable: this is a network connection problem, not a ",
      "date problem. Check the network/proxy, or retry later.")
  } else if (all(kinds == "not_found")) {
    paste0(
      " The field was not found on either source: the cycle may ",
      "not be published yet, or the date is outside the GFS valid ",
      "range (roughly the last 10 days to about 16 days ahead).")
  } else {
    " The servers may be temporarily unavailable; retry later."
  }
  stop(
    "Failed to download GFS ", variable, " f", forecast_hour, ". ",
    detail, hint, call. = FALSE)
}

normalise_gfs <- function(
  path,
  bbox) {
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
  convert = identity,
  resolution = "medium") {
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
    progress_add_total(length(ends))
    fields <- lapply(ends, function(hour) {
      convert(gfs_field(variable, level, hour, init, bbox, resolution))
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
  progress_add_total(length(hours))
  fields <- lapply(hours, function(hour) {
    convert(gfs_field(variable, level, hour, init, bbox, resolution))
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
