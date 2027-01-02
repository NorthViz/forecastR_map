# ---- cache and downloads ----

cache_dir <- function(
  subdir = NULL) {
  base <- tools::R_user_dir("forecastRmap", "cache")
  dir <- if (is.null(subdir)) base else file.path(base, subdir)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  dir
}

cache_key <- function(
  text) {
  # Small stable hash (djb2) for cache file names; not cryptographic.
  bytes <- charToRaw(enc2utf8(text))
  hash <- 5381
  for (b in as.integer(bytes)) {
    hash <- (hash * 33 + b) %% 2147483647
  }
  sprintf("%08x", as.integer(hash))
}

download_cached <- function(
  url,
  subdir,
  ext,
  min_size = 2000,
  label = "data") {
  path <- file.path(
    cache_dir(subdir),
    paste0(cache_key(url), ".", ext))
  if (file.exists(path) && file.info(path)$size >= min_size) {
    return(path)
  }
  tmp <- paste0(path, ".tmp")
  status <- NULL
  for (attempt in 1:5) {
    handle <- curl::new_handle()
    if (file.exists(tmp) && file.info(tmp)$size > 0) {
      curl::handle_setopt(
        handle, resume_from_large = file.info(tmp)$size)
    }
    status <- tryCatch(
      curl::curl_download(url, tmp, quiet = TRUE, handle = handle,
                          mode = "ab"),
      error = function(e) e)
    if (!inherits(status, "error") && file.exists(tmp) &&
        file.info(tmp)$size >= min_size && valid_download(tmp, ext)) {
      break
    }
    if (inherits(status, "error") &&
        grepl("HTTP error 404", conditionMessage(status))) {
      break
    }
    if (attempt < 5) {
      Sys.sleep(3 * attempt)
    }
  }
  if (inherits(status, "error") || !file.exists(tmp) ||
      file.info(tmp)$size < min_size || !valid_download(tmp, ext)) {
    unlink(tmp)
    detail <- if (inherits(status, "error")) {
      conditionMessage(status)
    } else {
      "empty or truncated response"
    }
    stop(
      "Failed to download ", label, " from ", substr(url, 1, 160), " (", detail, "). ",
      "The requested date may be outside the source's valid range, ",
      "or the server may be temporarily unavailable.",
      call. = FALSE)
  }
  file.rename(tmp, path)
  path
}

# A constant field (e.g. night-time DSWRF = 0) is a valid GRIB2 file of
# only a few hundred bytes, so check the magic bytes, not just size.
valid_download <- function(
  path,
  ext) {
  if (ext != "grib2") {
    return(TRUE)
  }
  con <- file(path, "rb")
  on.exit(close(con))
  identical(rawToChar(readBin(con, "raw", 4)), "GRIB")
}

# ---- validation helpers ----

check_choice <- function(
  value,
  choices,
  arg) {
  if (length(value) != 1 || !value %in% choices) {
    stop(
      "`", arg, "` must be one of: ",
      paste0('"', choices, '"', collapse = ", "), ".",
      call. = FALSE)
  }
  value
}

as_date_arg <- function(
  date) {
  out <- tryCatch(as.Date(date), error = function(e) NULL)
  if (is.null(out) || length(out) != 1 || is.na(out)) {
    stop("`date` must be a single date, e.g. \"2027-01-03\".",
         call. = FALSE)
  }
  out
}

# ---- raster helpers ----

# Normalise a raster to longitude/latitude in -180..180 and crop to bbox.
normalise_raster <- function(
  raster,
  bbox = NULL) {
  if (terra::crs(raster) == "") {
    terra::crs(raster) <- "EPSG:4326"
  }
  if (!terra::is.lonlat(raster)) {
    raster <- terra::project(raster, "EPSG:4326")
  }
  ext <- terra::ext(raster)
  if (ext$xmax - ext$xmin >= 350 && ext$xmin >= 0) {
    raster <- terra::rotate(raster)
  } else if (!is.null(bbox)) {
    # Downloaded subsets may use 0-360 longitudes for a region written
    # in -180-180 (or vice versa); pick the shift overlapping the bbox.
    overlap <- function(dx) {
      width <- min(ext$xmax + dx, bbox[["xmax"]]) -
        max(ext$xmin + dx, bbox[["xmin"]])
      height <- min(ext$ymax, bbox[["ymax"]]) -
        max(ext$ymin, bbox[["ymin"]])
      max(width, 0) * max(height, 0)
    }
    shifts <- c(0, -360, 360)
    best <- shifts[which.max(vapply(shifts, overlap, numeric(1)))]
    if (best != 0) {
      raster <- terra::shift(raster, dx = best)
    }
  }
  if (!is.null(bbox)) {
    target <- terra::ext(bbox[["xmin"]], bbox[["xmax"]],
                         bbox[["ymin"]], bbox[["ymax"]])
    raster <- tryCatch(
      terra::crop(raster, target, snap = "out"),
      error = function(e) raster)
  }
  raster
}

cap_cells <- function(
  raster,
  max_cells = 2000000) {
  cells <- terra::ncell(raster)
  if (cells <= max_cells) {
    return(raster)
  }
  factor <- ceiling(sqrt(cells / max_cells))
  terra::aggregate(raster, fact = factor, fun = "mean", na.rm = TRUE)
}

# ---- derived quantities ----

vapor_pressure_deficit <- function(
  temp_c,
  rh_percent) {
  saturation <- 0.6108 * exp(17.27 * temp_c / (temp_c + 237.3))
  saturation * (1 - rh_percent / 100)
}

heat_index_c <- function(
  temp_c,
  rh_percent) {
  temp_f <- temp_c * 9 / 5 + 32
  simple <- 0.5 * (temp_f + 61 + (temp_f - 68) * 1.2 + rh_percent * 0.094)
  hi <- ifelse(
    (simple + temp_f) / 2 < 80,
    simple,
    -42.379 + 2.04901523 * temp_f + 10.14333127 * rh_percent -
      0.22475541 * temp_f * rh_percent - 0.00683783 * temp_f^2 -
      0.05481717 * rh_percent^2 + 0.00122874 * temp_f^2 * rh_percent +
      0.00085282 * temp_f * rh_percent^2 -
      0.00000199 * temp_f^2 * rh_percent^2)
  low_rh <- rh_percent < 13 & temp_f >= 80 & temp_f <= 112
  hi <- hi - ifelse(
    low_rh,
    ((13 - rh_percent) / 4) * sqrt((17 - abs(temp_f - 95)) / 17),
    0)
  high_rh <- rh_percent > 85 & temp_f >= 80 & temp_f <= 87
  hi <- hi + ifelse(
    high_rh, ((rh_percent - 85) / 10) * ((87 - temp_f) / 5), 0)
  (hi - 32) * 5 / 9
}

# Raster versions using terra arithmetic (vectorised, no per-cell R loop).
vpd_raster <- function(
  temp_c,
  rh_percent) {
  saturation <- 0.6108 * exp(17.27 * temp_c / (temp_c + 237.3))
  saturation * (1 - rh_percent / 100)
}

heat_index_raster <- function(
  temp_c,
  rh_percent) {
  temp_f <- temp_c * 9 / 5 + 32
  simple <- 0.5 * (temp_f + 61 + (temp_f - 68) * 1.2 + rh_percent * 0.094)
  full <- -42.379 + 2.04901523 * temp_f + 10.14333127 * rh_percent -
    0.22475541 * temp_f * rh_percent - 0.00683783 * temp_f^2 -
    0.05481717 * rh_percent^2 + 0.00122874 * temp_f^2 * rh_percent +
    0.00085282 * temp_f * rh_percent^2 -
    0.00000199 * temp_f^2 * rh_percent^2
  hi <- terra::ifel((simple + temp_f) / 2 < 80, simple, full)
  low <- rh_percent < 13 & temp_f >= 80 & temp_f <= 112
  hi <- hi - terra::ifel(
    low,
    ((13 - rh_percent) / 4) * sqrt((17 - abs(temp_f - 95)) / 17),
    0)
  high <- rh_percent > 85 & temp_f >= 80 & temp_f <= 87
  hi <- hi + terra::ifel(
    high, ((rh_percent - 85) / 10) * ((87 - temp_f) / 5), 0)
  (hi - 32) * 5 / 9
}
