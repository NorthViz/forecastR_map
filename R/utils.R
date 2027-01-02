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

# ---- download progress ----
# A progress session spans one map call: a header message naming the
# region and valid window, a bar ticking once per downloaded (or
# cached) file, and a closing summary. Controlled by the `progress`
# argument of the map functions and the `forecastRmap.progress`
# option; no extra dependency beyond utils::txtProgressBar.

.progress <- new.env(parent = emptyenv())
.progress$active <- FALSE
.progress$enabled <- FALSE
.progress$total <- 0
.progress$done <- 0
.progress$downloaded <- 0
.progress$cached <- 0
.progress$bar <- NULL

progress_enabled <- function(
  progress = TRUE) {
  isTRUE(progress) && isTRUE(getOption("forecastRmap.progress", TRUE))
}

progress_begin <- function(
  enabled,
  header = NULL) {
  .progress$active <- TRUE
  .progress$enabled <- isTRUE(enabled)
  .progress$total <- 0
  .progress$done <- 0
  .progress$downloaded <- 0
  .progress$cached <- 0
  .progress$bar <- NULL
  if (.progress$enabled && !is.null(header)) {
    message(header)
  }
  invisible(NULL)
}

progress_add_total <- function(
  n) {
  if (!.progress$active || n <= 0) {
    return(invisible(NULL))
  }
  .progress$total <- .progress$total + n
  if (.progress$enabled) {
    if (!is.null(.progress$bar)) {
      close(.progress$bar)
    }
    .progress$bar <- utils::txtProgressBar(
      min = 0, max = .progress$total, initial = .progress$done,
      style = 3, file = stderr())
  }
  invisible(NULL)
}

progress_tick <- function(
  cached = FALSE) {
  if (!.progress$active) {
    return(invisible(NULL))
  }
  .progress$done <- .progress$done + 1
  if (cached) {
    .progress$cached <- .progress$cached + 1
  } else {
    .progress$downloaded <- .progress$downloaded + 1
  }
  if (.progress$enabled && !is.null(.progress$bar)) {
    utils::setTxtProgressBar(
      .progress$bar, min(.progress$done, .progress$total))
  }
  invisible(NULL)
}

progress_note <- function(
  text) {
  if (.progress$active && .progress$enabled) {
    message(text)
  }
  invisible(NULL)
}

progress_end <- function() {
  if (!.progress$active) {
    return(invisible(NULL))
  }
  if (!is.null(.progress$bar)) {
    close(.progress$bar)
    .progress$bar <- NULL
  }
  if (.progress$enabled && .progress$done > 0) {
    message(sprintf(
      "Done: %d file(s) downloaded, %d from cache.",
      .progress$downloaded, .progress$cached))
  }
  .progress$active <- FALSE
  invisible(NULL)
}

# Classify a curl failure so callers can tell a network problem (TLS
# reset, DNS, connect timeout: retrying the same host is pointless,
# switch source) from a missing file (HTTP 404: date/cycle not
# published) and from other errors.
classify_download_error <- function(
  detail) {
  if (grepl("HTTP error 404|HTTP/[^ ]* 404", detail)) {
    "not_found"
  } else if (grepl(
    paste0(
      "SSL|TLS|Could not resolve|Failed to connect|Connection refused|",
      "Connection reset|Connection timed out|timed out|Timeout|",
      "Empty reply|Recv failure|Send failure|Network is unreachable|",
      "Couldn't connect|unable to connect"),
    detail, ignore.case = TRUE)) {
    "network"
  } else {
    "other"
  }
}

download_error <- function(
  label,
  url,
  detail,
  kind = classify_download_error(detail)) {
  structure(
    list(
      message = sprintf(
        "Failed to download %s from %s (%s).",
        label, substr(url, 1, 160), detail),
      call = NULL, kind = kind, url = url, label = label,
      detail = detail),
    class = c("forecastRmap_download_error", "error", "condition"))
}

download_cached <- function(
  url,
  subdir,
  ext,
  min_size = 2000,
  label = "data",
  range = NULL,
  quiet_tick = FALSE) {
  key_text <- if (is.null(range)) url else paste0(url, "#", range)
  path <- file.path(
    cache_dir(subdir),
    paste0(cache_key(key_text), ".", ext))
  if (file.exists(path) && file.info(path)$size >= min_size) {
    if (!quiet_tick) {
      progress_tick(cached = TRUE)
    }
    return(path)
  }
  tmp <- paste0(path, ".tmp")
  status <- NULL
  # Network failures fail fast: the caller switches to the backup
  # source instead of burning half a minute retrying a dead host.
  max_attempts <- 3
  for (attempt in seq_len(max_attempts)) {
    handle <- curl::new_handle(connecttimeout = 20)
    if (!is.null(range)) {
      curl::handle_setopt(handle, range = range)
      unlink(tmp)
    } else if (file.exists(tmp) && file.info(tmp)$size > 0) {
      curl::handle_setopt(
        handle, resume_from_large = file.info(tmp)$size)
    }
    status <- tryCatch(
      curl::curl_download(
        url, tmp, quiet = TRUE, handle = handle,
        mode = if (is.null(range)) "ab" else "wb"),
      error = function(e) e)
    if (!inherits(status, "error") && file.exists(tmp) &&
        file.info(tmp)$size >= min_size && valid_download(tmp, ext)) {
      break
    }
    if (inherits(status, "error")) {
      kind <- classify_download_error(conditionMessage(status))
      if (kind %in% c("network", "not_found")) {
        break
      }
    } else {
      # HTTP success but empty/invalid body (e.g. NOMADS subset with
      # no overlap): retrying the same URL will not help.
      break
    }
    if (attempt < max_attempts) {
      Sys.sleep(2 * attempt)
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
    stop(download_error(label, url, detail))
  }
  file.rename(tmp, path)
  if (!quiet_tick) {
    progress_tick(cached = FALSE)
  }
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
  if (!suppressWarnings(terra::is.lonlat(raster))) {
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
