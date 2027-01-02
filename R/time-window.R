# ---- date, cycle and time-zone resolution ----

# The map describes the 24-hour window starting at 00:00 on `date` in `tz`.
valid_window <- function(
  date,
  tz = "UTC") {
  date <- as_date_arg(date)
  if (!tz %in% OlsonNames()) {
    stop("`tz` must be a valid time zone name, e.g. \"UTC\" or ",
         "\"Asia/Shanghai\".", call. = FALSE)
  }
  start_local <- as.POSIXct(
    paste(format(date, "%Y-%m-%d"), "00:00:00"), tz = tz)
  start_utc <- as.POSIXct(
    format(start_local, tz = "UTC", usetz = FALSE), tz = "UTC")
  list(
    date = date,
    tz = tz,
    start = start_utc,
    end = start_utc + 24 * 3600)
}

# Pick the GFS initialisation time. `cycle = "auto"` takes the latest
# cycle that should already be published on NOMADS (about 6 hours after
# the cycle time) and that starts no later than the window start, so all
# forecast hours are non-negative. An explicit cycle is the cycle hour
# (0, 6, 12, 18 UTC) on the window-start date, stepped back a day if it
# would start after the window. `init_time` overrides both.
resolve_init <- function(
  window,
  cycle = "auto",
  init_time = NULL) {
  if (!is.null(init_time)) {
    init <- as.POSIXct(init_time, tz = "UTC")
    if (is.na(init)) {
      stop("`init_time` must be a POSIXct or a date-time string in UTC.",
           call. = FALSE)
    }
    return(init)
  }
  if (identical(cycle, "auto")) {
    now <- as.POSIXct(Sys.time(), tz = "UTC")
    published <- now - 6 * 3600
    # Latest 6-hour boundary at or before both limits.
    limit <- min(published, window$start)
    epoch <- as.numeric(limit)
    init_epoch <- floor(epoch / (6 * 3600)) * 6 * 3600
    init <- as.POSIXct(init_epoch, origin = "1970-01-01", tz = "UTC")
    # NOMADS keeps roughly the last 10 days of cycles.
    if (as.numeric(difftime(now, init, units = "days")) > 10) {
      stop(
        "No GFS cycle is available on NOMADS for ", window$date,
        ": the date is too far in the past. GFS maps cover roughly ",
        "the last 10 days to about 10 days ahead.",
        call. = FALSE)
    }
    if (as.numeric(difftime(window$end, init, units = "hours")) > 384) {
      stop(
        "Date ", window$date, " is beyond the GFS forecast range ",
        "(about 16 days from the latest cycle).",
        call. = FALSE)
    }
    return(init)
  }
  hour <- suppressWarnings(as.integer(cycle))
  if (is.na(hour) || !hour %in% c(0L, 6L, 12L, 18L)) {
    stop("`cycle` must be \"auto\" or one of 0, 6, 12, 18 (UTC).",
         call. = FALSE)
  }
  init <- as.POSIXct(
    paste(format(window$start, "%Y-%m-%d", tz = "UTC"),
          sprintf("%02d:00:00", hour)),
    tz = "UTC")
  if (init > window$start) {
    init <- init - 24 * 3600
  }
  init
}

window_label <- function(
  window) {
  sprintf(
    "%s 00:00 to %s 00:00 %s",
    format(window$date, "%Y-%m-%d"),
    format(window$date + 1, "%Y-%m-%d"),
    window$tz)
}
