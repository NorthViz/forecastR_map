# ---- NASA GFWED backend: Canadian Fire Weather Index System ----
# Daily NetCDF files from the NASA NCCS dataportal, no account needed.
# GEOS-5 version: 0.25 degree, near-real-time plus experimental forecasts.
# MERRA-2 version: 0.5 x 2/3 degree, 1981 to present, about 2 months
# latency. Both are calculated from 12:00 local time weather, so the
# package time zone does not re-aggregate them.

gfwed_urls <- function(
  date,
  source) {
  stamp <- format(date, "%Y%m%d")
  year <- format(date, "%Y")
  base <- "https://portal.nccs.nasa.gov/datashare/GlobalFWI/v2.0"
  if (source == "geos5") {
    analysis <- sprintf(
      "%s/fwiCalcs.GEOS-5/Default/GEOS-5/%s/FWI.GEOS-5.Daily.Default.%s.nc",
      base, year, stamp)
    # Experimental 8-day forecasts, initialised at 00 UTC:
    # fwiCalcs.GEOS5/Default/GEOS-5/YYYY/YYYYMMDD00/
    #   FWI.GEOS-5.Daily.Default.YYYYMMDD00.yyyymmdd.nc
    today <- as.Date(Sys.time(), tz = "UTC")
    inits <- today - 0:1
    forecasts <- sprintf(
      paste0(
        "%s/fwiCalcs.GEOS5/Default/GEOS-5/%s/%s00/",
        "FWI.GEOS-5.Daily.Default.%s00.%s.nc"),
      base, format(inits, "%Y"), format(inits, "%Y%m%d"),
      format(inits, "%Y%m%d"), stamp)
    if (date >= today) c(forecasts, analysis) else c(analysis, forecasts)
  } else {
    c(
      sprintf(
        "%s/fwiCalcs.MERRA2/Default/MERRA2/%s/FWI.MERRA2.Daily.Default.%s.nc",
        base, year, stamp),
      sprintf(
        paste0(
          "%s/fwiCalcs.MERRA2/Default/MERRA-2/%s/",
          "FWI.MERRA-2.Daily.Default.%s.nc"),
        base, year, stamp))
  }
}

gfwed_daily <- function(
  index,
  date,
  bbox,
  source = c("auto", "geos5", "merra2")) {
  source <- match.arg(source)
  today <- as.Date(Sys.time(), tz = "UTC")
  if (date > today + 8) {
    stop(
      "Date ", date, " is beyond the GFWED experimental forecast ",
      "range (about 7-8 days ahead).",
      call. = FALSE)
  }
  attempts <- if (source == "auto") {
    if (date >= today - 60) "geos5" else "merra2"
  } else {
    source
  }
  progress_note(sprintf(
    "Source: NASA GFWED %s for %s (local-noon based daily value).",
    toupper(index), format(date, "%Y-%m-%d")))
  progress_add_total(1)
  last_error <- NULL
  for (attempt in attempts) {
    for (url in gfwed_urls(date, attempt)) {
      result <- tryCatch({
        path <- download_cached(
          url, "gfwed", "nc", min_size = 10000,
          label = paste0("GFWED ", attempt, " ", date))
        raster <- terra::rast(path)
        layer <- match(toupper(index), toupper(names(raster)))
        if (is.na(layer)) {
          layer <- grep(
            toupper(index), toupper(names(raster)), fixed = TRUE)[1]
        }
        if (is.na(layer)) {
          stop("Variable ", toupper(index), " not found in GFWED file; ",
               "layers are: ", paste(names(raster), collapse = ", "))
        }
        list(
          raster = normalise_raster(raster[[layer]], bbox),
          source = attempt)
      }, error = function(e) e)
      if (!inherits(result, "error")) {
        return(result)
      }
      last_error <- result
    }
  }
  stop(
    "Could not obtain GFWED ", toupper(index), " for ", date, ": ",
    conditionMessage(last_error),
    " GEOS-5 daily files appear with a latency of about 1-2 days, ",
    "so today/tomorrow may not be published yet; MERRA-2 lags about ",
    "2 months.",
    call. = FALSE)
}
