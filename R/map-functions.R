# ---- exported map functions, one per variable family ----

# Shared plumbing: resolve region/time, obtain the raster (download or
# local data), then hand it to the plotting engine.
run_map <- function(
  spec_key,
  fetch,
  region,
  date,
  tz,
  cycle,
  init_time,
  legend,
  breaks,
  limits,
  transform,
  buffer,
  clip,
  crs,
  data,
  data_only,
  title,
  subtitle,
  caption,
  title_suffix = "",
  classified = NULL,
  arrows_uv = NULL) {
  check_choice(legend, c("discrete", "continuous"), "legend")
  check_choice(clip, c("none", "region"), "clip")
  spec <- indicator_scales[[spec_key]]
  region_obj <- resolve_region(region, buffer = buffer, crs = crs)
  window <- valid_window(date, tz)
  source_label <- "User data"
  cycle_label <- NULL
  if (!is.null(data)) {
    raster <- coerce_local_data(data, region_obj$bbox)
    if (terra::nlyr(raster) > 1) {
      raster <- raster[[1]]
    }
  } else {
    fetched <- fetch(region_obj, window, cycle, init_time)
    raster <- fetched$raster
    source_label <- fetched$source
    cycle_label <- fetched$cycle
    if (!is.null(fetched$classified)) {
      classified <- fetched$classified
    }
    if (!is.null(fetched$arrows_uv)) {
      arrows_uv <- fetched$arrows_uv
    }
  }
  if (data_only) {
    attr(raster, "forecastRmap") <- list(
      indicator = spec_key, region = region_obj$label,
      date = window$date, tz = tz, source = source_label,
      cycle = cycle_label)
    return(raster)
  }
  if (is.null(title)) {
    title <- paste0(spec$title, title_suffix)
  }
  if (is.null(subtitle)) {
    subtitle <- if (!is.null(data)) {
      region_obj$label
    } else {
      paste0(region_obj$label, " | ", window_label(window))
    }
  }
  if (is.null(caption)) {
    caption <- paste0(
      "Source: ", source_label,
      if (!is.null(cycle_label)) paste0(" | ", cycle_label) else "",
      " | Boundaries: Natural Earth")
  }
  build_map(
    raster, region_obj, spec,
    legend = legend, breaks = breaks, limits = limits,
    transform = transform, classified = classified,
    arrows_uv = arrows_uv, clip = clip,
    title = title, subtitle = subtitle, caption = caption,
    meta = list(
      indicator = spec_key, date = window$date, tz = tz,
      source = source_label, cycle = cycle_label))
}

gfs_fetch <- function(
  variable,
  level,
  agg,
  convert = identity,
  source_label = "NOAA GFS 0.25\u00b0 forecast") {
  function(region_obj, window, cycle, init_time) {
    init <- resolve_init(window, cycle, init_time)
    list(
      raster = gfs_daily(
        variable, level, window, init, region_obj$bbox,
        agg = agg, convert = convert),
      source = source_label,
      cycle = sprintf(
        "GFS cycle %s UTC", format(init, "%Y-%m-%d %H", tz = "UTC")))
  }
}

#' Map 24-hour precipitation total
#'
#' Daily precipitation total (APCP) from the NOAA GFS forecast, classified
#' into rain, sleet and snow by the daily mean 2 m temperature when
#' `classified = TRUE` (the default). With `legend = "continuous"` the
#' amount is drawn as a smooth gradient instead; the classified form is
#' discrete only, because its colours encode phase as well as amount.
#'
#' @details Definition: total precipitation (rain plus melted snow) over
#'   the 24-hour window, in mm (1 kg/m\eqn{^2} = 1 mm). Source variable:
#'   GFS `APCP` at the surface, summed from 6-hour accumulation buckets
#'   with overlap weights when the window is offset from the cycle grid.
#'   Phase classes use daily mean 2 m temperature: snow at or below
#'   0 \eqn{^\circ}C, sleet between 0 and 2 \eqn{^\circ}C, rain above
#'   2 \eqn{^\circ}C. This is a model forecast field, not observed
#'   precipitation; small totals (below about 0.1 mm) are not meaningful.
#' @inheritParams map_temperature
#' @param classified Classify into rain/sleet/snow (default) or draw the
#'   amount only.
#' @return A ggplot object, or a `terra` SpatRaster if `data_only = TRUE`.
#' @references NOAA Global Forecast System (GFS),
#'   \url{https://www.nco.ncep.noaa.gov/pmb/products/gfs/}.
#' @examples
#' \dontrun{
#' map_precipitation()
#' map_precipitation(region = "CHN", tz = "Asia/Shanghai")
#' map_precipitation(region = "global", legend = "continuous")
#' }
#' @export
map_precipitation <- function(
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  classified = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  legend <- match.arg(legend)
  clip <- match.arg(clip)
  fetch <- function(region_obj, window, cycle, init_time) {
    init <- resolve_init(window, cycle, init_time)
    amount <- gfs_daily(
      "APCP", "surface", window, init, region_obj$bbox, agg = "sum6")
    amount[amount < 0.1] <- NA
    out <- list(
      raster = amount,
      source = "NOAA GFS 0.25\u00b0 forecast (APCP)",
      cycle = sprintf(
        "GFS cycle %s UTC", format(init, "%Y-%m-%d %H", tz = "UTC")))
    if (classified && legend == "discrete") {
      temp <- gfs_daily(
        "TMP", "2_m_above_ground", window, init, region_obj$bbox,
        agg = "mean", convert = to_celsius)
      temp <- terra::resample(temp, amount, method = "bilinear")
      bins <- indicator_scales$precipitation$breaks
      amount_bin <- terra::classify(
        amount, cbind(bins[-length(bins)], bins[-1],
                      seq_len(length(bins) - 1)),
        others = length(bins) - 1)
      phase <- terra::classify(
        temp, matrix(c(-Inf, 0, 2, 0, 2, 1, 2, Inf, 0),
                     ncol = 3, byrow = TRUE))
      # Code = phase * n_bins + bin; phases: 0 rain, 1 sleet, 2 snow.
      n_bins <- length(bins) - 1
      out$raster <- phase * n_bins + amount_bin
      labels <- sprintf(
        "%s-%s", format(bins[-length(bins)]), format(bins[-1]))
      out$classified <- list(
        levels = c(paste("Rain", labels), paste("Sleet", labels),
                   paste("Snow", labels)),
        colours = c(
          bin_colours(bins, c("#deebf7", "#3182bd", "#08306b"), "sqrt"),
          bin_colours(bins, c("#fee6ce", "#fd8d3c", "#a63603"), "sqrt"),
          bin_colours(bins, c("#f7f7f7", "#bdbdbd", "#525252"), "sqrt")))
    }
    out
  }
  run_map(
    "precipitation", fetch, region, date, tz, cycle, init_time,
    legend, breaks, limits, transform, buffer, clip, crs, data,
    data_only, title, subtitle, caption)
}

#' Map air temperature at 2 m
#'
#' Daily mean, maximum or minimum 2 m air temperature (TMP) from the NOAA
#' GFS forecast.
#'
#' @details Definition: air temperature at 2 m above ground, in
#'   \eqn{^\circ}C. Source variable: GFS `TMP` at 2 m, sampled every
#'   3 hours over the 24-hour window and aggregated as mean, maximum or
#'   minimum. Extremes from 3-hourly samples can miss the true hourly
#'   peak by a small amount. This is a model forecast field at 0.25
#'   degree resolution, not station observations; valley and urban
#'   effects are not resolved.
#' @param stat Aggregation: `"mean"` (default), `"max"` or `"min"`.
#' @param region Region to map: `"USA"` (default, with Alaska/Hawaii
#'   insets), `"global"`, a continent name, a country ISO 3166-1
#'   alpha-3/alpha-2 code or English name (`"CHN"` merges Taiwan, Hong
#'   Kong and Macao), a named bounding box
#'   `c(xmin, ymin, xmax, ymax)` in degrees, or an `sf` polygon.
#' @param date Valid date the map describes (default tomorrow).
#' @param tz Time zone of the 24-hour aggregation window, default
#'   `"UTC"` so maps are comparable across countries. For a single
#'   country pass its time zone, e.g. `"Asia/Shanghai"`. Multi-time-zone
#'   countries aggregate in this single time zone.
#' @param cycle GFS cycle: `"auto"` (default, latest published cycle
#'   covering the window) or 0, 6, 12, 18 (UTC).
#' @param init_time Explicit GFS initialisation time (UTC), overriding
#'   `cycle`, for reproducibility.
#' @param legend `"discrete"` (default, fixed colour classes) or
#'   `"continuous"` (smooth gradient colour bar with the same palette,
#'   anchors and fixed limits).
#' @param breaks Legend breaks; fixed per indicator by default so colours
#'   are comparable across regions and dates. `"auto"` uses data-driven
#'   quantile breaks, or supply a numeric vector.
#' @param limits Colour scale limits; defaults to the break range.
#' @param transform Scale transform for the continuous legend:
#'   `"identity"`, `"sqrt"` or `"log1p"`. Defaults per indicator.
#' @param buffer Degrees added around a country/continent extent.
#' @param clip `"none"` (default, show surrounding context) or `"region"`
#'   (mask the raster to the region boundary).
#' @param crs Projection override (PROJ string). Default: Robinson for
#'   global, Lambert azimuthal equal-area centred on the region, LCC
#'   layout for the US preset.
#' @param data Optional local data instead of downloading: a `terra`
#'   SpatRaster, an `sf` object, a data frame with lon/lat/value
#'   columns, or a local file path (GeoTIFF, NetCDF, GRIB, GeoJSON,
#'   shapefile, GeoPackage, CSV). Values must already be in the
#'   indicator's unit; the caption marks the source as user data.
#'   Raster/vector input must carry a CRS.
#' @param data_only Return the underlying SpatRaster instead of a plot.
#' @param title,subtitle,caption Plot labels; defaults describe the
#'   indicator, region, valid window and source. All can also be changed
#'   afterwards with `+ ggplot2::labs(...)`.
#' @return A ggplot object with standard scale, guides, labs and theme,
#'   so any element can be overridden the ggplot2 way, e.g.
#'   `+ scale_fill_viridis_c()`, `+ guides(fill = guide_colourbar())`,
#'   `+ theme(legend.position = "top")`. For the US preset, overrides
#'   apply to the main panel; the Alaska/Hawaii insets keep the house
#'   style. Metadata (indicator, region, date, source, cycle) is in
#'   `attr(plot, "forecastRmap")`. If `data_only = TRUE`, a SpatRaster.
#' @references NOAA Global Forecast System (GFS),
#'   \url{https://www.nco.ncep.noaa.gov/pmb/products/gfs/}.
#' @examples
#' \dontrun{
#' map_temperature()
#' map_temperature(stat = "max", region = "CHN", tz = "Asia/Shanghai")
#' map_temperature(region = "global", legend = "continuous") +
#'   ggplot2::theme(legend.position = "bottom")
#' }
#' @export
map_temperature <- function(
  stat = c("mean", "max", "min"),
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  stat <- match.arg(stat)
  run_map(
    "temperature",
    gfs_fetch("TMP", "2_m_above_ground", stat, convert = to_celsius,
              source_label = "NOAA GFS 0.25\u00b0 forecast (TMP)"),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only,
    title, subtitle, caption,
    title_suffix = switch(
      stat, mean = " (daily mean)", max = " (daily maximum)",
      min = " (daily minimum)"))
}

#' Map humidity: relative humidity or dew point at 2 m
#'
#' Daily relative humidity (RH, percent) or dew point temperature (DPT,
#' also written Td, \eqn{^\circ}C) at 2 m from the NOAA GFS forecast.
#'
#' @details Source variables: GFS `RH` and `DPT` at 2 m, sampled every
#'   3 hours over the 24-hour window. Relative humidity is the daily mean
#'   by default (`stat = "min"` gives the daily minimum, relevant for
#'   fire and plant water stress); dew point is the daily mean. Model
#'   forecast field, not station observations.
#' @inheritParams map_temperature
#' @param variable `"relative"` (default) or `"dew_point"`.
#' @param stat Aggregation for relative humidity: `"mean"` or `"min"`.
#' @return A ggplot object, or a SpatRaster if `data_only = TRUE`.
#' @references NOAA Global Forecast System (GFS).
#' @examples
#' \dontrun{
#' map_humidity()
#' map_humidity(variable = "dew_point", region = "Europe")
#' }
#' @export
map_humidity <- function(
  variable = c("relative", "dew_point"),
  stat = c("mean", "min"),
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  variable <- match.arg(variable)
  stat <- match.arg(stat)
  if (variable == "relative") {
    run_map(
      "relative_humidity",
      gfs_fetch("RH", "2_m_above_ground", stat,
                source_label = "NOAA GFS 0.25\u00b0 forecast (RH)"),
      region, date, tz, cycle, init_time, match.arg(legend), breaks,
      limits, transform, buffer, match.arg(clip), crs, data, data_only,
      title, subtitle, caption,
      title_suffix = if (stat == "min") " (daily minimum)" else
        " (daily mean)")
  } else {
    run_map(
      "dew_point",
      gfs_fetch("DPT", "2_m_above_ground", "mean", convert = to_celsius,
                source_label = "NOAA GFS 0.25\u00b0 forecast (DPT)"),
      region, date, tz, cycle, init_time, match.arg(legend), breaks,
      limits, transform, buffer, match.arg(clip), crs, data, data_only,
      title, subtitle, caption, title_suffix = " (daily mean)")
  }
}

#' Map wind speed and direction at 10 m
#'
#' Daily mean 10 m wind speed (m/s) with direction arrows, from the NOAA
#' GFS forecast UGRD/VGRD components.
#'
#' @details Source variables: GFS `UGRD` and `VGRD` at 10 m, sampled
#'   every 3 hours; the components are averaged over the window, speed
#'   is the magnitude of the mean vector and arrows point along it
#'   (direction the wind blows towards). Averaging components first
#'   understates speed when direction varies during the day. With local
#'   `data`, a two-layer raster is read as U/V components; a single
#'   layer is drawn as speed without arrows.
#' @inheritParams map_temperature
#' @param arrows Draw direction arrows (default `TRUE`).
#' @return A ggplot object, or a SpatRaster if `data_only = TRUE`.
#' @references NOAA Global Forecast System (GFS).
#' @examples
#' \dontrun{
#' map_wind()
#' map_wind(region = c(xmin = 70, ymin = 15, xmax = 140, ymax = 55))
#' }
#' @export
map_wind <- function(
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  arrows = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  fetch <- function(region_obj, window, cycle, init_time) {
    init <- resolve_init(window, cycle, init_time)
    u <- gfs_daily("UGRD", "10_m_above_ground", window, init,
                   region_obj$bbox, agg = "mean")
    v <- gfs_daily("VGRD", "10_m_above_ground", window, init,
                   region_obj$bbox, agg = "mean")
    list(
      raster = sqrt(u^2 + v^2),
      source = "NOAA GFS 0.25\u00b0 forecast (UGRD/VGRD)",
      cycle = sprintf(
        "GFS cycle %s UTC", format(init, "%Y-%m-%d %H", tz = "UTC")),
      arrows_uv = if (arrows) list(u = u, v = v) else NULL)
  }
  run_map(
    "wind", fetch, region, date, tz, cycle, init_time,
    match.arg(legend), breaks, limits, transform, buffer,
    match.arg(clip), crs, data, data_only, title, subtitle, caption,
    title_suffix = " (daily mean)")
}

#' Map downward shortwave radiation at the surface
#'
#' Daily total downward shortwave radiation flux at the surface (DSWRF)
#' in MJ/m\eqn{^2}/day, from the NOAA GFS forecast.
#'
#' @details Source variable: GFS `DSWRF` at the surface, a 6-hour mean
#'   flux in W/m\eqn{^2}, averaged over the window with overlap weights
#'   and integrated to a daily total
#'   (MJ/m\eqn{^2}/day = mean W/m\eqn{^2} \eqn{\times} 0.0864). This is
#'   incoming solar radiation at the surface under forecast cloud, not
#'   top-of-atmosphere insolation and not net radiation.
#' @inheritParams map_temperature
#' @return A ggplot object, or a SpatRaster if `data_only = TRUE`.
#' @references NOAA Global Forecast System (GFS).
#' @examples
#' \dontrun{
#' map_solar_radiation(region = "Australia")
#' }
#' @export
map_solar_radiation <- function(
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  run_map(
    "solar_radiation",
    gfs_fetch("DSWRF", "surface", "mean6",
              convert = function(r) r * 0.0864,
              source_label = "NOAA GFS 0.25\u00b0 forecast (DSWRF)"),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only,
    title, subtitle, caption, title_suffix = " (daily total)")
}

#' Map daily maximum UV index
#'
#' Daily maximum UV index (dimensionless) from the CAMS atmosphere model
#' via the Open-Meteo air-quality API.
#'
#' @details Source variable: CAMS `uv_index`, hourly, sampled on a grid
#'   of points (spacing adapts to the extent, capped at about 2500
#'   points, and stated in the caption) and aggregated as the daily
#'   maximum over the window. The global CAMS domain is 0.4 degree,
#'   3-hourly, about 5 days ahead; Europe has a finer domain. This is a
#'   model field, not a measurement, and does not account for local
#'   shade, altitude microclimate or snow albedo at a specific site.
#' @inheritParams map_temperature
#' @return A ggplot object, or a SpatRaster if `data_only = TRUE`.
#' @references Copernicus Atmosphere Monitoring Service (CAMS) via
#'   Open-Meteo, \url{https://open-meteo.com/en/docs/air-quality-api}.
#' @examples
#' \dontrun{
#' map_uv_index(region = "CHN", tz = "Asia/Shanghai")
#' }
#' @export
map_uv_index <- function(
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  fetch <- function(region_obj, window, cycle, init_time) {
    sampled <- cams_daily("uv_index", window, region_obj$bbox, "max")
    list(
      raster = sampled$raster,
      source = sprintf(
        "CAMS via Open-Meteo (uv_index), %.2f\u00b0 point sampling",
        sampled$spacing),
      cycle = NULL)
  }
  run_map(
    "uv_index", fetch, region, date, tz, cycle, init_time,
    match.arg(legend), breaks, limits, transform, buffer,
    match.arg(clip), crs, data, data_only, title, subtitle, caption,
    title_suffix = " (daily maximum)")
}

#' Map volumetric soil moisture content
#'
#' Daily mean volumetric soil moisture (SOILW, m\eqn{^3}/m\eqn{^3}) in one
#' of four soil layers, from the NOAA GFS forecast.
#'
#' @details Source variable: GFS `SOILW` in layers 0-0.1, 0.1-0.4,
#'   0.4-1.0 and 1.0-2.0 m below ground, sampled every 3 hours and
#'   averaged. The default layer is the 0-10 cm surface layer. Values
#'   are model soil water fraction, not satellite retrievals or in-situ
#'   probes; absolute values depend on the model's soil texture map, so
#'   anomalies are usually more meaningful than levels.
#' @inheritParams map_temperature
#' @param layer Soil layer: `"0-10cm"` (default), `"10-40cm"`,
#'   `"40-100cm"` or `"100-200cm"`.
#' @return A ggplot object, or a SpatRaster if `data_only = TRUE`.
#' @references NOAA Global Forecast System (GFS).
#' @examples
#' \dontrun{
#' map_soil_moisture()
#' map_soil_moisture(layer = "40-100cm", region = "CHN")
#' }
#' @export
map_soil_moisture <- function(
  layer = c("0-10cm", "10-40cm", "40-100cm", "100-200cm"),
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  layer <- match.arg(layer)
  run_map(
    "soil_moisture",
    gfs_fetch("SOILW", soil_level(layer), "mean",
              source_label = "NOAA GFS 0.25\u00b0 forecast (SOILW)"),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only,
    title, subtitle, caption,
    title_suffix = sprintf(" (%s, daily mean)", layer))
}

#' Map soil temperature
#'
#' Daily mean soil temperature (TSOIL, \eqn{^\circ}C) in one of four soil
#' layers, from the NOAA GFS forecast.
#'
#' @details Source variable: GFS `TSOIL` in layers 0-0.1, 0.1-0.4,
#'   0.4-1.0 and 1.0-2.0 m below ground, sampled every 3 hours and
#'   averaged. The default layer is the 0-10 cm surface layer; without
#'   setting `layer` the surface layer is used. Model field, not soil
#'   probe measurements.
#' @inheritParams map_temperature
#' @param layer Soil layer: `"0-10cm"` (default), `"10-40cm"`,
#'   `"40-100cm"` or `"100-200cm"`.
#' @return A ggplot object, or a SpatRaster if `data_only = TRUE`.
#' @references NOAA Global Forecast System (GFS).
#' @examples
#' \dontrun{
#' map_soil_temperature()
#' map_soil_temperature(layer = "100-200cm", region = "global")
#' }
#' @export
map_soil_temperature <- function(
  layer = c("0-10cm", "10-40cm", "40-100cm", "100-200cm"),
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  layer <- match.arg(layer)
  run_map(
    "soil_temperature",
    gfs_fetch("TSOIL", soil_level(layer), "mean", convert = to_celsius,
              source_label = "NOAA GFS 0.25\u00b0 forecast (TSOIL)"),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only,
    title, subtitle, caption,
    title_suffix = sprintf(" (%s, daily mean)", layer))
}

#' Map particulate matter concentration (PM2.5 or PM10)
#'
#' 24-hour mean fine particulate matter (PM2.5, diameter at most
#' 2.5 \eqn{\mu}m) or particulate matter (PM10, diameter at most
#' 10 \eqn{\mu}m) concentration in \eqn{\mu}g/m\eqn{^3}, from the CAMS
#' atmosphere model via the Open-Meteo air-quality API. Concentrations
#' only: no national AQI and no composite index, because AQI scales
#' differ by country.
#'
#' @details Source variables: CAMS `pm2_5` / `pm10`, hourly, sampled on
#'   a grid of points (spacing adapts to the extent, capped at about
#'   2500 points, and stated in the caption) and averaged over the
#'   window. The global CAMS domain is 0.4 degree, 3-hourly, about
#'   5 days ahead; Europe has a finer 0.1 degree hourly domain, and the
#'   two domains are not coupled. This is a model field, not station
#'   measurements, and accuracy varies by region.
#' @inheritParams map_temperature
#' @param pollutant `"pm2.5"` (default) or `"pm10"`.
#' @return A ggplot object, or a SpatRaster if `data_only = TRUE`.
#' @references Copernicus Atmosphere Monitoring Service (CAMS) via
#'   Open-Meteo, \url{https://open-meteo.com/en/docs/air-quality-api}.
#' @examples
#' \dontrun{
#' map_air_quality()
#' map_air_quality(pollutant = "pm10", region = "Europe")
#' map_air_quality(region = "global", legend = "continuous")
#' }
#' @export
map_air_quality <- function(
  pollutant = c("pm2.5", "pm10"),
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  pollutant <- match.arg(pollutant)
  variable <- if (pollutant == "pm2.5") "pm2_5" else "pm10"
  fetch <- function(region_obj, window, cycle, init_time) {
    sampled <- cams_daily(variable, window, region_obj$bbox, "mean")
    list(
      raster = sampled$raster,
      source = sprintf(
        "CAMS via Open-Meteo (%s), %.2f\u00b0 point sampling",
        variable, sampled$spacing),
      cycle = NULL)
  }
  run_map(
    pollutant, fetch, region, date, tz, cycle, init_time,
    match.arg(legend), breaks, limits, transform, buffer,
    match.arg(clip), crs, data, data_only, title, subtitle, caption,
    title_suffix = " (24 h mean)")
}

#' Map potential evaporation
#'
#' Daily potential evaporation (PEVPR) in mm/day, from the NOAA GFS
#' forecast.
#'
#' @details Source variable: GFS `PEVPR` at the surface, a 6-hour mean
#'   potential evaporation rate in W/m\eqn{^2}, averaged over the window
#'   and converted with the latent heat of vaporisation
#'   (mm/day = W/m\eqn{^2} \eqn{\times} 86400 / 2.45e6). Potential
#'   evaporation is the atmospheric demand over a wet surface in the
#'   model; it is not actual evapotranspiration and not
#'   Penman-Monteith reference evapotranspiration, and values can be
#'   slightly negative under condensation.
#' @inheritParams map_temperature
#' @return A ggplot object, or a SpatRaster if `data_only = TRUE`.
#' @references NOAA Global Forecast System (GFS).
#' @examples
#' \dontrun{
#' map_evaporation(region = "CHN", tz = "Asia/Shanghai")
#' }
#' @export
map_evaporation <- function(
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  run_map(
    "evaporation",
    gfs_fetch("PEVPR", "surface", "mean6",
              convert = function(r) r * 86400 / 2.45e6,
              source_label = "NOAA GFS 0.25\u00b0 forecast (PEVPR)"),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only,
    title, subtitle, caption, title_suffix = " (daily total)")
}

# Shared fetch for the two derived temperature/humidity indicators.
derived_fetch <- function(
  derive,
  source_label) {
  function(region_obj, window, cycle, init_time) {
    init <- resolve_init(window, cycle, init_time)
    offsets <- seq(0, 21, by = 3)
    start_h <- as.numeric(
      difftime(window$start, init, units = "hours"))
    hours <- unique(vapply(start_h + offsets, available_hour, numeric(1)))
    fields <- lapply(hours, function(hour) {
      temp <- to_celsius(gfs_field(
        "TMP", "2_m_above_ground", hour, init, region_obj$bbox))
      rh <- gfs_field(
        "RH", "2_m_above_ground", hour, init, region_obj$bbox)
      rh <- terra::resample(rh, temp, method = "bilinear")
      derive(temp, rh)
    })
    list(
      raster = terra::app(
        terra::rast(fields), fun = max, na.rm = TRUE),
      source = source_label,
      cycle = sprintf(
        "GFS cycle %s UTC", format(init, "%Y-%m-%d %H", tz = "UTC")))
  }
}

#' Map vapor pressure deficit
#'
#' Daily maximum vapor pressure deficit (VPD, kPa), derived from NOAA
#' GFS 2 m temperature and relative humidity.
#'
#' @details VPD is saturation vapor pressure minus actual vapor
#'   pressure at 2 m, computed every 3 hours from GFS `TMP` and `RH`
#'   (Tetens formula) and aggregated as the daily maximum, the
#'   ecologically relevant summary for plant water stress. Higher VPD
#'   means stronger atmospheric drying demand. It is a derived model
#'   quantity, not a direct observation.
#' @inheritParams map_temperature
#' @return A ggplot object, or a SpatRaster if `data_only = TRUE`.
#' @references NOAA Global Forecast System (GFS); Tetens, O. (1930).
#' @examples
#' \dontrun{
#' map_vpd(region = "CHN", tz = "Asia/Shanghai")
#' }
#' @export
map_vpd <- function(
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  run_map(
    "vpd",
    derived_fetch(vpd_raster,
                  "Derived from NOAA GFS TMP/RH"),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only,
    title, subtitle, caption, title_suffix = " (daily maximum)")
}

#' Map heat index
#'
#' Daily maximum heat index (\eqn{^\circ}C), the apparent temperature
#' combining air temperature and relative humidity, derived from NOAA
#' GFS 2 m temperature and relative humidity.
#'
#' @details Computed every 3 hours from GFS `TMP` and `RH` with the
#'   Rothfusz (1990) regression used by the US National Weather Service
#'   (Steadman apparent temperature), aggregated as the daily maximum.
#'   The heat index assumes shade and light wind; it is not a full
#'   thermal comfort model and does not include solar radiation, wind
#'   or clothing effects.
#' @inheritParams map_temperature
#' @return A ggplot object, or a SpatRaster if `data_only = TRUE`.
#' @references Rothfusz, L. P. (1990). The heat index equation. NWS
#'   Technical Attachment SR 90-23; Steadman, R. G. (1979).
#' @examples
#' \dontrun{
#' map_heat_index(region = "India")
#' }
#' @export
map_heat_index <- function(
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  run_map(
    "heat_index",
    derived_fetch(heat_index_raster, "Derived from NOAA GFS TMP/RH"),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only,
    title, subtitle, caption, title_suffix = " (daily maximum)")
}

#' Map the Canadian Fire Weather Index System
#'
#' Daily Fire Weather Index (FWI) or one of its components from the
#' NASA Global Fire WEather Database (GFWED), globally.
#'
#' @details The Canadian Forest Fire Weather Index System (van Wagner
#'   1987) combines three fuel moisture codes with different memory -
#'   FFMC (fine fuel, days), DMC (duff, about two weeks) and DC
#'   (drought, about seven weeks) - into ISI (initial spread), BUI
#'   (buildup) and the headline FWI. All are dimensionless; FWI is
#'   unbounded, commonly 0-100+. GFWED calculates them from 12:00 local
#'   time temperature, relative humidity and wind, daily snow depth and
#'   previous-24-hour precipitation, so the `tz` argument does not
#'   re-aggregate this product. The default GEOS-5 version is
#'   near-real-time with experimental forecasts about a week ahead
#'   (labelled experimental by NASA, not operational; the caption says
#'   so); the MERRA-2 version covers 1981 to present at coarser
#'   resolution with about 2 months latency and is used automatically
#'   for older dates. Danger classes need local calibration: the fixed
#'   legend breaks are for comparability, not a universal danger
#'   rating.
#' @inheritParams map_temperature
#' @param index Component to map: `"fwi"` (default), `"ffmc"`, `"dmc"`,
#'   `"dc"`, `"isi"` or `"bui"`.
#' @param source `"auto"` (default), `"geos5"` or `"merra2"`.
#' @return A ggplot object, or a SpatRaster if `data_only = TRUE`.
#' @references Field, R. D. et al. (2015). Development of a global fire
#'   weather database. Natural Hazards and Earth System Sciences, 15,
#'   1407-1423; van Wagner, C. E. (1987). Development and structure of
#'   the Canadian Forest Fire Weather Index System. Forestry Technical
#'   Report 35. Data: \url{https://data.giss.nasa.gov/impacts/gfwed/}.
#' @examples
#' \dontrun{
#' map_fire_weather()
#' map_fire_weather(index = "dc", region = "Australia")
#' }
#' @export
map_fire_weather <- function(
  index = c("fwi", "ffmc", "dmc", "dc", "isi", "bui"),
  source = c("auto", "geos5", "merra2"),
  region = "USA",
  date = Sys.Date() + 1,
  tz = "UTC",
  cycle = "auto",
  init_time = NULL,
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data = NULL,
  data_only = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  index <- match.arg(index)
  source <- match.arg(source)
  fetch <- function(region_obj, window, cycle, init_time) {
    result <- gfwed_daily(index, window$date, region_obj$bbox, source)
    list(
      raster = result$raster,
      source = if (result$source == "geos5") {
        "NASA GFWED GEOS-5 (experimental forecast)"
      } else {
        "NASA GFWED MERRA-2 reanalysis"
      },
      cycle = "Local-noon based daily value")
  }
  run_map(
    index, fetch, region, date, tz, cycle, init_time,
    match.arg(legend), breaks, limits, transform, buffer,
    match.arg(clip), crs, data, data_only, title, subtitle, caption)
}

#' Map your own local data
#'
#' Draw arbitrary local data with the same engine, boundaries,
#' projections and legend style as the forecast maps.
#'
#' @details `data` may be a `terra` SpatRaster, an `sf` object
#'   (polygons or points, first numeric column or a `value` column), a
#'   data frame with lon/lat/value columns, or a local file path
#'   (GeoTIFF, NetCDF, GRIB, GeoJSON, shapefile, GeoPackage, CSV).
#'   Raster and vector input must carry a CRS; a missing CRS is an
#'   error, never a guess. The caption marks the source as user data.
#' @inheritParams map_temperature
#' @param data Local data to map (see Details).
#' @param label Legend title.
#' @param unit Unit shown after the label, optional.
#' @param palette Anchor colours for the ramp, from low to high.
#' @return A ggplot object, or a SpatRaster if `data_only = TRUE`.
#' @examples
#' grid <- expand.grid(lon = seq(100, 120, by = 2),
#'                     lat = seq(25, 40, by = 2))
#' grid$value <- grid$lon + grid$lat
#' map_custom(grid, label = "Example index", region = "CHN")
#' @export
map_custom <- function(
  data,
  label = "Value",
  unit = NULL,
  palette = c("#313695", "#74add1", "#e0f3f8", "#ffffbf", "#fdae61",
              "#d73027", "#a50026"),
  region = "USA",
  legend = c("discrete", "continuous"),
  breaks = NULL,
  limits = NULL,
  transform = c("identity", "sqrt", "log1p"),
  buffer = 0,
  clip = c("none", "region"),
  crs = NULL,
  data_only = FALSE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  legend <- match.arg(legend)
  clip <- match.arg(clip)
  transform <- match.arg(transform)
  region_obj <- resolve_region(region, buffer = buffer, crs = crs)
  raster <- coerce_local_data(data, region_obj$bbox)
  if (terra::nlyr(raster) > 1) {
    raster <- raster[[1]]
  }
  if (data_only) {
    return(raster)
  }
  values <- terra::values(raster)
  values <- values[is.finite(values)]
  if (is.null(breaks)) {
    breaks <- unique(stats::quantile(
      values, probs = seq(0, 1, length.out = 9), na.rm = TRUE))
  }
  spec <- list(
    title = label,
    label = if (!is.null(unit)) paste0(label, " (", unit, ")") else label,
    unit = unit %||% "",
    breaks = breaks,
    anchors = palette,
    transform = transform)
  build_map(
    raster, region_obj, spec,
    legend = legend, breaks = breaks, limits = limits,
    transform = transform, clip = clip,
    title = title %||% label,
    subtitle = subtitle %||% region_obj$label,
    caption = caption %||% "Source: User data | Boundaries: Natural Earth",
    meta = list(indicator = "custom", source = "User data"))
}

`%||%` <- function(
  x,
  y) {
  if (is.null(x)) y else x
}
