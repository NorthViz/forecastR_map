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
  resolution,
  progress,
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
    .gfs_state$used_aws <- FALSE
    progress_begin(
      progress_enabled(progress),
      sprintf(
        "Downloading %s for %s | valid %s | date %s (default is tomorrow when `date` is not set)",
        spec$title, region_obj$label, window_label(window),
        format(window$date, "%Y-%m-%d")))
    fetched <- tryCatch(
      fetch(region_obj, window, cycle, init_time, resolution),
      error = function(e) {
        progress_end()
        stop(e)
      })
    progress_end()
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
  convert = identity) {
  function(region_obj, window, cycle, init_time, resolution) {
    init <- resolve_init(window, cycle, init_time)
    spec <- gfs_resolution_spec(resolution)
    progress_note(sprintf(
      "Source: NOAA GFS %s, cycle %s UTC, resolution %s (%.2f\u00b0); NOMADS first, AWS Open Data backup if unreachable.",
      variable, format(init, "%Y-%m-%d %H", tz = "UTC"),
      spec$name, spec$degrees))
    raster <- gfs_daily(
      variable, level, window, init, region_obj$bbox,
      agg = agg, convert = convert, resolution = resolution)
    list(
      raster = raster,
      source = sprintf(
        "NOAA GFS %.2f\u00b0 forecast (%s)%s",
        spec$degrees, variable, gfs_source_suffix()),
      cycle = sprintf(
        "GFS cycle %s UTC", format(init, "%Y-%m-%d %H", tz = "UTC")))
  }
}
#' Map 24-hour precipitation total, classified by phase
#'
#' Downloads the NOAA GFS daily precipitation total for any region and
#' draws it with a fixed colour scale, by default classified into
#' rain, sleet and snow.
#'
#' @details Definition: total precipitation (rain plus melted snow)
#'   over the 24-hour window, in mm (1 kg/m^2 = 1 mm). Source
#'   variable: GFS `APCP` at the surface on the grid chosen by `resolution`,
#'   summed from 6-hour accumulation buckets with overlap weights when
#'   the window is offset from the cycle grid. Totals below 0.1 mm are
#'   treated as no precipitation and left blank. Fixed legend breaks
#'   are 0, 0.1, 1, 2.5, 5, 10, 25, 50, 100 mm.
#'
#'   With `classified = TRUE` and the discrete legend, each amount
#'   class is coloured by phase, judged from the daily mean 2 m
#'   temperature (`TMP`): snow at or below 0 degrees C, sleet above 0
#'   and at or below 2 degrees C, rain above 2 degrees C. The
#'   classified form is discrete only, because its colours encode
#'   phase as well as amount: with `legend = "continuous"` the amount
#'   is drawn as a smooth gradient and classification is skipped.
#'   Custom `breaks`/`limits`/`transform` likewise apply only to the
#'   unclassified form. With local `data`, no phase classification is
#'   possible and the amount is drawn unclassified.
#'
#'   This is a model forecast field, not observed precipitation;
#'   convective detail below the grid resolution is not resolved
#'   and small totals are not meaningful. Valid range and caching are
#'   as for [map_temperature()].
#' @inheritParams map_temperature
#' @param classified Logical scalar, default `TRUE`: classify into
#'   rain/sleet/snow as described in Details. `FALSE` draws the amount
#'   only. Only takes effect for downloaded data with
#'   `legend = "discrete"`.
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#'   Note: for the classified form, `data_only = TRUE` returns the
#'   classified code raster (phase times the number of amount classes
#'   plus amount class), not mm; use `classified = FALSE` or
#'   `legend = "continuous"` to get the amount raster in mm.
#' @seealso [map_temperature()], [map_soil_moisture()],
#'   [map_evaporation()], [add_hillshade()].
#' @references NOAA Global Forecast System (GFS),
#'   <https://www.nco.ncep.noaa.gov/pmb/products/gfs/>; data are fetched
#'   through the NOMADS GRIB filter,
#'   <https://nomads.ncep.noaa.gov/info.php?page=gribfilter>, with
#'   the AWS Open Data mirror as backup,
#'   <https://registry.opendata.aws/noaa-gfs-bdp-pds/>.
#'   Boundaries: Natural Earth, <https://www.naturalearthdata.com/>,
#'   via the rnaturalearth package,
#'   <https://docs.ropensci.org/rnaturalearth/>.
#' @examples
#' \dontrun{
#' map_precipitation()
#' map_precipitation(region = "CHN", tz = "Asia/Shanghai")
#' map_precipitation(region = "global", legend = "continuous")
#' map_precipitation(classified = FALSE, breaks = c(0, 5, 10, 25, 50))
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  classified = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  legend <- match.arg(legend)
  clip <- match.arg(clip)
  fetch <- function(region_obj, window, cycle, init_time, resolution) {
    init <- resolve_init(window, cycle, init_time)
    spec <- gfs_resolution_spec(resolution)
    progress_note(sprintf(
      "Source: NOAA GFS APCP, cycle %s UTC, resolution %s (%.2f\u00b0); NOMADS first, AWS Open Data backup if unreachable.",
      format(init, "%Y-%m-%d %H", tz = "UTC"), spec$name,
      spec$degrees))
    amount <- gfs_daily(
      "APCP", "surface", window, init, region_obj$bbox, agg = "sum6",
      resolution = resolution)
    amount[amount < 0.1] <- NA
    out <- list(
      raster = amount,
      source = sprintf(
        "NOAA GFS %.2f\u00b0 forecast (APCP)%s", spec$degrees,
        gfs_source_suffix()),
      cycle = sprintf(
        "GFS cycle %s UTC", format(init, "%Y-%m-%d %H", tz = "UTC")))
    if (classified && legend == "discrete") {
      temp <- gfs_daily(
        "TMP", "2_m_above_ground", window, init, region_obj$bbox,
        agg = "mean", convert = to_celsius, resolution = resolution)
      out$source <- sprintf(
        "NOAA GFS %.2f\u00b0 forecast (APCP)%s", spec$degrees,
        gfs_source_suffix())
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
#' Map air temperature at 2 m (daily mean, maximum or minimum)
#'
#' Downloads the NOAA GFS 2 m air temperature forecast, aggregates it
#' over a 24-hour window for any region, and draws a ggplot2 map with a
#' fixed colour scale. This page also documents the arguments shared
#' by all `map_*()` functions; the other map functions inherit them.
#'
#' @details Definition: air temperature at 2 m above ground, in degrees
#'   Celsius. Source variable: GFS `TMP` at level `2_m_above_ground`
#'   on the grid chosen by `resolution`, converted from kelvin when needed,
#'   sampled every 3 hours across the 24-hour window (8 samples;
#'   beyond forecast hour 120 the available GFS output steps are used)
#'   and aggregated as mean, maximum or minimum according to `stat`.
#'   Extremes from 3-hourly samples can miss the true hourly peak by a
#'   small amount. Fixed legend breaks are every 5 degrees from -35 to
#'   45. This is a model forecast field, not station observations;
#'   valley, coastal and urban effects below 0.25 degree resolution
#'   are not resolved.
#'
#'   Valid range: with `cycle = "auto"` the valid date may be roughly
#'   the last 10 days (NOMADS retention) to about 16 days ahead (the
#'   GFS forecast length); dates outside that range raise an error
#'   instead of drawing a map. Downloads are cached under
#'   `tools::R_user_dir("forecastRmap", "cache")`, so repeating a map
#'   does not re-download.
#'
#'   Download source: fields come from the NOMADS GRIB filter, which
#'   subsets by variable, level and bounding box. If NOMADS cannot be
#'   reached (network or TLS failure, which happens on some networks
#'   even when the date is valid) or a field is missing there, the
#'   same GFS field is fetched automatically from the AWS Open Data
#'   mirror (`noaa-gfs-bdp-pds`) using its `.idx` index and an HTTP
#'   range request for just the one GRIB message needed; the switch
#'   is announced in the progress messages and the caption then reads
#'   `"via AWS Open Data (Plan B)"`. Once a host proves unreachable,
#'   later fields in the session skip it. If both sources fail, the
#'   error says whether it was a network problem or a missing
#'   field/date problem. Advanced users can point the two sources
#'   elsewhere with `options(forecastRmap.gfs_nomads_base = ...)` and
#'   `options(forecastRmap.gfs_aws_base = ...)`.
#'
#'   No hillshade is ever added by the `map_*()` functions; use
#'   [add_hillshade()] on the finished plot if wanted.
#' @param stat Character scalar, one of `"mean"` (default), `"max"` or
#'   `"min"`: how the 3-hourly samples in the window are aggregated.
#' @param region Region to map, one of:
#'   * `"USA"` (default): United States preset with Alaska and Hawaii
#'     shown as not-to-scale insets at lower left, still carrying real
#'     data. `"US"` and `"United States of America"` select the same
#'     preset.
#'   * `"global"` (or `"world"`): whole world, longitude -180 to 180,
#'     latitude -60 to 85 (Antarctica excluded), Robinson projection.
#'   * A continent name: `"Africa"`, `"Asia"`, `"Europe"`,
#'     `"North America"`, `"South America"` or `"Oceania"`.
#'   * A country: ISO 3166-1 alpha-3 code (`"CHN"`, `"FRA"`), alpha-2
#'     code (`"CN"`, `"FR"`) or English name (`"China"`, `"France"`),
#'     case-insensitive. `"CHN"`/`"CN"`/`"China"` merge Taiwan, Hong
#'     Kong and Macao into China for extent, clipping and admin-1
#'     display, although Natural Earth lists them as separate
#'     geounits. Unknown names error with near-match suggestions;
#'     ambiguous names error asking for an ISO code.
#'   * A first-level admin unit (state, province or region) by
#'     English name (`"California"`, `"Shandong"`), ISO 3166-2 code
#'     (`"US-CA"`, `"CN-SD"`) or Chinese name with or without the
#'     province/city suffix (`"山东"` or `"山东省"` for
#'     Shandong, `"北京"` for Beijing). Country matching wins first, so
#'     `"CA"` is Canada and `"Georgia"` is the country; use the
#'     ISO 3166-2 code for the US state. Ambiguous unit names error
#'     listing the candidates with their countries; use the
#'     ISO 3166-2 code to disambiguate. The map label reads e.g.
#'     `"California, United States of America"`.
#'   * A named numeric bounding box of length 4 in degrees, exactly
#'     `c(xmin = , ymin = , xmax = , ymax = )`, e.g.
#'     `c(xmin = 70, ymin = 15, xmax = 140, ymax = 55)`.
#'   * An `sf`/`sfc` polygon object, transformed to EPSG:4326; its
#'     bounding box sets the extent.
#'
#'   Country boundaries and first-level admin boundaries (states,
#'   provinces) come from Natural Earth at scale 10 via rnaturalearth;
#'   admin-1 lines are drawn when available for the country. Name and
#'   code lists: ISO 3166 country codes,
#'   <https://www.iso.org/iso-3166-country-codes.html>; ISO 3166-2
#'   subdivision codes, <https://www.iso.org/iso-3166-country-codes.html>
#'   (see also the Wikipedia list of ISO 3166-2 codes per country);
#'   the exact names this package matches are the Natural Earth
#'   admin-0/admin-1 names, browsable via
#'   `rnaturalearth::ne_countries()` and `rnaturalearth::ne_states()`,
#'   documented at <https://docs.ropensci.org/rnaturalearth/>.
#' @param date Valid date the map describes (not the model run date):
#'   a single `Date` or a character string `"YYYY-MM-DD"`, e.g.
#'   `date = "2027-01-03"`. Default `Sys.Date() + 1` (tomorrow). The
#'   aggregation window is 00:00 on `date` to 00:00 next day in `tz`.
#' @param tz Character scalar, an IANA time zone name such as `"UTC"`
#'   (default), `"Asia/Shanghai"` or `"America/New_York"`; invalid
#'   names error. The default `"UTC"` keeps maps comparable across
#'   countries; for a single country pass its local time zone so the
#'   window is the local day. Multi-time-zone countries still aggregate
#'   in this single time zone.
#' @param cycle GFS cycle selection: `"auto"` (default) picks the
#'   latest cycle already published on NOMADS (about 6 hours after the
#'   cycle time) that starts no later than the window start. Or a
#'   numeric cycle hour, one of `0`, `6`, `12`, `18` (UTC), taken on
#'   the UTC date the window starts, stepped back one day if it would
#'   start after the window. Ignored when `data` is supplied.
#' @param init_time `NULL` (default) or an explicit GFS initialisation
#'   time as `POSIXct` or a character string in UTC, e.g.
#'   `init_time = "2027-01-02 00:00:00"`. Overrides `cycle`; use it to
#'   reproduce a map from a specific model run. The window must start
#'   at or after `init_time`, otherwise an error is raised.
#' @param legend Character scalar: `"discrete"` (default) draws fixed
#'   colour classes with a stepped colour bar; `"continuous"` draws a
#'   smooth gradient colour bar using the same palette anchors and the
#'   same fixed limits, so colours stay comparable across regions and
#'   dates either way.
#' @param breaks Legend breaks. `NULL` (default) uses the fixed breaks
#'   for the indicator (listed in Details), so the same colour means
#'   the same value on every map. `"auto"` uses data-driven quantile
#'   breaks (9 quantiles of the mapped values). Or a numeric vector of
#'   at least two increasing values, e.g. `breaks = c(0, 10, 20, 30)`.
#' @param limits Numeric vector of length 2, `c(min, max)`, giving the
#'   colour scale limits, e.g. `limits = c(-10, 35)`. Default `NULL`
#'   uses `range(breaks)`. Values outside the limits are squished to
#'   the end colours, not dropped.
#' @param transform Character scalar or `NULL`: colour scale transform
#'   `"identity"`, `"sqrt"` or `"log1p"`. `NULL` (default) uses the
#'   indicator's own default (`"sqrt"` for precipitation, PM2.5, PM10
#'   and the skewed fire indices FWI/DMC/ISI/BUI, `"identity"`
#'   otherwise). It shapes the continuous colour bar and the sampling
#'   of discrete bin colours.
#' @param buffer Numeric scalar, degrees added on every side of the
#'   region extent, e.g. `buffer = 2`. Default `0`. Applies to
#'   country, continent, bounding-box and `sf` regions; ignored for
#'   the `"global"` and United States presets, whose extents are fixed.
#' @param clip Character scalar: `"none"` (default) shows the raster
#'   across the whole extent, including neighbouring areas;
#'   `"region"` masks the raster to the region boundary polygon.
#' @param crs `NULL` (default) for automatic projection: Robinson for
#'   `"global"`, Lambert azimuthal equal-area centred on the region
#'   otherwise, Lambert conformal conic layout for the United States
#'   preset. Or a PROJ string overriding it, e.g.
#'   `crs = "+proj=robin +lon_0=0 +datum=WGS84 +units=m +no_defs"`.
#'   The override is ignored for the United States preset, whose
#'   inset layout fixes its projections.
#' @param data `NULL` (default) downloads the forecast. Supply local
#'   data instead to draw it with this indicator's fixed scale and
#'   legend; values must already be in the indicator's unit (the
#'   package does not guess or convert units) and the caption marks
#'   the source as user data. Accepted types:
#'   * a `terra` `SpatRaster` (first layer used if several);
#'   * an `sf`/`sfc` object of polygons or points, using its `value`
#'     column if present, else the first numeric column;
#'   * a data frame with longitude/latitude columns named `lon`/`lat`
#'     (or `longitude`/`latitude`, or `x`/`y`) plus a `value` column
#'     (or another numeric column);
#'   * a local file path: GeoTIFF (`.tif`), NetCDF (`.nc`), GRIB
#'     (`.grib`/`.grib2`), GeoJSON (`.geojson`), shapefile (`.shp`),
#'     GeoPackage (`.gpkg`) or CSV with lon/lat/value columns.
#'
#'   Raster and vector input must carry a CRS; a missing CRS is an
#'   error, never a guess. Data are reprojected to longitude/latitude
#'   and cropped to the region extent. When `data` is supplied,
#'   `date`, `tz`, `cycle` and `init_time` do not affect the values.
#' @param data_only Logical scalar, default `FALSE`. `TRUE` returns
#'   the underlying raster instead of building a plot (see Value).
#' @param resolution Character scalar, GFS download resolution:
#'   `"medium"` (default) is the 0.5 degree grid, `"high"` the
#'   0.25 degree grid and `"low"` the 1 degree grid. The default is
#'   deliberately moderate: for a United States temperature field,
#'   one forecast hour downloads roughly 170 kB at `"high"`, 45 kB
#'   at `"medium"` and 11 kB at `"low"` from NOMADS, so a daily map
#'   (8 samples) is about four times smaller at the default than at
#'   `"high"`. Set `resolution = "high"` explicitly when fine detail
#'   matters (small regions, coastlines, precipitation); `"low"`
#'   suits global overviews and slow networks. Only affects GFS
#'   downloads; ignored for CAMS (PM2.5/PM10/UV), GFWED fire weather
#'   and local `data`. The resolution actually used is named in the
#'   map caption, e.g. `"NOAA GFS 0.50° forecast (TMP)"`.
#' @param progress Logical scalar, default `TRUE`: while downloading,
#'   show a header message naming the indicator, region, valid date
#'   and window (the default `date` is tomorrow, and the header says
#'   so), a source line naming the variable, GFS cycle and
#'   resolution, a progress bar ticking once per file (cache hits
#'   count and are reported as such), and a closing summary of files
#'   downloaded versus taken from cache. Source switches to the AWS
#'   backup are announced here too. `progress = FALSE` silences all
#'   of it for one call; `options(forecastRmap.progress = FALSE)`
#'   silences it for the session. No messages are shown for local
#'   `data`.
#' @param title,subtitle,caption Character scalars or `NULL`
#'   (default). `NULL` builds labels from the indicator, region, valid
#'   window, source and cycle, e.g. title `"Air temperature at 2 m
#'   (daily mean)"`. Supply a string to replace one, or `""` to blank
#'   it. They can also be changed afterwards with
#'   `+ ggplot2::labs(...)`.
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#' @seealso [map_precipitation()], [map_humidity()], [map_wind()],
#'   [map_custom()] for your own data, [add_hillshade()],
#'   [theme_forecast()], and the package overview
#'   [forecastRmap-package].
#' @references NOAA Global Forecast System (GFS),
#'   <https://www.nco.ncep.noaa.gov/pmb/products/gfs/>; data are fetched
#'   through the NOMADS GRIB filter,
#'   <https://nomads.ncep.noaa.gov/info.php?page=gribfilter>, with
#'   the AWS Open Data mirror as backup,
#'   <https://registry.opendata.aws/noaa-gfs-bdp-pds/>.
#'   Boundaries: Natural Earth, <https://www.naturalearthdata.com/>,
#'   via the rnaturalearth package,
#'   <https://docs.ropensci.org/rnaturalearth/>.
#' @examples
#' \dontrun{
#' map_temperature()
#' map_temperature(stat = "max", region = "CHN", tz = "Asia/Shanghai")
#' map_temperature(stat = "min", region = "Europe",
#'                 date = "2027-01-03", legend = "continuous")
#' map_temperature(region = "global") +
#'   ggplot2::theme(legend.position = "bottom")
#' map_temperature(region = "California", tz = "America/Los_Angeles")
#' map_temperature(region = "FRA", resolution = "high")
#' map_temperature(progress = FALSE)
#' raster <- map_temperature(data_only = TRUE)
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  stat <- match.arg(stat)
  run_map(
    "temperature",
    gfs_fetch("TMP", "2_m_above_ground", stat, convert = to_celsius),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
    title, subtitle, caption,
    title_suffix = switch(
      stat, mean = " (daily mean)", max = " (daily maximum)",
      min = " (daily minimum)"))
}
#' Map relative humidity or dew point temperature at 2 m
#'
#' Downloads NOAA GFS 2 m humidity fields for any region and draws a
#' daily map with a fixed colour scale.
#'
#' @details Definitions: relative humidity (`RH`) is the ratio of
#'   actual to saturation water vapour pressure at 2 m, in percent;
#'   dew point temperature (`DPT`, also written Td) is the temperature
#'   to which air at 2 m must cool to saturate, in degrees Celsius.
#'   Source variables: GFS `RH` and `DPT` at level `2_m_above_ground`
#'   on the grid chosen by `resolution`, sampled every 3 hours across the window.
#'   Relative humidity is aggregated as the daily mean, or the daily
#'   minimum with `stat = "min"` (relevant for fire danger and plant
#'   water stress); dew point is always the daily mean and `stat` is
#'   ignored for it. Fixed legend breaks: relative humidity every
#'   10 percent from 0 to 100; dew point every 5 degrees from -20 to
#'   30. Model forecast fields, not station observations. Valid range
#'   and caching are as for [map_temperature()].
#' @inheritParams map_temperature
#' @param variable Character scalar: `"relative"` (default) maps
#'   relative humidity in percent; `"dew_point"` maps dew point
#'   temperature in degrees Celsius.
#' @param stat Character scalar: `"mean"` (default) or `"min"`,
#'   aggregation for relative humidity only; ignored when
#'   `variable = "dew_point"`.
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#' @seealso [map_temperature()], [map_vpd()], [map_heat_index()].
#' @references NOAA Global Forecast System (GFS),
#'   <https://www.nco.ncep.noaa.gov/pmb/products/gfs/>; data are fetched
#'   through the NOMADS GRIB filter,
#'   <https://nomads.ncep.noaa.gov/info.php?page=gribfilter>, with
#'   the AWS Open Data mirror as backup,
#'   <https://registry.opendata.aws/noaa-gfs-bdp-pds/>.
#'   Boundaries: Natural Earth, <https://www.naturalearthdata.com/>,
#'   via the rnaturalearth package,
#'   <https://docs.ropensci.org/rnaturalearth/>.
#' @examples
#' \dontrun{
#' map_humidity()
#' map_humidity(stat = "min", region = "Australia")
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  variable <- match.arg(variable)
  stat <- match.arg(stat)
  if (variable == "relative") {
    run_map(
      "relative_humidity",
      gfs_fetch("RH", "2_m_above_ground", stat),
      region, date, tz, cycle, init_time, match.arg(legend), breaks,
      limits, transform, buffer, match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
      title, subtitle, caption,
      title_suffix = if (stat == "min") " (daily minimum)" else
        " (daily mean)")
  } else {
    run_map(
      "dew_point",
      gfs_fetch("DPT", "2_m_above_ground", "mean", convert = to_celsius),
      region, date, tz, cycle, init_time, match.arg(legend), breaks,
      limits, transform, buffer, match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
      title, subtitle, caption, title_suffix = " (daily mean)")
  }
}
#' Map wind speed and direction at 10 m
#'
#' Downloads NOAA GFS 10 m wind components for any region and draws
#' daily mean wind speed with direction arrows.
#'
#' @details Definition: wind speed at 10 m above ground, in m/s, with
#'   arrows showing the direction the wind blows towards. Source
#'   variables: GFS `UGRD` (eastward) and `VGRD` (northward) at level
#'   `10_m_above_ground` on the grid chosen by `resolution`, sampled every
#'   3 hours; the components are averaged over the window first, speed
#'   is the magnitude of the mean vector and arrows follow it.
#'   Averaging components first understates speed when the direction
#'   varies during the day, and gusts are not shown. Arrows are drawn
#'   on a coarse grid where speed exceeds 0.5 m/s, with length scaled
#'   by speed. Fixed legend breaks are 0, 2, 4, 6, 8, 10, 14, 18, 24,
#'   32 m/s. Model forecast field, not station observations; terrain
#'   channelling below the grid resolution is not resolved. Valid
#'   range and caching are as for [map_temperature()].
#'
#'   With local `data`, the first raster layer (or the supplied
#'   values) is drawn as speed in m/s without arrows; `arrows` then
#'   has no effect.
#' @inheritParams map_temperature
#' @param arrows Logical scalar, default `TRUE`: draw direction
#'   arrows over the speed field. `FALSE` draws speed only. No effect
#'   with local `data`.
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#'   With `data_only = TRUE` the raster holds speed in m/s (the
#'   magnitude of the mean vector), not the U/V components.
#' @seealso [map_temperature()], [map_fire_weather()].
#' @references NOAA Global Forecast System (GFS),
#'   <https://www.nco.ncep.noaa.gov/pmb/products/gfs/>; data are fetched
#'   through the NOMADS GRIB filter,
#'   <https://nomads.ncep.noaa.gov/info.php?page=gribfilter>, with
#'   the AWS Open Data mirror as backup,
#'   <https://registry.opendata.aws/noaa-gfs-bdp-pds/>.
#'   Boundaries: Natural Earth, <https://www.naturalearthdata.com/>,
#'   via the rnaturalearth package,
#'   <https://docs.ropensci.org/rnaturalearth/>.
#' @examples
#' \dontrun{
#' map_wind()
#' map_wind(region = c(xmin = 70, ymin = 15, xmax = 140, ymax = 55))
#' map_wind(region = "Europe", arrows = FALSE, legend = "continuous")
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  arrows = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  fetch <- function(region_obj, window, cycle, init_time, resolution) {
    init <- resolve_init(window, cycle, init_time)
    spec <- gfs_resolution_spec(resolution)
    progress_note(sprintf(
      "Source: NOAA GFS UGRD/VGRD, cycle %s UTC, resolution %s (%.2f\u00b0); NOMADS first, AWS Open Data backup if unreachable.",
      format(init, "%Y-%m-%d %H", tz = "UTC"), spec$name,
      spec$degrees))
    u <- gfs_daily("UGRD", "10_m_above_ground", window, init,
                   region_obj$bbox, agg = "mean",
                   resolution = resolution)
    v <- gfs_daily("VGRD", "10_m_above_ground", window, init,
                   region_obj$bbox, agg = "mean",
                   resolution = resolution)
    list(
      raster = sqrt(u^2 + v^2),
      source = sprintf(
        "NOAA GFS %.2f\u00b0 forecast (UGRD/VGRD)%s", spec$degrees,
        gfs_source_suffix()),
      cycle = sprintf(
        "GFS cycle %s UTC", format(init, "%Y-%m-%d %H", tz = "UTC")),
      arrows_uv = if (arrows) list(u = u, v = v) else NULL)
  }
  run_map(
    "wind", fetch, region, date, tz, cycle, init_time,
    match.arg(legend), breaks, limits, transform, buffer,
    match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
    title, subtitle, caption,
    title_suffix = " (daily mean)")
}
#' Map downward shortwave radiation at the surface (daily total)
#'
#' Downloads the NOAA GFS surface solar radiation forecast for any
#' region and draws the daily total with a fixed colour scale.
#'
#' @details Definition: downward shortwave (solar) radiation flux at
#'   the surface, integrated over the 24-hour window, in MJ/m^2/day.
#'   Source variable: GFS `DSWRF` at the surface, a 6-hour mean flux
#'   in W/m^2, averaged over the window with overlap weights and
#'   converted by MJ/m^2/day = mean W/m^2 x 0.0864. Fixed legend
#'   breaks are every 5 MJ/m^2/day from 0 to 35. This is incoming
#'   solar radiation under forecast cloud, not top-of-atmosphere
#'   insolation, not net radiation and not photosynthetically active
#'   radiation. Model forecast field. Valid range and caching are as
#'   for [map_temperature()].
#' @inheritParams map_temperature
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#' @seealso [map_uv_index()], [map_evaporation()], [map_temperature()].
#' @references NOAA Global Forecast System (GFS),
#'   <https://www.nco.ncep.noaa.gov/pmb/products/gfs/>; data are fetched
#'   through the NOMADS GRIB filter,
#'   <https://nomads.ncep.noaa.gov/info.php?page=gribfilter>, with
#'   the AWS Open Data mirror as backup,
#'   <https://registry.opendata.aws/noaa-gfs-bdp-pds/>.
#'   Boundaries: Natural Earth, <https://www.naturalearthdata.com/>,
#'   via the rnaturalearth package,
#'   <https://docs.ropensci.org/rnaturalearth/>.
#' @examples
#' \dontrun{
#' map_solar_radiation()
#' map_solar_radiation(region = "Australia", tz = "Australia/Sydney")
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  run_map(
    "solar_radiation",
    gfs_fetch("DSWRF", "surface", "mean6",
              convert = function(r) r * 0.0864),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
    title, subtitle, caption, title_suffix = " (daily total)")
}
#' Map daily maximum UV index
#'
#' Samples the CAMS atmosphere model UV index forecast through the
#' Open-Meteo air-quality API and draws the daily maximum for any
#' region.
#'
#' @details Definition: the UV index is a dimensionless measure of
#'   erythemally weighted ultraviolet radiation at the surface; values
#'   around 3-5 are moderate, 6-7 high, 8-10 very high and 11 or more
#'   extreme in the usual WHO bands, which the fixed legend breaks
#'   (0, 1, 2, 3, 5, 7, 10, 13) roughly follow. Source variable: CAMS
#'   `uv_index` (all-sky; the clear-sky variant is not used), hourly
#'   values aggregated as the maximum over the 24-hour window.
#'
#'   Open-Meteo is a point API, so the map samples a grid of points:
#'   spacing adapts to the extent (minimum 0.25 degree, at most about
#'   2500 points) and the spacing used is stated in the caption, e.g.
#'   a global map is sampled much more coarsely than a country map.
#'   The underlying CAMS global domain is 0.4 degree and 3-hourly with
#'   about 5 days of forecast; Europe has a finer domain. Dates more
#'   than 5 days ahead raise an error. This is a model field, not a
#'   measurement, and does not account for local shade or snow albedo
#'   at a specific site. `cycle` and `init_time` do not apply to this
#'   source and are ignored.
#' @inheritParams map_temperature
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#' @seealso [map_air_quality()], [map_solar_radiation()].
#' @references Copernicus Atmosphere Monitoring Service (CAMS),
#'   <https://atmosphere.copernicus.eu/>, accessed through the
#'   Open-Meteo air-quality API,
#'   <https://open-meteo.com/en/docs/air-quality-api>.
#'   Boundaries: Natural Earth, <https://www.naturalearthdata.com/>,
#'   via the rnaturalearth package,
#'   <https://docs.ropensci.org/rnaturalearth/>.
#' @examples
#' \dontrun{
#' map_uv_index()
#' map_uv_index(region = "CHN", tz = "Asia/Shanghai")
#' map_uv_index(region = "Australia", legend = "continuous")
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  fetch <- function(region_obj, window, cycle, init_time, resolution) {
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
    match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
    title, subtitle, caption,
    title_suffix = " (daily maximum)")
}
#' Map volumetric soil moisture content by soil layer
#'
#' Downloads NOAA GFS soil moisture for one of four soil layers and
#' draws the daily mean for any region.
#'
#' @details Definition: volumetric soil moisture content, the volume
#'   of water per volume of soil, in m^3/m^3. Source variable: GFS
#'   `SOILW` in layers 0-0.1, 0.1-0.4, 0.4-1.0 and 1.0-2.0 m below
#'   ground on the grid chosen by `resolution`, sampled every 3 hours and
#'   averaged over the window. Fixed legend breaks are every
#'   0.05 m^3/m^3 from 0 to 0.5. Values are the model's soil water
#'   fraction, not satellite retrievals or in-situ probes; absolute
#'   levels depend on the model's soil texture map, so spatial
#'   patterns and anomalies are usually more meaningful than levels.
#'   Valid range and caching are as for [map_temperature()].
#' @inheritParams map_temperature
#' @param layer Character scalar naming the soil layer: `"0-10cm"`
#'   (default, surface layer), `"10-40cm"`, `"40-100cm"` or
#'   `"100-200cm"`. Without setting it, the 0-10 cm layer is mapped.
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#' @seealso [map_soil_temperature()], [map_precipitation()].
#' @references NOAA Global Forecast System (GFS),
#'   <https://www.nco.ncep.noaa.gov/pmb/products/gfs/>; data are fetched
#'   through the NOMADS GRIB filter,
#'   <https://nomads.ncep.noaa.gov/info.php?page=gribfilter>, with
#'   the AWS Open Data mirror as backup,
#'   <https://registry.opendata.aws/noaa-gfs-bdp-pds/>.
#'   Boundaries: Natural Earth, <https://www.naturalearthdata.com/>,
#'   via the rnaturalearth package,
#'   <https://docs.ropensci.org/rnaturalearth/>.
#' @examples
#' \dontrun{
#' map_soil_moisture()
#' map_soil_moisture(layer = "40-100cm", region = "CHN",
#'                   tz = "Asia/Shanghai")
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  layer <- match.arg(layer)
  run_map(
    "soil_moisture",
    gfs_fetch("SOILW", soil_level(layer), "mean"),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
    title, subtitle, caption,
    title_suffix = sprintf(" (%s, daily mean)", layer))
}
#' Map soil temperature by soil layer
#'
#' Downloads NOAA GFS soil temperature for one of four soil layers and
#' draws the daily mean for any region.
#'
#' @details Definition: soil temperature in degrees Celsius. Source
#'   variable: GFS `TSOIL` in layers 0-0.1, 0.1-0.4, 0.4-1.0 and
#'   1.0-2.0 m below ground on the grid chosen by `resolution`, sampled every
#'   3 hours and averaged over the window; kelvin values are detected
#'   and converted. Fixed legend breaks are every 5 degrees from -20
#'   to 35. Model field, not soil probe measurements; the surface
#'   layer follows air temperature and radiation closely, deeper
#'   layers lag the seasons. Valid range and caching are as for
#'   [map_temperature()].
#' @inheritParams map_temperature
#' @param layer Character scalar naming the soil layer: `"0-10cm"`
#'   (default, surface layer), `"10-40cm"`, `"40-100cm"` or
#'   `"100-200cm"`. Without setting it, the 0-10 cm layer is mapped.
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#' @seealso [map_soil_moisture()], [map_temperature()].
#' @references NOAA Global Forecast System (GFS),
#'   <https://www.nco.ncep.noaa.gov/pmb/products/gfs/>; data are fetched
#'   through the NOMADS GRIB filter,
#'   <https://nomads.ncep.noaa.gov/info.php?page=gribfilter>, with
#'   the AWS Open Data mirror as backup,
#'   <https://registry.opendata.aws/noaa-gfs-bdp-pds/>.
#'   Boundaries: Natural Earth, <https://www.naturalearthdata.com/>,
#'   via the rnaturalearth package,
#'   <https://docs.ropensci.org/rnaturalearth/>.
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  layer <- match.arg(layer)
  run_map(
    "soil_temperature",
    gfs_fetch("TSOIL", soil_level(layer), "mean", convert = to_celsius),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
    title, subtitle, caption,
    title_suffix = sprintf(" (%s, daily mean)", layer))
}
#' Map particulate matter concentration (PM2.5 or PM10)
#'
#' Samples the CAMS atmosphere model particulate matter forecast
#' through the Open-Meteo air-quality API and draws the 24-hour mean
#' concentration for any region.
#'
#' @details Definitions: PM2.5 is fine particulate matter with
#'   diameter at most 2.5 micrometres, PM10 particulate matter with
#'   diameter at most 10 micrometres; both are mapped as mass
#'   concentration in micrograms per cubic metre (ug/m^3), averaged
#'   over the 24-hour window. Concentrations only: no national AQI
#'   and no composite index, because AQI scales differ by country.
#'   Fixed legend breaks: PM2.5 at 0, 5, 10, 15, 25, 35, 55, 75, 110,
#'   150, 250; PM10 at 0, 10, 20, 30, 50, 75, 100, 150, 250, 400
#'   ug/m^3, with a square-root colour transform by default.
#'
#'   Source variables: CAMS `pm2_5` / `pm10`. Open-Meteo is a point
#'   API, so the map samples a grid of points: spacing adapts to the
#'   extent (minimum 0.25 degree, at most about 2500 points) and the
#'   spacing used is stated in the caption. The underlying CAMS global
#'   domain is 0.4 degree and 3-hourly with about 5 days of forecast;
#'   Europe has a finer 0.1 degree hourly domain, and the two domains
#'   are not coupled, so values can step at the domain edge. Dates
#'   more than 5 days ahead raise an error. This is a model field, not
#'   station measurements, and accuracy varies by region; local
#'   sources such as traffic are not resolved. `cycle` and
#'   `init_time` do not apply to this source and are ignored.
#' @inheritParams map_temperature
#' @param pollutant Character scalar: `"pm2.5"` (default) or `"pm10"`.
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#' @seealso [map_uv_index()], [map_wind()].
#' @references Copernicus Atmosphere Monitoring Service (CAMS),
#'   <https://atmosphere.copernicus.eu/>, accessed through the
#'   Open-Meteo air-quality API,
#'   <https://open-meteo.com/en/docs/air-quality-api>.
#'   Boundaries: Natural Earth, <https://www.naturalearthdata.com/>,
#'   via the rnaturalearth package,
#'   <https://docs.ropensci.org/rnaturalearth/>.
#' @examples
#' \dontrun{
#' map_air_quality()
#' map_air_quality(pollutant = "pm10", region = "Europe")
#' map_air_quality(region = "CHN", tz = "Asia/Shanghai",
#'                 legend = "continuous")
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  pollutant <- match.arg(pollutant)
  variable <- if (pollutant == "pm2.5") "pm2_5" else "pm10"
  fetch <- function(region_obj, window, cycle, init_time, resolution) {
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
    match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
    title, subtitle, caption,
    title_suffix = " (24 h mean)")
}
#' Map potential evaporation (daily total)
#'
#' Downloads the NOAA GFS potential evaporation forecast for any
#' region and draws the daily total with a fixed colour scale.
#'
#' @details Definition: potential evaporation in mm/day, the
#'   atmospheric evaporative demand over a wet surface in the model.
#'   Source variable: GFS `PEVPR` at the surface, a 6-hour mean
#'   potential evaporation rate in W/m^2, averaged over the window
#'   with overlap weights and converted with the latent heat of
#'   vaporisation, mm/day = W/m^2 x 86400 / 2.45e6. Fixed legend
#'   breaks are every 1 mm/day from 0 to 10 (the legend label reads
#'   "Poten. evap. (mm/day)"). Potential evaporation is not actual
#'   evapotranspiration and not Penman-Monteith reference
#'   evapotranspiration; values can be slightly negative under
#'   condensation, and are then squished to the lowest colour. Model
#'   forecast field. Valid range and caching are as for
#'   [map_temperature()].
#' @inheritParams map_temperature
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#' @seealso [map_solar_radiation()], [map_vpd()],
#'   [map_precipitation()].
#' @references NOAA Global Forecast System (GFS),
#'   <https://www.nco.ncep.noaa.gov/pmb/products/gfs/>; data are fetched
#'   through the NOMADS GRIB filter,
#'   <https://nomads.ncep.noaa.gov/info.php?page=gribfilter>, with
#'   the AWS Open Data mirror as backup,
#'   <https://registry.opendata.aws/noaa-gfs-bdp-pds/>.
#'   Boundaries: Natural Earth, <https://www.naturalearthdata.com/>,
#'   via the rnaturalearth package,
#'   <https://docs.ropensci.org/rnaturalearth/>.
#' @examples
#' \dontrun{
#' map_evaporation()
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  run_map(
    "evaporation",
    gfs_fetch("PEVPR", "surface", "mean6",
              convert = function(r) r * 86400 / 2.45e6),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
    title, subtitle, caption, title_suffix = " (daily total)")
}

# Shared fetch for the two derived temperature/humidity indicators.
derived_fetch <- function(
  derive,
  source_label) {
  function(region_obj, window, cycle, init_time, resolution) {
    init <- resolve_init(window, cycle, init_time)
    spec <- gfs_resolution_spec(resolution)
    progress_note(sprintf(
      "Source: NOAA GFS TMP/RH, cycle %s UTC, resolution %s (%.2f\u00b0); NOMADS first, AWS Open Data backup if unreachable.",
      format(init, "%Y-%m-%d %H", tz = "UTC"), spec$name,
      spec$degrees))
    offsets <- seq(0, 21, by = 3)
    start_h <- as.numeric(
      difftime(window$start, init, units = "hours"))
    hours <- unique(vapply(start_h + offsets, available_hour, numeric(1)))
    progress_add_total(2 * length(hours))
    fields <- lapply(hours, function(hour) {
      temp <- to_celsius(gfs_field(
        "TMP", "2_m_above_ground", hour, init, region_obj$bbox,
        resolution))
      rh <- gfs_field(
        "RH", "2_m_above_ground", hour, init, region_obj$bbox,
        resolution)
      rh <- terra::resample(rh, temp, method = "bilinear")
      derive(temp, rh)
    })
    list(
      raster = terra::app(
        terra::rast(fields), fun = max, na.rm = TRUE),
      source = paste0(source_label, gfs_source_suffix()),
      cycle = sprintf(
        "GFS cycle %s UTC", format(init, "%Y-%m-%d %H", tz = "UTC")))
  }
}
#' Map vapor pressure deficit (daily maximum)
#'
#' Derives vapor pressure deficit from NOAA GFS 2 m temperature and
#' relative humidity and draws the daily maximum for any region.
#'
#' @details Definition: vapor pressure deficit (VPD) is saturation
#'   vapor pressure minus actual vapor pressure at 2 m, in kPa; higher
#'   VPD means stronger atmospheric drying demand on plants. It is
#'   computed every 3 hours from GFS `TMP` and `RH` at 2 m using the
#'   Tetens formula for saturation vapor pressure,
#'   es = 0.6108 exp(17.27 T / (T + 237.3)) kPa with T in degrees
#'   Celsius, VPD = es (1 - RH/100), and aggregated as the daily
#'   maximum, the ecologically relevant summary for plant water
#'   stress. Fixed legend breaks are 0, 0.5, 1, 1.5, 2, 2.5, 3, 4,
#'   5 kPa. A derived model quantity, not a direct observation; it
#'   inherits GFS temperature and humidity biases. Valid range and
#'   caching are as for [map_temperature()].
#' @inheritParams map_temperature
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#' @seealso [map_humidity()], [map_heat_index()], [map_evaporation()].
#' @references Tetens, O. (1930). Uber einige meteorologische
#'   Begriffe. Zeitschrift fur Geophysik, 6, 297-309; formula as used
#'   in FAO Irrigation and Drainage Paper 56,
#'   <https://www.fao.org/4/x0490e/x0490e00.htm>. Input fields: NOAA
#'   Global Forecast System (GFS),
#'   <https://www.nco.ncep.noaa.gov/pmb/products/gfs/>.
#' @examples
#' \dontrun{
#' map_vpd()
#' map_vpd(region = "CHN", tz = "Asia/Shanghai", legend = "continuous")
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  run_map(
    "vpd",
    derived_fetch(vpd_raster,
                  "Derived from NOAA GFS TMP/RH"),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
    title, subtitle, caption, title_suffix = " (daily maximum)")
}
#' Map heat index (daily maximum apparent temperature)
#'
#' Derives the heat index from NOAA GFS 2 m temperature and relative
#' humidity and draws the daily maximum for any region.
#'
#' @details Definition: the heat index is an apparent temperature in
#'   degrees Celsius combining air temperature and relative humidity:
#'   how hot it feels to a person in shade with light wind. It is
#'   computed every 3 hours from GFS `TMP` and `RH` at 2 m with the
#'   Rothfusz (1990) regression used by the US National Weather
#'   Service (based on Steadman's apparent temperature), including the
#'   low- and high-humidity adjustments, and aggregated as the daily
#'   maximum. Fixed legend breaks are every 5 degrees from 15 to 50.
#'   It is not a full thermal comfort model: solar radiation, wind,
#'   clothing and acclimatisation are not included, so sun-exposed
#'   conditions feel hotter. A derived model quantity. Valid range
#'   and caching are as for [map_temperature()].
#' @inheritParams map_temperature
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#' @seealso [map_temperature()], [map_humidity()], [map_vpd()].
#' @references Rothfusz, L. P. (1990). The heat index equation (or,
#'   more than you ever wanted to know about heat index). NWS
#'   Technical Attachment SR 90-23. Steadman, R. G. (1979). The
#'   assessment of sultriness. Part I: A temperature-humidity index
#'   based on human physiology and clothing science. Journal of
#'   Applied Meteorology, 18, 861-873. Input fields: NOAA Global
#'   Forecast System (GFS),
#'   <https://www.nco.ncep.noaa.gov/pmb/products/gfs/>.
#' @examples
#' \dontrun{
#' map_heat_index()
#' map_heat_index(region = "India", tz = "Asia/Kolkata")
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  run_map(
    "heat_index",
    derived_fetch(heat_index_raster, "Derived from NOAA GFS TMP/RH"),
    region, date, tz, cycle, init_time, match.arg(legend), breaks,
    limits, transform, buffer, match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
    title, subtitle, caption, title_suffix = " (daily maximum)")
}
#' Map the Canadian Fire Weather Index System (FWI and components)
#'
#' Downloads daily Canadian Forest Fire Weather Index System values
#' from the NASA Global Fire WEather Database (GFWED) and draws them
#' for any region.
#'
#' @details The Canadian Forest Fire Weather Index System (van Wagner
#'   1987) combines three fuel moisture codes with different memory:
#'   FFMC (Fine Fuel Moisture Code, surface litter, responds in days),
#'   DMC (Duff Moisture Code, about two weeks) and DC (Drought Code,
#'   about seven weeks); from these come ISI (Initial Spread Index),
#'   BUI (Buildup Index) and the headline FWI (Fire Weather Index).
#'   All are dimensionless; FWI is unbounded and commonly ranges
#'   0-100+. Fixed legend breaks for FWI are 0, 5, 10, 20, 30, 40, 50,
#'   70, 100, with a square-root colour transform by default. Danger
#'   classes need local calibration: the fixed breaks are for
#'   comparability, not a universal danger rating.
#'
#'   GFWED calculates the indices from 12:00 local time temperature,
#'   relative humidity and wind, daily snow depth and previous-24-hour
#'   precipitation. The value for `date` is therefore a local-noon
#'   based daily value: `tz` does not re-aggregate it, and `cycle` /
#'   `init_time` do not apply and are ignored.
#'
#'   Two source versions exist. GEOS-5: global 0.25 degree,
#'   near-real-time analysis plus experimental forecasts about 7-8
#'   days ahead, labelled experimental by NASA, not an operational
#'   product (the caption says so); daily files appear with about
#'   1-2 days latency, so today/tomorrow may not be published yet and
#'   the function then errors rather than drawing a substitute.
#'   MERRA-2: global 0.5 x 2/3 degree reanalysis from 1981 with about
#'   2 months latency; its values are not perfectly continuous with
#'   the GEOS-5 version. Dates more than 8 days ahead raise an error.
#' @inheritParams map_temperature
#' @param index Character scalar naming the component to map: `"fwi"`
#'   (default), `"ffmc"`, `"dmc"`, `"dc"`, `"isi"` or `"bui"` (see
#'   Details).
#' @param source Character scalar: `"auto"` (default) uses GEOS-5 for
#'   dates from 60 days ago onwards and MERRA-2 for older dates;
#'   `"geos5"` or `"merra2"` forces one version. The version actually
#'   used is named in the caption and metadata.
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#' @seealso [map_temperature()], [map_humidity()], [map_wind()],
#'   [map_precipitation()].
#' @references Field, R. D., et al. (2015). Development of a global
#'   fire weather database. Natural Hazards and Earth System
#'   Sciences, 15, 1407-1423,
#'   <https://doi.org/10.5194/nhess-15-1407-2015>. van Wagner, C. E.
#'   (1987). Development and structure of the Canadian Forest Fire
#'   Weather Index System. Forestry Technical Report 35, Canadian
#'   Forestry Service. Data: NASA Global Fire WEather Database,
#'   <https://data.giss.nasa.gov/impacts/gfwed/>.
#' @examples
#' \dontrun{
#' map_fire_weather()
#' map_fire_weather(index = "dc", region = "Australia")
#' map_fire_weather(index = "ffmc", region = "Canada",
#'                  date = "2026-08-15", source = "merra2")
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
  resolution = c("medium", "high", "low"),
  progress = TRUE,
  title = NULL,
  subtitle = NULL,
  caption = NULL) {
  index <- match.arg(index)
  source <- match.arg(source)
  fetch <- function(region_obj, window, cycle, init_time, resolution) {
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
    match.arg(clip), crs, data, data_only, match.arg(resolution), progress,
    title, subtitle, caption)
}
#' Map your own local data with the forecast map engine
#'
#' Draws arbitrary local data with the same boundaries, projections,
#' legend style and ggplot2 behaviour as the forecast `map_*()`
#' functions, but with your own label, unit, palette and breaks.
#'
#' @details Unlike the indicator functions there is no fixed scale:
#'   by default `breaks` are the 9 quantiles (0, 12.5, ..., 100
#'   percent) of the mapped values, so colours are not comparable
#'   between different datasets unless you supply the same `breaks`
#'   and `limits` yourself. The caption marks the source as user
#'   data. No hillshade is added; use [add_hillshade()] afterwards if
#'   wanted.
#' @param data Local data to map, one of:
#'   * a `terra` `SpatRaster` (first layer used if several);
#'   * an `sf`/`sfc` object of polygons or points, using its `value`
#'     column if present, else the first numeric column;
#'   * a data frame with longitude/latitude columns named `lon`/`lat`
#'     (or `longitude`/`latitude`, or `x`/`y`) plus a `value` column
#'     (or another numeric column), one row per grid point;
#'   * a local file path: GeoTIFF (`.tif`), NetCDF (`.nc`), GRIB
#'     (`.grib`/`.grib2`), GeoJSON (`.geojson`), shapefile (`.shp`),
#'     GeoPackage (`.gpkg`) or CSV with lon/lat/value columns, e.g.
#'     `data = "ndvi.tif"`.
#'
#'   Raster and vector input must carry a CRS; a missing CRS is an
#'   error, never a guess. Data are reprojected to
#'   longitude/latitude and cropped to the region extent; point data
#'   are rasterised onto a grid over their extent.
#' @param label Character scalar, legend title and default plot title.
#'   Default `"Value"`, e.g. `label = "NDVI"`.
#' @param unit Character scalar or `NULL` (default): unit shown in
#'   brackets after the label in the legend, e.g. `unit = "mm"` gives
#'   legend title `"Rainfall (mm)"` for `label = "Rainfall"`.
#' @param palette Character vector of anchor colours from low to
#'   high, e.g. `c("#313695", "#ffffbf", "#a50026")`. Default is a
#'   blue-yellow-red ramp. Discrete bin colours are sampled from this
#'   ramp; the continuous bar interpolates through the anchors.
#' @param region Region to map, one of:
#'   * `"USA"` (default): United States preset with Alaska and Hawaii
#'     shown as not-to-scale insets at lower left, still carrying real
#'     data. `"US"` and `"United States of America"` select the same
#'     preset.
#'   * `"global"` (or `"world"`): whole world, longitude -180 to 180,
#'     latitude -60 to 85 (Antarctica excluded), Robinson projection.
#'   * A continent name: `"Africa"`, `"Asia"`, `"Europe"`,
#'     `"North America"`, `"South America"` or `"Oceania"`.
#'   * A country: ISO 3166-1 alpha-3 code (`"CHN"`, `"FRA"`), alpha-2
#'     code (`"CN"`, `"FR"`) or English name (`"China"`, `"France"`),
#'     case-insensitive. `"CHN"`/`"CN"`/`"China"` merge Taiwan, Hong
#'     Kong and Macao into China for extent, clipping and admin-1
#'     display, although Natural Earth lists them as separate
#'     geounits. Unknown names error with near-match suggestions;
#'     ambiguous names error asking for an ISO code.
#'   * A first-level admin unit (state, province or region) by
#'     English name (`"California"`, `"Shandong"`), ISO 3166-2 code
#'     (`"US-CA"`, `"CN-SD"`) or Chinese name with or without the
#'     province/city suffix (`"山东"` or `"山东省"` for
#'     Shandong, `"北京"` for Beijing). Country matching wins first, so
#'     `"CA"` is Canada and `"Georgia"` is the country; use the
#'     ISO 3166-2 code for the US state. Ambiguous unit names error
#'     listing the candidates with their countries; use the
#'     ISO 3166-2 code to disambiguate. The map label reads e.g.
#'     `"California, United States of America"`.
#'   * A named numeric bounding box of length 4 in degrees, exactly
#'     `c(xmin = , ymin = , xmax = , ymax = )`, e.g.
#'     `c(xmin = 70, ymin = 15, xmax = 140, ymax = 55)`.
#'   * An `sf`/`sfc` polygon object, transformed to EPSG:4326; its
#'     bounding box sets the extent.
#'
#'   Country boundaries and first-level admin boundaries (states,
#'   provinces) come from Natural Earth at scale 10 via rnaturalearth;
#'   admin-1 lines are drawn when available for the country. Name and
#'   code lists: ISO 3166 country codes,
#'   <https://www.iso.org/iso-3166-country-codes.html>; ISO 3166-2
#'   subdivision codes, <https://www.iso.org/iso-3166-country-codes.html>
#'   (see also the Wikipedia list of ISO 3166-2 codes per country);
#'   the exact names this package matches are the Natural Earth
#'   admin-0/admin-1 names, browsable via
#'   `rnaturalearth::ne_countries()` and `rnaturalearth::ne_states()`,
#'   documented at <https://docs.ropensci.org/rnaturalearth/>.
#' @param legend Character scalar: `"discrete"` (default) draws fixed
#'   colour classes with a stepped colour bar; `"continuous"` draws a
#'   smooth gradient colour bar using the same palette anchors and the
#'   same fixed limits, so colours stay comparable across regions and
#'   dates either way.
#' @param buffer Numeric scalar, degrees added on every side of the
#'   region extent, e.g. `buffer = 2`. Default `0`. Applies to
#'   country, continent, bounding-box and `sf` regions; ignored for
#'   the `"global"` and United States presets, whose extents are fixed.
#' @param clip Character scalar: `"none"` (default) shows the raster
#'   across the whole extent, including neighbouring areas;
#'   `"region"` masks the raster to the region boundary polygon.
#' @param crs `NULL` (default) for automatic projection: Robinson for
#'   `"global"`, Lambert azimuthal equal-area centred on the region
#'   otherwise, Lambert conformal conic layout for the United States
#'   preset. Or a PROJ string overriding it, e.g.
#'   `crs = "+proj=robin +lon_0=0 +datum=WGS84 +units=m +no_defs"`.
#'   The override is ignored for the United States preset, whose
#'   inset layout fixes its projections.
#' @param data_only Logical scalar, default `FALSE`. `TRUE` returns
#'   the underlying raster instead of building a plot (see Value).
#' @param title,subtitle,caption Character scalars or `NULL`
#'   (default). `NULL` builds labels from the indicator, region, valid
#'   window, source and cycle, e.g. title `"Air temperature at 2 m
#'   (daily mean)"`. Supply a string to replace one, or `""` to blank
#'   it. They can also be changed afterwards with
#'   `+ ggplot2::labs(...)`.
#' @param breaks `NULL` (default) uses quantile breaks of the data
#'   (see Details); or a numeric vector of at least two increasing
#'   values, e.g. `breaks = c(0, 0.2, 0.4, 0.6, 0.8)`. (`"auto"` is
#'   not needed here; quantiles are already the default.)
#' @param limits Numeric vector of length 2, `c(min, max)`, colour
#'   scale limits; default `NULL` uses `range(breaks)`. Values
#'   outside are squished to the end colours.
#' @param transform Character scalar: `"identity"` (default),
#'   `"sqrt"` or `"log1p"` colour scale transform, for skewed data.
#' @return A `ggplot` object (class `ggplot`) with standard ggplot2
#'   fill scale, guides, labs and [theme_forecast()] theme, so any
#'   element can be overridden afterwards, e.g.
#'   `+ ggplot2::scale_fill_viridis_c()`,
#'   `+ ggplot2::guides(fill = ggplot2::guide_colourbar())`,
#'   `+ ggplot2::theme(legend.position = "top")` or
#'   `+ ggplot2::labs(title = "My title")`. Metadata is attached as
#'   `attr(plot, "forecastRmap")`, a list with elements `indicator`,
#'   `date`, `tz`, `source`, `cycle`, `region`, `preset`, `boundary`,
#'   `crs` and `bbox` (the last two describe the main panel and are
#'   what [add_hillshade()] reads). For the United States preset the
#'   Alaska/Hawaii insets are pre-rendered panels: scale, guide, theme
#'   and label overrides apply to the main (contiguous US) panel only.
#'   If `data_only = TRUE`, a `terra` `SpatRaster` in longitude/latitude
#'   (EPSG:4326) cropped to the region, with
#'   `attr(raster, "forecastRmap")` holding `indicator`, `region`,
#'   `date`, `tz`, `source` and `cycle`; no plot is built.
#'   For `map_custom()` the metadata holds `indicator = "custom"` and
#'   `source = "User data"` (no date/cycle), and `data_only = TRUE`
#'   returns the coerced raster without metadata attributes.
#' @seealso [map_temperature()] for the shared arguments and for
#'   mapping local data on a fixed indicator scale via its `data`
#'   argument; [add_hillshade()], [theme_forecast()].
#' @examples
#' grid <- expand.grid(lon = seq(100, 120, by = 2),
#'                     lat = seq(25, 40, by = 2))
#' grid$value <- sin(grid$lon / 10) + cos(grid$lat / 10)
#' map_custom(grid, label = "Example index", region = "CHN")
#' map_custom(grid, label = "Example index", unit = "units",
#'            region = "CHN", legend = "continuous",
#'            breaks = c(-2, -1, 0, 1, 2))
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
