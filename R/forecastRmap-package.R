#' forecastRmap: Daily Weather Forecast Maps for Any Region
#'
#' Draws daily weather forecast maps for the whole world, a continent,
#' a country, a bounding box or a custom polygon, using ggplot2. One
#' function per variable family downloads forecast fields, aggregates
#' them over a 24-hour window in a chosen time zone (UTC by default,
#' so maps are comparable), and returns an ordinary ggplot object with
#' fixed legend scales: the same colour means the same value for every
#' region and date unless the user overrides breaks, limits, palette,
#' scale, guides, theme or labels the ggplot2 way.
#'
#' @section Map functions:
#' * [map_precipitation()] - 24-hour precipitation total (mm),
#'   classified into rain/sleet/snow.
#' * [map_temperature()] - 2 m air temperature (degrees C), daily
#'   mean/maximum/minimum. Its help page documents the arguments
#'   shared by all map functions.
#' * [map_humidity()] - 2 m relative humidity (percent) or dew point
#'   (degrees C).
#' * [map_wind()] - 10 m wind speed (m/s) with direction arrows.
#' * [map_solar_radiation()] - downward shortwave radiation at the
#'   surface (MJ/m^2/day).
#' * [map_uv_index()] - daily maximum UV index (dimensionless).
#' * [map_soil_moisture()] - volumetric soil moisture (m^3/m^3) in
#'   four layers.
#' * [map_soil_temperature()] - soil temperature (degrees C) in four
#'   layers.
#' * [map_air_quality()] - PM2.5 or PM10 concentration (ug/m^3),
#'   24-hour mean; concentrations only, no AQI.
#' * [map_evaporation()] - potential evaporation (mm/day).
#' * [map_vpd()] - vapor pressure deficit (kPa), daily maximum.
#' * [map_heat_index()] - heat index (degrees C), daily maximum.
#' * [map_fire_weather()] - Canadian Fire Weather Index System (FWI,
#'   FFMC, DMC, DC, ISI, BUI), dimensionless.
#' * [map_custom()] - your own local raster, vector, tabular or file
#'   data with the same engine.
#' * [add_hillshade()] - add DEM shaded relief under a finished map;
#'   hillshade is never added by default.
#' * [theme_forecast()] - the house ggplot2 theme.
#'
#'   Every `map_*()` function also accepts local `data` instead of
#'   downloading, and `data_only = TRUE` returns the underlying
#'   `terra` raster instead of a plot. Regions may be `"global"`, a
#'   continent, a country ISO code or English name (`"CHN"` merges
#'   Taiwan, Hong Kong and Macao), a state/province name or
#'   ISO 3166-2 code (`"California"`, `"US-CA"`, `"Shandong"`,
#'   `"CN-SD"`), a named bounding box or an `sf` polygon; the default
#'   region is `"USA"` with Alaska/Hawaii insets. Boundaries are
#'   Natural Earth scale 10 via rnaturalearth. Downloads show a
#'   progress bar with explanatory messages by default
#'   (`progress = FALSE` or `options(forecastRmap.progress = FALSE)`
#'   silences them), and the default valid date is tomorrow.
#'
#' @section Data sources:
#' Three backends, each with its own valid range; out-of-range dates
#' raise a clear error instead of drawing a substitute map.
#' * NOAA GFS forecast via the NOMADS GRIB filter, with the AWS
#'   Open Data mirror (`noaa-gfs-bdp-pds`) as automatic backup when
#'   NOMADS is unreachable (precipitation, temperature, humidity,
#'   wind, solar radiation, soil moisture/temperature, potential
#'   evaporation, and the inputs for VPD and heat index): roughly
#'   the last 10 days to about 16 days ahead. Download resolution is
#'   set by `resolution`: `"medium"` (0.5 degree, default), `"high"`
#'   (0.25 degree) or `"low"` (1 degree).
#' * CAMS atmosphere model via the Open-Meteo air-quality API
#'   (PM2.5, PM10, UV index), sampled on a point grid whose spacing is
#'   stated in the caption: about 5 days ahead.
#' * NASA GFWED Canadian Fire Weather Index System: GEOS-5
#'   near-real-time plus experimental forecasts about 7-8 days ahead,
#'   MERRA-2 reanalysis back to 1981.
#'
#'   Downloads are cached under
#'   `tools::R_user_dir("forecastRmap", "cache")`. All fields are model
#'   forecasts or reanalyses, not station observations; each help
#'   page states its definition, unit, aggregation and caveats.
#'
#' @section Installation:
#' The package is distributed from GitHub only, not CRAN, because it
#' depends on rnaturalearthhires (Natural Earth scale-10 data), which
#' is not on CRAN. Install that first from the rOpenSci repository,
#' then the package from GitHub:
#'
#' \preformatted{
#' install.packages("rnaturalearthhires",
#'                  repos = c("https://packages.ropensci.org",
#'                            "https://cloud.r-project.org"))
#' remotes::install_github("NorthViz/forecastR_map")
#' }
#'
#' @references NOAA GFS <https://www.nco.ncep.noaa.gov/pmb/products/gfs/>;
#'   NOMADS GRIB filter
#'   <https://nomads.ncep.noaa.gov/info.php?page=gribfilter>; AWS Open
#'   Data GFS mirror <https://registry.opendata.aws/noaa-gfs-bdp-pds/>;
#'   CAMS via
#'   Open-Meteo <https://open-meteo.com/en/docs/air-quality-api>; NASA
#'   GFWED <https://data.giss.nasa.gov/impacts/gfwed/>; Natural Earth
#'   <https://www.naturalearthdata.com/> via rnaturalearth
#'   <https://docs.ropensci.org/rnaturalearth/>.
#' @keywords internal
#' @importFrom rlang .data
"_PACKAGE"
