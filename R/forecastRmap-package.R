#' forecastRmap: Daily Weather Forecast Maps for Any Region
#'
#' Draws daily weather forecast maps for the whole world, a continent, a
#' country, or a custom area, using ggplot2. One function per variable
#' family downloads forecast fields from NOAA GFS, CAMS via Open-Meteo,
#' or NASA GFWED, aggregates them over a 24-hour window in a chosen time
#' zone, and returns an ordinary ggplot object with fixed, comparable
#' legend scales. Users can also map their own local data with the same
#' engine, and add a DEM hillshade to a finished map with
#' [add_hillshade()].
#'
#' @keywords internal
#' @importFrom rlang .data
"_PACKAGE"
