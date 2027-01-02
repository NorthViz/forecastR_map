# ---- fixed indicator scales ----
# Breaks and palettes are fixed per indicator so the same colour means the
# same value for every region and date. `anchors` are colours placed at the
# break values; discrete bin colours are sampled from the same ramp.

indicator_scales <- list(
  precipitation = list(
    title = "Precipitation",
    label = "Precipitation (mm)",
    unit = "mm",
    breaks = c(0, 0.1, 1, 2.5, 5, 10, 25, 50, 100),
    anchors = c("#f7fbff", "#deebf7", "#c6dbef", "#9ecae1", "#6baed6",
                "#3182bd", "#08519c", "#08306b", "#3b0f70"),
    transform = "sqrt"),
  temperature = list(
    title = "Air temperature at 2 m",
    label = "Temperature (\u00b0C)",
    unit = "\u00b0C",
    breaks = seq(-35, 45, by = 5),
    anchors = c("#313695", "#4575b4", "#74add1", "#abd9e9", "#e0f3f8",
                "#ffffbf", "#fee090", "#fdae61", "#f46d43", "#d73027",
                "#a50026"),
    transform = "identity"),
  dew_point = list(
    title = "Dew point temperature at 2 m",
    label = "Dew point (\u00b0C)",
    unit = "\u00b0C",
    breaks = seq(-20, 30, by = 5),
    anchors = c("#8c510a", "#bf812d", "#dfc27d", "#f6e8c3", "#c7eae5",
                "#80cdc1", "#35978f", "#01665e"),
    transform = "identity"),
  relative_humidity = list(
    title = "Relative humidity at 2 m",
    label = "Relative humidity (%)",
    unit = "%",
    breaks = seq(0, 100, by = 10),
    anchors = c("#fff5eb", "#fee6ce", "#fdd0a2", "#fdae6b", "#fd8d3c",
                "#74c476", "#41ab5d", "#238b45", "#006d2c", "#00441b",
                "#08306b"),
    transform = "identity"),
  wind = list(
    title = "Wind speed and direction at 10 m",
    label = "Wind speed (m/s)",
    unit = "m/s",
    breaks = c(0, 2, 4, 6, 8, 10, 14, 18, 24, 32),
    anchors = c("#f7fcf5", "#e5f5e0", "#c7e9c0", "#a1d99b", "#74c476",
                "#41ab5d", "#238b45", "#006d2c", "#00441b", "#542788"),
    transform = "identity"),
  solar_radiation = list(
    title = "Downward shortwave radiation at the surface",
    label = "Solar radiation (MJ/m\u00b2/day)",
    unit = "MJ/m\u00b2/day",
    breaks = seq(0, 35, by = 5),
    anchors = c("#2c115f", "#721f81", "#b73779", "#f1605d", "#feb078",
                "#fcfdbf"),
    transform = "identity"),
  uv_index = list(
    title = "UV index",
    label = "UV index",
    unit = "",
    breaks = c(0, 1, 2, 3, 5, 7, 10, 13),
    anchors = c("#4a9850", "#8cc63f", "#d9e021", "#fcee21", "#fbb03b",
                "#f15a24", "#ed1c24", "#92278f"),
    transform = "identity"),
  soil_moisture = list(
    title = "Volumetric soil moisture content",
    label = "Soil moisture (m\u00b3/m\u00b3)",
    unit = "m\u00b3/m\u00b3",
    breaks = seq(0, 0.5, by = 0.05),
    anchors = c("#8c510a", "#bf812d", "#dfc27d", "#f6e8c3", "#c7eae5",
                "#80cdc1", "#35978f", "#01665e", "#08306b"),
    transform = "identity"),
  soil_temperature = list(
    title = "Soil temperature",
    label = "Soil temperature (\u00b0C)",
    unit = "\u00b0C",
    breaks = seq(-20, 35, by = 5),
    anchors = c("#313695", "#4575b4", "#74add1", "#abd9e9", "#e0f3f8",
                "#ffffbf", "#fee090", "#fdae61", "#f46d43", "#d73027",
                "#a50026"),
    transform = "identity"),
  pm2.5 = list(
    title = "Fine particulate matter (PM2.5)",
    label = "PM2.5 (\u00b5g/m\u00b3)",
    unit = "\u00b5g/m\u00b3",
    breaks = c(0, 5, 10, 15, 25, 35, 55, 75, 110, 150, 250),
    anchors = c("#4a9850", "#8cc63f", "#d9e021", "#fcee21", "#fbb03b",
                "#f15a24", "#ed1c24", "#a50026", "#7e0023", "#4a0e2e",
                "#2b0a1e"),
    transform = "sqrt"),
  pm10 = list(
    title = "Particulate matter (PM10)",
    label = "PM10 (\u00b5g/m\u00b3)",
    unit = "\u00b5g/m\u00b3",
    breaks = c(0, 10, 20, 30, 50, 75, 100, 150, 250, 400),
    anchors = c("#4a9850", "#8cc63f", "#d9e021", "#fcee21", "#fbb03b",
                "#f15a24", "#ed1c24", "#a50026", "#7e0023", "#4a0e2e"),
    transform = "sqrt"),
  evaporation = list(
    title = "Potential evaporation",
    label = "Poten. evap. (mm/day)",
    unit = "mm/day",
    breaks = seq(0, 10, by = 1),
    anchors = c("#f7fbff", "#deebf7", "#c6dbef", "#9ecae1", "#6baed6",
                "#fdae61", "#f46d43", "#d73027", "#a50026"),
    transform = "identity"),
  vpd = list(
    title = "Vapor pressure deficit",
    label = "VPD (kPa)",
    unit = "kPa",
    breaks = c(0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5),
    anchors = c("#08306b", "#2171b5", "#6baed6", "#c6dbef", "#ffffbf",
                "#fee090", "#fdae61", "#f46d43", "#a50026"),
    transform = "identity"),
  heat_index = list(
    title = "Heat index",
    label = "Heat index (\u00b0C)",
    unit = "\u00b0C",
    breaks = seq(15, 50, by = 5),
    anchors = c("#4575b4", "#74add1", "#abd9e9", "#e0f3f8", "#ffffbf",
                "#fee090", "#fdae61", "#f46d43", "#d73027", "#a50026"),
    transform = "identity"),
  fwi = list(
    title = "Fire Weather Index",
    label = "FWI",
    unit = "",
    breaks = c(0, 5, 10, 20, 30, 40, 50, 70, 100),
    anchors = c("#4a9850", "#8cc63f", "#d9e021", "#fcee21", "#fbb03b",
                "#f15a24", "#ed1c24", "#a50026", "#4a0e2e"),
    transform = "sqrt"),
  ffmc = list(
    title = "Fine Fuel Moisture Code",
    label = "FFMC",
    unit = "",
    breaks = c(0, 70, 80, 85, 88, 90, 92, 94, 96, 100),
    anchors = c("#4a9850", "#8cc63f", "#d9e021", "#fcee21", "#fbb03b",
                "#f15a24", "#ed1c24", "#a50026", "#4a0e2e", "#2b0a1e"),
    transform = "identity"),
  dmc = list(
    title = "Duff Moisture Code",
    label = "DMC",
    unit = "",
    breaks = c(0, 10, 20, 30, 50, 75, 100, 150),
    anchors = c("#4a9850", "#8cc63f", "#d9e021", "#fcee21", "#fbb03b",
                "#f15a24", "#ed1c24", "#a50026"),
    transform = "sqrt"),
  dc = list(
    title = "Drought Code",
    label = "DC",
    unit = "",
    breaks = c(0, 100, 200, 300, 400, 600, 800),
    anchors = c("#4a9850", "#d9e021", "#fcee21", "#fbb03b", "#f15a24",
                "#ed1c24", "#a50026"),
    transform = "identity"),
  isi = list(
    title = "Initial Spread Index",
    label = "ISI",
    unit = "",
    breaks = c(0, 2, 5, 10, 15, 20, 30),
    anchors = c("#4a9850", "#d9e021", "#fcee21", "#fbb03b", "#f15a24",
                "#ed1c24", "#a50026"),
    transform = "sqrt"),
  bui = list(
    title = "Buildup Index",
    label = "BUI",
    unit = "",
    breaks = c(0, 20, 40, 60, 80, 100, 150, 200),
    anchors = c("#4a9850", "#8cc63f", "#d9e021", "#fcee21", "#fbb03b",
                "#f15a24", "#ed1c24", "#a50026", "#4a0e2e"),
    transform = "sqrt")
)

# Colours for discrete bins, sampled from the anchor ramp at bin midpoints
# (in transformed space when a transform is in use).
bin_colours <- function(
  breaks,
  anchors,
  transform = "identity") {
  ramp <- grDevices::colorRampPalette(anchors)
  mids <- (breaks[-length(breaks)] + breaks[-1]) / 2
  if (transform == "sqrt") {
    pos <- sqrt(pmax(mids, 0))
    span <- sqrt(pmax(range(breaks), 0))
  } else if (transform == "log1p") {
    pos <- log1p(pmax(mids, 0))
    span <- log1p(pmax(range(breaks), 0))
  } else {
    pos <- mids
    span <- range(breaks)
  }
  fraction <- (pos - span[1]) / (span[2] - span[1])
  fraction <- pmin(pmax(fraction, 0), 1)
  ramp(256)[pmax(1, round(fraction * 255) + 1)]
}

# Build the ggplot2 fill scale for one indicator. Standard scale objects,
# so users can replace them with their own `+ scale_fill_*()`.
fill_scale <- function(
  spec,
  legend = "discrete",
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  values = NULL) {
  if (identical(breaks, "auto")) {
    breaks <- if (!is.null(values) && any(is.finite(values))) {
      unique(stats::quantile(
        values[is.finite(values)],
        probs = seq(0, 1, length.out = 9), na.rm = TRUE))
    } else {
      spec$breaks
    }
  }
  if (is.null(breaks)) {
    breaks <- spec$breaks
  }
  breaks <- sort(unique(as.numeric(breaks)))
  if (length(breaks) < 2) {
    stop("`breaks` must contain at least two values.", call. = FALSE)
  }
  if (is.null(limits)) {
    limits <- range(breaks)
  }
  if (is.null(transform)) {
    transform <- spec$transform
  }
  check_choice(transform, c("identity", "sqrt", "log1p"), "transform")
  if (legend == "discrete") {
    ggplot2::scale_fill_stepsn(
      name = spec$label,
      colours = bin_colours(breaks, spec$anchors, transform),
      breaks = breaks[-c(1, length(breaks))],
      limits = limits,
      oob = scales::squish,
      guide = ggplot2::guide_coloursteps(
        barheight = grid::unit(
          max(9, (length(breaks) - 1) * 1.1), "lines"),
        barwidth = grid::unit(1.2, "lines")),
      na.value = NA)
  } else {
    inner <- breaks[breaks > limits[1] & breaks < limits[2]]
    ggplot2::scale_fill_gradientn(
      name = spec$label,
      colours = spec$anchors,
      values = scales::rescale(
        seq(limits[1], limits[2], length.out = length(spec$anchors)),
        from = limits),
      breaks = inner,
      limits = limits,
      oob = scales::squish,
      trans = transform,
      guide = ggplot2::guide_colourbar(
        barheight = grid::unit(14, "lines"),
        barwidth = grid::unit(1.2, "lines")),
      na.value = NA)
  }
}
