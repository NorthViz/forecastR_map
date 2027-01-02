# ---- shared ggplot2 plotting engine ----
# Returned plots are ordinary ggplot objects: standard fill scale, guides,
# labs and theme, all replaceable by the user with `+ scale_fill_*()`,
# `+ guides(...)`, `+ theme(...)`, `+ labs(...)` and extra layers.
#' House theme for forecast maps
#'
#' The minimal ggplot2 theme applied by every map in this package: no
#' axes or grid, bold left-aligned title, small grey caption, legend
#' on the right, white backgrounds.
#'
#' @details Exported so users can reuse it on their own plots or tweak
#'   a returned map, for example
#'   `map_temperature() + theme_forecast(base_size = 13)` or
#'   `theme_forecast() + ggplot2::theme(legend.position = "top")`.
#'   Because returned maps are ordinary ggplot objects, adding this
#'   theme (or any other) replaces the theme elements it sets.
#' @param base_size Numeric scalar, base font size in points.
#'   Default `11`; title, subtitle, caption and legend text scale
#'   from it.
#' @param ... Additional arguments passed to
#'   [ggplot2::theme_minimal()], e.g. `base_family = "serif"`.
#' @return A ggplot2 `theme` object, to add to a plot with `+`.
#' @seealso [map_temperature()], [map_custom()], [add_hillshade()].
#' @examples
#' theme_forecast()
#' theme_forecast(base_size = 13) +
#'   ggplot2::theme(legend.position = "bottom")
#' @export
theme_forecast <- function(
  base_size = 11,
  ...) {
  ggplot2::theme_minimal(base_size = base_size, ...) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0),
      plot.subtitle = ggplot2::element_text(colour = "grey30", hjust = 0),
      plot.caption = ggplot2::element_text(
        colour = "grey45", hjust = 0, size = base_size * 0.72),
      legend.title = ggplot2::element_text(size = base_size * 0.9),
      legend.key.height = ggplot2::unit(1.1, "lines"),
      legend.background = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(
        fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(
        fill = "white", colour = NA))
}

# Projected x/y limits for a lon/lat bbox under a CRS.
projected_limits <- function(
  bbox,
  crs) {
  lons <- seq(bbox[["xmin"]], bbox[["xmax"]], length.out = 25)
  lats <- seq(bbox[["ymin"]], bbox[["ymax"]], length.out = 25)
  edge <- rbind(
    cbind(lons, bbox[["ymin"]]), cbind(lons, bbox[["ymax"]]),
    cbind(bbox[["xmin"]], lats), cbind(bbox[["xmax"]], lats))
  points <- sf::st_as_sf(
    data.frame(lon = edge[, 1], lat = edge[, 2]),
    coords = c("lon", "lat"), crs = "EPSG:4326")
  coords <- sf::st_coordinates(sf::st_transform(points, crs))
  coords <- coords[is.finite(coords[, 1]) & is.finite(coords[, 2]), ]
  list(x = range(coords[, 1]), y = range(coords[, 2]))
}

prepare_boundary <- function(
  geometry,
  crs,
  bbox) {
  if (is.null(geometry) || nrow(geometry) == 0) {
    return(NULL)
  }
  geometry <- sf::st_make_valid(geometry)
  # Simplify in degrees before projecting; tolerance grows with extent.
  tolerance <- max(bbox[["xmax"]] - bbox[["xmin"]],
                   bbox[["ymax"]] - bbox[["ymin"]]) / 2000
  geometry <- tryCatch(
    sf::st_simplify(geometry, dTolerance = tolerance,
                    preserveTopology = TRUE),
    error = function(e) geometry)
  if (bbox[["xmax"]] - bbox[["xmin"]] > 180) {
    geometry <- tryCatch(
      sf::st_wrap_dateline(
        geometry,
        options = c("WRAPDATELINE=YES", "DATELINEOFFSET=180")),
      error = function(e) geometry)
  }
  transformed <- tryCatch(
    sf::st_transform(geometry, crs),
    error = function(e) NULL)
  if (is.null(transformed)) {
    return(NULL)
  }
  transformed[!sf::st_is_empty(transformed), ]
}

# One panel: raster + boundaries. Used for plain/global regions and for
# each panel of the US inset layout.
map_panel <- function(
  raster,
  region,
  bbox,
  crs,
  scale,
  classified = NULL,
  arrows = NULL,
  show_legend = TRUE,
  limits = NULL) {
  panel_extent <- terra::ext(
    bbox[["xmin"]], bbox[["xmax"]], bbox[["ymin"]], bbox[["ymax"]])
  # Local data may cover only part of a preset (e.g. CONUS without
  # Alaska/Hawaii). terra::crop() errors when extents do not overlap,
  # so draw an empty panel (boundaries only) instead of failing.
  overlaps <- !is.null(terra::intersect(terra::ext(raster), panel_extent))
  panel_raster <- if (overlaps) {
    terra::crop(raster, panel_extent, snap = "out")
  } else {
    blank <- terra::rast(panel_extent, resolution = 1, crs = "EPSG:4326")
    terra::values(blank) <- NA_real_
    blank
  }
  method <- if (!is.null(classified)) "near" else "bilinear"
  projected <- cap_cells(terra::project(panel_raster, crs, method = method))
  frame <- as.data.frame(projected, xy = TRUE, na.rm = FALSE)
  names(frame)[3] <- "value"
  if (!is.null(classified)) {
    frame$value <- factor(
      classified$levels[round(frame$value)],
      levels = classified$levels)
  }
  boundary <- prepare_boundary(region$boundary, crs, bbox)
  admin1 <- prepare_boundary(region$admin1, crs, bbox)
  if (is.null(limits)) {
    limits <- projected_limits(bbox, crs)
  }
  plot <- ggplot2::ggplot() +
    ggplot2::geom_raster(
      data = frame,
      ggplot2::aes(x = .data$x, y = .data$y, fill = .data$value),
      na.rm = TRUE)
  if (!is.null(admin1)) {
    plot <- plot + ggplot2::geom_sf(
      data = admin1, fill = NA, colour = "grey55", linewidth = 0.15)
  }
  if (!is.null(boundary)) {
    plot <- plot + ggplot2::geom_sf(
      data = boundary, fill = NA, colour = "grey25", linewidth = 0.35)
  }
  if (!is.null(arrows)) {
    plot <- plot + ggplot2::geom_segment(
      data = arrows,
      ggplot2::aes(x = .data$x, y = .data$y,
                   xend = .data$xend, yend = .data$yend),
      arrow = grid::arrow(length = grid::unit(0.09, "inches")),
      colour = "grey15", linewidth = 0.35)
  }
  plot <- plot +
    scale +
    ggplot2::coord_sf(
      crs = crs, datum = NA, expand = FALSE,
      xlim = limits$x, ylim = limits$y) +
    theme_forecast()
  if (!show_legend) {
    plot <- plot + ggplot2::theme(legend.position = "none")
  }
  plot
}

# Wind direction arrows sampled from mean U/V component rasters.
wind_arrows <- function(
  u_raster,
  v_raster,
  bbox,
  crs,
  n = 16) {
  lons <- seq(bbox[["xmin"]], bbox[["xmax"]], length.out = n)
  lats <- seq(bbox[["ymin"]], bbox[["ymax"]],
              length.out = max(6, round(n * 0.7)))
  grid <- expand.grid(lon = lons, lat = lats)
  points <- terra::vect(
    grid, geom = c("lon", "lat"), crs = "EPSG:4326")
  u <- terra::extract(u_raster, points)[, 2]
  v <- terra::extract(v_raster, points)[, 2]
  speed <- sqrt(u^2 + v^2)
  keep <- is.finite(speed) & speed > 0.5
  if (!any(keep)) {
    return(NULL)
  }
  grid <- grid[keep, ]
  u <- u[keep]
  v <- v[keep]
  speed <- speed[keep]
  step <- (bbox[["xmax"]] - bbox[["xmin"]]) / n
  scale <- step * 0.45 / pmax(speed, 4)
  end_lon <- grid$lon + u * scale / pmax(cos(grid$lat * pi / 180), 0.3)
  end_lat <- grid$lat + v * scale
  start <- sf::st_as_sf(
    grid, coords = c("lon", "lat"), crs = "EPSG:4326")
  end <- sf::st_as_sf(
    data.frame(lon = end_lon, lat = end_lat),
    coords = c("lon", "lat"), crs = "EPSG:4326")
  start_xy <- sf::st_coordinates(sf::st_transform(start, crs))
  end_xy <- sf::st_coordinates(sf::st_transform(end, crs))
  data.frame(
    x = start_xy[, 1], y = start_xy[, 2],
    xend = end_xy[, 1], yend = end_xy[, 2])
}

# Assemble the final map, including the US AK/HI inset layout.
build_map <- function(
  raster,
  region,
  spec,
  legend = "discrete",
  breaks = NULL,
  limits = NULL,
  transform = NULL,
  classified = NULL,
  arrows_uv = NULL,
  clip = "none",
  title = NULL,
  subtitle = NULL,
  caption = NULL,
  meta = list()) {
  if (clip == "region" && !is.null(region$boundary)) {
    mask <- terra::vect(sf::st_union(region$boundary))
    raster <- terra::mask(raster, mask)
  }
  if (!is.null(classified)) {
    scale <- ggplot2::scale_fill_manual(
      name = spec$label,
      values = classified$colours,
      drop = FALSE,
      na.translate = FALSE,
      guide = ggplot2::guide_legend(
        ncol = 3, keywidth = grid::unit(0.9, "lines"),
        keyheight = grid::unit(0.9, "lines")),
      na.value = NA)
  } else {
    values <- terra::values(raster)
    scale <- fill_scale(
      spec, legend = legend, breaks = breaks, limits = limits,
      transform = transform,
      values = if (identical(breaks, "auto")) values else NULL)
  }

  if (region$preset == "usa") {
    conus_bbox <- c(xmin = -125, ymin = 24, xmax = -66, ymax = 50)
    conus_crs <- paste(
      "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=-96",
      "+datum=WGS84 +units=m +no_defs")
    main_limits <- projected_limits(conus_bbox, conus_crs)
    height <- diff(main_limits$y)
    width <- diff(main_limits$x)
    main_limits$y[1] <- main_limits$y[1] - height * 0.30
    arrows <- if (!is.null(arrows_uv)) {
      wind_arrows(arrows_uv$u, arrows_uv$v, conus_bbox, conus_crs)
    }
    plot <- map_panel(
      raster, region, conus_bbox, conus_crs, scale,
      classified = classified, arrows = arrows, limits = main_limits)
    insets <- list(
      list(bbox = c(xmin = -180, ymin = 51, xmax = -129, ymax = 72),
           crs = paste(
             "+proj=lcc +lat_1=55 +lat_2=65 +lat_0=64 +lon_0=-154",
             "+datum=WGS84 +units=m +no_defs"),
           x = c(0.00, 0.34)),
      list(bbox = c(xmin = -161, ymin = 18, xmax = -154, ymax = 23),
           crs = paste(
             "+proj=lcc +lat_1=8 +lat_2=18 +lat_0=13 +lon_0=-157",
             "+datum=WGS84 +units=m +no_defs"),
           x = c(0.36, 0.50)))
    for (inset in insets) {
      panel <- map_panel(
        raster, region, inset$bbox, inset$crs, scale,
        classified = classified, show_legend = FALSE) +
        ggplot2::theme(
          plot.background = ggplot2::element_blank(),
          panel.background = ggplot2::element_blank())
      plot <- plot + ggplot2::annotation_custom(
        ggplot2::ggplotGrob(panel),
        xmin = main_limits$x[1] + width * inset$x[1],
        xmax = main_limits$x[1] + width * inset$x[2],
        ymin = main_limits$y[1],
        ymax = main_limits$y[1] + height * 0.30)
    }
    meta$crs <- conus_crs
    meta$bbox <- conus_bbox
  } else {
    arrows <- if (!is.null(arrows_uv)) {
      wind_arrows(arrows_uv$u, arrows_uv$v, region$bbox, region$crs)
    }
    plot <- map_panel(
      raster, region, region$bbox, region$crs, scale,
      classified = classified, arrows = arrows)
    meta$crs <- region$crs
    meta$bbox <- region$bbox
  }
  plot <- plot + ggplot2::labs(
    title = title, subtitle = subtitle, caption = caption)
  if (!is.null(classified)) {
    plot <- plot + ggplot2::theme(
      legend.text = ggplot2::element_text(size = 8))
  }
  meta$region <- region$label
  meta$preset <- region$preset
  meta$boundary <- region$boundary
  attr(plot, "forecastRmap") <- meta
  plot
}
