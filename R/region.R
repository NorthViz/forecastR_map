# ---- region resolution ----
# Boundaries come from Natural Earth via rnaturalearth at scale 10 by
# default, using the complete rnaturalearthdata + rnaturalearthhires data.

.ne_cache <- new.env(parent = emptyenv())

ne_countries_sf <- function() {
  if (is.null(.ne_cache$countries)) {
    countries <- rnaturalearth::ne_countries(
      scale = 10, returnclass = "sf")
    countries <- sf::st_make_valid(countries)
    .ne_cache$countries <- countries
  }
  .ne_cache$countries
}

continent_presets <- list(
  "Africa" = c(xmin = -20, ymin = -36, xmax = 52, ymax = 38),
  "Asia" = c(xmin = 25, ymin = -12, xmax = 180, ymax = 78),
  "Europe" = c(xmin = -26, ymin = 34, xmax = 46, ymax = 72),
  "North America" = c(xmin = -170, ymin = 5, xmax = -50, ymax = 84),
  "South America" = c(xmin = -82, ymin = -56, xmax = -34, ymax = 13),
  "Oceania" = c(xmin = 110, ymin = -50, xmax = 180, ymax = 0)
)

laea_crs <- function(
  lon,
  lat) {
  sprintf(
    "+proj=laea +lat_0=%.4f +lon_0=%.4f +datum=WGS84 +units=m +no_defs",
    lat, lon)
}

bbox_of <- function(
  geometry) {
  box <- sf::st_bbox(geometry)
  c(xmin = unname(box[["xmin"]]), ymin = unname(box[["ymin"]]),
    xmax = unname(box[["xmax"]]), ymax = unname(box[["ymax"]]))
}

ne_states_sf <- function() {
  if (is.null(.ne_cache$states)) {
    states <- rnaturalearth::ne_states(returnclass = "sf")
    states <- sf::st_make_valid(states)
    .ne_cache$states <- states
  }
  .ne_cache$states
}

admin1_for <- function(
  country_names) {
  pieces <- lapply(country_names, function(nm) {
    tryCatch(
      rnaturalearth::ne_states(country = nm, returnclass = "sf"),
      error = function(e) NULL)
  })
  pieces <- Filter(Negate(is.null), pieces)
  if (length(pieces) == 0) {
    return(NULL)
  }
  common <- Reduce(intersect, lapply(pieces, names))
  do.call(rbind, lapply(pieces, function(x) x[, common]))
}

resolve_region <- function(
  region = "USA",
  buffer = 0,
  crs = NULL) {
  countries <- ne_countries_sf()
  preset <- "plain"
  label <- NULL
  boundary <- NULL
  admin1 <- NULL
  bbox <- NULL
  map_crs <- crs

  if (inherits(region, c("sf", "sfc"))) {
    boundary <- sf::st_transform(
      sf::st_as_sf(region), "EPSG:4326")
    label <- "Custom region"
    bbox <- bbox_of(boundary)
  } else if (is.numeric(region)) {
    if (length(region) != 4 ||
        !all(c("xmin", "ymin", "xmax", "ymax") %in% names(region))) {
      stop(
        "A numeric `region` must be a named bounding box: ",
        "c(xmin = , ymin = , xmax = , ymax = ) in degrees.",
        call. = FALSE)
    }
    bbox <- region[c("xmin", "ymin", "xmax", "ymax")]
    label <- sprintf(
      "%.1f to %.1f\u00b0E, %.1f to %.1f\u00b0N",
      bbox[["xmin"]], bbox[["xmax"]], bbox[["ymin"]], bbox[["ymax"]])
    box_poly <- sf::st_as_sf(sf::st_sfc(
      sf::st_polygon(list(matrix(
        c(bbox[["xmin"]], bbox[["ymin"]], bbox[["xmax"]], bbox[["ymin"]],
          bbox[["xmax"]], bbox[["ymax"]], bbox[["xmin"]], bbox[["ymax"]],
          bbox[["xmin"]], bbox[["ymin"]]),
        ncol = 2, byrow = TRUE))),
      crs = "EPSG:4326"))
    hit <- sf::st_intersects(countries, box_poly, sparse = FALSE)[, 1]
    boundary <- countries[hit, ]
  } else if (is.character(region) && length(region) == 1) {
    key <- tolower(trimws(region))
    if (key == "global" || key == "world") {
      preset <- "global"
      label <- "Global"
      bbox <- c(xmin = -180, ymin = -60, xmax = 180, ymax = 85)
      boundary <- countries
      if (is.null(map_crs)) {
        map_crs <- "+proj=robin +lon_0=0 +datum=WGS84 +units=m +no_defs"
      }
    } else if (key %in% tolower(names(continent_presets))) {
      name <- names(continent_presets)[
        match(key, tolower(names(continent_presets)))]
      label <- name
      bbox <- continent_presets[[name]]
      boundary <- countries[countries$continent == name, ]
    } else {
      # Country by ISO3, ISO2, or English name. CHN merges Taiwan, Hong
      # Kong and Macao, which Natural Earth lists as separate geounits.
      if (key %in% c("chn", "cn", "china")) {
        rows <- countries$iso_a3 %in% c("CHN", "TWN", "HKG", "MAC")
        boundary <- countries[rows, ]
        label <- "China"
        admin1 <- admin1_for(c("china", "taiwan", "hong kong", "macao"))
      } else {
        # iso_a3_eh/iso_a2_eh/adm0_a3 are included because Natural
        # Earth stores -99 in iso_a3/iso_a2 for France and Norway;
        # without them "FRA"/"FR"/"NOR"/"NO" would not resolve.
        rows <- which(
          tolower(countries$iso_a3) == key |
            tolower(countries$iso_a3_eh) == key |
            tolower(countries$adm0_a3) == key |
            tolower(countries$iso_a2) == key |
            tolower(countries$iso_a2_eh) == key |
            tolower(countries$name) == key |
            tolower(countries$name_long) == key |
            tolower(countries$admin) == key |
            tolower(countries$geounit) == key)
        if (length(rows) > 1) {
          # Dependencies can share the sovereign's ISO codes (e.g.
          # Clipperton I. also carries FRA/FR); prefer the row whose
          # adm0_a3 is the code itself, then a sovereign-country row.
          exact <- rows[tolower(countries$adm0_a3[rows]) == key]
          if (length(exact) == 1) {
            rows <- exact
          } else {
            sovereign <- rows[countries$type[rows] %in%
                                c("Country", "Sovereign country")]
            if (length(sovereign) == 1) {
              rows <- sovereign
            }
          }
        }
        if (length(rows) > 0 &&
            length(unique(countries$adm0_a3[rows])) > 1) {
          stop(
            "Region \"", region, "\" is ambiguous: ",
            paste(unique(countries$name[rows]), collapse = ", "),
            ". Use an ISO code instead.",
            call. = FALSE)
        }
        if (length(rows) > 0) {
          boundary <- countries[rows, ]
          label <- boundary$name[1]
          admin1 <- admin1_for(boundary$name[1])
        } else {
          # First-level admin unit (state/province/region) by name,
          # ISO 3166-2 code, postal abbreviation or Chinese name.
          unit <- resolve_admin1(region, key)
          boundary <- unit$boundary
          label <- unit$label
          admin1 <- unit$boundary
        }
      }
      bbox <- bbox_of(boundary)
      # Countries with far-flung territories (France with French
      # Guiana, Norway with Svalbard) would get a near-global extent;
      # frame the largest landmass instead.
      if (bbox[["xmax"]] - bbox[["xmin"]] > 60 ||
          bbox[["ymax"]] - bbox[["ymin"]] > 45) {
        main <- main_landmass_bbox(boundary)
        if (!is.null(main) &&
            (main[["xmax"]] - main[["xmin"]] <
               (bbox[["xmax"]] - bbox[["xmin"]]) / 2 ||
             main[["ymax"]] - main[["ymin"]] <
               (bbox[["ymax"]] - bbox[["ymin"]]) / 2)) {
          bbox <- c(
            xmin = main[["xmin"]] - 1, ymin = main[["ymin"]] - 1,
            xmax = main[["xmax"]] + 1, ymax = main[["ymax"]] + 1)
        }
      }
      # Antimeridian countries (Russia, Fiji, New Zealand): the raw bbox
      # spans the whole world; trim to the main landmass extent and let
      # the boundary wrap in the projection step.
      if (bbox[["xmax"]] - bbox[["xmin"]] > 200) {
        bbox <- c(xmin = -180, ymin = bbox[["ymin"]],
                  xmax = 180, ymax = bbox[["ymax"]])
      }
      if (identical(toupper(region), "USA") ||
          identical(label, "United States of America")) {
        preset <- "usa"
        label <- "United States"
        bbox <- c(xmin = -180, ymin = 17, xmax = -66, ymax = 72)
        admin1 <- admin1_for("United States of America")
      }
    }
  } else {
    stop(
      "`region` must be \"global\", a continent, a country code or name, ",
      "a named bounding box, or an sf polygon.",
      call. = FALSE)
  }

  if (buffer != 0 && preset == "plain") {
    bbox <- c(xmin = bbox[["xmin"]] - buffer,
              ymin = max(-90, bbox[["ymin"]] - buffer),
              xmax = bbox[["xmax"]] + buffer,
              ymax = min(90, bbox[["ymax"]] + buffer))
  }
  if (is.null(map_crs)) {
    centre_lon <- mean(c(bbox[["xmin"]], bbox[["xmax"]]))
    centre_lat <- mean(c(bbox[["ymin"]], bbox[["ymax"]]))
    map_crs <- laea_crs(centre_lon, centre_lat)
  }
  list(
    label = label,
    bbox = bbox,
    boundary = boundary,
    admin1 = admin1,
    crs = map_crs,
    preset = preset)
}

# Resolve a state/province/region name against Natural Earth admin-1
# units: English name ("California", "Shandong"), ISO 3166-2 code
# ("US-CA", "CN-SD"), postal abbreviation ("CA" is Canada the country
# first, so postal codes only match when no country matched), or
# Chinese name with or without the \u7701/\u5e02 suffix ("\u5c71\u4e1c",
# "\u5c71\u4e1c\u7701"). Ambiguous names error listing the candidates with
# their countries and ISO 3166-2 codes.
resolve_admin1 <- function(
  region,
  key) {
  states <- ne_states_sf()
  strip_suffix <- function(x) {
    sub("(\u7701|\u5e02|\u81ea\u6cbb\u533a|\u7279\u522b\u884c\u653f\u533a)$", "", x)
  }
  name_zh <- if ("name_zh" %in% names(states)) {
    states$name_zh
  } else {
    rep(NA_character_, nrow(states))
  }
  rows <- which(
    tolower(states$name) == key |
      tolower(states$iso_3166_2) == key |
      tolower(states$postal) == key |
      (!is.na(name_zh) &
         (name_zh == region | strip_suffix(name_zh) == region)))
  if (length(rows) == 0) {
    near <- states$name[
      agrep(key, tolower(states$name), max.distance = 0.3)]
    near_country <- countries_near(region)
    suggestions <- utils::head(unique(c(near_country, near)), 5)
    stop(
      "Region \"", region, "\" not found. Use \"global\", a ",
      "continent, an ISO 3166-1 alpha-3/alpha-2 country code, an ",
      "English country name, a state/province name or ISO 3166-2 ",
      "code (e.g. \"California\", \"US-CA\", \"Shandong\", ",
      "\"CN-SD\"), a named bounding box, or an sf polygon.",
      if (length(suggestions) > 0) {
        paste0(" Did you mean: ",
               paste(suggestions, collapse = ", "), "?")
      } else {
        ""
      },
      call. = FALSE)
  }
  if (length(rows) > 1) {
    candidates <- sprintf(
      "%s (%s, %s)", states$name[rows], states$admin[rows],
      states$iso_3166_2[rows])
    stop(
      "Region \"", region, "\" is ambiguous: ",
      paste(candidates, collapse = "; "),
      ". Use the ISO 3166-2 code instead.",
      call. = FALSE)
  }
  boundary <- states[rows, ]
  list(
    boundary = boundary,
    label = sprintf("%s, %s", boundary$name[1], boundary$admin[1]))
}

countries_near <- function(
  region) {
  countries <- ne_countries_sf()
  key <- tolower(trimws(region))
  countries$name[
    agrep(key, tolower(countries$name), max.distance = 0.3)]
}

main_landmass_bbox <- function(
  boundary) {
  parts <- tryCatch(
    suppressWarnings(sf::st_cast(
      sf::st_geometry(boundary), "POLYGON")),
    error = function(e) NULL)
  if (is.null(parts) || length(parts) == 0) {
    return(NULL)
  }
  areas <- suppressWarnings(as.numeric(sf::st_area(parts)))
  if (all(!is.finite(areas))) {
    return(NULL)
  }
  bbox_of(parts[which.max(areas)])
}
