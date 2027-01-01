
library(dplyr)
library(ggplot2)
library(png)
library(sf)
library(terra)

forecastDate <- as.Date("2027-01-01")
initCycle <- 0

# ---- paths ----
baseDir <- normalizePath(".")
mapCrs <- paste(
  "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=-96",
  "+datum=WGS84 +units=m +no_defs"
)
usExtent <- ext(-125, -66, 24, 50)

startUtc <- as.POSIXct(
  paste(forecastDate, "12:00:00"), tz = "UTC"
)
initUtc <- as.POSIXct(
  paste(forecastDate, sprintf("%02d:00:00", initCycle)), tz = "UTC"
)
startHour <- as.numeric(difftime(startUtc, initUtc, units = "hours"))
precipHours <- startHour + c(6, 12, 18, 24)
tempHours <- startHour + c(12, 24)
cacheDir <- file.path(baseDir, "data", paste0(
  "gfs_", format(forecastDate, "%Y%m%d"), "_",
  sprintf("%02d", initCycle)
))
dir.create(cacheDir, showWarnings = FALSE, recursive = TRUE)
gfsDir <- paste0(
  "%2Fgfs.", format(forecastDate, "%Y%m%d"), "%2F",
  sprintf("%02d", initCycle), "%2Fatmos"
)
precipFiles <- file.path(
  cacheDir, sprintf("apcp_f%03d.grib2", precipHours)
)
tempFiles <- file.path(
  cacheDir, sprintf("tmp_f%03d.grib2", tempHours)
)
precipUrls <- paste0(
  "https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl?file=",
  sprintf("gfs.t%02dz.pgrb2.0p25.f%03d", initCycle, precipHours),
  "&var_APCP=on&lev_surface=on&subregion=",
  "&leftlon=235&rightlon=294&toplat=50&bottomlat=24&dir=", gfsDir
)
tempUrls <- paste0(
  "https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl?file=",
  sprintf("gfs.t%02dz.pgrb2.0p25.f%03d", initCycle, tempHours),
  "&var_TMP=on&lev_2_m_above_ground=on&subregion=",
  "&leftlon=235&rightlon=294&toplat=50&bottomlat=24&dir=", gfsDir
)
allFiles <- c(precipFiles, tempFiles)
allUrls <- c(precipUrls, tempUrls)
needDownload <- !file.exists(allFiles) |
  file.info(allFiles)$size < 10000
if (any(needDownload)) {
  download.file(
    allUrls[needDownload], allFiles[needDownload],
    mode = "wb", quiet = TRUE
  )
}
if (any(file.info(allFiles)$size < 10000)) {
  stop("GFS data download failed, check forecastDate and initCycle")
}

stateFile <- file.path(baseDir, "data", "us_states.geojson")
if (!file.exists(stateFile)) {
  download.file(
    paste0(
      "https://raw.githubusercontent.com/PublicaMundi/MappingAPI/",
      "master/data/geojson/us-states.json"
    ),
    stateFile, mode = "wb", quiet = TRUE
  )
}
state <- read_sf(stateFile) %>%
  filter(!name %in% c("Alaska", "Hawaii", "Puerto Rico")) %>%
  st_make_valid() %>%
  st_collection_extract("POLYGON") %>%
  st_transform(mapCrs)
usOutline <- st_sf(geometry = st_union(state))

basemapFile <- file.path(baseDir, "data", "us_terrain_basemap.png")
basemapExtentFile <- file.path(
  baseDir, "data", "us_terrain_basemap_extent.txt"
)
if (!file.exists(basemapFile)) {
  elevFile <- file.path(baseDir, "data", "wc2.1_30s_elev.tif")
  if (!file.exists(elevFile)) {
    elevZip <- file.path(baseDir, "wc2.1_30s_elev.zip")
    if (!file.exists(elevZip)) {
      elevZip <- file.path(baseDir, "data", "wc2.1_30s_elev.zip")
    options(timeout = 600)
    download.file(
      paste0(
        "https://geodata.ucdavis.edu/climate/worldclim/",
        "2_1/base/wc2.1_30s_elev.zip"
      ),
      elevZip, mode = "wb"
    )
    }
    unzip(elevZip, exdir = file.path(baseDir, "data"))
  }
  elevation <- rast(elevFile) %>%
    crop(usExtent) %>%
    project(mapCrs, res = 1200, method = "bilinear") %>%
    mask(vect(usOutline))
  slope <- terrain(elevation, "slope", unit = "radians")
  aspect <- terrain(elevation, "aspect", unit = "radians")
  shadeMean <- shade(
    slope, aspect, angle = 45,
    direction = 315
  ) %>%
    app(mean, na.rm = TRUE)
  elevMatrix <- t(as.matrix(elevation, wide = TRUE))
  shadeMatrix <- t(as.matrix(shadeMean, wide = TRUE))
  elevNorm <- pmin(pmax((elevMatrix - 1000) / 3400, 0), 1)
  tintPalette <- colorRampPalette(
    c("#fdfdfd", "#efeeec", "#d8d6d3")
  )(101)
  tintIndex <- round(elevNorm * 100) + 1
  tintRgb <- col2rgb(tintPalette[tintIndex])
  shadeFactor <- as.vector(0.5 + 0.5 * shadeMatrix)
  basemap <- rast(
    nrows = nrow(elevation), ncols = ncol(elevation),
    xmin = xmin(elevation), xmax = xmax(elevation),
    ymin = ymin(elevation), ymax = ymax(elevation),
    crs = mapCrs, nlyrs = 4
  )
  values(basemap) <- cbind(
    tintRgb[1, ] * shadeFactor,
    tintRgb[2, ] * shadeFactor,
    tintRgb[3, ] * shadeFactor,
    ifelse(is.na(as.vector(elevMatrix)), 0, 255)
  )
  writeRaster(
    basemap, basemapFile, datatype = "INT1U", overwrite = TRUE
  )
  writeLines(
    paste(
      xmin(elevation), xmax(elevation),
      ymin(elevation), ymax(elevation)
    ),
    basemapExtentFile
  )
}
basemapExtent <- as.numeric(strsplit(
  readLines(basemapExtentFile), " "
)[[1]])
basemapImage <- readPNG(basemapFile)

precipLayers <- which(grepl("06 hr", names(rast(precipFiles))))
precipTotal <- rast(precipFiles)[[precipLayers]] %>%
  app(sum, na.rm = TRUE) %>%
  rotate() %>%
  crop(usExtent) %>%
  disagg(fact = 6, method = "bilinear") %>%
  focal(w = matrix(1, 11, 11), fun = mean, na.rm = TRUE)
tempMean <- rast(tempFiles) %>%
  app(mean, na.rm = TRUE) %>%
  rotate() %>%
  crop(usExtent) %>%
  resample(precipTotal, method = "bilinear") %>%
  focal(w = matrix(1, 11, 11), fun = mean, na.rm = TRUE)
tempMean <- tempMean - 273.15

precipStack <- c(precipTotal, tempMean) %>%
  project(mapCrs, res = 5000, method = "bilinear") %>%
  mask(vect(usOutline))
names(precipStack) <- c("precip", "temp")
precipData <- as.data.frame(precipStack, xy = TRUE, na.rm = TRUE) %>%
  filter(precip >= 0.5) %>%
  mutate(
    precipClass = case_when(
      temp < 1 & precip < 2.5 ~ "Snow 0.5~2.5",
      temp < 1 & precip < 5 ~ "Snow 2.5~5",
      temp < 1 & precip < 10 ~ "Snow 5~10",
      temp < 1 & precip < 20 ~ "Snow 10~20",
      temp < 1 ~ "Snow ≥20",
      temp < 3 & precip < 10 ~ "Sleet 0.5~10",
      temp < 3 ~ "Sleet ≥10",
      precip < 10 ~ "Rain 0.5~10",
      precip < 25 ~ "Rain 10~25",
      precip < 50 ~ "Rain 25~50",
      precip < 100 ~ "Rain 50~100",
      TRUE ~ "Rain ≥100"
    ),
    precipClass = factor(precipClass, levels = c(
      "Rain 0.5~10", "Rain 10~25", "Rain 25~50", "Rain 50~100", "Rain ≥100",
      "Sleet 0.5~10", "Sleet ≥10",
      "Snow 0.5~2.5", "Snow 2.5~5", "Snow 5~10", "Snow 10~20", "Snow ≥20"
    ))
  )
classColors <- c(
  "Rain 0.5~10" = "#4fd44a", "Rain 10~25" = "#079c2b",
  "Rain 25~50" = "#2f8fff", "Rain 50~100" = "#0000d6",
  "Rain ≥100" = "#e000e0", "Sleet 0.5~10" = "#7fc96b",
  "Sleet ≥10" = "#1f9e46", "Snow 0.5~2.5" = "#c9c9c9",
  "Snow 2.5~5" = "#a8a8a8", "Snow 5~10" = "#7d7d7d",
  "Snow 10~20" = "#3d3d3d", "Snow ≥20" = "#4b1fd6"
)
tempData <- as.data.frame(
  precipStack[["temp"]], xy = TRUE, na.rm = TRUE
) %>%
  rename(temp = last_col())

legendData <- tibble(
  groupName = c(rep("Rain", 5), rep("Sleet", 2), rep("Snow", 5)),
  levelLabel = c(
    "0.5~10", "10~25", "25~50", "50~100", "≥100",
    "0.5~10", "≥10",
    "0.5~2.5", "2.5~5", "5~10", "10~20", "≥20"
  ),
  className = c(
    "Rain 0.5~10", "Rain 10~25", "Rain 25~50", "Rain 50~100", "Rain ≥100",
    "Sleet 0.5~10", "Sleet ≥10",
    "Snow 0.5~2.5", "Snow 2.5~5", "Snow 5~10", "Snow 10~20", "Snow ≥20"
  ),
  colIndex = c(rep(1, 5), rep(2, 2), rep(3, 5)),
  rowIndex = c(1:5, 1:2, 1:5)
) %>%
  mutate(
    tileX = -2450000 + (colIndex - 1) * 620000,
    tileY = -1250000 - (rowIndex - 1) * 135000,
    textX = tileX + 115000,
    tileColor = classColors[className]
  )
legendHeader <- tibble(
  groupName = c("Rain", "Sleet", "Snow"),
  headerX = -2450000 + (1:3 - 1) * 620000,
  headerY = -1100000
)

cityData <- tibble(
  cityName = c(
    "Seattle", "Portland", "San Francisco", "Los Angeles",
    "Las Vegas", "Phoenix", "Salt Lake City", "Denver",
    "Albuquerque", "Dallas", "Houston", "Kansas City",
    "Minneapolis", "Chicago", "St. Louis", "Nashville",
    "Atlanta", "Miami", "Charlotte", "Washington",
    "New York", "Boston"
  ),
  lon = c(
    -122.33, -122.68, -122.42, -118.24,
    -115.14, -112.07, -111.89, -104.99,
    -106.65, -96.80, -95.37, -94.58,
    -93.27, -87.63, -90.20, -86.78,
    -84.39, -80.19, -80.84, -77.04,
    -73.99, -71.06
  ),
  lat = c(
    47.61, 45.52, 37.77, 34.05,
    36.17, 33.45, 40.76, 39.74,
    35.08, 32.78, 29.76, 39.10,
    44.98, 41.88, 38.63, 36.16,
    33.75, 25.76, 35.23, 38.90,
    40.71, 42.36
  )
) %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(mapCrs)
cityCoords <- st_coordinates(cityData) %>%
  as_tibble() %>%
  rename(cityX = X, cityY = Y) %>%
  bind_cols(cityData %>% st_drop_geometry()) %>%
  mutate(
labelX = cityX,
    labelY = cityY
  )

p <- ggplot() +
  annotation_raster(
    basemapImage,
    xmin = basemapExtent[1], xmax = basemapExtent[2],
    ymin = basemapExtent[3], ymax = basemapExtent[4],
    interpolate = F
  ) +
  geom_raster(
    data = precipData,
    aes(x = x, y = y, fill = precipClass), alpha = 0.4
  ) +
  scale_fill_manual(values = classColors, guide = "none") +
  geom_sf(data = state, fill = NA, color = "#b5b5b5",
          linewidth = 0.2) +
  geom_contour(
    data = tempData,
    aes(x = x, y = y, z = temp),
    breaks = 0, color = "#d7301f", linewidth = 0.35,
    linetype = "dashed"
  ) +
  geom_sf(
    data = usOutline, fill = NA, color = "#666666",
    linewidth = 0.35
  ) +
  geom_point(
    data = cityCoords, aes(x = cityX, y = cityY),
    size = 0.9, color = "black"
  ) +
  geom_text(
    data = cityCoords,
    aes(x = labelX, y = labelY, label = cityName),
    size = 3.4, vjust = -0.9
  ) +
  annotate(
    "rect",
    xmin = -2600000, xmax = -700000,
    ymin = -1950000, ymax = -900000,
    fill = "white", alpha = 0.88, color = "#cccccc"
  ) +
  annotate(
    "text", x = -2550000, y = -980000, hjust = 0,
    label = "24-hour precipitation (mm)",
    size = 4.2, 
  ) +
  geom_text(
    data = legendHeader,
    aes(x = headerX, y = headerY, label = groupName),
    size = 3.8, hjust = 0
  ) +
  geom_tile(
    data = legendData,
    aes(x = tileX, y = tileY, fill = className),
    width = 170000, height = 105000, alpha = 0.4
  ) +
  geom_text(
    data = legendData,
    aes(x = textX, y = tileY, label = levelLabel),
    size = 3.6, hjust = 0
  ) +
  coord_sf(
    crs = mapCrs,
    xlim = c(-2650000, 2650000), ylim = c(-2000000, 1600000),
    expand = FALSE
  ) +
  labs(
    title = "U.S. Precipitation Forecast",
    subtitle = paste0(
      format(forecastDate, "%b %d"), " 12 UTC - ",
      format(forecastDate + 1, "%b %d"), " 12 UTC (GFS ",
      sprintf("%02d", initCycle), " UTC run)"
    ),
    caption = paste(
      "Basemap: U.S. state boundaries + WorldClim hillshade |",
      "Precipitation / temperature: NOAA GFS 0.25 deg |",
      "Red dashed line: 0 C isotherm"
    )
  ) +
  theme_void(base_) +
  theme(
    plot.background = element_rect(fill = "#dceef7", color = NA),
    panel.background = element_rect(fill = "#dceef7", color = NA),
    plot.title = element_text(size = 24, hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(size = 15, hjust = 0.5),
    plot.caption = element_text(size = 9, hjust = 1),
    plot.margin = margin(12, 12, 12, 12)
  )

print(p)
