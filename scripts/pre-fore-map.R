
library(dplyr)
library(ggplot2)
library(png)
library(sf)
library(terra)

forecastDate <- as.Date("2027-01-01")
initCycle <- 0

# ---- paths and regions ----
baseDir <- normalizePath(".")
mapCrs <- paste(
  "+proj=lcc +lat_1=33 +lat_2=45 +lat_0=39 +lon_0=-96",
  "+datum=WGS84 +units=m +no_defs"
)
alaskaCrs <- paste(
  "+proj=lcc +lat_1=55 +lat_2=65 +lat_0=64 +lon_0=-154",
  "+datum=WGS84 +units=m +no_defs"
)
hawaiiCrs <- paste(
  "+proj=lcc +lat_1=8 +lat_2=18 +lat_0=13 +lon_0=-157",
  "+datum=WGS84 +units=m +no_defs"
)
conusExtent <- ext(-125, -66, 24, 50)
alaskaExtent <- ext(-189, -129, 51, 72)
hawaiiExtent <- ext(-161, -154, 18, 23)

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
  sprintf("%02d", initCycle), "_all"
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
  "&leftlon=170&rightlon=295&toplat=72&bottomlat=18&dir=", gfsDir
)
tempUrls <- paste0(
  "https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl?file=",
  sprintf("gfs.t%02dz.pgrb2.0p25.f%03d", initCycle, tempHours),
  "&var_TMP=on&lev_2_m_above_ground=on&subregion=",
  "&leftlon=170&rightlon=295&toplat=72&bottomlat=18&dir=", gfsDir
)
allFiles <- c(precipFiles, tempFiles)
allUrls <- c(precipUrls, tempUrls)
needDownload <- !file.exists(allFiles) |
  file.info(allFiles)$size < 10000
if (any(needDownload)) {
  invisible(Map(
    download.file,
    allUrls[needDownload], allFiles[needDownload],
    MoreArgs = list(mode = "wb", quiet = TRUE)
  ))
}
if (any(file.info(allFiles)$size < 10000)) {
  stop("GFS data download failed, check forecastDate and initCycle")
}

# ---- state boundaries ----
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
stateAll <- read_sf(stateFile) %>%
  st_make_valid() %>%
  st_collection_extract("POLYGON")
stateConus <- stateAll %>%
  filter(!name %in% c("Alaska", "Hawaii", "Puerto Rico")) %>%
  st_transform(mapCrs)
stateAlaska <- stateAll %>%
  filter(name == "Alaska") %>%
  st_transform(alaskaCrs)
stateHawaii <- stateAll %>%
  filter(name == "Hawaii") %>%
  st_transform(hawaiiCrs)
outlineConus <- st_sf(geometry = st_union(stateConus))
outlineAlaska <- st_sf(geometry = st_union(stateAlaska))
outlineHawaii <- st_sf(geometry = st_union(stateHawaii))

# ---- inset placement, usmap style ----
alaskaScale <- 0.30
alaskaBox <- st_bbox(stateAlaska)
alaskaOffset <- c(
  -2620000 - alaskaBox[["xmin"]] * alaskaScale,
  -2180000 - alaskaBox[["ymin"]] * alaskaScale
)
hawaiiScale <- 1.5
hawaiiBox <- st_bbox(stateHawaii)
hawaiiOffset <- c(
  -1550000 - hawaiiBox[["xmin"]] * hawaiiScale,
  -2180000 - hawaiiBox[["ymin"]] * hawaiiScale
)
shiftSf <- function(x, scale, offset) {
  st_geometry(x) <- st_geometry(x) * scale + offset
  st_crs(x) <- mapCrs
  x
}
statePlot <- bind_rows(
  stateConus,
  shiftSf(stateAlaska, alaskaScale, alaskaOffset),
  shiftSf(stateHawaii, hawaiiScale, hawaiiOffset)
)
outlinePlot <- bind_rows(
  outlineConus,
  shiftSf(outlineAlaska, alaskaScale, alaskaOffset),
  shiftSf(outlineHawaii, hawaiiScale, hawaiiOffset)
)

# ---- DEM hillshade basemaps ----
elevFile <- file.path(baseDir, "data", "wc2.1_30s_elev.tif")
if (!file.exists(elevFile)) {
  elevZip <- file.path(baseDir, "data", "wc2.1_30s_elev.zip")
  if (!file.exists(elevZip)) {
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
makeBasemap <- function(regionExtent, regionCrs, outline,
                        cacheName, res) {
  basemapFile <- file.path(
    baseDir, "data", paste0(cacheName, "_terrain_basemap.png")
  )
  extentFile <- file.path(
    baseDir, "data", paste0(cacheName, "_terrain_basemap_extent.txt")
  )
  if (!file.exists(basemapFile) || !file.exists(extentFile)) {
    elevationAll <- rast(elevFile)
    if (xmin(regionExtent) < -180) {
      eastPart <- crop(
        elevationAll,
        ext(xmin(regionExtent) + 360, 180,
            ymin(regionExtent), ymax(regionExtent))
      )
      ext(eastPart) <- ext(
        xmin(regionExtent), -180,
        ymin(regionExtent), ymax(regionExtent)
      )
      westPart <- crop(
        elevationAll,
        ext(-180, xmax(regionExtent),
            ymin(regionExtent), ymax(regionExtent))
      )
      elevation <- merge(eastPart, westPart)
    } else {
      elevation <- crop(elevationAll, regionExtent)
    }
    elevation <- elevation %>%
      project(regionCrs, res = res, method = "bilinear") %>%
      mask(vect(outline))
    slope <- terrain(elevation, "slope", unit = "radians")
    aspect <- terrain(elevation, "aspect", unit = "radians")
    shadeMean <- shade(
      slope, aspect, angle = 45, direction = 315
    ) %>%
      app(mean, na.rm = TRUE)
    elevMatrix <- t(as.matrix(elevation, wide = TRUE))
    shadeMatrix <- t(as.matrix(shadeMean, wide = TRUE))
    elevNorm <- pmin(pmax((elevMatrix - 1000) / 3400, 0), 1)
    tintPalette <- colorRampPalette(
      c("#f7f7f7", "#e3e1de", "#bdbab5")
    )(101)
    tintIndex <- round(elevNorm * 100) + 1
    tintRgb <- col2rgb(tintPalette[tintIndex])
    shadeFactor <- as.vector(0.35 + 0.65 * shadeMatrix)
    basemap <- rast(
      nrows = nrow(elevation), ncols = ncol(elevation),
      xmin = xmin(elevation), xmax = xmax(elevation),
      ymin = ymin(elevation), ymax = ymax(elevation),
      crs = regionCrs, nlyrs = 4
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
      extentFile
    )
  }
  list(
    image = readPNG(basemapFile),
    extent = as.numeric(strsplit(readLines(extentFile), " ")[[1]])
  )
}
basemapConus <- makeBasemap(
  conusExtent, mapCrs, outlineConus, "conus", 2000
)
basemapAlaska <- makeBasemap(
  alaskaExtent, alaskaCrs, outlineAlaska, "alaska", 4000
)
basemapHawaii <- makeBasemap(
  hawaiiExtent, hawaiiCrs, outlineHawaii, "hawaii", 1500
)
shiftExtent <- function(extent, scale, offset) {
  c(
    extent[1] * scale + offset[1],
    extent[2] * scale + offset[1],
    extent[3] * scale + offset[2],
    extent[4] * scale + offset[2]
  )
}
extentConus <- basemapConus$extent
extentAlaska <- shiftExtent(
  basemapAlaska$extent, alaskaScale, alaskaOffset
)
extentHawaii <- shiftExtent(
  basemapHawaii$extent, hawaiiScale, hawaiiOffset
)

# ---- precipitation and temperature ----
precipLayers <- which(grepl("06 hr", names(rast(precipFiles))))
precipFull <- rast(precipFiles)[[precipLayers]] %>%
  app(sum, na.rm = TRUE) %>%
  disagg(fact = 4, method = "bilinear") %>%
  focal(w = matrix(1, 7, 7), fun = mean, na.rm = TRUE)
tempFull <- rast(tempFiles) %>%
  app(mean, na.rm = TRUE) %>%
  resample(precipFull, method = "bilinear") %>%
  focal(w = matrix(1, 7, 7), fun = mean, na.rm = TRUE)

makeRegionData <- function(regionExtent, regionCrs, outline,
                           scale, offset, res) {
  cropExtent <- ext(
    xmin(regionExtent) + 360, xmax(regionExtent) + 360,
    ymin(regionExtent), ymax(regionExtent)
  )
  precipRegion <- crop(precipFull, cropExtent)
  tempRegion <- crop(tempFull, cropExtent)
  ext(precipRegion) <- regionExtent
  ext(tempRegion) <- regionExtent
  regionStack <- c(precipRegion, tempRegion) %>%
    project(regionCrs, res = res, method = "bilinear") %>%
    mask(vect(outline))
  names(regionStack) <- c("precip", "temp")
  precipData <- as.data.frame(
    regionStack, xy = TRUE, na.rm = TRUE
  ) %>%
    filter(precip >= 0.5) %>%
    mutate(
      x = x * scale + offset[1],
      y = y * scale + offset[2],
      tileWidth = res * scale * 1.001,
      tileHeight = res * scale * 1.001,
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
        "Rain 0.5~10", "Rain 10~25", "Rain 25~50",
        "Rain 50~100", "Rain ≥100",
        "Sleet 0.5~10", "Sleet ≥10",
        "Snow 0.5~2.5", "Snow 2.5~5", "Snow 5~10",
        "Snow 10~20", "Snow ≥20"
      ))
    )
  tempData <- as.data.frame(
    regionStack[["temp"]], xy = TRUE, na.rm = TRUE
  ) %>%
    rename(temp = last_col()) %>%
    mutate(
      x = x * scale + offset[1],
      y = y * scale + offset[2]
    )
  list(precip = precipData, temp = tempData)
}
dataConus <- makeRegionData(
  conusExtent, mapCrs, outlineConus, 1, c(0, 0), 5000
)
dataAlaska <- makeRegionData(
  alaskaExtent, alaskaCrs, outlineAlaska,
  alaskaScale, alaskaOffset, 6000
)
dataHawaii <- makeRegionData(
  hawaiiExtent, hawaiiCrs, outlineHawaii,
  hawaiiScale, hawaiiOffset, 2500
)
precipData <- bind_rows(
  dataConus$precip, dataAlaska$precip, dataHawaii$precip
)
tempData <- bind_rows(
  dataConus$temp, dataAlaska$temp, dataHawaii$temp
)
classColors <- c(
  "Rain 0.5~10" = "#4fd44a", "Rain 10~25" = "#079c2b",
  "Rain 25~50" = "#2f8fff", "Rain 50~100" = "#0000d6",
  "Rain ≥100" = "#e000e0", "Sleet 0.5~10" = "#7fc96b",
  "Sleet ≥10" = "#1f9e46", "Snow 0.5~2.5" = "#c9c9c9",
  "Snow 2.5~5" = "#a8a8a8", "Snow 5~10" = "#7d7d7d",
  "Snow 10~20" = "#3d3d3d", "Snow ≥20" = "#4b1fd6"
)

legendData <- tibble(
  groupName = c(rep("Rain", 5), rep("Sleet", 2), rep("Snow", 5)),
  levelLabel = c(
    "0.5~10", "10~25", "25~50", "50~100", "100+",
    "0.5~10", "10+",
    "0.5~2.5", "2.5~5", "5~10", "10~20", "20+"
  ),
  className = c(
    "Rain 0.5~10", "Rain 10~25", "Rain 25~50",
    "Rain 50~100", "Rain ≥100",
    "Sleet 0.5~10", "Sleet ≥10",
    "Snow 0.5~2.5", "Snow 2.5~5", "Snow 5~10",
    "Snow 10~20", "Snow ≥20"
  ),
  colIndex = c(rep(1, 5), rep(2, 2), rep(3, 5)),
  rowIndex = c(1:5, 1:2, 1:5)
) %>%
  mutate(
    tileX = 920000 + (colIndex - 1) * 620000,
    tileY = -1850000 - (rowIndex - 1) * 105000,
    textX = tileX + 115000,
    tileColor = classColors[className]
  )
legendHeader <- tibble(
  groupName = c("Rain", "Sleet", "Snow"),
  headerX = 920000 + (1:3 - 1) * 620000,
  headerY = -1770000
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
  bind_cols(cityData %>% st_drop_geometry())

p <- ggplot() +
  annotation_raster(
    basemapConus$image,
    xmin = extentConus[1], xmax = extentConus[2],
    ymin = extentConus[3], ymax = extentConus[4],
    interpolate = FALSE
  ) +
  annotation_raster(
    basemapAlaska$image,
    xmin = extentAlaska[1], xmax = extentAlaska[2],
    ymin = extentAlaska[3], ymax = extentAlaska[4],
    interpolate = FALSE
  ) +
  annotation_raster(
    basemapHawaii$image,
    xmin = extentHawaii[1], xmax = extentHawaii[2],
    ymin = extentHawaii[3], ymax = extentHawaii[4],
    interpolate = FALSE
  ) +
  geom_tile(
    data = precipData,
    aes(
      x = x, y = y, fill = precipClass,
      width = tileWidth, height = tileHeight
    ),
    alpha = 0.45
  ) +
  scale_fill_manual(values = classColors, guide = "none") +
  geom_sf(
    data = statePlot, fill = NA, color = "#b5b5b5",
    linewidth = 0.2
  ) +
  geom_contour(
    data = dataConus$temp,
    aes(x = x, y = y, z = temp),
    breaks = 0, color = "#d7301f", linewidth = 0.35,
    linetype = "dashed"
  ) +
  geom_sf(
    data = outlinePlot, fill = NA, color = "#666666",
    linewidth = 0.35
  ) +
  geom_point(
    data = cityCoords, aes(x = cityX, y = cityY),
    size = 0.9, color = "black"
  ) +
  geom_text(
    data = cityCoords,
    aes(x = cityX, y = cityY, label = cityName),
    size = 3.4, vjust = -0.9
  ) +
  annotate(
    "text", x = -2170000, y = -2300000,
    label = "Alaska", size = 4
  ) +
  annotate(
    "text", x = -1200000, y = -2300000,
    label = "Hawaii", size = 4
  ) +
  annotate(
    "rect",
    xmin = 720000, xmax = 2620000,
    ymin = -2350000, ymax = -1550000,
    fill = "white", alpha = 0.88, color = "#cccccc"
  ) +
  annotate(
    "text", x = 770000, y = -1650000, hjust = 0,
    label = "24-hour precipitation (mm)", size = 4.2
  ) +
  geom_text(
    data = legendHeader,
    aes(x = headerX, y = headerY, label = groupName),
    size = 3.8, hjust = 0
  ) +
  geom_tile(
    data = legendData,
    aes(x = tileX, y = tileY, fill = className),
    width = 170000, height = 90000, alpha = 0.45
  ) +
  geom_text(
    data = legendData,
    aes(x = textX, y = tileY, label = levelLabel),
    size = 3.6, hjust = 0
  ) +
  coord_sf(
    crs = mapCrs,
    xlim = c(-2650000, 2650000), ylim = c(-2400000, 1600000),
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
      "Alaska and Hawaii shown as insets, not to scale |",
      "DEM hillshade: WorldClim elevation |",
      "Precipitation / temperature: NOAA GFS 0.25 deg |",
      "Red dashed line: 0 C isotherm"
    )
  ) +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "#dceef7", color = NA),
    panel.background = element_rect(fill = "#dceef7", color = NA),
    plot.title = element_text(size = 24, hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(size = 15, hjust = 0.5),
    plot.caption = element_text(size = 9, hjust = 1),
    plot.margin = margin(12, 12, 12, 12)
  )

print(p)
