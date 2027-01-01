
library(dplyr)
library(ggplot2)
library(png)
library(sf)
library(terra)

forecastDate <- as.Date("2026-12-18")
initCycle <- 6

# ---- paths ----
baseDir <- normalizePath(".")
mapCrs <- paste(
  "+proj=lcc +lat_1=25 +lat_2=47 +lat_0=35 +lon_0=105",
  "+datum=WGS84 +units=m +no_defs"
)
chinaExtent <- ext(72, 137, 15, 55)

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
  "&leftlon=70&rightlon=140&toplat=55&bottomlat=15&dir=", gfsDir
)
tempUrls <- paste0(
  "https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25.pl?file=",
  sprintf("gfs.t%02dz.pgrb2.0p25.f%03d", initCycle, tempHours),
  "&var_TMP=on&lev_2_m_above_ground=on&subregion=",
  "&leftlon=70&rightlon=140&toplat=55&bottomlat=15&dir=", gfsDir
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

provinceFile <- file.path(baseDir, "data", "china_province.geojson")
if (!file.exists(provinceFile)) {
  download.file(
    "https://geo.datav.aliyun.com/areas_v3/bound/100000_full.json",
    provinceFile, mode = "wb", quiet = TRUE
  )
}
province <- read_sf(provinceFile) %>%
  st_make_valid() %>%
  st_collection_extract("POLYGON") %>%
  st_transform(mapCrs)
chinaOutline <- st_sf(geometry = st_union(province))

basemapFile <- file.path(baseDir, "data", "terrain_basemap_v3.png")
basemapExtentFile <- file.path(
  baseDir, "data", "terrain_basemap_v3_extent.txt"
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
    crop(chinaExtent) %>%
    project(mapCrs, res = 1200, method = "bilinear") %>%
    mask(vect(chinaOutline))
  slope <- terrain(elevation, "slope", unit = "radians")
  aspect <- terrain(elevation, "aspect", unit = "radians")
  shadeMean <- shade(
    slope, aspect, angle = 45,
    direction = 315
  ) %>%
    app(mean, na.rm = TRUE)
  elevMatrix <- t(as.matrix(elevation, wide = TRUE))
  shadeMatrix <- t(as.matrix(shadeMean, wide = TRUE))
  elevNorm <- pmin(pmax((elevMatrix - 2000) / 6848, 0), 1)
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
  crop(chinaExtent) %>%
  disagg(fact = 6, method = "bilinear") %>%
  focal(w = matrix(1, 11, 11), fun = mean, na.rm = TRUE)
tempMean <- rast(tempFiles) %>%
  app(mean, na.rm = TRUE) %>%
  crop(chinaExtent) %>%
  resample(precipTotal, method = "bilinear") %>%
  focal(w = matrix(1, 11, 11), fun = mean, na.rm = TRUE)

precipStack <- c(precipTotal, tempMean) %>%
  project(mapCrs, res = 5000, method = "bilinear") %>%
  mask(vect(chinaOutline))
names(precipStack) <- c("precip", "temp")
precipData <- as.data.frame(precipStack, xy = TRUE, na.rm = TRUE) %>%
  filter(precip >= 0.5) %>%
  mutate(
    precipClass = case_when(
      temp < 1 & precip < 2.5 ~ "雪 0.5~2.5",
      temp < 1 & precip < 5 ~ "雪 2.5~5",
      temp < 1 & precip < 10 ~ "雪 5~10",
      temp < 1 & precip < 20 ~ "雪 10~20",
      temp < 1 ~ "雪 ≥20",
      temp < 3 & precip < 10 ~ "雨夹雪 0.5~10",
      temp < 3 ~ "雨夹雪 ≥10",
      precip < 10 ~ "雨 0.5~10",
      precip < 25 ~ "雨 10~25",
      precip < 50 ~ "雨 25~50",
      precip < 100 ~ "雨 50~100",
      TRUE ~ "雨 ≥100"
    ),
    precipClass = factor(precipClass, levels = c(
      "雨 0.5~10", "雨 10~25", "雨 25~50", "雨 50~100", "雨 ≥100",
      "雨夹雪 0.5~10", "雨夹雪 ≥10",
      "雪 0.5~2.5", "雪 2.5~5", "雪 5~10", "雪 10~20", "雪 ≥20"
    ))
  )
classColors <- c(
  "雨 0.5~10" = "#4fd44a", "雨 10~25" = "#079c2b",
  "雨 25~50" = "#2f8fff", "雨 50~100" = "#0000d6",
  "雨 ≥100" = "#e000e0", "雨夹雪 0.5~10" = "#7fc96b",
  "雨夹雪 ≥10" = "#1f9e46", "雪 0.5~2.5" = "#c9c9c9",
  "雪 2.5~5" = "#a8a8a8", "雪 5~10" = "#7d7d7d",
  "雪 10~20" = "#3d3d3d", "雪 ≥20" = "#4b1fd6"
)
tempData <- as.data.frame(
  precipStack[["temp"]], xy = TRUE, na.rm = TRUE
) %>%
  rename(temp = last_col())

legendData <- tibble(
  groupName = c(rep("雨", 5), rep("雨夹雪", 2), rep("雪", 5)),
  levelLabel = c(
    "0.5~10", "10~25", "25~50", "50~100", "≥100",
    "0.5~10", "≥10",
    "0.5~2.5", "2.5~5", "5~10", "10~20", "≥20"
  ),
  className = c(
    "雨 0.5~10", "雨 10~25", "雨 25~50", "雨 50~100", "雨 ≥100",
    "雨夹雪 0.5~10", "雨夹雪 ≥10",
    "雪 0.5~2.5", "雪 2.5~5", "雪 5~10", "雪 10~20", "雪 ≥20"
  ),
  colIndex = c(rep(1, 5), rep(2, 2), rep(3, 5)),
  rowIndex = c(1:5, 1:2, 1:5)
) %>%
  mutate(
    tileX = -2780000 + (colIndex - 1) * 640000,
    tileY = -1600000 - (rowIndex - 1) * 145000,
    textX = tileX + 115000,
    tileColor = classColors[className]
  )
legendHeader <- tibble(
  groupName = c("雨", "雨夹雪", "雪"),
  headerX = -2780000 + (1:3 - 1) * 640000,
  headerY = -1440000
)

cityData <- tibble(
  cityName = c(
    "北京", "天津", "石家庄", "太原", "呼和浩特", "沈阳", "长春",
    "哈尔滨", "上海", "南京", "杭州", "合肥", "福州", "南昌",
    "济南", "郑州", "武汉", "长沙", "广州", "南宁", "海口",
    "成都", "贵阳", "昆明", "拉萨", "西安", "兰州", "西宁",
    "银川", "乌鲁木齐", "重庆", "台北", "香港", "澳门"
  ),
  lon = c(
    116.40, 117.20, 114.51, 112.55, 111.75, 123.43, 125.32,
    126.53, 121.47, 118.80, 120.21, 117.28, 119.30, 115.86,
    117.12, 113.65, 114.30, 112.94, 113.26, 108.37, 110.32,
    104.07, 106.63, 102.71, 91.14, 108.94, 103.83, 101.78,
    106.23, 87.62, 106.55, 121.56, 114.17, 113.54
  ),
  lat = c(
    39.90, 39.13, 38.04, 37.87, 40.84, 41.80, 43.89,
    45.80, 31.23, 32.06, 30.25, 31.86, 26.08, 28.68,
    36.65, 34.76, 30.59, 28.23, 23.13, 22.82, 20.04,
    30.67, 26.65, 25.04, 29.65, 34.34, 36.06, 36.62,
    38.49, 43.83, 29.56, 25.03, 22.32, 22.20
  )
) %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(mapCrs)
cityCoords <- st_coordinates(cityData) %>%
  as_tibble() %>%
  rename(cityX = X, cityY = Y) %>%
  bind_cols(cityData %>% st_drop_geometry()) %>%
  mutate(
    labelX = case_when(
      cityName == "香港" ~ cityX + 90000,
      cityName == "澳门" ~ cityX - 90000,
      TRUE ~ cityX
    ),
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
  geom_sf(data = province, fill = NA, color = "#b5b5b5",
          linewidth = 0.2) +
  geom_contour(
    data = tempData,
    aes(x = x, y = y, z = temp),
    breaks = 0, color = "#d7301f", linewidth = 0.35,
    linetype = "dashed"
  ) +
  geom_sf(
    data = chinaOutline, fill = NA, color = "#666666",
    linewidth = 0.35
  ) +
  geom_point(
    data = cityCoords, aes(x = cityX, y = cityY),
    size = 0.9, color = "black"
  ) +
  geom_text(
    data = cityCoords,
    aes(x = labelX, y = labelY, label = cityName),
    size = 3.4, family = "PingFang SC", vjust = -0.9
  ) +
  annotate(
    "rect",
    xmin = -2920000, xmax = -980000,
    ymin = -2300000, ymax = -1260000,
    fill = "white", alpha = 0.88, color = "#cccccc"
  ) +
  annotate(
    "text", x = -2880000, y = -1330000, hjust = 0,
    label = "24小时降水量 (毫米)",
    size = 4.2, family = "PingFang SC"
  ) +
  geom_text(
    data = legendHeader,
    aes(x = headerX, y = headerY, label = groupName),
    size = 3.8, family = "PingFang SC", hjust = 0
  ) +
  geom_tile(
    data = legendData,
    aes(x = tileX, y = tileY, fill = className),
    width = 170000, height = 105000, alpha = 0.4
  ) +
  geom_text(
    data = legendData,
    aes(x = textX, y = tileY, label = levelLabel),
    size = 3.6, family = "PingFang SC", hjust = 0
  ) +
  coord_sf(
    crs = mapCrs,
    xlim = c(-2950000, 2750000), ylim = c(-2350000, 2050000),
    expand = FALSE
  ) +
  labs(
    title = "全国降水量预报图",
    subtitle = paste0(
      format(forecastDate, "%m月%d日"), "20时—",
      format(forecastDate + 1, "%m月%d日"), "20时（GFS ",
      sprintf("%02d", initCycle), "时起报）"
    ),
    caption = paste(
      "底图: 中国行政区划GeoJSON + WorldClim高程山体阴影",
      "降水/温度: NOAA GFS 0.25° | 红虚线: 0°C等温线(霜冻线近似)"
    )
  ) +
  theme_void(base_family = "PingFang SC") +
  theme(
    plot.background = element_rect(fill = "#dceef7", color = NA),
    panel.background = element_rect(fill = "#dceef7", color = NA),
    plot.title = element_text(size = 24, hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(size = 15, hjust = 0.5),
    plot.caption = element_text(size = 9, hjust = 1),
    plot.margin = margin(12, 12, 12, 12)
  )

print(p)
