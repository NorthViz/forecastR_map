# forecastR_map

Forecast maps made with R: precipitation, temperature, wind, PM2.5, and potential evaporation for the United States, drawn over a DEM terrain hillshade basemap with state boundaries and major-city labels. Alaska and Hawaii are shown as shifted insets at the lower left (usmap-style layout, not to scale), with data and DEM coverage for both; legends sit at the lower right, clear of the map, with left-aligned labels.

## Example: U.S. forecast maps

`scripts/forecastR-map.R` produces seven 24-hour forecast maps. Open `forecastR_map.Rproj` in RStudio so the working directory is the project root, set `forecastDate` and `initCycle` at the top of the script, and run it; each figure is shown with print and saved under `figures/` as PNG and SVG (the SVG embeds the PNG).

### Precipitation

Classified rain, sleet, and snow areas with a 0 C isotherm.

![U.S. precipitation forecast map](figures/precipitation.svg)

### Temperature

Mean, maximum, and minimum 2 m temperature over the 24-hour period, from 3-hourly GFS fields.

![U.S. mean temperature forecast map](figures/temperature-mean.svg)

![U.S. maximum temperature forecast map](figures/temperature-max.svg)

![U.S. minimum temperature forecast map](figures/temperature-min.svg)

### Wind

10 m wind speed as filled contours with downwind arrows at the middle of the period.

![U.S. wind forecast map](figures/wind.svg)

### PM2.5

24-hour mean PM2.5 concentration. CAMS forecasts are batch sampled from the Open-Meteo Air Quality API on a regular grid and interpolated; this is a model field, not station measurements, and the effective resolution is coarser than the GFS maps.

![U.S. PM2.5 forecast map](figures/pm25.svg)

### Potential evaporation

24-hour mean potential evaporation. The GFS potential evaporation rate field (PEVPR, surface, in W/m2 as 6-hourly means) is converted to mm/day by dividing by the latent heat of vaporization (2.45 MJ/kg): mm/day = W/m2 x 86400 / 2,450,000. This is potential evaporation under the model's surface scheme, not actual evapotranspiration and not a Penman-Monteith reference ET.

![U.S. potential evaporation forecast map](figures/evaporation.svg)

## Data sources

All data are downloaded from the network at run time; no large local files are required or stored in this repository:

- Precipitation, 2 m temperature, 10 m wind, and potential evaporation rate: NOAA GFS 0.25 degree forecasts via the NOMADS GRIB filter (`nomads.ncep.noaa.gov`), cached under `data/gfs_YYYYMMDD_CC_all/`
- PM2.5: Copernicus Atmosphere Monitoring Service (CAMS) via the Open-Meteo Air Quality API (`air-quality-api.open-meteo.com`), batch sampled and cached as a CSV in the same cache directory
- State boundaries: PublicaMundi MappingAPI GeoJSON, `https://raw.githubusercontent.com/PublicaMundi/MappingAPI/master/data/geojson/us-states.json`, cached as `data/us_states.geojson` (Puerto Rico is excluded; Alaska and Hawaii are reprojected and shifted to the lower left)
- Elevation for the hillshade basemap: WorldClim 2.1 30 s elevation (`wc2.1_30s_elev.zip` from `geodata.ucdavis.edu`), downloaded and unzipped into `data/` on first run; the derived DEM hillshade basemap PNGs for the contiguous United States, Alaska, and Hawaii are cached there too

## Layout

```
forecastR_map/
|-- scripts/    map scripts, one figure set per file
|-- data/       downloaded data and cached basemaps (not stored in the repository)
`-- figures/    example output figures
```

## Conventions

- Scripts start with a blank line, packages are loaded together at the top, and pipelines use `%>%`
- Variables use lowerCamelCase; figures are shown with print, and exporting is written out explicitly
- Forecast data are public, with the source noted in each figure caption and above

## Dependencies

R >= 4.3. Core packages: ggplot2, dplyr, sf, terra, png, and jsonlite. Install the packages listed in the library block at the top of each script.
