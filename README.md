
# pre_fore_map

Precipitation forecast maps made with R: classified rain, sleet, and snow areas from NOAA GFS forecasts, drawn over a DEM terrain hillshade basemap with state boundaries, major-city labels, and a 0 °C isotherm.

## Example: U.S. precipitation forecast map

`scripts/pre-fore-map.R` produces a 24-hour precipitation forecast map for the United States. Alaska and Hawaii are shown as shifted insets at the lower left (usmap-style layout, not to scale), with precipitation and DEM coverage for both; the legend sits at the lower right, clear of the map. Open `pre_fore_map.Rproj` in RStudio so the working directory is the project root, set `forecastDate` and `initCycle` at the top of the script, and run it; the figure is shown with print.

![U.S. precipitation forecast map](figures/pre-fore-map.svg)

All data are downloaded from the network at run time; no large local files are required or stored in this repository:

- Precipitation and 2 m temperature: NOAA GFS 0.25° forecasts via the NOMADS GRIB filter (`nomads.ncep.noaa.gov`), cached under `data/gfs_YYYYMMDD_CC_all/`
- State boundaries: PublicaMundi MappingAPI GeoJSON, `https://raw.githubusercontent.com/PublicaMundi/MappingAPI/master/data/geojson/us-states.json`, cached as `data/us_states.geojson` (Puerto Rico is excluded; Alaska and Hawaii are reprojected and shifted to the lower left)
- Elevation for the hillshade basemap: WorldClim 2.1 30 s elevation (`wc2.1_30s_elev.zip` from `geodata.ucdavis.edu`), downloaded and unzipped into `data/` on first run; the derived DEM hillshade basemap PNGs for the contiguous United States, Alaska, and Hawaii are cached there too

## Layout

```
pre_fore_map/
├── scripts/    map scripts, one figure per file
├── data/       downloaded data and cached basemaps (not stored in the repository)
└── figures/    example output figures
```

## Conventions

- Scripts start with a blank line, packages are loaded together at the top, and pipelines use `%>%`
- Variables use lowerCamelCase; figures are shown with print, and exporting is written out explicitly
- Forecast data are public, with the source noted in the figure caption and above

## Dependencies

R >= 4.3. Core packages: ggplot2, dplyr, sf, terra, and png. Install the packages listed in the library block at the top of each script.
