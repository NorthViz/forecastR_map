# viz_gis

A collection of R data visualization and GIS workflows: spatial data processing, map production, ecological statistical graphics, and templates for publication-quality figures.

## Contents

- Maps: administrative boundaries, sampling-site distributions, raster terrain and climate surfaces, and spatial maps of precipitation and temperature
- Community and ordination: NMDS and PCoA ordination plots, taxon composition star plots, and core-taxon comparisons
- Statistical graphics: heatmaps, circular classification trees, forest plots, and effect-size plots
- Tables and model communication: baseline tables, regression effect tables, marginal effects, and prediction curves

## Layout

```
viz_gis/
├── R/          reusable functions
├── scripts/    example scripts, one figure per file
├── data/       example data (small, publicly shareable)
├── figures/    example output figures
└── docs/       methods notes and guidance on reading the figures
```

## Conventions

- Scripts start with a blank line, packages are loaded together at the top, and pipelines use `%>%`
- Variables use lowerCamelCase; figures are shown with print, and exporting is written out explicitly
- Example data are simulated or public, with the source noted at the top of each script

## Example: China precipitation forecast map

`scripts/china-precip-map.R` reproduces a national 24-hour precipitation forecast map in the style of the China Meteorological Administration: classified rain / sleet / snow areas over a terrain hillshade basemap, province boundaries, capital-city labels, and a dashed 0 °C isotherm. Open `viz_gis.Rproj` in RStudio so the working directory is the project root, set `forecastDate` and `initCycle` at the top of the script, and run it; the figure is shown with print.

All data are downloaded from the network at run time; no large local files are required or stored in this repository:

- Precipitation and 2 m temperature: NOAA GFS 0.25° forecasts via the NOMADS GRIB filter (`nomads.ncep.noaa.gov`), cached under `data/gfs_YYYYMMDD_CC/`
- Province boundaries: Aliyun DataV GeoAtlas, `https://geo.datav.aliyun.com/areas_v3/bound/100000_full.json`, cached as `data/china_province.geojson`
- Elevation for the hillshade basemap: WorldClim 2.1 30 s elevation (`wc2.1_30s_elev.zip` from `geodata.ucdavis.edu`), downloaded and unzipped into `data/` on first run; the derived basemap PNG is cached there too

## Dependencies

R >= 4.3. Core packages: ggplot2, dplyr, sf, terra, and tmap. Install the packages listed in the library block at the top of each script.
