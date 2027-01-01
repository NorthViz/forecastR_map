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

## Example: U.S. precipitation forecast map

`scripts/us-precip-map.R` produces a 24-hour precipitation forecast map for the United States: classified rain / sleet / snow areas over a DEM terrain hillshade basemap, state boundaries, major-city labels, and a dashed 0 °C isotherm. Alaska and Hawaii are shown as shifted insets at the lower left (usmap-style layout, not to scale), with precipitation and DEM coverage for both; the legend sits at the lower right. Open `viz_gis.Rproj` in RStudio so the working directory is the project root, set `forecastDate` and `initCycle` at the top of the script, and run it; the figure is shown with print.

![U.S. precipitation forecast map](figures/us-precip-map.svg)

All data are downloaded from the network at run time; no large local files are required or stored in this repository:

- Precipitation and 2 m temperature: NOAA GFS 0.25° forecasts via the NOMADS GRIB filter (`nomads.ncep.noaa.gov`), cached under `data/gfs_YYYYMMDD_CC_all/`
- State boundaries: PublicaMundi MappingAPI GeoJSON, `https://raw.githubusercontent.com/PublicaMundi/MappingAPI/master/data/geojson/us-states.json`, cached as `data/us_states.geojson` (Puerto Rico is excluded; Alaska and Hawaii are reprojected and shifted to the lower left)
- Elevation for the hillshade basemap: WorldClim 2.1 30 s elevation (`wc2.1_30s_elev.zip` from `geodata.ucdavis.edu`), downloaded and unzipped into `data/` on first run; the derived DEM hillshade basemap PNGs for the contiguous United States, Alaska, and Hawaii are cached there too

## Dependencies

R >= 4.3. Core packages: ggplot2, dplyr, sf, terra, and tmap. Install the packages listed in the library block at the top of each script.
