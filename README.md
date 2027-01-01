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

## Dependencies

R >= 4.3. Core packages: ggplot2, dplyr, sf, terra, and tmap. Install the packages listed in the library block at the top of each script.
