# forecastRmap 0.2.0

* Download progress: `map_*()` functions now show a header message
  (indicator, region, valid date and window; the default date is
  tomorrow and the header says so), a source line (variable, GFS
  cycle, resolution), a progress bar ticking once per file with cache
  hits counted, and a closing downloaded-versus-cached summary.
  Silence with `progress = FALSE` per call or
  `options(forecastRmap.progress = FALSE)` per session.
* GFS backup source (Plan B): if NOMADS cannot be reached (network or
  TLS failure) or a field is missing there, the same GFS field is
  fetched automatically from the AWS Open Data mirror
  (`noaa-gfs-bdp-pds`) via its `.idx` index and an HTTP range request
  for the single GRIB message needed. The switch is announced and
  named in the map caption ("via AWS Open Data (Plan B)"). Errors now
  distinguish network problems from missing fields/dates. Network
  failures fail fast instead of retrying a dead host, and an
  unreachable host is skipped for later fields in the session.
* New `resolution` argument for GFS downloads: `"medium"` (0.5
  degree, new default), `"high"` (0.25 degree, the previous
  behaviour) and `"low"` (1 degree). The moderate default downloads
  roughly a quarter of the bytes per field for a United States map.
  Ignored for CAMS, GFWED and local data.
* `region` now accepts first-level admin units: state/province names
  (`"California"`, `"Shandong"`), ISO 3166-2 codes (`"US-CA"`,
  `"CN-SD"`) and Chinese names with or without the province/city
  suffix. Ambiguous names error listing candidates. Country matching
  still wins first (`"CA"` is Canada).
* Fixed `region = "FRA"` / `"FR"` / `"NOR"` / `"NO"` failing: Natural
  Earth stores `-99` in the ISO fields for France and Norway, so
  country matching now also uses the `iso_a3_eh`, `iso_a2_eh` and
  `adm0_a3` fields.

# forecastRmap 0.1.0

* First release: 13 `map_*()` indicator functions (precipitation,
  temperature, humidity, wind, solar radiation, UV index, soil
  moisture, soil temperature, PM2.5/PM10, potential evaporation,
  VPD, heat index, Canadian FWI system), `map_custom()` for local
  data, `add_hillshade()` and `theme_forecast()`. GFS via NOMADS,
  CAMS via Open-Meteo, fire weather via NASA GFWED; Natural Earth
  boundaries via rnaturalearth.
