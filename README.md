# Hot Creek storm-pulse working project

GEOG 576 — Hot Creek watershed, January 2, 2017.

## Open the project in RStudio

1. Extract the ZIP to your mounted Google Drive or another project directory.
2. Open the extracted folder as an RStudio project (File > New Project > Existing Directory), or set the working directory to the extracted folder.
3. If needed, install the two R packages: `install.packages(c("sf", "av"))`.
4. Run `source("scripts/route_and_animate.R")`. This writes an R-generated MP4 and modeled outlet signal to `outputs/`. The R script is supplied for RStudio execution; it has not been executed in this environment because R is unavailable.
5. Open `Hot_Creek_Final.qmd` in RStudio and choose Render after reviewing/editing the draft. The report references the included preview and video; change the filename to the R version if you prefer the R-rendered output. Quarto rendering was not tested here.

The supplied MP4 is a working, independently generated Python preview based on your actual data. It is not a calibrated discharge model.

## Files

- `data/Hot_Creek_Routing_Network.gpkg`: UTM 11N stream reaches, watershed boundary, StreamStats point, raster pour point, routing outlet.
- `data/Hot_Creek_Reach_Attributes.csv`: measured length, sampled elevations, slope, travel-time attributes, original node IDs and Strahler order.
- `data/event_precipitation_hourly.csv`: 97 hourly timestamps. Selected storm flag, effective input and original observation/quality metadata.
- `data/event_discharge_15min.csv`: 385 observed discharge timestamps.
- `data/event_metrics.csv`: prior event metrics (event ID 265), including runoff ratio.
- `data/network_stats.json`: validated derived network statistics.
- `outputs/`: preview still, draft MP4 and modeled outlet signal.
- `scripts/route_and_animate.R`: R routing and animation workflow.

## Reproducibility notes

Source spatial data: user's ArcGIS Default.gdb (HotC_SynthStr_30k_Clip), hotc_fill, hotc_fdr, hotc_pp_rast and StreamStats watershed shape. Actual reach lengths are UTM-based; slopes are upstream-to-downstream endpoint drops divided by length. The downstream graph is a single connected directed tree. Original spatial input archives are not duplicated in this bundle because their size exceeds practical archival limits.

Source time series: prior Drive Hot_Creek_Hydrograph_Outputs, original three CSV files named in report, filtered to event 265 and its 96-hour display window.

The January 2 storm is selected because it was the top-ranked precipitation event in the processed record. Later precipitation is displayed but excluded from the routed input. The 2 m/s velocity is an illustrative modeling assumption, not a calibrated estimate. A near-zero effective precipitation estimate is not hidden by the relative color scale: show the absolute event total and runoff ratio alongside the animation. Channel length is used as a source-weight proxy; the outcome is relative intensity, not a computed flow rate.

Before submitting: check professor's course-specific tutor/requirements; run the R script; render the Quarto report; revise the text; publish the project on your GitHub, archive the final version in Zenodo, and embed the report/video on your portfolio.

## Original-processing and Python preview reproduction (optional)

The Python scripts are retained for transparent provenance. The packaged inputs are ready for the R workflow; the following is only needed to reconstruct the preparation or the precise Python draft video. From the project root, place the five extracted spatial inputs in `work/` (including the nested watershed shapefile folder). Use a Python installation with GDAL bindings and NumPy to run `scripts/check_spatial_gdal.py` and `scripts/characterize_network_gdal.py`; it writes the reconstructed GeoPackage and attributes under `out/`. Copy those outputs into `data/`, along with `work/network_stats.json`. Place the three original processed hydrograph CSVs in `work/` and run `scripts/prepare_event.py` (requires pandas). For the draft rendering, convert the four layers to local projected GeoJSON with GDAL's ogr2ogr:

```sh
ogr2ogr -f GeoJSON work/reaches.json data/Hot_Creek_Routing_Network.gpkg reaches -lco RFC7946=NO
ogr2ogr -f GeoJSON work/watershed.json data/Hot_Creek_Routing_Network.gpkg watershed -lco RFC7946=NO
ogr2ogr -f GeoJSON work/outlet.json data/Hot_Creek_Routing_Network.gpkg routing_outlet -lco RFC7946=NO
ogr2ogr -f GeoJSON work/streamstats.json data/Hot_Creek_Routing_Network.gpkg streamstats_point -lco RFC7946=NO
python scripts/render_preview.py
```

The renderer requires NumPy, pandas, matplotlib and ffmpeg. The R script independently performs the routing and animation from the same prepared inputs.
