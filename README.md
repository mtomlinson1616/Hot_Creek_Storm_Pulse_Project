# Hot Creek Storm-Pulse Routing and Visualization

A reproducible one-dimensional visualization of the January 2, 2017 storm pulse moving through the synthetic stream network of the Hot Creek watershed near Mammoth Lakes, California.

This project was completed by Miles Tomlinson for GEOG 576 at San Diego State University.

## Project overview

The analysis combines a DEM-derived synthetic stream network with hourly precipitation and 15-minute discharge records. Effective precipitation was estimated using the event runoff ratio and routed through the network using reach length, directed connectivity, and a constant-velocity travel-time model.

The final animation synchronizes:

- Relative routed intensity across the stream network
- Hourly precipitation observations
- The measured discharge hydrograph
- A common moving timestamp

This is a conceptual routing visualization, not a calibrated or predictive discharge model.

## Key results

- Watershed area: 68.3 mi²
- Selected event: January 2, 2017
- Event precipitation: 93.8 mm
- Synthetic network: 3,326 reaches
- Maximum Strahler order: 7
- Longest flow path: 40.68 km
- Assumed channel velocity: 2 m/s
- Maximum modeled channel travel time: 5.65 hours
- Peak-precipitation to observed peak-discharge interval: 68 hours

The difference between the modeled channel travel time and observed discharge response demonstrates the importance of processes not represented by the routing model, including subsurface storage, antecedent conditions, snow accumulation or melt, and later precipitation.

## Final deliverables

- [Rendered Quarto report](Hot_Creek_Final.html)
- [Quarto source document](Hot_Creek_Final.qmd)
- [Final R-generated animation](outputs/Hot_Creek_Storm_Pulse_R.mp4)
- [Animation preview](outputs/Hot_Creek_Storm_Pulse_Preview.png)

## Repository structure

- `data/` — Processed event data, reach attributes, network statistics, and routing GeoPackage
- `scripts/route_and_animate.R` — Final R routing and animation workflow
- `scripts/` — Additional preparation and provenance scripts
- `outputs/` — Final animation, preview image, outlet signal, and related outputs
- `Hot_Creek_Final.qmd` — Quarto report source
- `Hot_Creek_Final.html` — Rendered report
- `Hot_Creek_Final_files/` — Supporting files required by the rendered HTML
- `Hot_Creek_Storm_Pulse.Rproj` — RStudio project file

## Reproducing the animation

1. Clone or download this repository.
2. Open `Hot_Creek_Storm_Pulse.Rproj` in RStudio.
3. Install the required R packages if necessary:

   ```r
   install.packages(c("sf", "av"))
