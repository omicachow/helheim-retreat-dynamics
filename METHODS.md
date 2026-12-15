# Methods and file guide

## Reading the tables

Coordinates are in metres. The local s axis points downstream and n points left looking downstream. [Axes](input/axes.csv) use EPSG:3413. [Plans](input/plans.csv) give the reference station, front dates and centreline positions. H2026 is the main event. Its net displacement does not constrain how many individual calving events occurred.

The central array has 25 nominal sites at 200 m spacing. At each window, a plane is fitted to each of the two velocity components at the actual points. The fitted intercepts u and v are in m/day. Spatial gradients are converted to yr⁻¹ using 365.25 days. The SSA solver uses a 365-day year for its velocity conversion.

- ex and ey are the downstream and transverse normal strain rates. Their sum div is the horizontal divergence.
- a = ∂u/∂n and b = ∂v/∂s. The symmetric shear term S = (a + b)/2 and spin W = (b − a)/2. Figures use −W for positive clockwise rotation.
- mid_f and mid_b denote forward and reverse tracking with midpoint sampling. The two tracks and the shifted arrays overlap. They provide sensitivity checks for one event.
- Empty cells can indicate failed fits, unavailable data or undefined ratios. Retain validity and coverage flags.

## Three comparisons

1. **Timing.** In [timing.csv](results/timing.csv), take mid_f segments 4 and 6. Divide the later div by the earlier div and compare −W over the same pair. Segment 5 lies between them.
2. **Matched speed change.** Subtract segment 2 from segment 5 on R096. Compare with cut 308500, idx 7 in [centered.csv](results/centered.csv). This is a single illustrative case. The ratio of the two divergence changes is about 9.92.
3. **Envelope.** Fit each modelled velocity change in [centered_points.csv](results/centered_points.csv). Maximize div/u across the 96 perturbations. Divide the matched optical ratios div/deltaU in [joint.csv](results/joint.csv) by this global maximum, 0.08493 yr⁻¹ per m/day. The modelMax column in each row is specific to that cut. It can be smaller than the global maximum.

## What can be rerun?

[check_results.py](check_results.py) re-fits 12 optical windows and 100 model cases from point tables, checks against archived results within 10⁻⁷ absolute tolerance, and uses the paired optical comparisons in joint.csv. It does not fetch satellite data or rerun the ice-flow solver.

| Files | Role |
| --- | --- |
| paths, timing, interval, neighbour, opt, opt_points, shift, backward | Optical estimates, shifted arrays and tracking choices |
| synthetic, null, triangles | Measurement controls and geometry of the rotation–divergence path |
| radar_series, window_test | Composite radar estimates and temporal weighting sensitivity |
| mechanics, projection, model_points, common, bounds | Solver diagnostics and spatial sampling checks |
| centered, centered_points, joint | Ten-day midpoint trajectories and matched comparisons |
| history, comparison, estimates | Cross-year screening and regional optical/radar checks |

The [source directory](src/) preserves research scripts for inspection. Some scripts write output tables. Run them in a disposable copy. The NumPy/pandas/SciPy analysis also uses pyproj for geospatial work. Figure generation uses ReportLab, Pillow, Poppler and local fonts.

[Case 308500/7](case-308500-7/) additionally contains 14 Sentinel-2 B08 crops and a prepared finite-element section. Its separate runner repeats image matching and the SSA solve on one fixed geometry, then compares the estimates with the archived optical measurements, model points and case 7 nodal field. Radar grids and the other three model sections remain outside that package.

## Model and interpretation

Four stationary domains span 750 m in front section coordinates. For each domain there is one reference solution, then two forcing families, two magnitudes and six distributions. Front loads correspond to uniform changes of 10 or 40 kPa in total force, with higher local peaks. Bed experiments reduce effective pressure by 10% or 40%. Offset 9999 labels spatially uniform forcing. The four fixed domains are independent experiments. None follows the observed 2.35 km retreat in time.

[Design](methods/Design.md) · [Transfer across products](methods/Transfer.md) · [Timing](methods/Timing.md) · [Geometry](methods/Geometry.md) · [Across years](methods/Series.md). These notes document exploratory choices, including checks designed after inspecting earlier results.

## Sources

- [Sentinel-2 Level-2A via Earth Search](https://earth-search.aws.element84.com/v1). Contains modified Copernicus Sentinel data (2022–2026).
- [PROMICE Greenland ice velocity](https://doi.org/10.22008/FK2/K70OPK) via [SHIVER](https://shiver-zarr.readthedocs.io/en/latest/zarr_data/contributing_data.html). See [Solgaard et al. (2021)](https://doi.org/10.5194/essd-13-3491-2021).
- [Greenland flowlines, Felikson et al.](https://doi.org/10.5281/zenodo.4284759).
- [Model inputs, Sommers et al.](https://doi.org/10.5281/zenodo.11373409) and [associated study](https://doi.org/10.1029/2024GL109168).

The upstream products retain their own terms. This repository does not grant additional rights to third-party material.
