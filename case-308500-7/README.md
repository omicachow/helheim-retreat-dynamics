# Helheim Glacier · July 2026 · case 308500/7

[Study site and paired vectors](https://helheim.omicachow.com/research/308500-7) · [Download the self-contained input and code bundle](https://helheim.omicachow.com/research/helheim-308500-7.zip)

**What can be reproduced?** Track ice motion from 14 cropped Sentinel-2 near-infrared images, solve a fixed-front shallow shelf approximation (SSA) model on a prepared mesh, and fit both velocity fields. Case 7 was selected for a speed change close to R096. It is one illustrative comparison, not a prediction of the observed retreat.

## Run from the extracted folder or repository root

Use Python 3.12 on a 64-bit machine. Keep the sibling `src/` folder. The smaller website ZIP and a complete GitHub checkout both work. The only downloads needed after extraction are Python packages. No external account, GPU, MATLAB or ISSM is required. On macOS or Linux:

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r case-308500-7/requirements.txt
.venv/bin/python case-308500-7/run.py --out my-results
```

Windows PowerShell:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r case-308500-7/requirements.txt
.\.venv\Scripts\python.exe case-308500-7/run.py --out my-results
```

Expect `PASS 308500/7` after the numerical checks. For another run omit `--out` or use a fresh directory. The solver runs in scratch space. Existing results are protected. Use `--verify-only` for integrity checks alone. Use normal Python without `-O`. If a checksum fails, re-extract a clean copy and check for automatic line-ending conversion.

| Change | Sentinel-2 R096 | R139 | SSA 308500/7 |
|---|---:|---:|---:|
| Along-flow speed (m/day) | +0.839188 | +0.922738 | +0.851385 |
| Along-flow normal strain rate (1/yr) | +0.248185 | +0.223326 | +0.030071 |
| Transverse normal strain rate (1/yr) | +0.095913 | +0.126623 | +0.004608 |
| Horizontal divergence (1/yr) | +0.344098 | +0.349949 | +0.034679 |
| Local spin W (1/yr) | −0.197727 | −0.201561 | +0.111552 |

R096 divergence change divided by case 7 divergence change is **9.9223**. Signs in the last row refer to *changes* in spin. They cannot establish opposite absolute directions of rotation. Both orbits cover the same event. The pre-retreat flow was not calibrated to 2026. Differences in tracking, sampling, initial conditions and the fixed boundary remain possible explanations.

## Image tracking

- [Scene list](input/season_scenes.csv) gives UTC times, STAC item IDs, B08 source URLs, crop offsets and hashes. [Chips](input/summer) are indexed by the first column. Each compressed NumPy file holds a 420 × 420 array of digital numbers (`dn`), its upper-left column and row (`x,y`, zero-based) and an intermediate source digest (`sha`). Use the manifest for the distributed file digest. Tile 24WWU, UTM 24N, 10 m pixels. A pixel centre at whole-tile column c and row r is (499980 + 10(c+0.5), 7400040 − 10(r+0.5)) m. Zero padding and missing pixels invalidate matching windows.
- Two satellite tracks over the **same** retreat span 16 June to 15 August 2026. From the six consecutive ten-day pairs, subtract window 2 (26 June–6 July) from window 5 (26 July–5 August). Image time stamps determine the exact intervals. The other pairs are needed for the common validity mask.
- [Tracking](../src/fit.py) uses normalized cross-correlation on 61 × 61 pixels, windowed sinc refinement and forward/reverse quality checks. [Timing](../src/timing.py) re-centres the search at half the estimated displacement. Keep the central 5 × 5 sites from the 7 × 7 candidate lattice. Neighbouring windows overlap.
- Positions are projected into EPSG:3413. The s axis points downstream along (0.9944410988, 0.1052943542), n points left looking downstream. The study centre lies 1600 m along s from (306000, −2579000) m. Sites are 200 m apart. Fit each component at the actual observation midpoints over the nominal 800 m square. Report the fitted centre speed and gradients. Horizontal divergence = ∂u/∂s + ∂v/∂n. W = (∂v/∂s − ∂u/∂n)/2, positive counterclockwise. Multiply daily gradients by 365.25.

## Fixed-front model

[Prepared section](input/section308500.npz) · [Solver](../src/kernel.py) · [Loads](../src/mechanics.py) · [Sampling](../src/midpoint.py)

- P1 triangular elements, 5,451 nodes and 10,632 triangles. Retain elements with all vertices west of x = 308500 m. This cut defines a fixed mesh. It does not trace the satellite front. The model is a local SSA experiment on geometry derived from Aleah Sommers' archive, not a rerun of the parent study.
- X (EPSG:3413 metres), E (zero-based connectivity), H0 and S0 (thickness and surface in metres), rheo (Glen stiffness B), C (friction parameter), N (effective pressure, Pa), base (two-component prior equilibrium in m per 365-day year), fixed (constrained velocity components), ix and free_edge (boundary nodes), force (18 assembled load bands), edges_x, edges_y, edges_h (boundary quadrature coordinates and thickness). The archived base provides the initial iterate, prescribed velocities and reference reactions at the cut. It contains no case 7 perturbation solution.
- Glen exponent 3, ice density 917 kg/m³, gravity 9.81 m/s², linear basal coefficient C²N in the archived convention. The reference load balances the cut edge. Case 7 adds an eastward load with a Gaussian profile centred at n = −1800 m, σ = 700 m. Normalize to the total force equivalent of a uniform **40 kPa** over the loaded section. The peak band amplitude is about **451.13 kPa**. Basal effective pressure is unchanged in this run. Use 5 m quadrature over 18 bands of 300 m.
- Recompute the reference and all 24 perturbations on this section to preserve the common sampling mask. This takes one of the four original sections. Case 7 is differenced against case 0. Integrate trajectories five days each side of the same 25 locations with midpoint steps of 0.25 day and check against 0.5 day steps. The two steady solutions represent a sensitivity test. No moving boundary, calving sequence or event timing is fitted.

## Audit trail

| File | Content |
|---|---|
| [Paired R096 data](reference/paired.csv) | 25 nominal sites, fitted-field inputs side by side. Early and late u,v and both changes are in m/day. Each window uses its actual midpoint positions for the plane fit. |
| [Optical points](reference/optical_points.csv) | 300 image-derived velocities, 25 sites × 6 windows × 2 tracks. du,dv are **velocities** in m/day. ds,dn identify nominal offsets, ss,nn locate the actual midpoint in local metres. |
| [Model points](reference/model_points.csv) | 25 sites. du,dv are **velocity changes** in m/day. |
| [Fits](reference/fits.csv) | Window means fitted at the centre, optical changes 5−2 and model change 7−0. u,v are in m/day. ex,ey,div,W are in 1/yr. |
| [Case parameters](reference/case.csv) | Original solver inputs and diagnostics. Offset in m, amplitude and peak in kPa, maxdu in m/day, dt_error in m. |
| [Reference field](reference/field7.npz) | Archived nodal velocity perturbation array du in projected x,y components (m/day). |

The runner checks SHA-256 digests before computing. Reference tables and the archived perturbation are comparison targets only. Absolute tolerances are 10⁻⁵ m/day for tracked velocities, 10⁻⁴ m for local midpoint offsets, 10⁻⁶ m/day for model point and nodal velocity changes and 10⁻⁵ in the reported fit units. Solver relative residual must be below 10⁻⁸. Numerical agreement tests reproducibility, not observational accuracy.

## Provenance and terms

Contains modified Copernicus Sentinel data (2026). [Earth Search Level-2A](https://earth-search.aws.element84.com/v1/collections/sentinel-2-l2a) · [Sentinel legal notice](https://sentinels.copernicus.eu/documents/247904/690755/Sentinel_Data_Legal_Notice). Cropped and padded B08 chips preserve the matching inputs. No endorsement is implied.

Aleah Sommers (2024), [Helheim model archive](https://doi.org/10.5281/zenodo.11373409), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Associated paper](https://doi.org/10.1029/2024GL109168). Source: Helheim_termforce_year2_v3.mat, MD5 e92062dd2b02977988cd7279bd01467f. Adaptations include subsetting the earlier mesh, solving a local reference state, cutting the domain and assembling boundary loads. The original archive's licensing applies to the derived model inputs.

The starting point is the distributed B08 chips and prepared finite-element section. Rebuilding the section from the parent MATLAB archive, retrieving full scenes, PROMICE processing and simulations on the three other sections are outside this run. [Original results and method notes](https://github.com/omicachow/helheim-retreat-dynamics/tree/93350834c0d02e77274387fa3d987ddd79a88189).
