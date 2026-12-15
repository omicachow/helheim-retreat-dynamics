# Helheim Glacier · Retreat and ice deformation

**When ice speeds up, how much does it spread apart?** This study follows a fixed 800 m × 800 m patch of Helheim Glacier in southeast Greenland during a net centreline retreat of 2.35 km between 9 and 24 July 2026.

**[Reproduce case 308500/7](case-308500-7/)** · [Input data, parameters and paired velocities](https://helheim.omicachow.com/research/308500-7) · [Download ZIP](https://helheim.omicachow.com/research/helheim-308500-7.zip)

Run the image tracking and finite-element solve with Python 3.12. From the repository root in a fresh environment:

```sh
python -m pip install -r case-308500-7/requirements.txt
python case-308500-7/run.py
```

[English brief · 2 pages](reports/helheim-rotation-en.pdf) · [中文研究报告 · 8 页](reports/helheim-rotation-zh.pdf) · [中文研究进展与复习提要 · 8 页](reports/helheim-study-notes-zh.pdf) · [Data and methods](METHODS.md)

![Clockwise rotation and horizontal divergence over six ten-day windows on two Sentinel-2 tracks](figures/fig1.png)

*Dates mark interval midpoints. Rates are in inverse years. Adjacent windows share a scene. The two Sentinel-2 tracks observe the same event.*

## What changed?

From 16–26 July to 5–15 August, clockwise rotation returned to nearly the same rate. Horizontal divergence, a measure of how rapidly surface area expands, increased by a factor of **1.74 on R096 and 2.01 on R139**. Independent radar composites did not resolve the same sequence. The observations leave the physical cause open.

A separate comparison brackets the retreat using 26 June–6 July and 26 July–5 August. The fixed-geometry model includes four reference states and 96 perturbations of front traction or basal effective pressure.

| Change across the retreat | Along-flow speed (m/day) | Horizontal divergence (yr⁻¹) |
| --- | ---: | ---: |
| Sentinel-2 R096 | +0.839 | +0.344 |
| Sentinel-2 R139 | +0.923 | +0.350 |
| One front-forcing case with similar acceleration to R096 | +0.851 | +0.035 |

For the selected case, the observed divergence change on R096 was about ten times the modelled change. Normalizing by the speed change and comparing against the **largest** model ratio gives a factor of **4.10–4.83** across tracking directions, tracks and spatial supports. This comparison applies to the tested ensemble. It does not identify a unique cause or establish a general calving threshold.

## 中文导读

冰川前缘退缩时，冰体仍在向海洋流动。要判断冰面是否在拉伸，需要看相邻位置的流速相差多少。这里有些模拟能重现测区平均增速，却低估了相邻冰面加快分离的程度。

[研究报告](reports/helheim-rotation-zh.pdf)给出观测、雷达对照和模型结果。[复习说明](reports/helheim-study-notes-zh.pdf)第 4 至 6 页讨论七种可能解释，包括影像匹配、取样、模型初态、前缘移动、冰底水压、裂隙张开和浮力弯曲。第 7 至 8 页给出检验顺序和自测题。不同过程可能同时起作用。

## Check the numbers

From the repository root, run Python 3.9 or later. The check uses only the standard library and runs offline.

```sh
python3 check_results.py
```

The script verifies file hashes, fits velocity gradients from the published optical and model points, and recomputes the comparisons above. [Methods and file guide](METHODS.md) explains which results can be reproduced from this release, units, provenance and limitations.

- [Six figures](figures/) · [Derived tables](results/) · [Analysis source](src/) · [Exploratory method notes in Chinese](methods/)
- [Main time series](results/timing.csv) · [All 100 model cases](results/centered.csv) · [Common-point comparisons](results/joint.csv)

Contains modified Copernicus Sentinel data (2022–2026). See [data sources and attribution](METHODS.md#sources) for PROMICE, SHIVER, flowlines and model inputs.
