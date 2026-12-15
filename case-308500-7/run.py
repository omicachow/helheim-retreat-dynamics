"""Re-track Sentinel-2 chips and re-solve SSA. Run this file as a fresh Python process."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

BASE = Path(__file__).resolve().parent
ROOT = BASE.parent
CUT = 308500
FIELDS = ["u", "v", "ex", "ey", "div", "W"]


def verify():
    if not __debug__:
        raise RuntimeError("Run Python without -O so the solver's numerical checks are active.")
    rows = (BASE / "checksums.txt").read_text(encoding="utf8").splitlines()
    for line in rows:
        digest, rel = line.split("  ", 1)
        path = ROOT / rel
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Missing or modified file: {rel}")
    print(f"Verified {len(rows)} files.", flush=True)


def run(work, out):
    src = work / "src"
    src.mkdir()
    for name in "base measure fit timing kernel mechanics project midpoint".split():
        shutil.copyfile(ROOT / "src" / (name + ".py"), src / (name + ".py"))
    shutil.copytree(BASE / "input", work / "input")
    sys.path.insert(0, str(src))
    import numpy as np
    import pandas as pd
    import timing
    import mechanics
    import midpoint

    print("Tracking 14 B08 chips on R096 and R139...", flush=True)
    timing.run()
    folder = work / "results"
    paths = pd.read_csv(folder / "paths.csv")
    optical = paths[(paths.method == "mid_f") & (paths.ds.abs() <= 400) &
                    (paths.dn.abs() <= 400)].copy()
    assert len(optical) == 300 and optical.allpass.all()
    print("Solving the reference and 24 perturbations on the 308500 mesh...", flush=True)
    records = mechanics.run(CUT)
    with (folder / "mechanics.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow("cut idx type offset amplitude peak iterations residual maxdu".split())
        writer.writerows(records)
    rows, points = midpoint.run(CUT)
    case = rows[7]
    model = points[7]
    assert (case["idx"], case["type"], case["amplitude"], case["offset"]) == (7, "front", 40, -1800)
    assert len(model) == 25 and model.valid.all() and case["passed"] and case["residual"] < 1e-8
    with np.load(folder / "field308500.npz", allow_pickle=False) as file:
        field = file["du"][7]
    fits = []
    for orbit in ("R096", "R139"):
        group = optical[optical.orbit == orbit]
        series = []
        for seg in range(1, 7):
            vals = timing.metrics(group[group.seg == seg])
            assert vals["passed"] and vals["n"] == 25
            series.append({k: vals[k] for k in FIELDS})
            fits.append(dict(source=orbit, window=str(seg), **series[-1]))
        delta = {k: series[4][k] - series[1][k] for k in FIELDS}
        fits.append(dict(source=orbit, window="5-2", **delta))
    fits.append(dict(source="SSA", window="7-0", **{k: case[k] for k in FIELDS}))
    fits = pd.DataFrame(fits)
    # Only now open the benchmark values. Never feed a saved solution to postprocessing.
    def compare(frame, name, keys, columns, tolerance):
        ref = pd.read_csv(BASE / "reference" / name)
        a = frame.set_index(keys).sort_index()
        b = ref.set_index(keys).sort_index()
        assert a.index.is_unique and a.index.equals(b.index), name
        x, y = (v[columns].to_numpy(dtype=float) for v in (a, b))
        assert np.isfinite(x).all() and np.isfinite(y).all()
        np.testing.assert_allclose(x, y, atol=tolerance, rtol=0, err_msg=name)
        print(f"{name}: {len(x)} rows, max absolute difference {abs(x-y).max():.3g}")
    compare(optical, "optical_points.csv", ["orbit","seg","ds","dn"], ["du","dv"], 1e-5)
    compare(optical, "optical_points.csv", ["orbit","seg","ds","dn"], ["ss","nn"], 1e-4)
    compare(model, "model_points.csv", ["ds","dn"], ["du","dv"], 1e-6)
    compare(fits, "fits.csv", ["source","window"], FIELDS, 1e-5)
    with np.load(BASE / "reference" / "field7.npz", allow_pickle=False) as f:
        ref = f["du"]
    assert field.shape == (5451, 2) and np.isfinite(field).all() and np.isfinite(ref).all()
    np.testing.assert_allclose(field, ref, atol=1e-6, rtol=0)
    print(f"SSA field: max absolute difference {abs(field-ref).max():.3g} m/day")
    delta = fits[fits.window.isin(["5-2", "7-0"])].set_index("source")
    ratio = delta.loc["R096","div"] / delta.loc["SSA","div"]
    assert round(ratio, 2) == 9.92 and delta.loc["R096","W"] < 0 < delta.loc["SSA","W"]
    print(delta.to_string(float_format=lambda v: f"{v:+.6f}"))
    print(f"R096 / case 7 divergence change: {ratio:.6f}")
    if out:
        out.mkdir(parents=True, exist_ok=False)
        for frame, file in [(optical, "optical_points"), (model, "model_points"),
                            (fits, "fits"), (pd.DataFrame([case]), "case")]:
            frame.to_csv(out / (file + ".csv"), index=False)
        np.savez_compressed(out / "field7.npz", du=field)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Write fresh results into a new directory.")
    parser.add_argument("--verify-only", action="store_true", help="Verify archive integrity only.")
    args = parser.parse_args()
    verify()
    if not args.verify_only:
        if args.out and args.out.exists():
            parser.error("--out must name a new directory")
        for var in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
            os.environ[var] = "1"
        os.environ["PROJ_NETWORK"] = "OFF"
        start = perf_counter()
        with TemporaryDirectory(prefix="helheim-") as d:
            run(Path(d), args.out)
        print(f"PASS 308500/7 in {perf_counter() - start:.1f} s")
