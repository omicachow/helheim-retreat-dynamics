"""Re-fit the central array from released point measurements. Python 3.9+."""
from pathlib import Path
import csv
import hashlib
import math
from collections import defaultdict

ROOT = Path(__file__).resolve().parent


def require(condition, label):
    if not condition:
        raise ValueError(label)


def table(name):
    with (ROOT / "results" / (name + ".csv")).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def group(name, keys):
    groups = defaultdict(list)
    for row in table(name):
        groups[tuple(row[k] for k in keys.split())].append(row)
    return groups


def mean(values):
    return math.fsum(values) / len(values)


def fit(rows, flag):
    """OLS at the actual midpoints, cropped by nominal offsets (metres)."""
    pts = {}
    for p in rows:
        if p[flag] == "True" and max(abs(float(p[k])) for k in ("ds", "dn")) <= 400:
            pts.setdefault((p["cx"], p["cy"]), p)
    require(len(pts) >= 15, "Insufficient coverage")
    x, y, u, v = [[float(p[k]) for p in pts.values()] for k in ("ss", "nn", "du", "dv")]
    xm, ym = mean(x), mean(y)
    x = [i - xm for i in x]
    y = [i - ym for i in y]

    def dot(a, b):
        return math.fsum(i * j for i, j in zip(a, b))

    xx, xy, yy = dot(x, x), dot(x, y), dot(y, y)
    det = xx * yy - xy * xy
    require(det > 0, "Singular array")

    def plane(z):
        dx = (dot(x, z) * yy - dot(y, z) * xy) / det
        dy = (dot(y, z) * xx - dot(x, z) * xy) / det
        return mean(z) - xm * dx - ym * dy, dx * 365.25, dy * 365.25

    speed, ex, a = plane(u)
    _, b, ey = plane(v)
    return dict(n=len(pts), u=speed, ex=ex, ey=ey, div=ex + ey, W=(b - a) / 2)


def compare(row, fit_result):
    for key, value in fit_result.items():
        require(math.isclose(float(row[key]), value, abs_tol=1e-7), key)


def main():
    manifest = (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    for line in manifest:
        digest, name = line.split("  ", 1)
        require(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name)
    print(f"Verified {len(manifest)} files.")
    paths = group("paths", "orbit method seg")
    timing = group("timing", "orbit method seg")
    for orbit in ("R096", "R139"):
        z = {}
        for i in range(1, 7):
            key = orbit, "mid_f", str(i)
            z[i] = fit(paths[key], "allpass")
            compare(timing[key][0], z[i])
        speed = z[5]["u"] - z[2]["u"]
        div = z[5]["div"] - z[2]["div"]
        print(f"{orbit}: segments 2 to 5, speed change {speed:.4f} m/d, divergence change {div:.4f}/yr")
        print(f"  segments 4 to 6, divergence factor {z[6]['div']/z[4]['div']:.3f}, clockwise rotation {-z[4]['W']:.4f} to {-z[6]['W']:.4f}/yr")

    points = group("centered_points", "cut idx")
    runs = group("centered", "cut idx")
    require(len(points) == len(runs) == 100, "Expected 100 runs")
    ratios = []
    for key, (row,) in runs.items():
        z = fit(points[key], "valid")
        compare(row, z)
        if row["type"] != "base":
            require(z["u"] > 0, "Nonpositive velocity change")
            ratios.append(z["div"] / z["u"])
    require(len(ratios) == 96, "Expected 96 perturbations")
    ceiling = max(ratios)
    obs = [float(r["div"]) / float(r["deltaU"]) for r in table("joint")]
    print(f"Peak model ratio {ceiling:.5f}, matched optical range {min(obs):.5f} to {max(obs):.5f}")
    print(f"Optical / peak model ratio: {min(obs)/ceiling:.2f} to {max(obs)/ceiling:.2f}")


if __name__ == "__main__":
    main()

