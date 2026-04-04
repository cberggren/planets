#!/usr/bin/env python3
"""Generate synthetic coronary artery point clouds in .vtx format.

Outputs:
- Patient-specific main vessel lumen and EEM point clouds.
- Outer adventitia point cloud offset 0.4 mm from EEM.
- Five branch lumen point clouds with smooth branch takeoff profile.

.vtx format used here: plain text, one xyz point per line (mm):
    x y z
"""

from __future__ import annotations

import argparse
import json
import math
import random
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


@dataclass
class VesselConfig:
    length_mm: float = 50.0
    n_sections: int = 250
    n_theta: int = 72


def v_add(a, b):
    return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]


def v_sub(a, b):
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def v_scale(a, s):
    return [a[0] * s, a[1] * s, a[2] * s]


def v_dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def v_cross(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def v_norm(a):
    return math.sqrt(v_dot(a, a))


def v_unit(a):
    n = v_norm(a)
    if n < 1e-12:
        return [1.0, 0.0, 0.0]
    return v_scale(a, 1.0 / n)


def linspace(start: float, stop: float, n: int) -> list[float]:
    if n <= 1:
        return [start]
    step = (stop - start) / (n - 1)
    return [start + i * step for i in range(n)]


def centerline(s_vals: Iterable[float], length_mm: float) -> list[list[float]]:
    pts = []
    for s in s_vals:
        z = length_mm * s
        x = 2.5 * math.sin(2.0 * math.pi * s) + 0.8 * math.sin(6.0 * math.pi * s + 0.2)
        y = 1.6 * math.cos(1.6 * math.pi * s + 0.3) + 0.4 * math.sin(5.0 * math.pi * s)
        pts.append([x, y, z])
    return pts


def radius_profiles(s_vals: Iterable[float]) -> tuple[list[float], list[float]]:
    r_lumen, r_eem = [], []
    for s in s_vals:
        rl = 1.7 - 0.55 * s + 0.08 * math.sin(4.0 * math.pi * s + 0.1)
        wt = 0.45 + 0.05 * math.cos(3.0 * math.pi * s)
        r_lumen.append(rl)
        r_eem.append(rl + wt)
    return r_lumen, r_eem


def compute_frames(points: list[list[float]]):
    tangents = []
    n = len(points)
    for i in range(n):
        if i == 0:
            d = v_sub(points[1], points[0])
        elif i == n - 1:
            d = v_sub(points[n - 1], points[n - 2])
        else:
            d = v_sub(points[i + 1], points[i - 1])
        tangents.append(v_unit(d))

    up = [0.0, 0.0, 1.0]
    if max(abs(v_dot(t, up)) for t in tangents) > 0.95:
        up = [0.0, 1.0, 0.0]

    normals = [[0.0, 0.0, 0.0] for _ in range(n)]
    binormals = [[0.0, 0.0, 0.0] for _ in range(n)]

    n0 = v_sub(up, v_scale(tangents[0], v_dot(up, tangents[0])))
    n0 = v_unit(n0)
    b0 = v_cross(tangents[0], n0)
    normals[0], binormals[0] = n0, b0

    for i in range(1, n):
        prev_n = normals[i - 1]
        t = tangents[i]
        v = v_sub(prev_n, v_scale(t, v_dot(prev_n, t)))
        if v_norm(v) < 1e-8:
            v = v_cross(binormals[i - 1], t)
        normals[i] = v_unit(v)
        binormals[i] = v_cross(t, normals[i])

    return tangents, normals, binormals


def tube_surface_points(centers, normals, binormals, radii, n_theta):
    pts = []
    for i in range(len(centers)):
        for j in range(n_theta):
            theta = 2.0 * math.pi * j / n_theta
            c, s = math.cos(theta), math.sin(theta)
            p = v_add(
                centers[i],
                v_add(v_scale(normals[i], radii[i] * c), v_scale(binormals[i], radii[i] * s)),
            )
            pts.append(p)
    return pts


def write_vtx(path: Path, points):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as f:
        for p in points:
            f.write(f"{p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n")


def sample_centerline_by_length(cl, target_s):
    seg = [v_norm(v_sub(cl[i + 1], cl[i])) for i in range(len(cl) - 1)]
    cum = [0.0]
    for d in seg:
        cum.append(cum[-1] + d)
    total = cum[-1]
    target = target_s * total

    idx = 1
    while idx < len(cum) and cum[idx] < target:
        idx += 1
    idx = max(1, min(idx, len(cl) - 1))

    denom = cum[idx] - cum[idx - 1]
    t = 0.0 if denom < 1e-12 else (target - cum[idx - 1]) / denom
    p = v_add(v_scale(cl[idx - 1], 1.0 - t), v_scale(cl[idx], t))
    return p, idx


def branch_direction(parent_tangent, seed):
    rng = random.Random(seed)
    rand = [rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)]
    rand = v_unit(rand)
    v = v_sub(rand, v_scale(parent_tangent, v_dot(rand, parent_tangent)))
    if v_norm(v) < 1e-8:
        v = v_cross(parent_tangent, [1.0, 0.0, 0.0])
    v = v_unit(v)
    d = v_add(v_scale(v, 0.55), v_scale(parent_tangent, 0.83))
    return v_unit(d)


def make_branch_points(origin, parent_tangent, branch_seed, length_mm, r0, n_sections, n_theta):
    d = branch_direction(parent_tangent, branch_seed)
    s_vals = linspace(0.0, 1.0, n_sections)

    ortho = v_cross(d, [0.0, 0.0, 1.0])
    if v_norm(ortho) < 1e-8:
        ortho = [1.0, 0.0, 0.0]
    ortho = v_unit(ortho)

    cl = []
    radii = []
    for s in s_vals:
        curvature = 0.12 * math.sin(math.pi * s)
        p = v_add(origin, v_add(v_scale(d, length_mm * s), v_scale(ortho, length_mm * curvature)))
        cl.append(p)

        r = r0 * (0.25 + 0.75 * (1.0 - math.exp(-7.0 * s))) * (1.0 - 0.35 * s)
        radii.append(max(r, 0.35))

    _, n, b = compute_frames(cl)
    return tube_surface_points(cl, n, b, radii, n_theta)


def generate(config: VesselConfig, outdir: Path, seed: int = 17):
    s_vals = linspace(0.0, 1.0, config.n_sections)
    cl = centerline(s_vals, config.length_mm)
    tang, nrm, binrm = compute_frames(cl)

    r_lumen, r_eem = radius_profiles(s_vals)
    r_outer = [r + 0.4 for r in r_eem]

    lumen = tube_surface_points(cl, nrm, binrm, r_lumen, config.n_theta)
    eem = tube_surface_points(cl, nrm, binrm, r_eem, config.n_theta)
    outer = tube_surface_points(cl, nrm, binrm, r_outer, config.n_theta)

    write_vtx(outdir / "main_lumen.vtx", lumen)
    write_vtx(outdir / "main_eem.vtx", eem)
    write_vtx(outdir / "main_outer_adventitia.vtx", outer)

    branch_s = [0.16, 0.31, 0.47, 0.66, 0.82]
    branches = []
    for i, s0 in enumerate(branch_s, start=1):
        origin, idx = sample_centerline_by_length(cl, s0)
        r_parent = r_lumen[idx]
        branch_pts = make_branch_points(
            origin=origin,
            parent_tangent=tang[idx],
            branch_seed=seed + i,
            length_mm=8.0 + 1.2 * i,
            r0=max(0.55, 0.58 * r_parent),
            n_sections=95,
            n_theta=48,
        )
        name = f"branch_{i}_lumen.vtx"
        write_vtx(outdir / name, branch_pts)
        branches.append({"name": name, "takeoff_fraction": s0, "n_points": len(branch_pts)})

    meta = {
        "units": "mm",
        "vtx_format": "xyz rows",
        "main_length_target_mm": config.length_mm,
        "n_main_sections": config.n_sections,
        "n_main_theta": config.n_theta,
        "n_main_lumen_points": len(lumen),
        "n_main_eem_points": len(eem),
        "n_main_outer_points": len(outer),
        "outer_adventitia_offset_from_eem_mm": 0.4,
        "branches": branches,
    }
    (outdir / "dataset_metadata.json").write_text(json.dumps(meta, indent=2))
    return meta


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path("data/test_pointclouds"))
    parser.add_argument("--length-mm", type=float, default=50.0)
    parser.add_argument("--sections", type=int, default=250)
    parser.add_argument("--theta", type=int, default=72)
    return parser.parse_args()


def main():
    args = parse_args()
    cfg = VesselConfig(length_mm=args.length_mm, n_sections=args.sections, n_theta=args.theta)
    meta = generate(cfg, args.outdir)
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
