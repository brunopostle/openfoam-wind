"""Compare the CFD pressure coefficients of a closed box with EN 1991-1-4.

    python3 tools/compare_en1991.py out/runs/box_000 [out/runs/box_015 ...]

Reads the run's members.json and VTK patches (CFD axes: wind along +x). The
box's walls are sorted by their normals and its faces into the zones of
EN 1991-1-4 7.2.2 (vertical walls, Table 7.1) and 7.2.3 (flat roofs with sharp
eaves, Table 7.2), and each zone's area-weighted mean Cp is set beside cpe,10.
With several runs (directions), the zones are those for wind along the model's
+x, each run's faces turned back into the model's axes, and the envelope is the
largest (D) or smallest (others) over the runs and both sides: EN 1991-1-4 7.1
gives cpe as the most onerous within +-45 degrees of a direction.

Cp is referred to the inlet's Uref (at Zref). EN 1991-1-4 refers cpe to the
peak velocity pressure at the reference height ze (= h for h <= b); the run's
probe gives the mean wind approaching the building at roof height, and Cp is
given again referred to that.
"""

import json
import re
import sys
from pathlib import Path

import numpy as np
import pyvista as pv


def walls_cpe(h_over_d):
    """cpe,10 of Table 7.1 (D and E interpolated in h/d)."""
    def interp(points):
        x, y = zip(*points)
        return float(np.interp(h_over_d, x, y))

    return {
        "A": -1.2, "B": -0.8, "C": -0.5,
        "D": interp([(0.25, 0.7), (1.0, 0.8), (5.0, 0.8)]),
        "E": interp([(0.25, -0.3), (1.0, -0.5), (5.0, -0.7)]),
    }


ROOF_CPE = {"F": -1.8, "G": -1.2, "H": -0.7, "I": "+0.2/-0.2"}


def run_faces(run):
    """Faces of a run in the model's axes: (outward normal, centre, area, Cp)."""
    members = json.loads((run / "members.json").read_text())
    header = (run / "buildingDomain").read_text().splitlines()[0]
    direction = float(re.search(r"wind direction (\S+) degrees", header).group(1))
    a = np.radians(direction)  # back from the CFD axes to the model's
    turn = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
    vtk = sorted((p for p in (run / "VTK").glob("*_*") if p.is_dir()),
                 key=lambda p: float(p.name.rsplit("_", 1)[1]))[-1]
    faces = []
    for name, m in members.items():
        s = pv.read(vtk / "boundary" / f"buildings_{name}.vtp")
        s = s.compute_cell_sizes(length=False, volume=False)
        z = turn @ np.array(m["z"])
        for c, area, cp in zip(s.cell_centers().points, s.cell_data["Area"], s.cell_data["Cp"]):
            faces.append((z, turn @ c, area, cp))
    rescale = None
    probe_file = next(run.glob("postProcessing/approachingWind/*/U"), None)
    if probe_file:
        last = [l for l in probe_file.read_text().splitlines() if not l.startswith("#")][-1]
        rescale = (25.0 / float(last.split()[1].strip("("))) ** 2
    return direction, faces, rescale


def zone_means(faces, rescale):
    """Mean Cp of each zone for wind along the model's +x, each side apart."""
    points = np.array([f[1] for f in faces])
    x0, y0 = points[:, 0].min(), points[:, 1].min()
    d = points[:, 0].max() - x0
    b = points[:, 1].max() - y0
    h = points[:, 2].max()
    e = min(b, 2 * h)
    zones = {}
    for z, c, a, cp in faces:
        x, y = c[0] - x0, c[1] - y0
        side = "1" if y < b / 2 else "2"
        if z[2] > 0.9:
            if x < e / 10:
                zone = "F" + side if min(y, b - y) < e / 4 else "G"
            elif x < e / 2:
                zone = "H"
            else:
                zone = "I"
        elif z[0] < -0.9:
            zone = "D"
        elif z[0] > 0.9:
            zone = "E"
        else:
            zone = ("A" if x < e / 5 else "B" if x < e else "C") + side
        zones.setdefault(zone, []).append((a, cp * (rescale or 1.0)))
    means = {k: float((np.array(v)[:, 0] * np.array(v)[:, 1]).sum() / np.array(v)[:, 0].sum())
             for k, v in zones.items()}
    return (d, b, h, e), means


def main():
    runs = [Path(r) for r in sys.argv[1:]]
    table = {}
    for run in runs:
        direction, faces, rescale = run_faces(run)
        (d, b, h, e), means = zone_means(faces, rescale)
        table[direction] = means
    directions = sorted(table)
    print(f"box d = {d:.2f} m along x, b = {b:.2f} m, h = {h:.2f} m; h/d = {h / d:.2f}, "
          f"e = {e:.2f} m. Cp referred to the approaching wind at roof height "
          f"(probe 2 h upstream); zones for wind along +x, sides 1 (y = 0) and 2 apart")
    cpe = walls_cpe(h / d) | ROOF_CPE
    print(f"{'zone':5}" + "".join(f"{f'{t:g} deg':>9}" for t in directions)
          + f"{'envelope':>10}{'cpe,10':>11}")
    for zone in "ABCDEFGHI":
        keys = [k for k in (zone, zone + "1", zone + "2") if any(k in table[t] for t in directions)]
        if not keys:
            continue
        for k in keys:
            row = [table[t].get(k) for t in directions]
            print(f"{k:5}" + "".join(f"{v:+9.2f}" if v is not None else f"{'':9}" for v in row))
        values = [table[t][k] for t in directions for k in keys if k in table[t]]
        worst = max(values) if zone == "D" else min(values)
        ref = cpe[zone] if isinstance(cpe[zone], str) else f"{cpe[zone]:+.2f}"
        print(f"{'':5}" + " " * 9 * len(directions) + f"{worst:+10.2f}{ref:>11}")


if __name__ == "__main__":
    main()
