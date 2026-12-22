"""Peak against mean pressure coefficients by EN 1991-1-4 zone, UWO generic building.

    python3 tools/uwo_peaks.py out.csv ADW025o100D040a1800.HDF [...]

Appends a row per zone and wind angle to out.csv. For each zone of the flat roof
(F G H I, EN 1991-1-4 7.2.3, sharp eaves) and the walls (A B C D E, 7.2.2) of the
wind's principal direction (the multiple of 90 degrees nearest the wind angle;
an angle at 45 degrees takes both), the taps are averaged over the zone at each
instant, weighted by the area nearest each (a 1 ft grid on each face), and the
zone's series gives:

    mean    its mean Cp
    peak    its expected extreme over the whole record (the side of the mean's
            sign: the suction peak where the mean is a suction), from a Gumbel
            fit by moments to the extremes of 10 equal parts, the way the
            report's Lieblein-fitted peaks are made (mean of the largest of 10)
    peak10  the same fit's expected extreme in 10 minutes at full scale, the
            period of EN 1991-1-4's mean wind (the record is 0.64 h at full scale,
            the report's figure for open country at 84 mph at roof height)
    raw     its extreme over the record as measured

All coefficients are referred to the mean dynamic pressure at eave height
(times 1 / Roof_Height_Velocity_Ratio^2).

The record is 100 s at 500 samples a second at 1:100: about 22 samples a second
for 38 minutes at full scale, against the 10-minute mean of EN 1991-1-4.

UWO axes: X 0-80 ft, Y 0-125 ft, ridge along Y; wind angle 0 is from +Y,
clockwise positive (90 is from +X).
"""

import csv
import sys
from pathlib import Path

import netCDF4
import numpy as np
from scipy.spatial import cKDTree

FT = 0.3048
GAMMA = 0.5772156649


def walls_cpe(h_over_d):
    """EN 1991-1-4 Table 7.1 cpe,10 for walls, D and E interpolated in h/d (to 1)."""
    t = float(np.clip((h_over_d - 0.25) / 0.75, 0, 1))
    return {"A": -1.2, "B": -0.8, "C": -0.5, "D": 0.7 + 0.1 * t, "E": -0.3 - 0.2 * t}


ROOF_CPE = {"F": -1.8, "G": -1.2, "H": -0.7, "I": -0.2}  # I is +/-0.2


def faces(d):
    """Each face: number, outward normal, the 2D axes of its grid, extents in ft."""
    length = float(np.asarray(d["Building_Length_Ft"][:]).ravel()[0])  # Y
    width = float(np.asarray(d["Building_Width_Ft"][:]).ravel()[0])  # X
    height = float(np.asarray(d["Building_Height_Ft"][:]).ravel()[0])
    return length, width, height, {
        1: ((0, -1), "XZ", (0, width, 0, height)),
        3: ((0, 1), "XZ", (0, width, 0, height)),
        2: ((-1, 0), "YZ", (0, length, 0, height)),
        4: ((1, 0), "YZ", (0, length, 0, height)),
        5: (None, "XY", (0, width / 2, 0, length)),
        6: (None, "XY", (width / 2, width, 0, length)),
    }


def zone_weights(d, taps, phi):
    """Zone name -> weights over the taps, for wind from principal direction phi."""
    length, width, height, fs = faces(d)
    flow = -np.array([np.sin(np.radians(phi)), np.cos(np.radians(phi))])
    flow = np.round(flow)
    b = (width if flow[1] else length) * FT  # crosswind
    depth = (length if flow[1] else width) * FT
    h = height * FT
    e = min(b, 2 * h)
    wall_cpe = walls_cpe(h / depth)

    def along(x, y):  # distance from the windward face, m
        if flow[1] < 0:
            return (length - y) * FT
        if flow[1] > 0:
            return y * FT
        if flow[0] < 0:
            return (width - x) * FT
        return x * FT

    def across(x, y):  # distance to the nearer side edge, m
        v = (x if flow[1] else y) * FT
        return np.minimum(v, b - v)

    names = {}
    for face, (normal, axes, (a0, a1, b0, b1)) in fs.items():
        on = taps[:, 1] == face
        if not on.any():
            continue
        ga, gb = np.meshgrid(np.arange(a0 + 0.5, a1, 1.0), np.arange(b0 + 0.5, b1, 1.0))
        ga, gb = ga.ravel(), gb.ravel()
        col = {"X": 2, "Y": 3, "Z": 4}
        ta = taps[on, col[axes[0]]]
        tb = taps[on, col[axes[1]]]
        _, nearest = cKDTree(np.c_[ta, tb]).query(np.c_[ga, gb])
        tap_index = np.flatnonzero(on)[nearest]
        if axes == "XY":
            u, v = along(ga, gb), across(ga, gb)
            zone = np.where(u >= e / 2, "I", np.where(u >= e / 10, "H",
                            np.where(v < e / 4, "F", "G")))
        else:
            c = np.dot(normal, flow)
            if c < -0.5:
                zone = np.full(ga.shape, "D")
            elif c > 0.5:
                zone = np.full(ga.shape, "E")
            else:
                x = ga if axes == "XZ" else (0 if face == 2 else width)
                y = ga if axes == "YZ" else (0 if face == 1 else length)
                u = along(np.broadcast_to(x, ga.shape), np.broadcast_to(y, ga.shape))
                zone = np.where(u < e / 5, "A", np.where(u < e, "B", "C"))
        for z in np.unique(zone):
            w = names.setdefault(z, np.zeros(len(taps)))
            np.add.at(w, tap_index[zone == z], 1.0)
    cpe = {**ROOF_CPE, **wall_cpe}
    return {z: (w / w.sum(), cpe[z]) for z, w in names.items()}


RECORD_S = 0.64 * 3600  # full scale


def expected_peak(series, side, parts=10):
    """Expected extremes over the record and over 10 minutes, and the raw one.

    The record's: the mean of the largest of `parts` Gumbel-distributed part
    extremes; 10 minutes is 600 / (RECORD_S / parts) parts.
    """
    chunks = np.array_split(side * series, parts)
    x = np.array([c.max() for c in chunks])
    beta = x.std(ddof=1) * np.sqrt(6) / np.pi
    in_10_minutes = 600 / (RECORD_S / parts)
    return (side * (x.mean() + beta * np.log(parts)),
            side * (x.mean() + beta * np.log(in_10_minutes)),
            side * (side * series).max())


def main():
    out = Path(sys.argv[1])
    new = not out.exists()
    with out.open("a", newline="") as f:
        writer = csv.writer(f)
        if new:
            writer.writerow(["angle", "direction", "zone", "taps", "mean", "peak", "peak10", "raw",
                             "rms", "cpe10"])
        for hdf in sys.argv[2:]:
            d = netCDF4.Dataset(hdf)
            theta = float(np.asarray(d["Wind_Angle"][:]).ravel()[0]) % 360
            ratio = float(np.asarray(d["Roof_Height_Velocity_Ratio"][:]).ravel()[0])
            scale = float(np.asarray(d["Ts_Multiplier"][:]).ravel()[0]) / ratio**2
            taps = np.asarray(d["Tap_Coordinates_3D"][:]).T
            taps = taps[taps[:, 1] != 0]  # face 0: internal taps
            order = np.asarray(d["Tap_Position_List"][:]).ravel().astype(int)
            row = {n: i for i, n in enumerate(order)}
            ts = np.asarray(d["Time_Series"][:], dtype=float)
            ts = ts[[row[int(n)] for n in taps[:, 0]]] * scale
            near = round(theta / 90) * 90
            directions = {near % 360}
            if abs(abs(theta - near) - 45) < 1e-6:
                directions.add((near + (90 if theta > near else -90)) % 360)
            for phi in sorted(directions):
                for z, (w, cpe) in sorted(zone_weights(d, taps, phi).items()):
                    s = w @ ts
                    mean = s.mean()
                    side = 1 if mean > 0 else -1
                    peak, peak10, raw = expected_peak(s, side)
                    writer.writerow([f"{theta:g}", f"{phi:g}", z, int((w > 0).sum()),
                                     f"{mean:.4f}", f"{peak:.4f}", f"{peak10:.4f}", f"{raw:.4f}",
                                     f"{s.std():.4f}", f"{cpe:.3f}"])
            print(f"{Path(hdf).name}: angle {theta:g}, directions {sorted(directions)}",
                  flush=True)
            d.close()


if __name__ == "__main__":
    main()
