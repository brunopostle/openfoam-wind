"""Peak against mean pressure coefficients by ASCE 7-22 MWFRS zone, UWO generic building.

    python3 tools/uwo_peaks_asce.py out.csv ADW025o100D040a1800.HDF [...]

The ASCE 7-22 counterpart of tools/uwo_peaks.py. Appends a row per zone and wind
angle to out.csv. The zones are those of the directional procedure (Chapter 27,
Figure 27.3-1) for the wind's principal direction (the multiple of 90 degrees
nearest the wind angle; an angle at 45 degrees takes both):

    WW  windward wall               Cp +0.8
    LW  leeward wall                Cp from L/B (-0.5 at 0-1, -0.3 at 2, -0.2 at 4)
    SW  side walls                  Cp -0.7
    R1  roof, 0 to h/2 from the windward edge   Cp -0.9 (h/L <= 0.5)
    R2  roof, h/2 to h                          -0.9
    R3  roof, h to 2h                           -0.5
    R4  roof, beyond 2h                         -0.3

The roof is 1/4:12, under 10 degrees, so the flat roof values apply for both
directions. Each zone's series is the area-weighted mean of its taps at each
instant, as in uwo_peaks.py, and gives:

    mean    its mean Cp
    peak60  the expected extreme in one hour at full scale, on the side of the
            mean's sign, from a Gumbel fit by moments to the extremes of 10 equal
            parts. ASCE 49 and the UWO data refer peaks to an hour.
    peak    the same fit's expected extreme over the whole record (0.64 h)

All coefficients are referred to the mean dynamic pressure at eave height.
"""

import csv
import sys
from pathlib import Path

import netCDF4
import numpy as np
from scipy.spatial import cKDTree

from uwo_peaks import FT, RECORD_S, faces


def leeward_cp(l_over_b):
    """ASCE 7-22 Figure 27.3-1 leeward wall Cp, linear in L/B."""
    return float(np.interp(l_over_b, [0, 1, 2, 4], [-0.5, -0.5, -0.3, -0.2]))


ROOF_CP = {"R1": -0.9, "R2": -0.9, "R3": -0.5, "R4": -0.3}


def zone_weights(d, taps, phi):
    """Zone name -> (weights over the taps, ASCE Cp), for wind from direction phi."""
    length, width, height, fs = faces(d)
    flow = np.round(-np.array([np.sin(np.radians(phi)), np.cos(np.radians(phi))]))
    b = (width if flow[1] else length) * FT  # crosswind
    depth = (length if flow[1] else width) * FT
    h = height * FT

    def along(x, y):  # distance from the windward face, m
        if flow[1] < 0:
            return (length - y) * FT
        if flow[1] > 0:
            return y * FT
        if flow[0] < 0:
            return (width - x) * FT
        return x * FT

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
            u = along(ga, gb)
            zone = np.where(u < h / 2, "R1", np.where(u < h, "R2",
                            np.where(u < 2 * h, "R3", "R4")))
        else:
            c = np.dot(normal, flow)
            zone = np.full(ga.shape, "WW" if c < -0.5 else "LW" if c > 0.5 else "SW")
        for z in np.unique(zone):
            w = names.setdefault(z, np.zeros(len(taps)))
            np.add.at(w, tap_index[zone == z], 1.0)
    cp = {**ROOF_CP, "WW": 0.8, "SW": -0.7, "LW": leeward_cp(depth / b)}
    return {z: (w / w.sum(), cp[z]) for z, w in names.items()}


def expected_peak(series, side, period_s, parts=10):
    """Expected extreme in period_s at full scale and over the record."""
    chunks = np.array_split(side * series, parts)
    x = np.array([c.max() for c in chunks])
    beta = x.std(ddof=1) * np.sqrt(6) / np.pi
    n = period_s / (RECORD_S / parts)
    return side * (x.mean() + beta * np.log(n)), side * (x.mean() + beta * np.log(parts))


def main():
    out = Path(sys.argv[1])
    new = not out.exists()
    with out.open("a", newline="") as f:
        writer = csv.writer(f)
        if new:
            writer.writerow(["angle", "direction", "zone", "taps", "mean", "peak60", "peak",
                             "rms", "cp"])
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
                for z, (w, cp) in sorted(zone_weights(d, taps, phi).items()):
                    s = w @ ts
                    mean = s.mean()
                    side = 1 if mean > 0 else -1
                    peak60, peak = expected_peak(s, side, 3600)
                    writer.writerow([f"{theta:g}", f"{phi:g}", z, int((w > 0).sum()),
                                     f"{mean:.4f}", f"{peak60:.4f}", f"{peak:.4f}",
                                     f"{s.std():.4f}", f"{cp:.3f}"])
            print(f"{Path(hdf).name}: angle {theta:g}, directions {sorted(directions)}",
                  flush=True)
            d.close()


if __name__ == "__main__":
    main()
