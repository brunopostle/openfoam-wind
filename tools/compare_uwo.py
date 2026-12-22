"""Compare CFD mean Cp on the UWO generic low building with the wind tunnel.

    python3 tools/compare_uwo.py out/runs/uwo_im_090 ADW025o100D040a0900.HDF [plot.png [taps.csv]]

The UWO/NIST data (BLWT-SS20-2003) give each tap's mean Cp referred to the
tunnel's upper reference speed; times 1 / Roof_Height_Velocity_Ratio^2 it is
referred to the mean dynamic pressure at eave height. The CFD's Cp (referred to
the inlet's 25 m/s at 10 m) is referred to its own inflow at eave height, from
the log profile of z0 (0.03 m, open country).

UWO axes: the building is X 0-80 ft, Y 0-125 ft, the ridge along Y; wind angle
0 is wind from +Y, clockwise positive. The model of make_models.py gable has
its length along x: x = Y, y = 80 ft - X (a turn of -90 degrees), and a UWO
angle theta is the direction 180 - theta of ifc_to_cfd.py.
"""

import sys
from pathlib import Path

import netCDF4
import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).parent))
from compare_en1991 import run_faces  # noqa: E402

FT = 0.3048
Z0, UREF, ZREF = 0.03, 25.0, 10.0


def log_u(z):
    return UREF * np.log((z + Z0) / Z0) / np.log((ZREF + Z0) / Z0)


def main():
    run, hdf = Path(sys.argv[1]), sys.argv[2]
    plot = sys.argv[3] if len(sys.argv) > 3 else None
    table = sys.argv[4] if len(sys.argv) > 4 else None

    d = netCDF4.Dataset(hdf)
    theta = float(np.asarray(d["Wind_Angle"][:]).ravel()[0])
    ratio = float(np.asarray(d["Roof_Height_Velocity_Ratio"][:]).ravel()[0])
    eave = float(np.asarray(d["Building_Height_Ft"][:]).ravel()[0]) * FT
    width_ft = float(np.asarray(d["Building_Width_Ft"][:]).ravel()[0])
    taps = np.asarray(d["Tap_Coordinates_3D"][:]).T  # no, face, X, Y, Z
    stats = np.asarray(d["Tap_Max_Min_Mean_RMS"][:]).T  # no, max, min, mean, rms
    mean_ref = dict(zip(stats[:, 0].astype(int), stats[:, 3]))
    numbers = taps[:, 0].astype(int)
    # Face 0 holds the internal pressure taps
    keep = np.array([n in mean_ref for n in numbers]) & (taps[:, 1] != 0)
    taps, numbers = taps[keep], numbers[keep]
    measured = np.array([mean_ref[n] for n in numbers]) / ratio**2
    xyz = np.c_[taps[:, 3] * FT, (width_ft - taps[:, 2]) * FT, taps[:, 4] * FT]

    direction, faces, _ = run_faces(run)
    if abs((180 - theta) % 360 - direction % 360) > 1e-6:
        raise SystemExit(f"UWO angle {theta:g} is direction {180 - theta:g}, the run is {direction:g}")
    centres = np.array([f[1] for f in faces])
    normals = np.array([f[0] for f in faces])
    cp_cfd = np.array([f[3] for f in faces]) * (UREF / log_u(eave)) ** 2
    distance, index = cKDTree(centres).query(xyz)
    computed = cp_cfd[index]
    flow = np.array([np.cos(np.radians(direction)), np.sin(np.radians(direction)), 0.0])

    def kind(n):
        if n[2] > 0.5:
            return "roof, windward half" if np.dot(n[:2], flow[:2]) < -1e-3 else (
                "roof, leeward half" if np.dot(n[:2], flow[:2]) > 1e-3 else "roof")
        c = np.dot(n, flow)
        return "windward wall" if c < -0.7 else "leeward wall" if c > 0.7 else "side walls"

    kinds = np.array([kind(normals[i]) for i in index])
    print(f"UWO {Path(hdf).name}: angle {theta:g} (direction {direction:g} here), eave {eave:.2f} m, "
          f"Cp to eave height: tunnel x {1 / ratio**2:.3f}, CFD x {(UREF / log_u(eave)) ** 2:.3f}")
    print(f"taps {len(xyz)}, nearest CFD face within {distance.max():.2f} m (median {np.median(distance):.2f})")
    print(f"{'surface':22}{'taps':>5}{'UWO':>8}{'CFD':>8}{'rms diff':>10}")
    for k in ("windward wall", "side walls", "leeward wall", "roof, windward half",
              "roof, leeward half", "roof"):
        m = kinds == k
        if m.any():
            print(f"{k:22}{m.sum():5d}{measured[m].mean():+8.2f}{computed[m].mean():+8.2f}"
                  f"{np.sqrt(((measured[m] - computed[m]) ** 2).mean()):10.2f}")
    r = np.corrcoef(measured, computed)[0, 1]
    print(f"all taps: correlation {r:.3f}, rms difference "
          f"{np.sqrt(((measured - computed) ** 2).mean()):.2f}, mean difference "
          f"{(computed - measured).mean():+.2f}")

    if table:
        with open(table, "w") as out:
            out.write("tap,uwo_face,x_m,y_m,z_m,surface,cp_uwo_mean,cp_cfd_mean,distance_m\n")
            for i in range(len(xyz)):
                out.write(f"{numbers[i]},{int(taps[i, 1])},{xyz[i, 0]:.3f},{xyz[i, 1]:.3f},"
                          f"{xyz[i, 2]:.3f},{kinds[i]},{measured[i]:.4f},{computed[i]:.4f},"
                          f"{distance[i]:.3f}\n")
        print(f"wrote {table}")

    if plot:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
        ax = axes[0]
        ax.scatter(measured, computed, s=8, c="#3b6ea5")
        lims = [min(measured.min(), computed.min()) - 0.1, max(measured.max(), computed.max()) + 0.1]
        ax.plot(lims, lims, color="#888", lw=1)
        ax.set_xlabel("UWO wind tunnel mean Cp")
        ax.set_ylabel("CFD mean Cp")
        ax.set_title(f"Every tap, UWO angle {theta:g}°")
        ax.set_aspect("equal")
        # A section through the middle of the building, along the wind
        ax = axes[1]
        along = np.abs(flow[0]) > 0.5
        mid = (xyz[:, 1] if along else xyz[:, 0])
        centre = np.median(np.unique(np.round(mid, 2)))
        line = np.abs(mid - centre) < 1.0
        # Walk the section: up the windward wall, over the roof, down the leeward wall
        pos = xyz[line] @ flow
        start = pos.min()
        walk = np.where(
            kinds[line] == "windward wall", xyz[line, 2],
            np.where(kinds[line] == "leeward wall",
                     eave + (pos.max() - start) + (eave - xyz[line, 2]),
                     eave + (pos - start)),
        )
        order = np.argsort(walk)
        ax.plot(walk[order], measured[line][order], "o-", ms=4, label="UWO wind tunnel", color="#c0392b")
        ax.plot(walk[order], computed[line][order], "s-", ms=4, label="CFD", color="#3b6ea5")
        for x in (eave, eave + pos.max() - start):
            ax.axvline(x, color="#bbb", lw=0.8)
        ax.axhline(0, color="#888", lw=0.8)
        ax.set_xlabel("distance along the section: windward wall, roof, leeward wall (m)")
        ax.set_ylabel("mean Cp (eave height)")
        ax.set_title(f"Section near the middle ({line.sum()} taps)")
        ax.legend()
        fig.tight_layout()
        fig.savefig(plot, dpi=110)
        print(f"wrote {plot}")


if __name__ == "__main__":
    main()
