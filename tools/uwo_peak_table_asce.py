"""Tabulate tools/uwo_peaks_asce.py's zone peaks against G x mean on qh (ASCE 7-22).

    python3 tools/uwo_peak_table_asce.py peaks_asce.csv [EAVE_FT]

EAVE_FT is the building's eave height in ft at full scale, 40 (im1) unless given.

ASCE 7-22 gives the MWFRS pressure as qh Kd G Cp. qh is the velocity pressure of
the 3 s gust at roof height and G = 0.85 for a rigid building. Kd covers the
probability of the wind direction and is left out here. The UWO coefficients
are on the mean (hourly) dynamic pressure qm at eave height, so each is divided
by G x qh / qm:

    qh / qm = Kz(h) / Kz(10 m) x (V3s / V3600 at 10 m)^2 / (Vm(h) / Vm(10 m))^2

with Kz of exposure C (alpha 9.5, zg 900 ft, Table 26.11-1), the Durst ratio
1.52 for open terrain (ASCE 7-22 commentary Figure C26.5-1) and a log profile
with z0 = 0.03 m, the UWO open terrain.

For each wind sector (along the ridge, direction 0 with 45 degrees either side;
across it, 90 and 270) and zone, the envelope over the sector's angles:

    mean   mean Cp on qm, as the CFD gives it
    peak   one-hour peak Cp on G qh
    need   the factor k on the mean that reaches the peak: design k Cp G qh
    code   how far G Cp qh with the code's Cp falls short of the peak (positive)
"""

import collections
import csv
import math
import sys

Z0, G, DURST = 0.03, 0.85, 1.52
ORDER = ["WW", "LW", "SW", "R1", "R2", "R3", "R4"]


def kz(z):
    """ASCE 7-22 exposure C velocity pressure exposure coefficient, z in m."""
    return 2.01 * (max(z, 15 * 0.3048) / (900 * 0.3048)) ** (2 / 9.5)


def main():
    H = (float(sys.argv[2]) if len(sys.argv) > 2 else 40) * 0.3048
    ratio = kz(H) / kz(10) * DURST**2 / (math.log(H / Z0) / math.log(10 / Z0)) ** 2
    with open(sys.argv[1]) as f:
        rows = list(csv.DictReader(f))
    groups = collections.defaultdict(list)
    for r in rows:
        sector = "along the ridge" if r["direction"] == "0" else "across the ridge"
        groups[(sector, r["zone"])].append(r)
    print(f"qh / qm at eave height ({H:.2f} m, z0 {Z0} m): {ratio:.3f}; "
          f"G qh / qm: {G * ratio:.3f}")
    print("mean on qm, peak on G qh, at eave height; envelopes over each sector\n")
    head = f"{'wind':18}{'zone':>5}{'Cp':>7}{'mean':>8}{'peak':>8}{'need':>7}{'code short':>12}"
    for sector in ("along the ridge", "across the ridge"):
        print(head)
        for z in ORDER:
            rs = groups.get((sector, z))
            if not rs:
                continue
            cp = float(rs[0]["cp"])
            s = 1 if cp > 0 else -1
            mean = s * max(s * float(r["mean"]) for r in rs)
            peak = s * max(s * float(r["peak60"]) for r in rs) / (G * ratio)
            print(f"{sector:18}{z:>5}{cp:7.2f}{mean:8.2f}{peak:8.2f}{peak / mean:7.2f}"
                  f"{100 * (1 - cp / peak):11.0f}%")
        print()


if __name__ == "__main__":
    main()
