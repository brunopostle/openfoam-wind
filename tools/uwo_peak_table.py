"""Tabulate tools/uwo_peaks.py's zone peaks against mean x (1 + 7 Iv) and cpe,10.

    python3 tools/uwo_peak_table.py docs/results/uwo_im_peaks.csv [EAVE_FT]

EAVE_FT is the building's eave height in ft at full scale, 40 (im1) unless given.

For each wind sector (wind along the ridge, direction 0 with 45 degrees either
side; across it, 90 and 270, the same by symmetry) and zone, the envelope over
the sector's angles of the mean Cp and of the 10-minute peak Cp, on the side of
the zone's EN cpe,10 (suction, but pressure on the windward wall D). Every
coefficient is given on qp = (1 + 7 Iv) qm at eave height, as the static loads
of cfd_to_ifc.py --factor are: the peak divided by 1 + 7 Iv.

    need   the factor on the mean that reaches the peak: peak / (1+7Iv) / mean
    floor  max(|mean|, |cpe,10|) against the peak: how far a floor at cpe,10
           falls short (positive) or exceeds it (negative)
"""

import collections
import csv
import sys

import numpy as np

Z0 = 0.03
ORDER = "FGHIABCDE"


def main():
    z_eave = (float(sys.argv[2]) if len(sys.argv) > 2 else 40) * 0.3048
    g = 1 + 7 / np.log(z_eave / Z0)
    with open(sys.argv[1]) as f:
        rows = list(csv.DictReader(f))
    groups = collections.defaultdict(list)
    for r in rows:
        sector = "along the ridge" if r["direction"] == "0" else "across the ridge"
        groups[(sector, r["zone"])].append(r)
    print(f"1 + 7 Iv at eave height ({z_eave:.2f} m, z0 {Z0} m): {g:.3f}")
    print("coefficients on qp at eave height; envelopes over each sector\n")
    head = (f"{'wind':18}{'zone':>5}{'cpe,10':>8}{'mean':>11}{'peak':>7}"
            f"{'need':>7}{'mean short':>12}{'floor short':>13}")
    for sector in ("along the ridge", "across the ridge"):
        print(head)
        for z in ORDER:
            rs = groups.get((sector, z))
            if not rs:
                continue
            cpe = float(rs[0]["cpe10"])
            s = 1 if cpe > 0 else -1
            mean = s * max(s * float(r["mean"]) for r in rs)
            peak = s * max(s * float(r["peak10"]) for r in rs) / g
            floor = s * max(abs(mean), abs(cpe))
            print(f"{sector:18}{z:>5}{cpe:8.2f}{mean:11.2f}{peak:7.2f}{peak / mean:7.2f}"
                  f"{100 * (1 - mean / peak):11.0f}%{100 * (1 - floor / peak):12.0f}%")
        print()


if __name__ == "__main__":
    main()
