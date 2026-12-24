"""Scatter of zone mean and peak Cp between mirror-image wind angles.

    python3 tools/uwo_mirror_scatter.py peaks.csv [...]

The UWO buildings are symmetric about their long axis, so wind from angle theta
and from 360 - theta load the same zones the same way. The relative difference
between the two estimates of a zone's mean or peak is the noise in one estimate
(the finite record, the Gumbel fit, the model and its taps). Zones with a
coefficient under 0.1 at both angles are left out, as are EN side wall zones B
and C and ASCE's SW. Prints the median and the 90th percentile of the
difference, over all angle pairs and zones, for each file.
"""

import csv
import sys

import numpy as np

LEFT_OUT = {"B", "C", "SW"}


def main():
    for name in sys.argv[1:]:
        with open(name) as f:
            rows = list(csv.DictReader(f))
        peak = "peak10" if "peak10" in rows[0] else "peak60"
        by = {(float(r["angle"]), float(r["direction"]), r["zone"]): r for r in rows}
        diffs = {"mean": [], peak: []}
        for (angle, direction, zone), r in by.items():
            if zone in LEFT_OUT or not 0 < angle < 180 or angle == 90:
                continue
            m = by.get((360 - angle, (360 - direction) % 360, zone))
            if not m:
                continue
            for key, out in diffs.items():
                x, y = float(r[key]), float(m[key])
                if abs(x) + abs(y) > 0.2:
                    out.append(abs(x - y) / ((abs(x) + abs(y)) / 2))
        dm, dp = np.array(diffs["mean"]), np.array(diffs[peak])
        print(f"{name}: {len(dp)} pairs; mean Cp median {np.median(dm):.1%}, "
              f"90th percentile {np.percentile(dm, 90):.1%}; {peak} median "
              f"{np.median(dp):.1%}, 90th percentile {np.percentile(dp, 90):.1%}")


if __name__ == "__main__":
    main()
