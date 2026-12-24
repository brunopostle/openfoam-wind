"""The peak factor each zone needs, for every UWO building of section 6.

    python3 tools/uwo_peak_summary.py DIR

DIR holds <set>.csv and <set>_asce.csv from tools/uwo_buildings.sh. For each
building, code and zone, the factor needed is the larger of the two sectors'
"need" from tools/uwo_peak_table.py and tools/uwo_peak_table_asce.py, at the
building's own eave height. Then, over the main zones (EN: all but side wall
zones B and C, whose cpe,10 is several times their peak; ASCE: all), how many
building, sector and zone cases need more than the tool's k, and the
distribution of the need.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).parent
# set, eave height (ft), plan width x length (ft): BLWT-SS20-2003
BUILDINGS = [
    ("ou1", 12, 160, 250), ("ii1", 12, 80, 125), ("ox1", 40, 160, 250),
    ("jn1", 12, 40, 62.5), ("ik1", 24, 80, 125), ("im1", 40, 80, 125),
    ("jp1", 40, 40, 62.5),
]
CODES = [
    ("EN 1991-1-4", "", "FGHIABCDE", set("FGHIADE"), 1.2),
    ("ASCE 7-22", "_asce", ["WW", "LW", "SW", "R1", "R2", "R3", "R4"],
     {"WW", "LW", "SW", "R1", "R2", "R3", "R4"}, 1.6),
]


def needs(folder, name, suffix, eave):
    """(sector, zone) -> need, from the table script's output."""
    out = subprocess.run(
        ["python3", str(TOOLS / f"uwo_peak_table{suffix}.py"),
         str(folder / f"{name}{suffix}.csv"), str(eave)],
        capture_output=True, text=True, check=True).stdout
    found = {}
    for line in out.splitlines():
        f = line.split()
        if len(f) > 7 and f[1] == "the":
            found[(f[0], f[3])] = float(f[7])
    return found


def main():
    folder = Path(sys.argv[1])
    for title, suffix, zones, main_zones, k in CODES:
        print(f"{title}: factor needed per zone (larger of the two sectors), k = {k}\n")
        print("| set | eaves (ft) | plan (ft) | h/b | " + " | ".join(zones) + " |")
        print("|---" * (4 + len(zones)) + "|")
        values, over = [], []
        for name, eave, width, length in BUILDINGS:
            n = needs(folder, name, suffix, eave)
            cells = []
            for z in zones:
                vs = [v for (s, zz), v in n.items() if zz == z]
                cells.append(f"{max(vs):.2f}" if vs else "-")
            print(f"| {name} | {eave} | {width:g} x {length:g} | "
                  f"{eave / length:.2f}-{eave / width:.2f} | " + " | ".join(cells) + " |")
            for (sector, z), v in n.items():
                if z in main_zones:
                    values.append(v)
                    if v > k:
                        over.append(f"{name} {sector} {z} {v:.2f}")
        v = np.array(values)
        print(f"\nmain zones: {len(v)} cases, {len(over)} need more than {k}; "
              f"median {np.median(v):.2f}, 90th percentile {np.percentile(v, 90):.2f}, "
              f"95th {np.percentile(v, 95):.2f}, largest {v.max():.2f}")
        print("over k: " + "; ".join(over) + "\n")


if __name__ == "__main__":
    main()
