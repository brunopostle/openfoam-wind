"""Compare each wind load case ISM analysed with the CFD's own force on the building.

    python3 tools/check_roundtrip.py results.json out/runs/building_01 [--factor 1]

For each 'Wind <ddd>' load case in ISM's results.json: OpenFOAM's pressure
force on the building (forces function object, last iteration; CFD axes, wind
along +x) turned back into the model's axes and times --factor (the gust
factor run_wind was given), the force ISM read from the IFC file, the force it
gave the solver, its reactions, and the force and moment imbalances.
Viscous force is left out on both sides: cfd_to_ifc.py writes pressure only.
"""

import argparse
import json
import math
from pathlib import Path


def cfd_force(run):
    """Pressure force of the last iteration of a kept run, CFD axes."""
    rows = [
        line.split()
        for line in (run / "postProcessing/buildingForces/0/force.dat").open()
        if line.strip() and not line.startswith("#")
    ]
    return [float(v) for v in rows[-1][4:7]]


def to_model(force, direction):
    """Turn a CFD-axes vector back by +direction about z."""
    a = math.radians(direction)
    x, y, z = force
    return [x * math.cos(a) - y * math.sin(a), x * math.sin(a) + y * math.cos(a), z]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("results", type=Path)
    parser.add_argument("runs", help="run directory stem, out/runs/<model>")
    parser.add_argument("--factor", type=float, default=1.0)
    args = parser.parse_args()

    results = json.loads(args.results.read_text())
    print(
        f"{args.results}: ISM {results['run']['library']['version']}, "
        f"results schema {results['schema_version']}, factor {args.factor:g}"
    )
    fmt = "  {:<24} " + "{:>12.1f}" * 3
    for name, case in results["global_reactions"]["by_load_case"].items():
        if not name.startswith("Wind "):
            continue
        direction = float(name.split()[1])
        cfd = to_model(cfd_force(Path(f"{args.runs}_{name.split()[1]}")), direction)
        conversion = case["load_conversion"]
        print(f"{name}")
        print(fmt.format("CFD pressure force, N", *(args.factor * v for v in cfd)))
        print(fmt.format("IFC actions, N", *conversion["ifc_force_N"]))
        print(fmt.format("given to the solver, N", *conversion["written_force_N"]))
        print(fmt.format("reactions, N", *(case[k] for k in ("fx_N", "fy_N", "fz_N"))))
        print(fmt.format("IFC actions moment, Nm", *conversion["ifc_moment_Nm"]))
        print(fmt.format("solver moment, Nm", *conversion["written_moment_Nm"]))
        largest = max(abs(v) for v in cfd) * args.factor
        error = max(
            abs(a * args.factor - b) for a, b in zip(cfd, conversion["ifc_force_N"])
        )
        print(
            f"  IFC against CFD {error / largest:.1e} of the largest component;"
            f" imbalance {case['imbalance_N']:.1e} N,"
            f" {case['moment_imbalance_Nm']:.1e} Nm;"
            f" load check within tolerance: {conversion['within_tolerance']}"
        )
    codes = sorted({w.get("code") for w in results.get("warnings", [])})
    print("warnings:", ", ".join(codes) or "none")


if __name__ == "__main__":
    main()
