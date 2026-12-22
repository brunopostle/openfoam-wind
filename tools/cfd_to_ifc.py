"""Write the wind pressures of a CFD run into the IFC file as a load case.

Each member's patch (buildings_m<n>, see ifc_to_cfd.py) is read from the
foamToVTK output: every face's force is its pressure times its area along
its normal, which points out of the air into the member. Faces on both sides
of a member add up to its net load. The forces are summed over square bins
in the member's local axes, and each bin becomes an IfcStructuralLoadSingleForce
at the centroid of its faces' area, in an IfcStructuralLoadConfiguration of
a DISCRETE IfcStructuralSurfaceAction in LOCAL_COORDS. The total force is
kept exactly; the moment is off by at most the force times half a bin.

A location off the member's face (a snapped face's centre can lie just
outside its outline) or in an opening is moved to the nearest point of the
face, and the largest move is reported. Members with no patch, which no air
reached or which are smaller than a cell, are listed: they get no wind load.

Usage:
    python3 tools/cfd_to_ifc.py model.ifc out.ifc [--case DIR] [--time T]
        [--name 'Wind +x'] [--bin 0.5] [--model NAME] [--factor F]
"""

import argparse
import json
from pathlib import Path

import ifcopenshell
import ifcopenshell.api.group
import ifcopenshell.api.structural
import ifcopenshell.util.unit
import numpy as np
import pyvista as pv
from shapely.geometry import Point, Polygon
from shapely.ops import nearest_points


def member_forces(vtp):
    """Face centroids (global) and pressure force vectors of a patch."""
    surface = pv.read(vtp).compute_cell_sizes(length=False, volume=False)
    normals = surface.compute_normals(
        cell_normals=True,
        point_normals=False,
        auto_orient_normals=False,
        consistent_normals=False,
        split_vertices=False,
    ).cell_data["Normals"]
    area = surface.cell_data["Area"]
    forces = (surface.cell_data["pStatic"] * area)[:, None] * normals
    return surface.cell_centers().points, area, forces


def bin_forces(centres_2d, area, forces_local, size):
    """Sum forces over square bins: (location, force) per bin."""
    keys = np.floor(centres_2d / size).astype(int)
    _, inverse = np.unique(keys, axis=0, return_inverse=True)
    inverse = inverse.ravel()
    result = []
    for b in range(inverse.max() + 1):
        mask = inverse == b
        a = area[mask]
        location = (centres_2d[mask] * a[:, None]).sum(0) / a.sum()
        result.append((location, forces_local[mask].sum(0)))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("ifc")
    parser.add_argument("output")
    parser.add_argument("--case", default=".")
    parser.add_argument("--time", help="time directory of the VTK output (latest)")
    parser.add_argument("--name", default="Wind +x", help="load case name")
    parser.add_argument("--bin", type=float, default=0.5, help="bin size, metres")
    parser.add_argument("--model", help="IfcStructuralAnalysisModel Name or GlobalId")
    parser.add_argument(
        "--factor",
        type=float,
        default=1.0,
        help="multiply every force: 1.2 (1 + 7 Iv(ze)) for static design loads",
    )
    args = parser.parse_args()

    case = Path(args.case)
    members = json.loads((case / "constant" / "members.json").read_text())
    vtk = case / "VTK"
    times = sorted(
        (p for p in vtk.glob("*_*") if p.is_dir()),
        key=lambda p: float(p.name.rsplit("_", 1)[1]),
    )
    step = next(p for p in times if p.name.endswith(f"_{args.time}")) if args.time else times[-1]

    ifc = ifcopenshell.open(args.ifc)
    length = ifcopenshell.util.unit.calculate_unit_scale(ifc, "LENGTHUNIT")
    force_unit = ifcopenshell.util.unit.calculate_unit_scale(ifc, "FORCEUNIT")
    models = ifc.by_type("IfcStructuralAnalysisModel")
    if args.model:
        models = [m for m in models if args.model in (m.Name, m.GlobalId)]
    if len(models) != 1:
        raise SystemExit(f"Choose one analysis model with --model: {[m.Name for m in models]}")

    case_group = ifcopenshell.api.structural.add_structural_load_case(
        ifc, name=args.name, action_type="VARIABLE_Q", action_source="WIND_W"
    )
    case_group.Description = (
        f"Mean pressures of a steady CFD run (OpenFOAM, {step.name})"
        + (f", times {args.factor:g}" if args.factor != 1.0 else "")
    )
    ifcopenshell.api.structural.assign_structural_load_group(
        ifc, load_groups=[case_group], structural_analysis_model=models[0]
    )

    total = np.zeros(3)
    missing, largest_move, n_forces = [], (0.0, None), 0
    for name, m in members.items():
        vtp = step / "boundary" / f"buildings_{name}.vtp"
        if not vtp.exists():
            missing.append(m["ifc_guid"])
            continue
        centres, area, forces = member_forces(vtp)
        total += forces.sum(0)
        axes = np.array([m["x"], m["y"], m["z"]])
        centres_2d = ((centres - np.array(m["origin"])) @ axes.T)[:, :2]
        face = Polygon(m["outline"], m["holes"])
        inner = face.buffer(-1e-4)  # a little inside, clear of ISM's tolerance

        values, locations = [], []
        for location, force in bin_forces(centres_2d, area, forces @ axes.T, args.bin):
            point = Point(location)
            if not inner.covers(point):
                moved = np.array(nearest_points(inner, point)[0].coords[0])
                move = float(np.linalg.norm(moved - location))
                if move > largest_move[0]:
                    largest_move = (move, m["ifc_guid"])
                location = moved
            f = force * args.factor / force_unit
            values.append(
                ifc.createIfcStructuralLoadSingleForce(
                    None, float(f[0]), float(f[1]), float(f[2]), None, None, None
                )
            )
            locations.append([float(location[0] / length), float(location[1] / length)])
        configuration = ifc.createIfcStructuralLoadConfiguration(
            f"{args.name} {name}", values, locations
        )
        member = ifc.by_guid(m["ifc_guid"])
        activity = ifcopenshell.api.structural.add_structural_activity(
            ifc,
            applied_load=configuration,
            structural_member=member,
            ifc_class="IfcStructuralSurfaceAction",
            predefined_type="DISCRETE",
            global_or_local="LOCAL_COORDS",
        )
        activity.Name = args.name
        ifcopenshell.api.group.assign_group(ifc, products=[activity], group=case_group)
        n_forces += len(values)

    ifc.write(args.output)
    if args.factor != 1.0:
        print(f"{args.name}: forces times {args.factor:g}")
    print(f"{args.name}: {n_forces} forces on {len(members) - len(missing)} members")
    print(f"total force (N, CFD axes: x along the wind): {np.array2string(total, precision=1)}")
    if largest_move[1]:
        print(f"largest location moved onto its face: {largest_move[0]:.3f} m ({largest_move[1]})")
    if missing:
        print(f"NO WIND LOAD on {len(missing)} members without a patch: {', '.join(missing)}")


if __name__ == "__main__":
    main()
