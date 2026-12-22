"""Write the surfaces of an IFC structural analysis model as CFD geometry.

Each surface member and load-transfer surface becomes one solid of a
multi-solid ASCII STL, named m<n>, so that snappyHexMesh gives it a patch of
its own (buildings_m<n>). members.json maps each name to the member's
GlobalId and local axes, for mapping the pressures back.

The surfaces are the analysis model's mid-planes, of no thickness. No
manifold is needed: snappyHexMesh keeps the air connected to locationInMesh,
so a member no air reaches ends with an empty patch.

Usage (ifc_structural_mechanics on PYTHONPATH):
    python3 tools/ifc_to_cfd.py model.ifc [--model NAME] [--case DIR]
"""

import argparse
import json
from pathlib import Path

import gmsh
import numpy as np

from ifc_structural_mechanics.domain.structural_member import (
    LoadTransferSurface,
    SurfaceMember,
)
from ifc_structural_mechanics.ifc.extractor import Extractor


def triangulate(outline, holes):
    """Triangles covering a planar outline less its holes, in global axes."""
    gmsh.model.add("face")
    occ = gmsh.model.occ

    def loop(corners):
        points = [occ.addPoint(*c) for c in corners]
        lines = [
            occ.addLine(points[i], points[(i + 1) % len(points)])
            for i in range(len(points))
        ]
        return occ.addCurveLoop(lines)

    loops = [loop(outline)] + [loop(h) for h in holes]
    occ.addPlaneSurface(loops)
    occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMin", 1e3)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 1e3)
    gmsh.model.mesh.generate(2)
    tags, coords, _ = gmsh.model.mesh.getNodes()
    xyz = dict(zip(tags, coords.reshape(-1, 3)))
    _, _, nodes = gmsh.model.mesh.getElements(2)
    triangles = [[xyz[n] for n in tri] for tri in nodes[0].reshape(-1, 3)]
    gmsh.model.remove()
    return triangles


def local_2d(corners, origin, x_axis, normal):
    """Corners in a member's local x and y, measured from its origin."""
    y_axis = np.cross(normal, x_axis)
    relative = np.array(corners, dtype=float) - np.array(origin, dtype=float)
    return [[float(p @ x_axis), float(p @ y_axis)] for p in relative]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("ifc")
    parser.add_argument("--model", help="IfcStructuralAnalysisModel Name or GlobalId")
    parser.add_argument("--case", default=".", help="OpenFOAM case directory")
    parser.add_argument(
        "--direction",
        type=float,
        default=0.0,
        help="the way the wind blows, degrees anticlockwise from the model's +x",
    )
    args = parser.parse_args()

    # The CFD wind blows along +x: turn the model by -direction about z.
    # Everything written (STL, origins, axes) is in the turned frame; locations
    # and forces in each member's local axes are the same in either.
    angle = np.radians(-args.direction)
    turn = np.array(
        [
            [np.cos(angle), -np.sin(angle), 0.0],
            [np.sin(angle), np.cos(angle), 0.0],
            [0.0, 0.0, 1.0],
        ]
    )

    extractor = Extractor(args.ifc)
    model = (
        extractor.extract_model(analysis_model=args.model)
        if args.model
        else extractor.extract_model()
    )
    surfaces = [m for m in model.members if isinstance(m, SurfaceMember)]
    surfaces += list(model.load_transfer_surfaces)

    case = Path(args.case)
    (case / "constant" / "triSurface").mkdir(parents=True, exist_ok=True)
    members = {}
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    lines = []
    all_points = []
    for n, member in enumerate(surfaces):
        name = f"m{n:03d}"
        normal = turn @ np.array(member.normal, dtype=float)
        x_axis = turn @ np.array(member.local_x, dtype=float)
        members[name] = {
            "ifc_guid": member.ifc_guid,
            "load_transfer": isinstance(member, LoadTransferSurface),
            "origin": list(map(float, turn @ np.array(member.origin, dtype=float))),
            "x": list(map(float, x_axis)),
            "y": list(map(float, np.cross(normal, x_axis))),
            "z": list(map(float, normal)),
            # Outline and openings in the member's local axes, metres
            "outline": local_2d(member.geometry, member.origin, turn.T @ x_axis, turn.T @ normal),
            "holes": [
                local_2d(h, member.origin, turn.T @ x_axis, turn.T @ normal)
                for h in member.holes
            ],
        }
        lines.append(f"solid {name}")
        for tri in triangulate(member.geometry, member.holes):
            a, b, c = (turn @ np.array(p) for p in tri)
            facet = np.cross(b - a, c - a)
            facet /= np.linalg.norm(facet)
            lines.append(f"  facet normal {facet[0]:.6g} {facet[1]:.6g} {facet[2]:.6g}")
            lines.append("    outer loop")
            for p in (a, b, c):
                lines.append(f"      vertex {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}")
                all_points.append(p)
            lines.append("    endloop")
            lines.append("  endfacet")
        lines.append(f"endsolid {name}")
    gmsh.finalize()

    (case / "constant" / "triSurface" / "building.stl").write_text("\n".join(lines) + "\n")
    (case / "constant" / "members.json").write_text(json.dumps(members, indent=1) + "\n")

    lo, hi = np.min(all_points, axis=0), np.max(all_points, axis=0)
    height = max(hi[2], 1.0)
    # Domain: 5 H upstream, 15 H downstream, 5 H each side, 6 H high (wind along +x)
    domain = {
        "xMin": lo[0] - 5 * height, "xMax": hi[0] + 15 * height,
        "yMin": lo[1] - 5 * height, "yMax": hi[1] + 5 * height,
        "zMin": min(lo[2], 0.0), "zMax": 6 * height,
    }
    base = height / 3  # background cell size
    cells = {
        "xCells": round((domain["xMax"] - domain["xMin"]) / base),
        "yCells": round((domain["yMax"] - domain["yMin"]) / base),
        "zCells": round((domain["zMax"] - domain["zMin"]) / base),
    }
    box = {"boxMin": lo - height, "boxMax": hi + [3 * height, height, height]}
    text = [
        f"// Written by tools/ifc_to_cfd.py from {Path(args.ifc).name},"
        f" wind direction {args.direction:g} degrees from the model's +x"
    ]
    text += [f"{k} {v:.6g};" for k, v in domain.items()]
    text += [f"{k} {v};" for k, v in cells.items()]
    text += [f"{k} ({v[0]:.6g} {v[1]:.6g} {v[2]:.6g});" for k, v in box.items()]
    # A point in the air: above the building, upstream
    # (off the background cells' faces by an odd fraction, as snappyHexMesh needs)
    nudge = 0.0371 * base
    outside = [lo[0] - 2 * height + nudge, (lo[1] + hi[1]) / 2 + nudge, hi[2] + height + nudge]
    text.append(f"outsidePoint ({outside[0]:.6g} {outside[1]:.6g} {outside[2]:.6g});")
    # Where the approaching wind is measured: 2 H upstream, at roof height
    probe = [lo[0] - 2 * height, (lo[1] + hi[1]) / 2, hi[2]]
    text.append(f"probePoint ({probe[0]:.6g} {probe[1]:.6g} {probe[2]:.6g});")
    (case / "system" / "buildingDomain").write_text("\n".join(text) + "\n")
    print(f"{len(surfaces)} surfaces, height {height:.3g} m, cells {cells}")


if __name__ == "__main__":
    main()
