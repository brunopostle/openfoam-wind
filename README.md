# Wind loads on IFC structural analysis models from OpenFOAM

Research toolchain: the surfaces of an `IfcStructuralAnalysisModel` (surface
members and load-transfer surfaces, their mid-planes) are the CFD geometry;
the mean surface pressures of a steady RANS run come back into the IFC file as
one load case per wind direction, DISCRETE `IfcStructuralSurfaceAction`s of
point forces, which ifc_structural_mechanics (ISM) analyses.

OpenFOAM v2606 (openfoam.com) in the `opencfd/openfoam-run:2606` container
(`./foam`), or the native packages (`openfoam2606`).

    export PYTHONPATH=~/src/ifc_structural_mechanics/src
    FACTOR=2.52 ./run_wind model.ifc out/model_wind.ifc 0 90 180 270

- `tools/ifc_to_cfd.py`: the model's surfaces as a multi-solid STL, one solid
  (patch) per member, turned so the wind blows along +x; `members.json` maps
  patches to GlobalIds and local axes; `system/buildingDomain` sizes the domain.
- `0.orig/include/ABLConditions`: the approaching wind (log profile, 25 m/s
  at 10 m, z0 0.05 m).
- `system/buildingPressure`: pressure in Pa and Cp, forces, a probe of the
  approaching wind at roof height.
- `tools/cfd_to_ifc.py`: each member's face forces summed over 0.5 m bins in
  its local axes, written as a load case; `--factor` (FACTOR) multiplies them,
  a gust factor qp/qm = 1 + 7 Iv(ze) (EN 1991-1-4 4.5), recorded in the load
  case's Description. Members with no patch (no air reached them, or smaller
  than a cell) are listed: they get no wind load.
- `tools/make_models.py`: test models (`box`, `shed` with load-transfer cladding).
- `tools/compare_en1991.py`: zone Cp of a closed box against cpe,10.

## Findings (2026-12-22)

- Totals: the members' forces equal OpenFOAM's pressure force; ISM's reactions
  balance them to ~1e-3 N, its load-totals check passes.
- A closed 10 x 20 x 10 m box, realizable k-epsilon, Cp referred to the
  approaching wind at roof height, against cpe,10:

  | zone | 0 deg, surfaces 0.21 m | envelope 0-45 deg, surfaces 0.42 m | cpe,10 |
  |---|---|---|---|
  | A | -0.85 | -0.81 | -1.20 |
  | B | -0.55 | -0.54 | -0.80 |
  | D | +0.76 | +0.74 | +0.80 |
  | E | -0.32 | -0.50 | -0.50 |
  | F | -1.34 | -1.48 | -1.80 |
  | G | -1.29 | -1.15 | -1.20 |
  | H | -0.64 | -0.65 | -0.70 |

  EN 1991-1-4 7.1 gives cpe as the most onerous within +-45 degrees, hence
  the envelope. Side-wall and roof-corner suctions stay low: steady RANS
  under-predicts separation at sharp edges (standard and realizable
  k-epsilon alike); the finer surface mesh raised F by 12% at 0 degrees.
- The approaching wind at roof height is 22.8 m/s for 25 m/s at the inlet:
  the profile decays over the fetch (top boundary a symmetry plane), so the
  pressures are about 17% low unless referred to the probe.
- The shed's load-transfer cladding: walls span between columns and eaves
  beams; a supported edge with no member along it is E-LOD-014 in ISM.
