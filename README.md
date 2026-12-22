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
- `tools/compare_uwo.py`: tap by tap against the UWO/NIST wind tunnel data of
  generic low buildings (BLWT-SS20-2003, HDF4 files from
  https://s3.amazonaws.com/nist-el/resilience_multihazards/winddata/, read with
  netCDF4); `make_models.py gable` is the Test 3 building.

## Findings (2026-12-22)

- Totals: the members' forces equal OpenFOAM's pressure force; ISM's reactions
  balance them to ~1e-3 N, its load-totals check passes.
- A closed 10 x 20 x 10 m box, realizable k-epsilon, Cp referred to the
  inlet's 25 m/s at 10 m (= h), against cpe,10:

  | zone | 0 deg, surfaces 0.21 m | envelope 0-45 deg, surfaces 0.42 m | cpe,10 |
  |---|---|---|---|
  | A | -0.70 | -0.68 | -1.20 |
  | B | -0.46 | -0.45 | -0.80 |
  | D | +0.63 | +0.62 | +0.80 |
  | E | -0.26 | -0.44 | -0.50 |
  | F | -1.12 | -1.25 | -1.80 |
  | G | -1.07 | -0.95 | -1.20 |
  | H | -0.53 | -0.54 | -0.70 |

  EN 1991-1-4 7.1 gives cpe as the most onerous within +-45 degrees, hence
  the envelope. Every zone is below cpe,10, by 10-45%: the side walls and
  roof corners most, as steady RANS under-predicts separation at sharp edges
  (standard and realizable k-epsilon alike; the finer surface mesh raised F
  by 12%). cpe,10 are codified values from peak pressures in wind tunnels, so
  this is not like for like: see the wind tunnel comparison below.
- The inlet profile holds: in the box's domain without the box (out/empty,
  probes at the inlet, the building, x = 60 m and the outlet) the wind at each
  height changes by under 2% and follows the log law above the first cell.
  The probe 2 h upstream of the box reads 22.8 m/s at roof height because the
  box slows the air there: it is not a reference.
- The shed's load-transfer cladding: walls span between columns and eaves
  beams; a supported edge with no member along it is E-LOD-014 in ISM.
- Against the wind tunnel: UWO Test 3, 125 x 80 ft, 40 ft eaves, 1/4:12
  roof, open country (z0 0.03 m), file IM1 (ADW025o100D040a*.HDF), mean Cp
  of 655 external taps, both referred to the mean dynamic pressure at eave
  height (the tunnel's by 1/0.657^2, the CFD's by its log profile):

  | surface | UWO 90 deg | CFD | UWO 0 deg | CFD |
  |---|---|---|---|---|
  | windward wall | +0.53 | +0.52 | +0.61 | +0.61 |
  | side walls | -0.44 | -0.53 | -0.33 | -0.39 |
  | leeward wall | -0.14 | -0.22 | -0.11 | -0.16 |
  | roof, windward half | -0.88 | -0.88 | | |
  | roof, leeward half | -0.23 | -0.30 | | |
  | roof | | | -0.56 | -0.57 |
  | correlation, all taps | 0.978 | | 0.969 | |
  | rms difference | 0.11 | | 0.13 | |

  The CFD's means match the measured means, suction at the roof's leading
  edge included (docs/uwo_im_090.png); where they differ the CFD is the more
  onerous. So the gap to cpe,10 on the box is the code's: its values are
  enveloped peak-derived coefficients, not means. What the static method
  still lacks is the peak: qp x mean Cp covers the gusts of the approaching
  wind, not the building's own turbulence in separated zones (the UWO files
  have Lieblein-fitted peak Cp per tap to calibrate a factor against).

## Reproducing the validation

Every result above came from `simpleFoam`, 400 iterations (forces steady to
<0.1% over the last 50), on 6 processes in `opencfd/openfoam-run:2606`
(OpenFOAM v2606) under podman on Fedora 43. Settings as committed unless
listed: realizable k-epsilon (`constant/turbulenceProperties`), inlet log
profile Uref 25 m/s at Zref 10 m, rough ground (`atmNutkWallFunction`),
domain 5H upstream, 15H downstream, 5H each side, 6H high, background cells
H/3, surfaces refined to level 4 (H/48), 0.5 m force bins.

| result | model | z0 | turbulence | surfaces | cells |
|---|---|---|---|---|---|
| UWO comparison, 90 and 0 deg | `make_models.py gable` | 0.03 m | realizable k-eps | level 4, 0.26 m | 280k, 286k |
| box, 0 deg, fine | `make_models.py box` | 0.05 m | realizable k-eps | level 4, 0.21 m | 183k |
| box, 0-45 deg envelope | `make_models.py box` | 0.05 m | realizable k-eps | level 3, 0.42 m | 125k-141k |
| box, 0 deg, standard k-eps | `make_models.py box` | 0.05 m | k-epsilon | level 3, 0.42 m | 125k |
| empty domain | the box's domain, no box | 0.05 m | realizable k-eps | none | 41k |

    export PYTHONPATH=~/src/ifc_structural_mechanics/src
    python3 tools/make_models.py gable out/uwo_im.ifc
    # z0 0.03 in 0.orig/include/ABLConditions for the UWO comparison
    ./run_wind out/uwo_im.ifc out/uwo_im_wind.ifc 90 180
    curl -O https://s3.amazonaws.com/nist-el/resilience_multihazards/winddata/ss20-test3/im1/im1.zip
    # inner files ADW025o100D040a0900.zip (90 deg) and ...a3600.zip (0 deg), HDF4
    python3 tools/compare_uwo.py out/runs/uwo_im_090 ADW025o100D040a0900.HDF plot.png taps.csv

`docs/results/` keeps what the write-up needs without rerunning: the
comparison outputs (`*.txt`), every tap's measured and computed mean Cp
(`uwo_im_*_taps.csv`), the force histories and domains of the runs, and the
empty domain's profiles (probes at x = -45, 5, 60, 150 m, heights 1, 2, 5,
10, 20, 40 m, y = 10 m; cell-centre values). `docs/uwo_im_*.png` are the
plots. The UWO run named 180 is UWO's 0 (360) degrees: UWO angle theta is
direction 180 - theta here.

Sources: Ho, Surry and Morrish, *NIST/TTU Cooperative Agreement - Windstorm
Mitigation Initiative: Wind Tunnel Experiments on Generic Low Buildings*,
BLWT-SS20-2003, Alan G. Davenport Wind Engineering Group, UWO (report at
https://www.nist.gov/document/blwt-ss20-2003pdf; data via
https://www.nist.gov/el/mssd/nist-aerodynamic-database/university-western-ontario-data-sets).
EN 1991-1-4:2005 Tables 7.1 and 7.2 for cpe,10.
