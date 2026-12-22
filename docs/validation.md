# Wind loads from CFD for IFC structural analysis models: validation

Bruno Postle, December 2026. Work in progress: see [What this does not
show](#what-this-does-not-show).

We intend to move our structural analysis from proprietary software to an open
source toolchain: [IfcOpenShell](https://ifcopenshell.org) and Bonsai for the
model, [ifc_structural_mechanics](https://github.com/brunopostle/ifc_structural_mechanics)
(ISM) with CalculiX for the analysis. We will do that as fast as we can show
that each part gives the right answers, and these reports are where we show it,
to ourselves and to anyone checking our work. ISM's own checks against hand
calculations, Code_Aster and RFEM 6 (the RFEM models and results by Robert,
balrobs on GitHub) are in ISM's repository and run on every commit. This
report covers a step before analysis: wind loads.

The codes give wind pressure coefficients for simple shapes. For anything else
we would otherwise need a wind tunnel. This repository tries the other route:
a steady CFD run in [OpenFOAM](https://www.openfoam.com) on the surfaces of the
IFC structural analysis model, its surface pressures written back into the IFC
file as one load case per wind direction, which ISM (or any program that reads
IFC structural loads) then analyses. The question here is whether the
pressures are right and whether they arrive in the structural model intact.

## Summary

- **The loads arrive intact.** Each load case's total force in the IFC file
  equals OpenFOAM's pressure force on the building to within 1.4e-4 of its
  largest component, and ISM's reactions balance the loads to 3e-3 N. ISM's
  own check, which adds up the IFC file's actions by a separate route, finds
  nothing lost or moved.
- **The approaching wind is what we asked for.** In the domain without a
  building, the wind at each height stays within 2% of the inlet's from inlet
  to outlet, and follows the log law.
- **The mean pressures match a wind tunnel.** On the UWO/NIST generic low
  building (Test 3, 40 ft eaves, open country) the CFD's mean Cp at 655
  pressure taps correlates with the measured means at 0.978 and 0.969 for two
  wind directions, with an rms difference of 0.11 and 0.13. Suction at the
  roof's leading edge is right too. Where the CFD differs it is the more
  onerous.
- **The mean pressures are below EN 1991-1-4's cpe,10 by 10-45%** on a box.
  This is not a fault of the CFD: cpe,10 are codified from peak pressures, the
  CFD gives means (previous point).
- **So static design loads need a peak factor.** We use mean Cp x qp, with
  qp = (1 + 7 Iv) qm (EN 1991-1-4 4.5). That covers the gusts of the
  approaching wind, not the turbulence the building makes where the flow
  separates, at roof edges and side walls. Choosing that factor is the next
  piece of work.

## Method

![Wind speed in the vertical plane through the middle of the UWO building, wind from the left](images/uwo_im_090_section.png)

1. **Geometry from the structural model.** `tools/ifc_to_cfd.py` reads the
   IFC file with ISM's extractor and takes the mid-surfaces of its surface
   members (walls, slabs, roofs) and load-transfer surfaces (cladding that
   carries load to a frame without stiffness of its own). Each becomes a solid
   of a multi-solid STL, so each member is its own patch in OpenFOAM, and
   `members.json` keeps each patch's GlobalId and local axes. The model is
   turned so the wind always blows along +x in the CFD. We mesh the analysis
   model's surfaces, not the architectural bodies: those are where the loads
   will be applied, and a frame structure is expected to carry its cladding as
   load-transfer surfaces.
2. **Mesh.** `snappyHexMesh` in a domain 5H upstream, 15H downstream, 5H to
   each side and 6H high (H the building's height), background cells H/3,
   refined to level 4 (H/48) at the surfaces.
3. **Wind.** A neutral atmospheric boundary layer at the inlet
   (`atmBoundaryLayerInlet`: log profile, 25 m/s at 10 m, roughness length
   z0), rough ground (`atmNutkWallFunction`), realizable k-epsilon,
   `simpleFoam` for 400 iterations (forces steady to under 0.1% over the last
   50).
4. **Back to IFC.** `tools/cfd_to_ifc.py` takes each face's force (pressure
   times area along its normal) from `foamToVTK`'s patches, sums it over
   0.5 m squares in the member's local axes, and writes an
   `IfcStructuralLoadSingleForce` at each square's centroid, together a
   DISCRETE `IfcStructuralSurfaceAction` in LOCAL_COORDS on the member, in a
   new `IfcStructuralLoadCase` (VARIABLE_Q, WIND_W) per direction. The total
   force is kept exactly; the moment is off by at most the force times half a
   square. A factor (the gust factor) multiplies the forces and is recorded in
   the load case's Description.
5. **Analysis.** ISM reads the DISCRETE actions like any others.

`./run_wind model.ifc out.ifc 0 90 180 270` does all of it, a load case per
direction listed.

## 1. The loads arrive intact

`tools/check_roundtrip.py` compares, for each wind load case, OpenFOAM's
pressure force on the building (its `forces` function object, turned back to
the model's axes) with what ISM read from the IFC file, what it gave CalculiX,
and the reactions. Two models:

- **building_01** from IfcOpenShell's
  [analysis-models](https://github.com/IfcOpenShell/analysis-models): a small
  building of walls, slabs and beams with an opening in its roof, four directions,
  factor 1. 867 forces on 12 members per direction.
- **A portal frame shed** (`make_models.py shed`) whose walls and roof are
  load-transfer surfaces spanning between columns and eaves beams, two
  directions, factor 2.52.

| model, load case | CFD force (x, y, z), N | IFC actions, N | ISM reactions, N | imbalance, N |
|---|---|---|---|---|
| building_01, Wind 000 | 9110.6, -7.2, 321.4 | 9110.7, -6.9, 321.1 | -9110.7, 6.9, -321.1 | 1.9e-4 |
| building_01, Wind 090 | 20.0, 9045.8, 608.7 | 20.1, 9046.3, 608.1 | -20.1, -9046.3, -608.1 | 1.2e-4 |
| building_01, Wind 180 | -9102.6, -3.2, 658.1 | -9102.3, -1.9, 656.8 | 9102.3, 1.9, -656.8 | 2.3e-4 |
| building_01, Wind 270 | -1.4, -9083.3, 580.5 | -1.3, -9082.8, 580.0 | 1.3, 9082.8, -580.0 | 1.7e-4 |
| shed, Wind 000 (x 2.52) | 23276.1, -2.4, 23165.1 | 23276.1, -2.4, 23165.1 | -23276.1, 2.4, -23165.1 | 3.3e-3 |
| shed, Wind 090 (x 2.52) | 1.2, 35592.8, 37780.1 | 1.2, 35592.8, 37780.1 | -1.2, -35592.8, -37780.1 | 3.3e-3 |

ISM's results.json has, for each load case, the force and moment of the file's
actions worked out apart from the loads it writes (`load_conversion`): for
building_01 the two agree to 4e-4 N and 3e-3 Nm, and every load case passes.
On the shed the moment the solver gets differs from the file's by 23 kNm and
58 kNm. That is by design: a load-transfer surface passes each part of its
load to the nearest supported edge, which moves the resultant of a load that
is not uniform (here the roof's suction, strongest at the windward eaves)
towards the edge it is strongest at. ISM records how far
(`load_transfer_moment_Nm`) and allows for it, so its check still finds a lost
load. Full output: `docs/results/roundtrip_*.txt`.

Two things this exercise found that a user must know:

- A member smaller than a CFD cell, or one no air reaches, gets no patch and
  no wind load. `cfd_to_ifc.py` lists them (building_01 has one, a
  0.1 x 0.2 m plate).
- An edge of a load-transfer surface held by nothing in the model (the shed's
  cladding at the ground, first time round) makes ISM stop with E-LOD-014
  rather than lose the load. The cladding's foot edges need a member or a
  support.

## 2. The approaching wind holds its profile

A known trouble with ABL inflow in RANS is that the profile decays along an
empty domain, so the building sees a different wind from the one specified.
The box's domain without the box (41k cells, z0 0.05 m), mean wind speed at
probes along the domain (m/s; cell-centre values, the first cell's centre is at
1.67 m):

| height probed, m | x = -45 m (inlet) | 5 m (the building) | 60 m | 150 m (outlet) | spread |
|---|---|---|---|---|---|
| 1 and 2 (first cell) | 16.67 | 16.75 | 16.86 | 16.95 | 1.7% |
| 5 | 21.75 | 21.78 | 21.88 | 22.04 | 1.4% |
| 10 | 24.15 | 24.23 | 24.34 | 24.53 | 1.6% |
| 20 | 27.85 | 27.92 | 28.04 | 28.25 | 1.4% |
| 40 | 31.32 | 31.42 | 31.46 | 31.39 | 0.4% |

The log law with z0 0.05 m gives 16.7 m/s at 1.67 m and 25.0 m/s at 10 m
(24.2 at the 8.33 m cell centre). So the pressures can be referred to the
inlet's profile. A probe 2H upstream of a building reads low because the
building slows the air there (22.8 m/s at roof height against 25.0 for the
box): it is not a reference, and rescaling to it would overstate Cp by about
17%.

## 3. A box against EN 1991-1-4

![Mean Cp on the 10 x 20 x 10 m box, wind along +x from the near left, referred to the inlet's dynamic pressure at 10 m](images/box_000_cp.png)

A closed box 10 m along the wind, 20 m across and 10 m high, z0 0.05 m, Cp
referred to the inlet's mean dynamic pressure at 10 m (the box's height),
zone averages (`tools/compare_en1991.py`) against cpe,10 (EN 1991-1-4:2005
Tables 7.1 and 7.2, h/d = 1):

| zone | 0 deg, surfaces 0.21 m | envelope 0-45 deg, surfaces 0.42 m | cpe,10 |
|---|---|---|---|
| A (side wall, front) | -0.70 | -0.68 | -1.20 |
| B (side wall, rest) | -0.46 | -0.45 | -0.80 |
| D (windward wall) | +0.63 | +0.62 | +0.80 |
| E (leeward wall) | -0.26 | -0.44 | -0.50 |
| F (roof, windward corners) | -1.12 | -1.25 | -1.80 |
| G (roof, windward edge) | -1.07 | -0.95 | -1.20 |
| H (roof, middle) | -0.53 | -0.54 | -0.70 |

The code's cpe is the most onerous over wind directions within 45 degrees
(EN 1991-1-4 7.1), hence the envelope of four runs. Standard k-epsilon gave
nearly the same (`docs/results/box_000_kEpsilon_en1991.txt`); halving the
surface cells raised F by 12% and changed the rest by a few per cent.

Every zone is below cpe,10, the side walls and roof corners most. On its own
this could mean that steady RANS misses suction at sharp edges, a known
weakness of k-epsilon models. Section 4 shows that it is not the reason here.

## 4. Against a wind tunnel

![Measured and computed mean Cp, UWO Test 3 IM1 building, UWO angle 90 (wind across the long side)](images/uwo_im_090.png)

The University of Western Ontario's tests of generic low buildings for NIST
(Ho, Surry and Morrish, BLWT-SS20-2003) are published with the time series and
statistics of every pressure tap. We used Test 3: a building 125 x 80 ft
(38.1 x 24.4 m) on plan with a 1/4:12 gable roof, here with 40 ft (12.19 m)
eaves, in open country (file IM1, scaled z0 0.03 m), at two wind angles. The
tunnel's mean Cp per tap, referred to its mean dynamic pressure at eave height,
against the CFD's at the nearest face (within 0.17 m, median 0.09 m), referred
to the inlet profile's at eave height:

| surface | UWO 90 deg | CFD | UWO 0 deg | CFD |
|---|---|---|---|---|
| windward wall | +0.53 | +0.52 | +0.61 | +0.61 |
| side walls | -0.44 | -0.53 | -0.33 | -0.39 |
| leeward wall | -0.14 | -0.22 | -0.11 | -0.16 |
| roof, windward half | -0.88 | -0.88 | | |
| roof, leeward half | -0.23 | -0.30 | | |
| roof | | | -0.56 | -0.57 |
| correlation, all 655 taps | 0.978 | | 0.969 | |
| rms difference | 0.11 | | 0.13 | |

![The same at UWO angle 0 (wind along the long side)](images/uwo_im_000.png)

The CFD finds the means the tunnel measured, the roof's leading-edge suction
included; where they differ, the CFD's suction is a little stronger. So the
box's gap to cpe,10 is not RANS failing at the edges: cpe,10 are envelopes of
coefficients derived from peak pressures, and a mean is a different quantity.

![Mean Cp on the UWO building, CFD, wind from the near left](images/uwo_im_090_cp.png)

![Wind speed at half eave height, seen from above](images/uwo_im_090_plan.png)

![Streamlines released upstream at 0.3 times the eave height](images/uwo_im_090_streamlines.png)

## What this does not show

- **Peak pressures.** Steady RANS gives means. Static design loads from it are
  mean Cp x qp, which covers the gusts of the approaching wind but not the
  building's own turbulence in separated zones, where peak over mean is larger.
  The UWO files have Lieblein-fitted peak Cp for every tap, to calibrate a
  factor per zone, or a floor at the code's cpe. Until then these loads are
  not a substitute for the code's in separated zones.
- **Internal pressure.** Only the air outside a closed building is modelled.
  cpi has to come from the code and be added as its own load case.
- **Friction.** Only pressure is written; friction on long surfaces (EN
  1991-1-4 5.3(3)) is not.
- **Dynamic response.** Static loads only: cs cd, along-wind resonance and
  vortex shedding are outside this.
- **Mesh independence.** One step of surface refinement was tried (F rose 12%
  between 0.42 and 0.21 m cells); there is no full mesh study.
- **Other buildings.** One wind tunnel building at two angles, of one family
  (low, gable roofed, open country). Tall buildings, surroundings and
  interference are untested.
- **Other solvers.** One CFD code and one turbulence model family.

## Reproducing this

Every result comes from `simpleFoam`, 400 iterations, on 6 processes in
`opencfd/openfoam-run:2606` (OpenFOAM v2606) under podman on Fedora 43, with
ISM 0.3.0. Settings as committed unless listed:

| result | model | z0 | turbulence | surface cells | cells |
|---|---|---|---|---|---|
| UWO comparison, 90 and 0 deg | `make_models.py gable` | 0.03 m | realizable k-eps | level 4, 0.26 m | 280k, 286k |
| box, 0 deg, fine | `make_models.py box` | 0.05 m | realizable k-eps | level 4, 0.21 m | 183k |
| box, 0-45 deg envelope | `make_models.py box` | 0.05 m | realizable k-eps | level 3, 0.42 m | 125k-141k |
| box, 0 deg, standard k-eps | `make_models.py box` | 0.05 m | k-epsilon | level 3, 0.42 m | 125k |
| empty domain | the box's domain, no box | 0.05 m | realizable k-eps | none | 41k |
| round trip | building_01, `make_models.py shed` | 0.05 m | realizable k-eps | level 4 | |

    export PYTHONPATH=~/src/ifc_structural_mechanics/src
    python3 tools/make_models.py gable out/uwo_im.ifc
    # z0 0.03 in 0.orig/include/ABLConditions for the UWO comparison
    ./run_wind out/uwo_im.ifc out/uwo_im_wind.ifc 90 180
    curl -O https://s3.amazonaws.com/nist-el/resilience_multihazards/winddata/ss20-test3/im1/im1.zip
    # inner files ADW025o100D040a0900.zip (90 deg) and ...a3600.zip (0 deg), HDF4
    python3 tools/compare_uwo.py out/runs/uwo_im_090 ADW025o100D040a0900.HDF plot.png taps.csv
    pvbatch --force-offscreen-rendering tools/render_cfd.py out/runs/uwo_im_090 \
        docs/images/uwo_im_090 --height 12.19 --z0 0.03

The run named 180 is UWO's 0 (360) degrees: UWO's angle theta is direction
180 - theta here.

`docs/results/` keeps what this report needs without rerunning: the
comparisons' output (`*.txt`), every tap's measured and computed mean Cp
(`uwo_im_*_taps.csv`), the force histories and domains of the runs, the empty
domain's probes, and the round-trip checks.

## References

- Ho, T.C.E., Surry, D. and Morrish, D. (2003). *NIST/TTU Cooperative
  Agreement - Windstorm Mitigation Initiative: Wind Tunnel Experiments on
  Generic Low Buildings*. BLWT-SS20-2003, Alan G. Davenport Wind Engineering
  Group, University of Western Ontario.
  [Report](https://www.nist.gov/document/blwt-ss20-2003pdf);
  [data](https://www.nist.gov/el/mssd/nist-aerodynamic-database/university-western-ontario-data-sets).
  The per-tap tables in `docs/results/` are derived from these data.
- EN 1991-1-4:2005, *Eurocode 1: Actions on structures - Part 1-4: General
  actions - Wind actions*. Tables 7.1 and 7.2; 4.5 for the peak velocity
  pressure.
- OpenFOAM v2606, OpenCFD Ltd. The case started from its
  `windAroundBuildings` tutorial.
- [IfcOpenShell analysis-models](https://github.com/IfcOpenShell/analysis-models)
  for building_01.
