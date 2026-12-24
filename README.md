# Wind loads on IFC structural analysis models from OpenFOAM

Research toolchain: the surfaces of an `IfcStructuralAnalysisModel` (surface
members and load-transfer surfaces, their mid-planes) are the CFD geometry;
the mean surface pressures of a steady RANS run come back into the IFC file as
one load case per wind direction, DISCRETE `IfcStructuralSurfaceAction`s of
point forces, which ifc_structural_mechanics (ISM) analyses.

OpenFOAM v2606 (openfoam.com) in the `opencfd/openfoam-run:2606` container
(`./foam`), or the native packages (`openfoam2606`).

    export PYTHONPATH=~/src/ifc_structural_mechanics/src
    FACTOR=2.6 ./run_wind model.ifc out/model_wind.ifc 0 90 180 270

- `tools/ifc_to_cfd.py`: the model's surfaces as a multi-solid STL, one solid
  (patch) per member, turned so the wind blows along +x; `members.json` maps
  patches to GlobalIds and local axes; `system/buildingDomain` sizes the domain.
- `0.orig/include/ABLConditions`: the approaching wind (log profile, 25 m/s
  at 10 m, z0 0.05 m).
- `system/buildingPressure`: pressure in Pa and Cp, forces, a probe of the
  approaching wind at roof height.
- `tools/cfd_to_ifc.py`: each member's face forces summed over 0.5 m bins in
  its local axes, written as a load case; `--factor` (FACTOR) multiplies them,
  recorded in the load case's Description. For static design loads give it
  1.2 (1 + 7 Iv(ze)): the gust factor qp/qm of EN 1991-1-4 4.5 times 1.2, the
  peak factor the UWO data call for (docs/validation.md section 5); 2.6 at
  12.2 m in open country. Members with no patch (no air reached them, or smaller
  than a cell) are listed: they get no wind load.
- `tools/make_models.py`: test models (`box`, `shed` with load-transfer cladding).
- `tools/compare_en1991.py`: zone Cp of a closed box against cpe,10.
- `tools/check_roundtrip.py`: each wind load case's force in the IFC file
  and ISM's reactions against OpenFOAM's force on the building.
- `tools/render_cfd.py`: pictures of a run with ParaView, headless
  (`pvbatch --force-offscreen-rendering`): Cp on the building, wind speed in
  two planes, streamlines.
- `tools/uwo_peaks.py`, `tools/uwo_peak_table.py`: peak against mean Cp
  by EN 1991-1-4 zone from the UWO time series, all 37 wind angles;
  `tools/uwo_peaks_asce.py`, `tools/uwo_peak_table_asce.py` the same by
  ASCE 7-22 zone.
- `tools/uwo_buildings.sh`, `tools/uwo_peak_summary.py`,
  `tools/uwo_mirror_scatter.py`: the same on seven buildings of the database,
  the factor each zone needs, and the scatter between mirror-image wind angles
  (validation section 6).
- `tools/compare_uwo.py`: tap by tap against the UWO/NIST wind tunnel data of
  generic low buildings (BLWT-SS20-2003, HDF4 files from
  https://s3.amazonaws.com/nist-el/resilience_multihazards/winddata/, read with
  netCDF4); `make_models.py gable` is the Test 3 building.

## Validation

[docs/validation.md](docs/validation.md): the loads arrive in the IFC file and
ISM's analysis intact; the inlet's wind profile holds; mean Cp on a box against
EN 1991-1-4; and tap by tap against the UWO/NIST wind tunnel data of a generic
low building, where the means agree (correlation 0.97-0.98); and the peak
factor on mean pressures that the tunnel's time series call for (1.2), checked
on seven buildings of the database (sufficient in 88 of 98 zone cases). It also
says what the work does not show, and how to reproduce every result.

![Mean Cp on the UWO building](docs/images/uwo_im_090_cp.png)

## Licence

GPL-3.0-or-later (LICENSE), as OpenFOAM, whose `windAroundBuildings` tutorial
the case started from, and ifc_structural_mechanics. The per-tap tables in
`docs/results/uwo_im_*_taps.csv` and the zone peaks in
`docs/results/uwo_buildings/` are derived from the UWO/NIST data (Ho, Surry
and Morrish, BLWT-SS20-2003; references in docs/validation.md).
