"""Pictures of a kept CFD run, headless with ParaView's pvbatch.

    pvbatch --force-offscreen-rendering tools/render_cfd.py out/runs/uwo_im_090 \
        docs/images/uwo_im_090 --height 12.19 --z0 0.03

Reads the run's foamToVTK output (run_wind keeps the building patches and the
flow field) in CFD axes, wind along +x, and writes <prefix>_cp.png (pressure
coefficient on the building), <prefix>_section.png (wind speed in the vertical
plane along the wind through the building's middle), <prefix>_plan.png (wind
speed in a horizontal plane at half the building's height) and
<prefix>_streamlines.png.

Cp is pStatic over the mean dynamic pressure of the inlet's log profile at
--height (Uref 25 m/s at 10 m, roughness --z0, as in
0.orig/include/ABLConditions), the reference of the comparisons. A run kept
before run_wind wrote the flow field has the building pictures only.
"""

import argparse
import math
import sys
from pathlib import Path

from paraview.simple import (
    AppendDatasets,
    Calculator,
    CellDatatoPointData,
    ColorBy,
    CreateView,
    GetColorTransferFunction,
    GetScalarBar,
    LoadPalette,
    Render,
    SaveScreenshot,
    Show,
    Slice,
    StreamTracer,
    Tube,
    XMLPolyDataReader,
    XMLUnstructuredGridReader,
)

RHO = 1.225
UREF, ZREF = 25.0, 10.0
SIZE = [1600, 900]


def log_profile(z, z0):
    """Mean wind speed of the inlet profile at height z."""
    return UREF * math.log((z + z0) / z0) / math.log((ZREF + z0) / z0)


def latest_vtk(run):
    """The newest foamToVTK time directory of a run."""
    dirs = sorted(
        (p for p in (run / "VTK").glob("*_*") if p.is_dir()),
        key=lambda p: float(p.name.rsplit("_", 1)[1]),
    )
    if not dirs:
        sys.exit(f"{run}: no VTK output")
    return dirs[-1]


def new_view(focal, position, up=(0, 0, 1), parallel_scale=None):
    """A white render view looking at focal from position."""
    view = CreateView("RenderView")
    view.ViewSize = SIZE
    view.OrientationAxesVisibility = 1
    view.CameraFocalPoint = list(focal)
    view.CameraPosition = list(position)
    view.CameraViewUp = list(up)
    if parallel_scale:
        view.CameraParallelProjection = 1
        view.CameraParallelScale = parallel_scale
    return view


def colour(display, view, field, association, title, cmap, value_range):
    """Colour a display by a field with a titled scalar bar."""
    # mostly ambient light, so a face's colour reads against the scale
    display.Ambient, display.Diffuse, display.Specular = 0.75, 0.3, 0.0
    ColorBy(display, (association, field))
    lut = GetColorTransferFunction(field)
    lut.ApplyPreset(cmap, True)
    lut.RescaleTransferFunction(*value_range)
    lut.AutomaticRescaleRangeMode = "Never"
    display.SetScalarBarVisibility(view, True)
    bar = GetScalarBar(lut, view)
    bar.Title = title
    bar.ComponentTitle = ""
    bar.TitleColor = bar.LabelColor = [0.1, 0.1, 0.1]
    bar.TitleFontSize = bar.LabelFontSize = 18
    bar.RangeLabelFormat = "%-#.2f"
    bar.WindowLocation = "Any Location"
    bar.Orientation = "Horizontal"
    bar.Position = [0.3, 0.04]
    bar.ScalarBarLength = 0.4


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("run", type=Path, help="a kept run, out/runs/<name>")
    parser.add_argument("prefix", help="output path and name start")
    parser.add_argument(
        "--height",
        type=float,
        default=ZREF,
        help="reference height of Cp, m (default 10)",
    )
    parser.add_argument(
        "--z0", type=float, default=0.05, help="roughness length of the run's inlet, m"
    )
    parser.add_argument("--cp-range", type=float, nargs=2, default=(-1.5, 1.5))
    args = parser.parse_args()

    LoadPalette("WhiteBackground")
    vtk = latest_vtk(args.run)
    q = 0.5 * RHO * log_profile(args.height, args.z0) ** 2
    Path(args.prefix).parent.mkdir(parents=True, exist_ok=True)

    patches = sorted((vtk / "boundary").glob("buildings_*.vtp"))
    # one reader per patch: a reader given several files takes them as times
    building = AppendDatasets(
        Input=[XMLPolyDataReader(FileName=[str(p)]) for p in patches]
    )
    building.UpdatePipeline()
    (x0, x1, y0, y1, z0, z1) = building.GetDataInformation().GetBounds()
    middle = ((x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2)
    span = max(x1 - x0, y1 - y0, z1 - z0)

    # Cp on the building, seen from upwind and above, the windward corner nearest
    cp = Calculator(
        Input=building,
        AttributeType="Cell Data",
        ResultArrayName="Cp_ref",
        Function=f"pStatic/{q}",
    )
    view = new_view(middle, (x0 - 1.3 * span, y0 - 1.1 * span, z1 + 1.0 * span))
    display = Show(cp, view)
    colour(
        display,
        view,
        "Cp_ref",
        "CELLS",
        f"Cp, q at {args.height:g} m (wind along +x)",
        "Cool to Warm",
        args.cp_range,
    )
    view.ResetCamera(False)
    view.GetActiveCamera().Dolly(0.85)  # room for the scale
    Render(view)
    SaveScreenshot(f"{args.prefix}_cp.png", view, ImageResolution=SIZE)
    # and from downwind, the leeward and roof's far side
    view.CameraPosition = [x1 + 1.3 * span, y1 + 1.1 * span, z1 + 1.0 * span]
    view.ResetCamera(False)
    view.GetActiveCamera().Dolly(0.85)  # room for the scale
    Render(view)
    SaveScreenshot(f"{args.prefix}_cp_lee.png", view, ImageResolution=SIZE)

    internal = vtk / "internal.vtu"
    if not internal.exists():
        print(f"{args.run}: no flow field kept, building pictures only")
        return
    flow = CellDatatoPointData(
        Input=XMLUnstructuredGridReader(FileName=[str(internal)])
    )
    speed_range = (0.0, 1.2 * log_profile(z1, args.z0))

    def speed_slice(origin, normal, focal, position, up, scale, name):
        cut = Slice(Input=flow)
        cut.SliceType = "Plane"
        cut.SliceType.Origin = list(origin)
        cut.SliceType.Normal = list(normal)
        v = new_view(focal, position, up, scale)
        d = Show(cut, v)
        colour(d, v, "U", "POINTS", "wind speed, m/s", "Turbo", speed_range)
        d.LookupTable.VectorMode = "Magnitude"
        b = Show(building, v)
        b.DiffuseColor = b.AmbientColor = [0.25, 0.25, 0.25]
        b.ColorArrayName = ["POINTS", ""]
        Render(v)
        SaveScreenshot(f"{args.prefix}_{name}.png", v, ImageResolution=SIZE)

    # vertical plane along the wind; ParaView's Turbo is a perceptual rainbow
    speed_slice(
        (0, middle[1], 0),
        (0, 1, 0),
        (middle[0] + 0.6 * span, middle[1], 1.2 * z1),
        (middle[0] + 0.6 * span, middle[1] - 10 * span, 1.2 * z1),
        (0, 0, 1),
        0.75 * span,
        "section",
    )
    # horizontal plane at half height, seen from above
    speed_slice(
        (0, 0, z1 / 2),
        (0, 0, 1),
        (middle[0] + 0.6 * span, middle[1], z1 / 2),
        (middle[0] + 0.6 * span, middle[1], z1 + 10 * span),
        (0, 1, 0),
        1.0 * span,
        "plan",
    )

    # streamlines from a line across the wind upstream, low down
    tracer = StreamTracer(Input=flow, SeedType="Line")
    tracer.Vectors = ["POINTS", "U"]
    tracer.SeedType.Point1 = [x0 - 0.5 * span, y0 - 0.3 * span, 0.3 * z1]
    tracer.SeedType.Point2 = [x0 - 0.5 * span, y1 + 0.3 * span, 0.3 * z1]
    tracer.SeedType.Resolution = 60
    tracer.MaximumStreamlineLength = 6 * span
    tubes = Tube(Input=tracer, Radius=0.004 * span)
    view = new_view(middle, (x0 - 1.0 * span, y0 - 1.6 * span, z1 + 1.4 * span))
    d = Show(tubes, view)
    colour(d, view, "U", "POINTS", "wind speed, m/s", "Turbo", speed_range)
    d.LookupTable.VectorMode = "Magnitude"
    b = Show(building, view)
    b.DiffuseColor = b.AmbientColor = [0.7, 0.7, 0.7]
    b.Opacity = 0.6
    b.ColorArrayName = ["POINTS", ""]
    view.ResetCamera(False)
    view.GetActiveCamera().Dolly(2.0)  # the building, not the whole wake
    Render(view)
    SaveScreenshot(f"{args.prefix}_streamlines.png", view, ImageResolution=SIZE)


if __name__ == "__main__":
    main()
