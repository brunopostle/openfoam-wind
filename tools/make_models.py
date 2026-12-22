"""Write test models for the wind toolchain as IFC4 structural analysis models.

    python3 tools/make_models.py box out/box.ifc
    python3 tools/make_models.py shed out/shed.ifc

box:  a closed concrete box, d = 10 m along x, b = 20 m along y, h = 10 m:
      four walls and a roof, 0.2 m shells, their feet held (all six).
      For the EN 1991-1-4 external pressure coefficients of walls and flat
      roofs (h/d = 1, e = min(b, 2h) = 20 m).
shed: a steel frame 12 x 8 x 5 m, columns at the corners held at their feet,
      eaves beams, and its four walls and roof as load-transfer surfaces
      (USERDEFINED, LOAD_TRANSFER) bearing on the columns and the beams: the
      wall cladding spans between them, as on rails, and its foot bears on
      nothing (a supported edge with no member along it is E-LOD-014).
"""

import sys

import ifcopenshell
import ifcopenshell.guid


class Writer:
    def __init__(self, name):
        self.f = ifcopenshell.file(schema="IFC4")
        c = self.f.create_entity
        self.c = c
        self.up = c("IfcDirection", (0.0, 0.0, 1.0))
        axes = c(
            "IfcAxis2Placement3D",
            c("IfcCartesianPoint", (0.0, 0.0, 0.0)),
            self.up,
            c("IfcDirection", (1.0, 0.0, 0.0)),
        )
        self.placement = c("IfcLocalPlacement", None, axes)
        units = c(
            "IfcUnitAssignment",
            [
                c("IfcSIUnit", None, "LENGTHUNIT", None, "METRE"),
                c("IfcSIUnit", None, "MASSUNIT", "KILO", "GRAM"),
                c("IfcSIUnit", None, "FORCEUNIT", None, "NEWTON"),
                c("IfcSIUnit", None, "PRESSUREUNIT", None, "PASCAL"),
            ],
        )
        self.context = c(
            "IfcGeometricRepresentationContext", None, "Model", 3, 1e-5, axes, None
        )
        project = c(
            "IfcProject", self.guid(), None, name, None, None, None, None,
            [self.context], units,
        )
        self.model = c(
            "IfcStructuralAnalysisModel", self.guid(), None, name, None, None,
            "LOADING_3D", axes, None, None, self.placement,
        )
        c("IfcRelDeclares", self.guid(), None, None, None, project, [self.model])
        self.products = []

    @staticmethod
    def guid():
        return ifcopenshell.guid.new()

    def material(self, name, e, nu, density):
        c = self.c
        m = c("IfcMaterial", name, None, None)

        def prop(n, kind, v):
            return c("IfcPropertySingleValue", n, None, c(kind, v), None)

        c("IfcMaterialProperties", "Pset_MaterialMechanical", None, [
            prop("YoungModulus", "IfcModulusOfElasticityMeasure", e),
            prop("PoissonRatio", "IfcPositiveRatioMeasure", nu),
        ], m)
        c("IfcMaterialProperties", "Pset_MaterialCommon", None, [
            prop("MassDensity", "IfcMassDensityMeasure", density),
        ], m)
        return m

    def vertex(self, p):
        return self.c("IfcVertexPoint", self.c("IfcCartesianPoint", tuple(map(float, p))))

    def shape(self, kind, item):
        t = self.c("IfcTopologyRepresentation", self.context, "Reference", kind, [item])
        return self.c("IfcProductDefinitionShape", None, None, [t])

    def associate(self, products, material):
        self.c("IfcRelAssociatesMaterial", self.guid(), None, None, None, products, material)

    def connect(self, member, connection):
        self.c(
            "IfcRelConnectsStructuralMember", self.guid(), None, None, None,
            member, connection, None, None, None, None,
        )

    def surface(self, name, corners, normal, x_axis, thickness=None, material=None,
                load_transfer=False):
        """A planar surface member through corners (3D), its plane at corners[0]."""
        c = self.c
        vs = [self.vertex(p) for p in corners]
        loop = c("IfcEdgeLoop", [
            c("IfcOrientedEdge", None, None, c("IfcEdge", vs[i], vs[(i + 1) % len(vs)]), True)
            for i in range(len(vs))
        ])
        plane = c("IfcPlane", c(
            "IfcAxis2Placement3D",
            c("IfcCartesianPoint", tuple(map(float, corners[0]))),
            c("IfcDirection", tuple(map(float, normal))),
            c("IfcDirection", tuple(map(float, x_axis))),
        ))
        face = c("IfcFaceSurface", [c("IfcFaceBound", loop, True)], plane, True)
        member = c(
            "IfcStructuralSurfaceMember", self.guid(), None, name, None,
            "LOAD_TRANSFER" if load_transfer else None, self.placement,
            self.shape("Face", face), "USERDEFINED" if load_transfer else "SHELL",
            thickness,
        )
        if material:
            self.associate([member], material)
        self.products.append(member)
        return member

    def curve_member(self, name, a, b, profile_set):
        member = self.c(
            "IfcStructuralCurveMember", self.guid(), None, name, None, None,
            self.placement, self.shape("Edge", self.c("IfcEdge", self.vertex(a), self.vertex(b))),
            "RIGID_JOINED_MEMBER",
            self.c("IfcDirection", (0.0, 0.0, 1.0) if a[:2] != b[:2] else (1.0, 0.0, 0.0)),
        )
        self.associate([member], profile_set)
        self.products.append(member)
        return member

    def held(self, kind, flags):
        return self.c(kind, None, *[self.c("IfcBoolean", f) for f in flags])

    def edge(self, name, a, b, members, held=False):
        connection = self.c(
            "IfcStructuralCurveConnection", self.guid(), None, name, None, None,
            self.placement, self.shape("Edge", self.c("IfcEdge", self.vertex(a), self.vertex(b))),
            self.held("IfcBoundaryEdgeCondition", [True] * 6) if held else None,
            self.up,
        )
        for m in members:
            self.connect(m, connection)
        self.products.append(connection)
        return connection

    def point(self, name, p, members, held=False):
        connection = self.c(
            "IfcStructuralPointConnection", self.guid(), None, name, None, None,
            self.placement, self.shape("Vertex", self.vertex(p)),
            self.held("IfcBoundaryNodeCondition", [True] * 6) if held else None, None,
        )
        for m in members:
            self.connect(m, connection)
        self.products.append(connection)
        return connection

    def write(self, path):
        self.c("IfcRelAssignsToGroup", self.guid(), None, None, None, self.products, None, self.model)
        self.f.write(path)


def box(path, d=10.0, b=20.0, h=10.0):
    w = Writer("Box")
    concrete = w.material("Concrete", 3.0e10, 0.2, 2500.0)
    corners = [(0, 0), (d, 0), (d, b), (0, b)]
    walls = []
    for i, name in enumerate(("South", "East", "North", "West")):
        (ax, ay), (bx, by) = corners[i], corners[(i + 1) % 4]
        along = ((bx - ax) / max(abs(bx - ax), abs(by - ay)), (by - ay) / max(abs(bx - ax), abs(by - ay)))
        outward = (along[1], -along[0], 0.0)
        walls.append(w.surface(
            f"Wall {name}", [(ax, ay, 0), (bx, by, 0), (bx, by, h), (ax, ay, h)],
            outward, (*along, 0.0), 0.2, concrete,
        ))
        w.edge(f"Foot {name}", (ax, ay, 0), (bx, by, 0), [walls[-1]], held=True)
    roof = w.surface("Roof", [(x, y, h) for x, y in corners], (0, 0, 1), (1, 0, 0), 0.2, concrete)
    for i, wall in enumerate(walls):
        (ax, ay), (bx, by) = corners[i], corners[(i + 1) % 4]
        w.edge(f"Eaves {i}", (ax, ay, h), (bx, by, h), [wall, roof])
        w.edge(f"Corner {i}", (bx, by, 0), (bx, by, h), [wall, walls[(i + 1) % 4]])
    w.write(path)


def shed(path, length=12.0, width=8.0, h=5.0):
    w = Writer("Shed")
    steel = w.material("Steel", 2.1e11, 0.3, 7850.0)
    c = w.c

    def profiles(name, bw, dp):
        profile = c("IfcRectangleProfileDef", "AREA", name, None, bw, dp)
        return c("IfcMaterialProfileSet", None, None,
                 [c("IfcMaterialProfile", name, None, steel, profile, None, None)], None)

    column_set, beam_set = profiles("Column", 0.3, 0.3), profiles("Beam", 0.2, 0.5)
    corners = [(0, 0), (length, 0), (length, width), (0, width)]
    columns = []
    for i, (x, y) in enumerate(corners):
        column = w.curve_member(f"Column {i}", (x, y, 0), (x, y, h), column_set)
        w.point(f"Base {i}", (x, y, 0), [column], held=True)
        columns.append(column)
    beams = []
    for i in range(4):
        (ax, ay), (bx, by) = corners[i], corners[(i + 1) % 4]
        beams.append(w.curve_member(f"Eaves beam {i}", (ax, ay, h), (bx, by, h), beam_set))
    for i, (x, y) in enumerate(corners):
        w.point(f"Knee {i}", (x, y, h), [columns[i], beams[i], beams[i - 1]])

    roof = w.surface("Roof cladding", [(x, y, h) for x, y in corners], (0, 0, 1), (1, 0, 0),
                     load_transfer=True)
    walls = []
    for i, name in enumerate(("South", "East", "North", "West")):
        (ax, ay), (bx, by) = corners[i], corners[(i + 1) % 4]
        span = max(abs(bx - ax), abs(by - ay))
        along = ((bx - ax) / span, (by - ay) / span)
        walls.append(w.surface(
            f"Wall cladding {name}", [(ax, ay, 0), (bx, by, 0), (bx, by, h), (ax, ay, h)],
            (along[1], -along[0], 0.0), (*along, 0.0), load_transfer=True,
        ))
        w.edge(f"Eaves {name}", (ax, ay, h), (bx, by, h), [beams[i], walls[-1], roof])
    for i, (x, y) in enumerate(corners):
        w.edge(f"Corner {i}", (x, y, 0), (x, y, h), [columns[i], walls[i], walls[i - 1]])
    w.write(path)


if __name__ == "__main__":
    {"box": box, "shed": shed}[sys.argv[1]](sys.argv[2])
