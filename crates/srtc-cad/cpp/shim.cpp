// OCCT shim for srtc-cad. Keep this surface minimal (read / heal / mesh /
// diagnostics / test-shape writer) — see docs/STEP_IMPORT_PLAN.md §2.

#include "srtc-cad/src/ffi.rs.h"
#include "cpp/shim.h"

#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRep_Builder.hxx>
#include <BRepGProp.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <IFSelect_ReturnStatus.hxx>
#include <IGESControl_Reader.hxx>
#include <IGESControl_Writer.hxx>
#include <IGESData_GlobalSection.hxx>
#include <IGESData_IGESModel.hxx>
#include <Message.hxx>
#include <Message_Messenger.hxx>
#include <Message_PrinterOStream.hxx>
#include <Poly_Triangulation.hxx>
#include <STEPControl_Reader.hxx>
#include <STEPControl_Writer.hxx>
#include <ShapeFix_Shape.hxx>
#include <ShapeFix_Solid.hxx>
#include <Standard_Failure.hxx>
#include <Standard_Version.hxx>
#include <TCollection_HAsciiString.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>

#include <cmath>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace srtc_cad {
namespace {

[[noreturn]] void fail(const std::string &msg) { throw std::runtime_error(msg); }

// Drop OCCT's default stdout printer (transfer statistics etc.) so the CLI
// emits only its own output; diagnostics we care about flow through RawPart
// warnings instead.
void silence_occt_messenger() {
    static const bool once = [] {
        Message::DefaultMessenger()->RemovePrinters(
            STANDARD_TYPE(Message_PrinterOStream));
        return true;
    }();
    (void)once;
}

std::string to_std(rust::Str s) { return std::string(s.data(), s.size()); }

// Sew free faces together, then run the general ShapeFix ladder. Returns the
// input unchanged if either step produces a null shape.
TopoDS_Shape heal_shape(const TopoDS_Shape &shape, double sew_tol_mm) {
    BRepBuilderAPI_Sewing sewing(sew_tol_mm);
    sewing.Add(shape);
    sewing.Perform();
    TopoDS_Shape sewed = sewing.SewedShape();
    if (sewed.IsNull()) {
        sewed = shape;
    }
    Handle(ShapeFix_Shape) fixer = new ShapeFix_Shape(sewed);
    fixer->Perform();
    TopoDS_Shape fixed = fixer->Shape();
    return fixed.IsNull() ? sewed : fixed;
}

int count_subshapes(const TopoDS_Shape &shape, TopAbs_ShapeEnum kind) {
    int n = 0;
    for (TopExp_Explorer ex(shape, kind); ex.More(); ex.Next()) {
        ++n;
    }
    return n;
}

// Promote free closed shells to solids (surfaces-only exports sew into closed
// shells that OCCT never turns into TopoDS_Solid on its own — without a solid
// the mesher still works but orientation/volume semantics degrade). Existing
// solids and open shells pass through unchanged. Sets `n_promoted`.
TopoDS_Shape promote_shells_to_solids(const TopoDS_Shape &shape, int &n_promoted) {
    n_promoted = 0;
    BRep_Builder builder;
    TopoDS_Compound out;
    builder.MakeCompound(out);
    for (TopExp_Explorer ex(shape, TopAbs_SOLID); ex.More(); ex.Next()) {
        builder.Add(out, ex.Current());
    }
    for (TopExp_Explorer ex(shape, TopAbs_SHELL, TopAbs_SOLID); ex.More(); ex.Next()) {
        const TopoDS_Shell &shell = TopoDS::Shell(ex.Current());
        if (shell.Closed()) {
            try {
                ShapeFix_Solid fix;
                TopoDS_Solid solid = fix.SolidFromShell(shell);
                if (!solid.IsNull()) {
                    builder.Add(out, solid);
                    ++n_promoted;
                    continue;
                }
            } catch (...) {
            }
        }
        builder.Add(out, shell);
    }
    for (TopExp_Explorer ex(shape, TopAbs_FACE, TopAbs_SHELL); ex.More(); ex.Next()) {
        builder.Add(out, ex.Current());
    }
    return n_promoted > 0 ? TopoDS_Shape(out) : shape;
}

double shape_volume_mm3(const TopoDS_Shape &shape) {
    try {
        GProp_GProps props;
        BRepGProp::VolumeProperties(shape, props);
        return props.Mass();
    } catch (...) {
        return -1.0;
    }
}

double shape_area_mm2(const TopoDS_Shape &shape) {
    try {
        GProp_GProps props;
        BRepGProp::SurfaceProperties(shape, props);
        return props.Mass();
    } catch (...) {
        return -1.0;
    }
}

// Append every face triangulation to the part, transformed into part space.
// Nodes are duplicated per face; welding happens on the Rust side.
void extract_mesh(const TopoDS_Shape &shape, RawPart &part) {
    for (TopExp_Explorer ex(shape, TopAbs_FACE); ex.More(); ex.Next()) {
        const TopoDS_Face &face = TopoDS::Face(ex.Current());
        part.n_faces += 1;

        TopLoc_Location loc;
        Handle(Poly_Triangulation) tri = BRep_Tool::Triangulation(face, loc);
        if (tri.IsNull()) {
            continue;
        }
        part.n_faces_meshed += 1;

        const gp_Trsf trsf = loc.Transformation();
        const auto base = static_cast<std::uint32_t>(part.vertices_mm.size() / 3);
        for (Standard_Integer i = 1; i <= tri->NbNodes(); ++i) {
            const gp_Pnt p = tri->Node(i).Transformed(trsf);
            part.vertices_mm.push_back(p.X());
            part.vertices_mm.push_back(p.Y());
            part.vertices_mm.push_back(p.Z());
        }
        const bool reversed = (face.Orientation() == TopAbs_REVERSED);
        for (Standard_Integer i = 1; i <= tri->NbTriangles(); ++i) {
            Standard_Integer a = 0, b = 0, c = 0;
            tri->Triangle(i).Get(a, b, c);
            if (reversed) {
                std::swap(b, c);
            }
            part.triangles.push_back(base + static_cast<std::uint32_t>(a) - 1);
            part.triangles.push_back(base + static_cast<std::uint32_t>(b) - 1);
            part.triangles.push_back(base + static_cast<std::uint32_t>(c) - 1);
        }
    }
}

RawPart process_shape(const TopoDS_Shape &input, rust::String name,
                      const ImportParams &p) {
    RawPart part{};
    part.name = std::move(name);

    TopoDS_Shape shape = input;
    part.brep_valid_initial = BRepCheck_Analyzer(shape).IsValid();
    part.brep_valid_final = part.brep_valid_initial;

    // Heal when the b-rep is invalid, when forced, or when a shape with faces
    // carries no solid (surfaces-only exports are "valid" b-reps that would
    // otherwise skip healing entirely and mesh as open surfaces). Sew
    // tolerance escalates ×10 per rung until the goal is met: a solid for
    // solid-less input, validity otherwise. If no rung reaches the goal the
    // first (least-distorting) rung's result is kept.
    const int n_solids_in = count_subshapes(shape, TopAbs_SOLID);
    const int n_faces_in = count_subshapes(shape, TopAbs_FACE);
    const bool needs_heal = !part.brep_valid_initial || p.force_heal ||
                            (n_faces_in > 0 && n_solids_in == 0);
    if (needs_heal) {
        TopoDS_Shape best;
        bool best_valid = false;
        bool have_best = false;
        int best_promoted = 0;
        double used_tol_mm = p.sew_tol_mm;
        for (int rung = 0; rung < 4; ++rung) {
            const double tol_mm = p.sew_tol_mm * std::pow(10.0, rung);
            try {
                TopoDS_Shape healed = heal_shape(shape, tol_mm);
                int promoted = 0;
                healed = promote_shells_to_solids(healed, promoted);
                const bool valid = BRepCheck_Analyzer(healed).IsValid();
                const int solids = count_subshapes(healed, TopAbs_SOLID);
                const bool goal_met =
                    n_solids_in == 0 ? solids > 0 : valid;
                if (!have_best || goal_met) {
                    best = healed;
                    best_valid = valid;
                    have_best = true;
                    best_promoted = promoted;
                    used_tol_mm = tol_mm;
                }
                if (goal_met) {
                    break;
                }
            } catch (const Standard_Failure &e) {
                part.warnings.push_back(rust::String(
                    std::string("healing failed: ") + e.GetMessageString()));
            } catch (const std::exception &e) {
                part.warnings.push_back(
                    rust::String(std::string("healing failed: ") + e.what()));
            }
        }
        if (have_best) {
            shape = best;
            part.healed = true;
            part.brep_valid_final = best_valid;
            if (used_tol_mm > p.sew_tol_mm * 1.001) {
                std::ostringstream w;
                w << "healed at escalated sew tolerance " << used_tol_mm
                  << " mm (base " << p.sew_tol_mm << " mm)";
                part.warnings.push_back(rust::String(w.str()));
            }
            if (best_promoted > 0) {
                std::ostringstream w;
                w << "promoted " << best_promoted
                  << " closed shell(s) to solid(s)";
                part.warnings.push_back(rust::String(w.str()));
            }
        }
    }

    BRepMesh_IncrementalMesh mesher(shape, p.lin_defl_mm,
                                    /*isRelative=*/Standard_False,
                                    p.ang_defl_rad,
                                    p.parallel ? Standard_True : Standard_False);
    (void)mesher;
    extract_mesh(shape, part);

    part.brep_volume_mm3 = shape_volume_mm3(shape);
    part.brep_area_mm2 = shape_area_mm2(shape);
    if (part.n_faces_meshed < part.n_faces) {
        std::ostringstream w;
        w << (part.n_faces - part.n_faces_meshed) << " of " << part.n_faces
          << " faces failed to triangulate";
        part.warnings.push_back(rust::String(w.str()));
    }
    return part;
}

} // namespace

rust::Vec<RawPart> import_step(rust::Str path, ImportParams const &params) {
    silence_occt_messenger();
    const std::string file = to_std(path);

    STEPControl_Reader reader;
    if (reader.ReadFile(file.c_str()) != IFSelect_RetDone) {
        fail("failed to read STEP file: " + file);
    }
    if (reader.NbRootsForTransfer() == 0) {
        fail("STEP file contains no transferable roots: " + file);
    }
    reader.TransferRoots();
    const Standard_Integer n_shapes = reader.NbShapes();
    if (n_shapes == 0) {
        fail("STEP transfer produced no shapes: " + file);
    }

    rust::Vec<RawPart> parts;
    for (Standard_Integer i = 1; i <= n_shapes; ++i) {
        std::ostringstream name;
        name << "root_" << (i - 1);
        std::cerr << "[import] part " << i << "/" << n_shapes << " ("
                  << (100 * i / n_shapes) << "%) " << name.str() << std::endl;
        try {
            parts.push_back(
                process_shape(reader.Shape(i), rust::String(name.str()), params));
        } catch (const Standard_Failure &e) {
            RawPart failed{};
            failed.name = rust::String(name.str());
            failed.warnings.push_back(rust::String(
                std::string("conversion failed: ") + e.GetMessageString()));
            parts.push_back(std::move(failed));
        } catch (const std::exception &e) {
            RawPart failed{};
            failed.name = rust::String(name.str());
            failed.warnings.push_back(
                rust::String(std::string("conversion failed: ") + e.what()));
            parts.push_back(std::move(failed));
        }
    }
    return parts;
}

namespace {

// The shapes the test writers know, by name.
TopoDS_Shape make_test_shape(const std::string &k) {
    TopoDS_Shape shape;
    if (k == "box") {
        // 10 x 20 x 30 mm; volume 6000 mm^3 = 6 cm^3.
        shape = BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape();
    } else if (k == "cylinder") {
        // r = 5 mm, h = 20 mm; volume = 500*pi mm^3.
        shape = BRepPrimAPI_MakeCylinder(5.0, 20.0).Shape();
    } else if (k == "open-box") {
        // A box shell with one face removed: meshes fine but can never be
        // watertight — exercises the "degraded" outcome downstream.
        const TopoDS_Shape box = BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape();
        BRepBuilderAPI_Sewing sewing(1.0e-6);
        bool skipped_one = false;
        for (TopExp_Explorer ex(box, TopAbs_FACE); ex.More(); ex.Next()) {
            if (!skipped_one) {
                skipped_one = true;
                continue;
            }
            sewing.Add(ex.Current());
        }
        sewing.Perform();
        shape = sewing.SewedShape();
        if (shape.IsNull()) {
            fail("open-box construction failed");
        }
    } else if (k == "two-boxes") {
        // Two separate bodies in one file: the 10 x 20 x 30 mm box and a
        // 5 mm cube 50 mm away along x. 6000 + 125 mm^3.
        BRep_Builder builder;
        TopoDS_Compound both;
        builder.MakeCompound(both);
        builder.Add(both, BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape());
        builder.Add(both,
                    BRepPrimAPI_MakeBox(gp_Pnt(50.0, 0.0, 0.0), 5.0, 5.0, 5.0).Shape());
        shape = both;
    } else {
        fail("unknown test shape kind: " + k);
    }
    return shape;
}

// Convert each body to a part, reporting progress; a body that throws becomes a
// part with no mesh and the reason in its warnings.
rust::Vec<RawPart> process_bodies(const std::vector<TopoDS_Shape> &bodies,
                                  const std::string &prefix,
                                  const ImportParams &params) {
    rust::Vec<RawPart> parts;
    const Standard_Integer n = static_cast<Standard_Integer>(bodies.size());
    for (Standard_Integer i = 1; i <= n; ++i) {
        std::ostringstream name;
        name << prefix << (i - 1);
        std::cerr << "[import] part " << i << "/" << n << " (" << (100 * i / n)
                  << "%) " << name.str() << std::endl;
        try {
            parts.push_back(
                process_shape(bodies[i - 1], rust::String(name.str()), params));
        } catch (const Standard_Failure &e) {
            RawPart failed{};
            failed.name = rust::String(name.str());
            failed.warnings.push_back(rust::String(
                std::string("conversion failed: ") + e.GetMessageString()));
            parts.push_back(std::move(failed));
        } catch (const std::exception &e) {
            RawPart failed{};
            failed.name = rust::String(name.str());
            failed.warnings.push_back(
                rust::String(std::string("conversion failed: ") + e.what()));
            parts.push_back(std::move(failed));
        }
    }
    return parts;
}

} // namespace

// An IGES file is a flat list of entities with no part structure: either
// manifold solids (entity 186, rare) or, far more often, loose trimmed surfaces
// (144) that only become a body once sewn. Each solid is one part. The remaining
// faces are sewn at the base tolerance and every connected shell that results is
// one part, healed and promoted to a solid by `process_shape` like a
// surfaces-only STEP export. Faces that join nothing at that tolerance go
// together into one last part, where `process_shape`'s tolerance ladder gets a
// further try at them.
rust::Vec<RawPart> import_iges(rust::Str path, ImportParams const &params) {
    silence_occt_messenger();
    const std::string file = to_std(path);

    IGESControl_Reader reader;
    if (reader.ReadFile(file.c_str()) != IFSelect_RetDone) {
        fail("failed to read IGES file: " + file);
    }
    reader.TransferRoots();
    const TopoDS_Shape all = reader.OneShape();
    if (all.IsNull() || count_subshapes(all, TopAbs_FACE) == 0) {
        fail("IGES file holds no surfaces or solids: " + file);
    }

    std::vector<TopoDS_Shape> bodies;
    for (TopExp_Explorer ex(all, TopAbs_SOLID); ex.More(); ex.Next()) {
        bodies.push_back(ex.Current());
    }

    BRep_Builder builder;
    TopoDS_Compound loose;
    builder.MakeCompound(loose);
    int n_loose = 0;
    for (TopExp_Explorer ex(all, TopAbs_FACE, TopAbs_SOLID); ex.More(); ex.Next()) {
        builder.Add(loose, ex.Current());
        ++n_loose;
    }
    if (n_loose > 0) {
        BRepBuilderAPI_Sewing sewing(params.sew_tol_mm);
        sewing.Add(loose);
        sewing.Perform();
        TopoDS_Shape sewed = sewing.SewedShape();
        if (sewed.IsNull()) {
            sewed = loose;
        }
        for (TopExp_Explorer ex(sewed, TopAbs_SHELL); ex.More(); ex.Next()) {
            bodies.push_back(ex.Current());
        }
        TopoDS_Compound rest;
        builder.MakeCompound(rest);
        int n_rest = 0;
        for (TopExp_Explorer ex(sewed, TopAbs_FACE, TopAbs_SHELL); ex.More(); ex.Next()) {
            builder.Add(rest, ex.Current());
            ++n_rest;
        }
        if (n_rest > 0) {
            bodies.push_back(rest);
        }
    }
    return process_bodies(bodies, "body_", params);
}

void write_test_step(rust::Str path, rust::Str kind) {
    silence_occt_messenger();
    const std::string file = to_std(path);
    const std::string k = to_std(kind);
    const TopoDS_Shape shape = make_test_shape(k);

    STEPControl_Writer writer;
    if (writer.Transfer(shape, STEPControl_AsIs) != IFSelect_RetDone) {
        fail("STEP transfer failed for test shape: " + k);
    }
    if (writer.Write(file.c_str()) != IFSelect_RetDone) {
        fail("STEP write failed: " + file);
    }
}

// The same test shapes as IGES. `brep` writes manifold solids (entity 186);
// without it the shape goes out as loose trimmed surfaces (144), which is what
// most CAD systems export and what exercises the sewing path.
void write_test_iges(rust::Str path, rust::Str kind, bool brep) {
    silence_occt_messenger();
    const std::string file = to_std(path);
    const std::string k = to_std(kind);
    const TopoDS_Shape shape = make_test_shape(k);

    IGESControl_Writer writer("MM", brep ? 1 : 0);
    if (!writer.AddShape(shape)) {
        fail("IGES transfer failed for test shape: " + k);
    }
    // OCCT stamps the header with the login name of whoever ran it; a generated
    // example should not carry one.
    IGESData_GlobalSection header = writer.Model()->GlobalSection();
    header.SetAuthorName(new TCollection_HAsciiString("srtc-cad"));
    writer.Model()->SetGlobalSection(header);
    writer.ComputeModel();
    if (!writer.Write(file.c_str())) {
        fail("IGES write failed: " + file);
    }
}

void write_primitive_step(rust::Str path, rust::Str kind, double outer_mm,
                          double thickness_mm) {
    silence_occt_messenger();
    const std::string file = to_std(path);
    const std::string k = to_std(kind);
    if (outer_mm <= 0.0) {
        fail("write_primitive_step: outer size must be positive");
    }

    // Solid primitive of a given size, centered at the origin.
    auto make_solid = [&](double size) -> TopoDS_Shape {
        if (k == "sphere") {
            return BRepPrimAPI_MakeSphere(size).Shape();
        }
        if (k == "cube") {
            return BRepPrimAPI_MakeBox(gp_Pnt(-size, -size, -size), 2.0 * size,
                                       2.0 * size, 2.0 * size)
                .Shape();
        }
        fail("write_primitive_step: unknown kind '" + k + "' (want sphere|cube)");
    };

    TopoDS_Shape shape = make_solid(outer_mm);
    if (thickness_mm > 0.0) {
        const double inner = outer_mm - thickness_mm;
        if (inner <= 0.0) {
            fail("write_primitive_step: thickness must be < outer size");
        }
        shape = BRepAlgoAPI_Cut(shape, make_solid(inner)).Shape();
        if (shape.IsNull()) {
            fail("write_primitive_step: shell cut produced a null shape");
        }
    }

    STEPControl_Writer writer;
    if (writer.Transfer(shape, STEPControl_AsIs) != IFSelect_RetDone) {
        fail("STEP transfer failed for primitive: " + k);
    }
    if (writer.Write(file.c_str()) != IFSelect_RetDone) {
        fail("STEP write failed: " + file);
    }
}

rust::String occt_version() { return rust::String(OCC_VERSION_COMPLETE); }

} // namespace srtc_cad
