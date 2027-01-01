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
#include <IGESBasic_SingularSubfigure.hxx>
#include <IGESBasic_SubfigureDef.hxx>
#include <BRepToIGES_BREntity.hxx>
#include <IGESData_HArray1OfIGESEntity.hxx>
#include <IGESGeom_TransformationMatrix.hxx>
#include <TColStd_HArray2OfReal.hxx>
#include <IGESControl_Writer.hxx>
#include <IGESData_IGESEntity.hxx>
#include <TopoDS_Iterator.hxx>
#include <Transfer_TransientProcess.hxx>
#include <TransferBRep.hxx>
#include <XSControl_TransferReader.hxx>
#include <XSControl_WorkSession.hxx>
#include <gp_Trsf.hxx>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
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
                                  const std::vector<std::string> &names,
                                  const ImportParams &params) {
    rust::Vec<RawPart> parts;
    const Standard_Integer n = static_cast<Standard_Integer>(bodies.size());
    for (Standard_Integer i = 1; i <= n; ++i) {
        std::ostringstream name;
        name << names[i - 1];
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

// ── IGES ────────────────────────────────────────────────────────────────────
//
// An IGES file holds manifold solids (entity 186, rare) or, far more often,
// loose trimmed surfaces (144) that only become a body once sewn. Its assembly
// structure, when it has one, is subfigures: a definition (308) lists entities,
// and each instance (408) places one definition. OCCT transfers a definition
// once and gives every instance the same shape under a different location, so
// the structure survives as COMPOUNDS THAT SHARE A TShape. That is what this
// reads back: each distinct compound is one tree level, defined once.
//
// Within one level each solid is a body; its remaining faces are sewn at the
// base tolerance and every connected shell is a body, healed and promoted to a
// solid by `process_shape` like a surfaces-only STEP export. Faces that join
// nothing go together into one last body.
namespace {

struct IgesChild {
    int def;
    gp_Trsf placement;
};

struct IgesDef {
    std::string name;
    std::vector<int> bodies; // indices into the global body list
    std::vector<IgesChild> children;
};

struct IgesScene {
    std::vector<IgesDef> defs;
    std::map<const TopoDS_TShape *, int> by_tshape;
    std::vector<TopoDS_Shape> bodies;
    std::vector<std::string> body_names;
    std::map<const TopoDS_TShape *, std::string> names;
    std::map<std::string, int> name_uses;
    double sew_tol_mm = 1.0e-3;
};

std::string trimmed(const Handle(TCollection_HAsciiString) &s) {
    if (s.IsNull()) {
        return {};
    }
    std::string out(s->ToCString());
    const auto a = out.find_first_not_of(" \t");
    const auto b = out.find_last_not_of(" \t");
    return a == std::string::npos ? std::string() : out.substr(a, b - a + 1);
}

// The subfigure name behind a transferred compound, or "" when it has none.
std::string iges_name(const IgesScene &scene, const TopoDS_Shape &shape) {
    const auto found = scene.names.find(shape.TShape().get());
    return found == scene.names.end() ? std::string() : found->second;
}

// Map each subfigure's transferred shape to the name its definition carries.
void iges_collect_names(IgesScene &scene, IGESControl_Reader &reader) {
    if (reader.WS().IsNull() || reader.WS()->TransferReader().IsNull()) {
        return;
    }
    Handle(Transfer_TransientProcess) tp = reader.WS()->TransferReader()->TransientProcess();
    Handle(IGESData_IGESModel) model = reader.IGESModel();
    if (tp.IsNull() || model.IsNull()) {
        return;
    }
    for (Standard_Integer i = 1; i <= model->NbEntities(); ++i) {
        Handle(IGESData_IGESEntity) ent = model->Entity(i);
        Handle(IGESBasic_SubfigureDef) def = Handle(IGESBasic_SubfigureDef)::DownCast(ent);
        if (def.IsNull()) {
            Handle(IGESBasic_SingularSubfigure) inst =
                Handle(IGESBasic_SingularSubfigure)::DownCast(ent);
            if (inst.IsNull()) {
                continue;
            }
            def = inst->Subfigure();
        }
        if (def.IsNull()) {
            continue;
        }
        const std::string name = trimmed(def->Name());
        if (name.empty()) {
            continue;
        }
        try {
            const TopoDS_Shape result = TransferBRep::ShapeResult(tp, ent);
            if (!result.IsNull()) {
                scene.names.emplace(result.TShape().get(), name);
            }
        } catch (const Standard_Failure &) {
        }
    }
}

// `hint` names the bodies of an unnamed level that will be folded into a named
// parent, so a part is called after the subfigure it belongs to.
int iges_define(IgesScene &scene, const TopoDS_Shape &compound, const std::string &hint) {
    const TopoDS_TShape *key = compound.TShape().get();
    const auto found = scene.by_tshape.find(key);
    if (found != scene.by_tshape.end()) {
        return found->second;
    }
    const int index = static_cast<int>(scene.defs.size());
    scene.by_tshape.emplace(key, index);
    scene.defs.emplace_back();
    scene.defs[index].name = iges_name(scene, compound);

    BRep_Builder builder;
    TopoDS_Compound loose;
    builder.MakeCompound(loose);
    int n_loose = 0;
    std::vector<TopoDS_Shape> local;
    // Children in this level's own frame: locations are NOT accumulated.
    for (TopoDS_Iterator it(compound, Standard_True, Standard_False); it.More(); it.Next()) {
        const TopoDS_Shape &child = it.Value();
        if (child.ShapeType() == TopAbs_COMPOUND) {
            if (count_subshapes(child, TopAbs_FACE) == 0) {
                continue; // curves, points, annotation
            }
            const gp_Trsf placement = child.Location().Transformation();
            const std::string own = scene.defs[index].name.empty() ? hint : scene.defs[index].name;
            const int sub = iges_define(scene, child.Located(TopLoc_Location()),
                                        placement.Form() == gp_Identity ? own : std::string());
            scene.defs[index].children.push_back({sub, placement});
        } else if (child.ShapeType() == TopAbs_SOLID || child.ShapeType() == TopAbs_COMPSOLID) {
            local.push_back(child);
        } else {
            for (TopExp_Explorer ex(child, TopAbs_FACE); ex.More(); ex.Next()) {
                builder.Add(loose, ex.Current());
                ++n_loose;
            }
        }
    }
    if (n_loose > 0) {
        BRepBuilderAPI_Sewing sewing(scene.sew_tol_mm);
        sewing.Add(loose);
        sewing.Perform();
        TopoDS_Shape sewed = sewing.SewedShape();
        if (sewed.IsNull()) {
            sewed = loose;
        }
        for (TopExp_Explorer ex(sewed, TopAbs_SHELL); ex.More(); ex.Next()) {
            local.push_back(ex.Current());
        }
        TopoDS_Compound rest;
        builder.MakeCompound(rest);
        int n_rest = 0;
        for (TopExp_Explorer ex(sewed, TopAbs_FACE, TopAbs_SHELL); ex.More(); ex.Next()) {
            builder.Add(rest, ex.Current());
            ++n_rest;
        }
        if (n_rest > 0) {
            local.push_back(rest);
        }
    }
    const std::string base = scene.defs[index].name.empty() ? hint : scene.defs[index].name;
    for (std::size_t k = 0; k < local.size(); ++k) {
        std::string body = base.empty() ? "body_" + std::to_string(scene.bodies.size()) : base;
        // Part names are what scripts select by: keep them distinct.
        const int seen = scene.name_uses[body]++;
        if (seen > 0) {
            body += "_" + std::to_string(seen + 1);
        }
        scene.defs[index].bodies.push_back(static_cast<int>(scene.bodies.size()));
        scene.bodies.push_back(local[k]);
        scene.body_names.push_back(body);
    }
    return index;
}

void push_trsf(rust::Vec<double> &out, const gp_Trsf &t) {
    for (Standard_Integer r = 1; r <= 3; ++r) {
        for (Standard_Integer c = 1; c <= 4; ++c) {
            out.push_back(t.Value(r, c));
        }
    }
}

struct IgesLevel {
    std::string name;
    gp_Trsf placement;
};

void iges_place(const IgesScene &scene, int def, const gp_Trsf &world,
                std::vector<IgesLevel> &chain, rust::Vec<RawInstance> &out) {
    const IgesDef &d = scene.defs[def];
    for (int body : d.bodies) {
        RawInstance inst{};
        inst.prototype = static_cast<std::uint32_t>(body);
        std::string path;
        for (const IgesLevel &level : chain) {
            path += level.name + "/";
            inst.level_names.push_back(rust::String(level.name));
            push_trsf(inst.level_transforms_mm, level.placement);
        }
        inst.level_names.push_back(rust::String(scene.body_names[body]));
        push_trsf(inst.level_transforms_mm, gp_Trsf());
        inst.path = rust::String(path + scene.body_names[body]);
        push_trsf(inst.transform_mm, world);
        out.push_back(std::move(inst));
    }
    for (const IgesChild &child : d.children) {
        std::string name = scene.defs[child.def].name;
        // An unnamed level placed where its parent is adds nothing to the tree
        // (writers wrap each body's faces in such a group): fold it away.
        if (name.empty() && child.placement.Form() == gp_Identity) {
            iges_place(scene, child.def, world, chain, out);
            continue;
        }
        if (name.empty()) {
            name = "group_" + std::to_string(child.def);
        }
        chain.push_back({name, child.placement});
        iges_place(scene, child.def, world * child.placement, chain, out);
        chain.pop_back();
    }
}

} // namespace

RawScene import_iges(rust::Str path, ImportParams const &params) {
    silence_occt_messenger();
    const std::string file = to_std(path);

    IGESControl_Reader reader;
    if (reader.ReadFile(file.c_str()) != IFSelect_RetDone) {
        fail("failed to read IGES file: " + file);
    }
    reader.TransferRoots();
    TopoDS_Shape all = reader.OneShape();
    if (all.IsNull() || count_subshapes(all, TopAbs_FACE) == 0) {
        fail("IGES file holds no surfaces or solids: " + file);
    }
    if (all.ShapeType() != TopAbs_COMPOUND || !all.Location().IsIdentity()) {
        BRep_Builder builder;
        TopoDS_Compound wrap;
        builder.MakeCompound(wrap);
        builder.Add(wrap, all);
        all = wrap;
    }

    IgesScene scene;
    scene.sew_tol_mm = params.sew_tol_mm;
    iges_collect_names(scene, reader);
    const int root = iges_define(scene, all, std::string());

    RawScene out{};
    out.parts = process_bodies(scene.bodies, scene.body_names, params);
    std::vector<IgesLevel> chain;
    iges_place(scene, root, gp_Trsf(), chain, out.instances);
    // A file with no sub-assemblies stays a flat list of parts, each placed
    // once as drawn: every placement is then a bare part under the root.
    bool flat = true;
    for (const RawInstance &inst : out.instances) {
        flat = flat && inst.level_names.size() == 1;
    }
    if (flat) {
        out.instances.clear();
    }
    return out;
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

    IGESControl_Writer writer("MM", brep ? 1 : 0);
    if (k == "subfigures") {
        // An assembly as CAD systems write one: a subfigure definition (308)
        // per part, placed by instances (408). "bracket" holds a 10x20x30 box
        // and two placements of "pin" (a 5 mm cube); the file places "bracket"
        // twice, the second turned 90 degrees about z and moved.
        BRepToIGES_BREntity transfer;
        transfer.SetModel(writer.Model());
        transfer.SetTransferProcess(writer.TransferProcess());
        const auto define = [](const char *name,
                               std::vector<Handle(IGESData_IGESEntity)> members) {
            Handle(IGESData_HArray1OfIGESEntity) list = new IGESData_HArray1OfIGESEntity(
                1, static_cast<Standard_Integer>(members.size()));
            for (std::size_t i = 0; i < members.size(); ++i) {
                list->SetValue(static_cast<Standard_Integer>(i + 1), members[i]);
            }
            Handle(IGESBasic_SubfigureDef) def = new IGESBasic_SubfigureDef;
            def->Init(0, new TCollection_HAsciiString(name), list);
            return def;
        };
        const auto place = [](const Handle(IGESBasic_SubfigureDef) &def, gp_XYZ at) {
            Handle(IGESBasic_SingularSubfigure) inst = new IGESBasic_SingularSubfigure;
            inst->Init(def, at, Standard_False, 1.0);
            return inst;
        };
        Handle(IGESBasic_SubfigureDef) pin = define(
            "pin", {transfer.TransferShape(BRepPrimAPI_MakeBox(5.0, 5.0, 5.0).Shape())});
        Handle(IGESBasic_SubfigureDef) bracket = define(
            "bracket",
            {transfer.TransferShape(BRepPrimAPI_MakeBox(10.0, 20.0, 30.0).Shape()),
             place(pin, gp_XYZ(20.0, 0.0, 0.0)), place(pin, gp_XYZ(20.0, 10.0, 0.0))});
        Handle(IGESBasic_SingularSubfigure) first = place(bracket, gp_XYZ(0.0, 0.0, 0.0));
        Handle(IGESBasic_SingularSubfigure) second = place(bracket, gp_XYZ(0.0, 0.0, 0.0));
        // x' = -y + 100, y' = x, z' = z + 7.
        Handle(TColStd_HArray2OfReal) m = new TColStd_HArray2OfReal(1, 3, 1, 4, 0.0);
        m->SetValue(1, 2, -1.0);
        m->SetValue(2, 1, 1.0);
        m->SetValue(3, 3, 1.0);
        m->SetValue(1, 4, 100.0);
        m->SetValue(3, 4, 7.0);
        Handle(IGESGeom_TransformationMatrix) turn = new IGESGeom_TransformationMatrix;
        turn->Init(m);
        second->InitTransf(turn);
        if (!writer.AddEntity(first) || !writer.AddEntity(second)) {
            fail("IGES transfer failed for test shape: " + k);
        }
    } else if (!writer.AddShape(make_test_shape(k))) {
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

void flush_and_exit(int code) {
    std::cout.flush();
    std::cerr.flush();
    std::fflush(nullptr);
    std::_Exit(code);
}

} // namespace srtc_cad
