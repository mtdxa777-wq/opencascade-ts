#include "hlr.h"

#include "mesher.h"

#include <BRepAdaptor_Curve.hxx>
#include <BRep_Tool.hxx>
#include <GCPnts_QuasiUniformDeflection.hxx>
#include <HLRAlgo_Projector.hxx>
#include <HLRBRep_Algo.hxx>
#include <HLRBRep_HLRToShape.hxx>
#include <Standard_Failure.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Elips.hxx>
#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace {

void collectEdges(const TopoDS_Shape& compound, double deflection, std::vector<float>& out) {
  if (compound.IsNull()) {
    return;
  }
  for (TopExp_Explorer exp(compound, TopAbs_EDGE); exp.More(); exp.Next()) {
    addEdgePolyline(TopoDS::Edge(exp.Current()), deflection, out);
  }
}

// Build a valid gp_Ax2 even when `up` is (nearly) parallel to `dir`.
gp_Ax2 projectionAxes(double dx, double dy, double dz, double ux, double uy, double uz) {
  gp_Dir dir(dx, dy, dz);
  gp_Vec up(ux, uy, uz);
  gp_Vec xDir = up - gp_Vec(dx, dy, dz) * (up.Dot(gp_Vec(dx, dy, dz)));
  if (xDir.Magnitude() < 1e-9) {
    // up collinear with view direction: pick any perpendicular axis
    xDir = std::abs(dir.Z()) < 0.9 ? gp_Vec(0, 0, 1) : gp_Vec(1, 0, 0);
  }
  xDir.Normalize();
  return gp_Ax2(gp_Pnt(0, 0, 0), dir, gp_Dir(xDir));
}

Handle(HLRBRep_Algo) runHlr(const OccShape& shape, const gp_Ax2& frame) {
  Handle(HLRBRep_Algo) algo = new HLRBRep_Algo();
  algo->Add(shape.get());
  algo->Projector(HLRAlgo_Projector(frame));
  algo->Update();
  algo->Hide();
  return algo;
}

void writeVector(std::ostringstream& out, const gp_Dir& vector) {
  // +0.0 gives both directions of an aligned view the same zero encoding.
  out << '[' << (vector.X() + 0.0) << ',' << (vector.Y() + 0.0) << ','
      << (vector.Z() + 0.0) << ']';
}

void writeProjection(std::ostringstream& out, const gp_Vec& vector, const gp_Ax2& frame) {
  out << '[' << vector.Dot(gp_Vec(frame.XDirection())) << ','
      << vector.Dot(gp_Vec(frame.YDirection())) << ']';
}

void writeConic(std::ostringstream& out, const char* kind, const gp_Ax2& curveAxes,
                double major, double minor, double first, double last, const gp_Ax2& frame) {
  out << "{\"kind\":\"" << kind << "\",\"center\":";
  writeProjection(out, gp_Vec(frame.Location(), curveAxes.Location()), frame);
  out << ",\"cosine\":";
  writeProjection(out, gp_Vec(curveAxes.XDirection()) * major, frame);
  out << ",\"sine\":";
  writeProjection(out, gp_Vec(curveAxes.YDirection()) * minor, frame);
  // HLR's 3D edges use forward native parameters. Keeping both values unwrapped
  // preserves the sweep, including spans crossing the periodic seam.
  out << ",\"start\":" << first << ",\"end\":" << last << '}';
}

void writeSpans(const TopoDS_Shape& compound, const gp_Ax2& frame, bool legacyOutline,
                double deflection, std::ostringstream& out, bool& needsComma) {
  for (TopExp_Explorer exp(compound, TopAbs_EDGE); exp.More(); exp.Next()) {
    const TopoDS_Edge edge = TopoDS::Edge(exp.Current());
    if (BRep_Tool::Degenerated(edge)) {
      continue;
    }
    const BRepAdaptor_Curve curve(edge);
    const double first = curve.FirstParameter();
    const double last = curve.LastParameter();
    if (!std::isfinite(first) || !std::isfinite(last) || last < first) {
      throw std::runtime_error("invalid curve interval; use hiddenLines for this view");
    }
    if (first == last) {
      continue;
    }
    const GeomAbs_CurveType type = curve.GetType();
    const gp_Pnt a = curve.Value(first);
    const gp_Pnt b = curve.Value(last);
    if (type == GeomAbs_Line) {
      const gp_Vec delta(a, b);
      if (std::hypot(delta.Dot(gp_Vec(frame.XDirection())),
                     delta.Dot(gp_Vec(frame.YDirection()))) <= 1e-12) {
        continue;
      }
    }
    if (needsComma) {
      out << ',';
    }
    needsComma = true;

    if (type == GeomAbs_Circle) {
      const gp_Circ circle = curve.Circle();
      writeConic(out, "circle", circle.Position(), circle.Radius(), circle.Radius(),
                 first, last, frame);
    } else if (type == GeomAbs_Ellipse) {
      const gp_Elips ellipse = curve.Ellipse();
      writeConic(out, "ellipse", ellipse.Position(), ellipse.MajorRadius(), ellipse.MinorRadius(),
                 first, last, frame);
    } else if (type == GeomAbs_Line) {
      out << "{\"kind\":\"line\",\"points\":[";
      writeProjection(out, gp_Vec(frame.Location(), a), frame);
      out << ',';
      writeProjection(out, gp_Vec(frame.Location(), b), frame);
      out << "]}";
    } else {
      const GCPnts_QuasiUniformDeflection samples(curve, deflection);
      if (!samples.IsDone() || samples.NbPoints() < 2) {
        throw std::runtime_error("could not sample a curve; use hiddenLines for this view");
      }
      out << "{\"kind\":\"polyline\",\"source\":\""
          << (legacyOutline ? "legacy-outline" : "sampled-cad") << "\",\"points\":[";
      for (int i = 1; i <= samples.NbPoints(); ++i) {
        if (i > 1) {
          out << ',';
        }
        writeProjection(out, gp_Vec(frame.Location(), samples.Value(i)), frame);
      }
      out << "]}";
    }
  }
}

void writeVisibility(HLRBRep_HLRToShape& hlr, bool visible, const gp_Ax2& frame,
                     double deflection, std::ostringstream& out) {
  bool needsComma = false;
  // Sharp and G1 select the same HLR intervals in 2D and 3D. The 3D path
  // retains the CAD support instead of HLR's approximate 2D conversion.
  writeSpans(hlr.CompoundOfEdges(HLRBRep_Sharp, visible, true),
             frame, false, deflection, out, needsComma);
  writeSpans(hlr.CompoundOfEdges(HLRBRep_Rg1Line, visible, true),
             frame, false, deflection, out, needsComma);
  // OCCT applies a different edge filter to 3D outlines. Keep the legacy
  // 2D silhouette category so edges aren't added or duplicated here.
  writeSpans(visible ? hlr.OutLineVCompound() : hlr.OutLineHCompound(),
             gp_Ax2(), true, deflection, out, needsComma);
}

} // namespace

HlrData computeHiddenLines(const OccShape& shape,
                           double dirX, double dirY, double dirZ,
                           double upX, double upY, double upZ,
                           double deflection) {
  const double defl = deflection > 1e-6 ? deflection : 0.1;

  const auto algo = runHlr(shape, projectionAxes(dirX, dirY, dirZ, upX, upY, upZ));
  HLRBRep_HLRToShape hlr(algo);

  HlrData data;
  // Visible: sharp edges, smooth (rg1) edges and silhouette outlines.
  collectEdges(hlr.VCompound(), defl, data.visible.points);
  collectEdges(hlr.Rg1LineVCompound(), defl, data.visible.points);
  collectEdges(hlr.OutLineVCompound(), defl, data.visible.points);
  // Hidden: same categories on the far side.
  collectEdges(hlr.HCompound(), defl, data.hidden.points);
  collectEdges(hlr.Rg1LineHCompound(), defl, data.hidden.points);
  collectEdges(hlr.OutLineHCompound(), defl, data.hidden.points);
  return data;
}

std::string computeHiddenCurves(const OccShape& shape,
                                double dirX, double dirY, double dirZ,
                                double upX, double upY, double upZ,
                                double deflection) {
  const double length = std::hypot(dirX, dirY, dirZ);
  if (shape.get().IsNull() || !std::isfinite(length) || length <= 1e-12 ||
      !std::isfinite(upX) || !std::isfinite(upY) || !std::isfinite(upZ) ||
      !std::isfinite(deflection) || deflection <= 1e-6) {
    throw std::invalid_argument("supply a non-null shape, finite view and deflection above 1e-6");
  }
  const gp_Ax2 frame = projectionAxes(dirX / length, dirY / length, dirZ / length, upX, upY, upZ);
  const auto algo = runHlr(shape, frame);
  HLRBRep_HLRToShape hlr(algo);
  std::ostringstream out;
  out.imbue(std::locale::classic());
  out << std::setprecision(std::numeric_limits<double>::max_digits10);
  out << "{\"xAxis\":";
  writeVector(out, frame.XDirection());
  out << ",\"yAxis\":";
  writeVector(out, frame.YDirection());
  out << ",\"visible\":[";
  writeVisibility(hlr, true, frame, deflection, out);
  out << "],\"hidden\":[";
  writeVisibility(hlr, false, frame, deflection, out);
  out << "]}";
  return out.str();
}
