// Internal: the interface between the Evaluator and the two library families.
#pragma once

#include "patch/evaluator.hh"

namespace patch {

/// What an Evaluation keeps of the library state to compute its fields and
/// ribbon surfaces from.  It reads the state of the backend that made the
/// evaluation, which a later evaluation changes: fields and ribbon surfaces
/// are those of the evaluation only until then (see Evaluation).
class Source {
public:
  virtual ~Source() = default;
  virtual int loops() const = 0;
  virtual int sides(int loop) const = 0;  ///< `loop` is valid
  virtual bool has(FieldId::Kind kind) const = 0;
  /// `kind` is available, `loop` valid, and so is `side` except for
  /// ControlBlend; throws af::Error for other bad indices.
  virtual std::vector<double> field(const FieldId& id) const = 0;
  /// See Evaluation::implicitView(); `loop` and `side` are valid.
  virtual std::vector<Evaluation::ImplicitEntry> implicitView(int, int) const { return {}; }
  /// See Evaluation::distanceAt(), distanceZones() and zoneSeparators(); has(FieldId::Distance)
  /// holds, `loop` and `side` are valid, the kind is Distance or ViewDistance.
  virtual std::vector<double> distanceAt(const FieldId&, const std::vector<af::Vec2>&) const { return {}; }
  virtual std::vector<Evaluation::DistanceZone> distanceZones(int, int, const std::vector<af::Vec2>&) const { return {}; }
  virtual std::vector<Evaluation::ZoneSeparator> zoneSeparators(int, int) const { return {}; }
  /// See Evaluation::sideValues(); `vertex` is valid.
  virtual std::vector<SideValues> sideValues(std::size_t vertex) const = 0;
  /// See Evaluation::ribbonSurfaces(); the arguments are valid.
  virtual std::vector<af::TriMesh> ribbonSurfaces(double length, int along, int across) const = 0;

  // Constrained ribbons; `side` is a side that can be constrained, in the
  // running order of Evaluation::constraints.  Only the sources of the types
  // overCurvedDomain() have them.
  /// `scalars` with the control vector at `s` made `vector` (see
  /// moveControlVector()); throws af::Error if that is not possible.
  virtual Scalars withControlVector(std::size_t side, const Scalars& scalars, double s, const af::Vec3& vector,
                                    int pinnedEnds) const;
  /// The constant functions in the default basis of the side.
  virtual Scalars constantScalars(std::size_t side, double alpha, double beta) const;
};

/// One library family with its state between evaluations.
class Backend {
public:
  virtual ~Backend() = default;
  /// `settings.type` is available for `model` and belongs to this backend.
  /// With Change::Interior the previous call succeeded with the same settings.
  /// `deformationOnly`: the previous call succeeded, in full (not as an
  /// interior change), for this very model, with settings that differ from
  /// these in nothing but the deformation of the local parameters
  /// (Settings::deformParameters, deformValue, deformPerSide, deformValues):
  /// a backend may then keep its domain and what it computed on it before
  /// the deformation.  What it returns is what it returns without.
  /// Fills everything but Evaluation::seconds; may throw any std::exception.
  virtual Evaluation evaluate(const PatchModel& model, const Settings& settings, Change change, bool deformationOnly = false) = 0;
  /// See Evaluator::placeRibbons(); the previous call of evaluate() succeeded
  /// for `model`.  The state of the backend stays that of this evaluation.
  virtual std::vector<Placement> place(PatchModel& model, bool alphaOnly, int pinnedEnds);
};

std::unique_ptr<Backend> makeTransfiniteBackend();  ///< the transfinite types and GB
std::unique_ptr<Backend> makeCdgbsBackend();        ///< the types overCurvedDomain()

/// Makes all triangles counter-clockwise in the domain (they are uniformly
/// oriented when they arrive).
void orientTriangles(Evaluation& evaluation);

/// A strip of `along` x `across` vertices (>= 2 each) for
/// Source::ribbonSurfaces(): vertex j * along + i is at step i along the side
/// in row j across it.  The points are left at the origin for the caller to
/// set.  The triangles are for a strip that goes into the patch and are
/// oriented like the patch: their normal is (direction along) x (direction
/// across) if the patch is to the left of the side's direction, seen from
/// where its normals point — as it is for an outer loop — and the opposite
/// if it is to the right.
af::TriMesh ribbonStrip(int along, int across, bool patchOnLeft = true);

}  // namespace patch
