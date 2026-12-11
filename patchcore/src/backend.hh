// Internal: the interface between the Evaluator and the two library families.
#pragma once

#include "patch/evaluator.hh"

namespace patch {

/// What an Evaluation keeps of the library state to compute its fields and
/// ribbon surfaces from.  The fields of an implementation must not be affected
/// by later evaluations; its ribbon surfaces may be (transfinite's are).
class Source {
public:
  virtual ~Source() = default;
  virtual int loops() const = 0;
  virtual int sides(int loop) const = 0;  ///< `loop` is valid
  virtual bool has(FieldId::Kind kind) const = 0;
  /// `kind` is available, `loop` valid, and so is `side` except for
  /// ControlBlend; throws af::Error for other bad indices.
  virtual std::vector<double> field(const FieldId& id) const = 0;
  /// See Evaluation::sideValues(); `vertex` is valid.
  virtual std::vector<SideValues> sideValues(std::size_t vertex) const = 0;
  /// See Evaluation::ribbonSurfaces(); the arguments are valid.
  virtual std::vector<af::TriMesh> ribbonSurfaces(double length, int along, int across) const = 0;
};

/// One library family with its state between evaluations.
class Backend {
public:
  virtual ~Backend() = default;
  /// `settings.type` is available for `model` and belongs to this backend.
  /// With Change::Interior the previous call succeeded with the same settings.
  /// Fills everything but Evaluation::seconds; may throw any std::exception.
  virtual Evaluation evaluate(const PatchModel& model, const Settings& settings, Change change) = 0;
};

std::unique_ptr<Backend> makeTransfiniteBackend();  ///< the transfinite types and GB
std::unique_ptr<Backend> makeCdgbsBackend();        ///< CurvedDomainGBS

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
