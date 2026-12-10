// Internal: the interface between the Evaluator and the two library families.
#pragma once

#include "patch/evaluator.hh"

namespace patch {

/// What an Evaluation keeps of the library state to compute its fields from.
/// Implementations must not be affected by later evaluations.
class FieldSource {
public:
  virtual ~FieldSource() = default;
  virtual int loops() const = 0;
  virtual int sides(int loop) const = 0;  ///< `loop` is valid
  virtual bool has(FieldId::Kind kind) const = 0;
  /// `kind` is available, `loop` valid, and so is `side` except for
  /// ControlBlend; throws af::Error for other bad indices.
  virtual std::vector<double> field(const FieldId& id) const = 0;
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

}  // namespace patch
