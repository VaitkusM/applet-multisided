// Editing the scalar functions of constrained ribbons (the functions declared
// under "Constrained ribbons" in evaluator.hh).  The arithmetic is libcdgbs's
// (ConstrainedRibbon.hpp); here the edits are checked and written to the model.
#include "backend.hh"
#include "scalars.hh"

#include <cmath>

namespace patch {
namespace {

// Limits on the freedom that can be added to the scalars of a side: enough
// for any shape, and few enough control vectors to pick one.
constexpr int kMaxScalarDegree = 7;
constexpr std::size_t kMaxCoefficients = 64;

// The side as a constrained ribbon, if it is one.
const Evaluation::Constraint& constraintOf(const Evaluation& evaluation, int side) {
  if (side < 0 || std::size_t(side) >= evaluation.constraints.size() || !evaluation.source)
    throw af::Error(evaluation.constraints.empty() ? "this patch type has no constrained ribbons"
                                                   : "the patch has no such side");
  const Evaluation::Constraint& constraint = evaluation.constraints[std::size_t(side)];
  if (!constraint.unavailable.empty())
    throw af::Error("side " + std::to_string(side) + " cannot be constrained: " + constraint.unavailable);
  return constraint;
}

// Whether the constraints of the model are those of the sides of the evaluation.
bool ofThisPatch(const PatchModel& model, const Evaluation& evaluation) {
  return model.constraintStructure == evaluation.constraintStructure &&
         model.constraints.size() == evaluation.constraints.size();
}

// The scalars to edit: those the model has for the side now — which may be
// newer than the evaluation — or else those in effect in the evaluation.
Scalars current(const PatchModel& model, const Evaluation& evaluation, int side) {
  if (ofThisPatch(model, evaluation) && !model.constraints[std::size_t(side)].empty())
    return model.constraints[std::size_t(side)];
  return evaluation.constraints[std::size_t(side)].scalars;
}

// Makes `scalars` the constraint of the side; the other sides keep what
// they have in the evaluation.
Change commit(PatchModel& model, const Evaluation& evaluation, int side, Scalars scalars) {
  if (!ofThisPatch(model, evaluation)) {
    model.constraints.clear();
    for (const Evaluation::Constraint& c : evaluation.constraints)
      model.constraints.push_back(c.given ? c.scalars : Scalars{});
    model.constraintStructure = evaluation.constraintStructure;
  }
  model.constraints[std::size_t(side)] = std::move(scalars);
  return Change::Interior;
}

}  // namespace

Change moveControlVector(PatchModel& model, const Evaluation& evaluation, int side, std::size_t vector,
                         const af::Vec3& tip, bool pinCorners) {
  const Evaluation::Constraint& constraint = constraintOf(evaluation, side);
  if (vector >= constraint.vectors.size()) throw af::Error("the side has no such control vector");
  if (!tip.allFinite()) throw af::Error("a control vector must end at a finite position");
  const Evaluation::ControlVector& at = constraint.vectors[vector];
  // The cross-derivative that puts the second control row at `tip`.
  const af::Vec3 derivative = (tip - at.base) * double(constraint.crossDegree);
  return commit(model, evaluation, side,
                evaluation.source->withControlVector(std::size_t(side), current(model, evaluation, side), at.s,
                                                     derivative, pinCorners));
}

Change setControlValues(PatchModel& model, const Evaluation& evaluation, int side, double s, double alpha,
                        double beta, bool pinCorners) {
  constraintOf(evaluation, side);
  if (!(s >= 0 && s <= 1)) throw af::Error("the parameter of a control vector must be in [0, 1]");
  if (!(alpha > 0) || !std::isfinite(alpha) || !std::isfinite(beta))
    throw af::Error("alpha must be positive, and both alpha and beta finite");
  libcdgbs::RibbonScalars scalars = toLib(current(model, evaluation, side));
  libcdgbs::ScalarValue value;
  value.s = s;
  value.alpha = alpha;
  value.beta = beta;
  std::string problem;
  if (!libcdgbs::setScalarValues(scalars, value, pinCorners, &problem)) throw af::Error(problem);
  return commit(model, evaluation, side, fromLib(scalars));
}

Change setConstantScalars(PatchModel& model, const Evaluation& evaluation, double alpha, double beta) {
  if (evaluation.constraints.empty() || !evaluation.source)
    throw af::Error("this patch type has no constrained ribbons");
  if (!(alpha > 0) || !std::isfinite(alpha) || !std::isfinite(beta))
    throw af::Error("alpha must be positive, and both alpha and beta finite");
  std::vector<Scalars> constraints;
  bool any = false;
  for (std::size_t side = 0; side < evaluation.constraints.size(); ++side) {
    const bool available = evaluation.constraints[side].unavailable.empty();
    constraints.push_back(available ? evaluation.source->constantScalars(side, alpha, beta) : Scalars{});
    any = any || available;
  }
  if (!any) throw af::Error("no side of the patch can be constrained: the ribbons need exactly two rows");
  model.constraints = std::move(constraints);
  model.constraintStructure = evaluation.constraintStructure;
  return Change::Interior;
}

Change elevateScalars(PatchModel& model, const Evaluation& evaluation, int side) {
  constraintOf(evaluation, side);
  libcdgbs::RibbonScalars scalars = toLib(current(model, evaluation, side));
  if (int(scalars.degree) >= kMaxScalarDegree)
    throw af::Error("the scalar functions of the side have the highest degree offered already");
  if (!libcdgbs::elevateScalarDegree(scalars)) throw af::Error("the degree of the scalar functions could not be raised");
  if (scalars.size() > kMaxCoefficients)
    throw af::Error("the scalar functions of the side have as many coefficients as are offered already");
  return commit(model, evaluation, side, fromLib(scalars));
}

Change refineScalars(PatchModel& model, const Evaluation& evaluation, int side) {
  constraintOf(evaluation, side);
  libcdgbs::RibbonScalars scalars = toLib(current(model, evaluation, side));
  if (!libcdgbs::refineScalars(scalars)) throw af::Error("the knots of the scalar functions could not be refined");
  if (scalars.size() > kMaxCoefficients)
    throw af::Error("the scalar functions of the side have as many coefficients as are offered already");
  return commit(model, evaluation, side, fromLib(scalars));
}

}  // namespace patch
