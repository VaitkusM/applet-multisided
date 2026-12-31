// Editing the scalar functions of constrained ribbons (the functions declared
// under "Constrained ribbons" in evaluator.hh).  The arithmetic is libcdgbs's
// (ConstrainedRibbon.hpp); here the edits are checked and written to the model.
#include "backend.hh"
#include "scalars.hh"

#include <algorithm>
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

// `pinnedEnds` is one of the counts there are.
void checkPinned(int pinnedEnds) {
  if (pinnedEnds < 0 || pinnedEnds > 2) throw af::Error("the number of pinned ends must be 0, 1 or 2");
}

// The number of sides of the model, through all loops.
std::size_t sideCount(const PatchModel& model) {
  std::size_t count = 0;
  for (const auto& loop : model.loops) count += loop.size();
  return count;
}

// Whether the constraints of the model are those of its sides as they are.
bool current(const PatchModel& model) { return model.constraintStructure == sideStructure(model); }

// What the model has for one of its sides (nothing if its constraints are
// those of other sides).
Scalars ofModel(const PatchModel& model, int ribbon) {
  if (!current(model) || ribbon < 0 || std::size_t(ribbon) >= model.constraints.size()) return {};
  return model.constraints[std::size_t(ribbon)];
}

// The scalars to edit: those the model has for the side now — which may be
// newer than the evaluation — joined over the sides of the model it consists
// of; or else those in effect in the evaluation.
Scalars scalarsOf(const PatchModel& model, const Evaluation& evaluation, int side) {
  const Evaluation::Constraint& constraint = evaluation.constraints[std::size_t(side)];
  std::vector<libcdgbs::RibbonScalars> pieces;
  std::size_t degree = 0;
  bool any = false;
  for (int ribbon : constraint.ribbons) {
    pieces.push_back(toLib(ofModel(model, ribbon)));
    if (!any && !pieces.back().empty()) degree = pieces.back().degree;
    any = any || !pieces.back().empty();
  }
  if (!any) return constraint.scalars;
  if (pieces.size() == 1) return fromLib(pieces.front());
  for (libcdgbs::RibbonScalars& piece : pieces)
    if (piece.empty()) piece = identityPiece(degree);
  libcdgbs::RibbonScalars joined;
  return libcdgbs::joinScalars(pieces, joined) ? fromLib(joined) : constraint.scalars;
}

// Writes `scalars`, those of a side of the evaluated patch, to the sides of
// the model that side consists of.  Throws af::Error if they cannot be split.
void assign(std::vector<Scalars>& constraints, const Evaluation::Constraint& constraint, const Scalars& scalars) {
  const std::vector<int>& ribbons = constraint.ribbons;
  if (ribbons.size() == 1 || scalars.empty()) {
    for (int ribbon : ribbons) constraints[std::size_t(ribbon)] = scalars;
    return;
  }
  std::vector<libcdgbs::RibbonScalars> pieces;
  if (!libcdgbs::splitScalars(toLib(scalars), ribbons.size(), pieces) || pieces.size() != ribbons.size())
    throw af::Error("the scalar functions of a side merged at smooth corners could not be split");
  for (std::size_t k = 0; k < ribbons.size(); ++k) constraints[std::size_t(ribbons[k])] = fromLib(pieces[k]);
}

// The constraints of the model, of its sides as they are: what it has, or —
// if that was made for other sides — what the evaluation has in effect.
std::vector<Scalars> constraintsOf(const PatchModel& model, const Evaluation& evaluation) {
  std::vector<Scalars> constraints(sideCount(model));
  if (current(model)) {
    for (std::size_t i = 0; i < constraints.size() && i < model.constraints.size(); ++i)
      constraints[i] = model.constraints[i];
  } else {
    for (const Evaluation::Constraint& c : evaluation.constraints)
      if (c.given) assign(constraints, c, c.scalars);
  }
  return constraints;
}

// Makes `scalars` the constraint of the side; the other sides keep theirs.
// All or nothing.
Change commit(PatchModel& model, const Evaluation& evaluation, int side, const Scalars& scalars) {
  std::vector<Scalars> constraints = constraintsOf(model, evaluation);
  assign(constraints, evaluation.constraints[std::size_t(side)], scalars);
  model.constraints = std::move(constraints);
  model.constraintStructure = sideStructure(model);
  return Change::Interior;
}

}  // namespace

Change moveControlVector(PatchModel& model, const Evaluation& evaluation, int side, std::size_t vector,
                         const af::Vec3& tip, int pinnedEnds) {
  checkPinned(pinnedEnds);
  const Evaluation::Constraint& constraint = constraintOf(evaluation, side);
  if (vector >= constraint.vectors.size()) throw af::Error("the side has no such control vector");
  if (!tip.allFinite()) throw af::Error("a control vector must end at a finite position");
  const Evaluation::ControlVector& at = constraint.vectors[vector];
  // The cross-derivative that puts the second control row at `tip`.
  const af::Vec3 derivative = (tip - at.base) * double(constraint.crossDegree);
  return commit(model, evaluation, side,
                evaluation.source->withControlVector(std::size_t(side), scalarsOf(model, evaluation, side), at.s,
                                                     derivative, pinnedEnds));
}

Change setControlValues(PatchModel& model, const Evaluation& evaluation, int side, double s, double alpha,
                        double beta, int pinnedEnds) {
  checkPinned(pinnedEnds);
  constraintOf(evaluation, side);
  if (!(s >= 0 && s <= 1)) throw af::Error("the parameter of a control vector must be in [0, 1]");
  if (!(alpha > 0) || !std::isfinite(alpha) || !std::isfinite(beta))
    throw af::Error("alpha must be positive, and both alpha and beta finite");
  libcdgbs::RibbonScalars scalars = toLib(scalarsOf(model, evaluation, side));
  libcdgbs::ScalarValue value;
  value.s = s;
  value.alpha = alpha;
  value.beta = beta;
  std::string problem;
  if (!libcdgbs::setScalarValues(scalars, value, std::size_t(pinnedEnds), &problem)) throw af::Error(problem);
  return commit(model, evaluation, side, fromLib(scalars));
}

Change setConstantScalars(PatchModel& model, const Evaluation& evaluation, double alpha, double beta) {
  if (evaluation.constraints.empty() || !evaluation.source)
    throw af::Error("this patch type has no constrained ribbons");
  if (!(alpha > 0) || !std::isfinite(alpha) || !std::isfinite(beta))
    throw af::Error("alpha must be positive, and both alpha and beta finite");
  std::vector<Scalars> constraints(sideCount(model));
  bool any = false;
  for (std::size_t side = 0; side < evaluation.constraints.size(); ++side) {
    const Evaluation::Constraint& constraint = evaluation.constraints[side];
    if (!constraint.unavailable.empty()) continue;
    assign(constraints, constraint, evaluation.source->constantScalars(side, alpha, beta));
    any = true;
  }
  if (!any) throw af::Error("no side of the patch can be constrained: the ribbons need exactly two rows");
  model.constraints = std::move(constraints);
  model.constraintStructure = sideStructure(model);
  return Change::Interior;
}

std::optional<double> multiplier(const Evaluation::Constraint& constraint) {
  if (!constraint.unavailable.empty()) return std::nullopt;
  const Scalars& scalars = constraint.scalars;
  if (scalars.alpha.empty()) return 1.0;
  for (const double alpha : scalars.alpha)
    if (alpha != scalars.alpha.front()) return std::nullopt;
  for (const double beta : scalars.beta)
    if (beta != 0.0) return std::nullopt;
  return scalars.alpha.front();
}

Change setMultipliers(PatchModel& model, const Evaluation& evaluation,
                      const std::vector<std::optional<double>>& values) {
  if (evaluation.constraints.empty() || !evaluation.source)
    throw af::Error("only the patches over the curved domain have ribbon multipliers");
  if (values.size() != evaluation.constraints.size())
    throw af::Error("the ribbon multipliers must be one per side: " + std::to_string(evaluation.constraints.size()));
  for (std::size_t side = 0; side < values.size(); ++side) {
    if (!values[side]) continue;
    constraintOf(evaluation, int(side));  // (throws if the side cannot be constrained)
    if (!(*values[side] > 0) || !std::isfinite(*values[side]))
      throw af::Error("a ribbon multiplier must be a positive number");
  }
  // On a copy, so that a side that cannot be written leaves the model alone.
  PatchModel edited = model;
  for (std::size_t side = 0; side < values.size(); ++side)
    if (values[side]) commit(edited, evaluation, int(side), evaluation.source->constantScalars(side, *values[side], 0.0));
  model.constraints = std::move(edited.constraints);
  model.constraintStructure = edited.constraintStructure;
  return Change::Interior;
}

Change setScalars(PatchModel& model, const Evaluation& evaluation, const std::vector<Scalars>& scalars) {
  if (evaluation.constraints.empty() || !evaluation.source)
    throw af::Error("this patch type has no constrained ribbons");
  if (scalars.size() != evaluation.constraints.size())
    throw af::Error("the scalar functions must be one entry per side: " + std::to_string(evaluation.constraints.size()));
  for (std::size_t side = 0; side < scalars.size(); ++side) {
    const Scalars& given = scalars[side];
    const std::string where = "side " + std::to_string(side) + ": ";
    if (given.empty()) {
      // (Nothing but "no functions": knots or a beta alone would be neither.)
      if (!given.beta.empty() || !given.knots.empty()) throw af::Error(where + "the scalar functions have inconsistent sizes");
      continue;
    }
    const Evaluation::Constraint& constraint = constraintOf(evaluation, int(side));  // (throws if it cannot be constrained)
    if (given.degree < 0 || given.degree > kMaxScalarDegree)
      throw af::Error(where + "the degree of the scalar functions must be from 0 to " + std::to_string(kMaxScalarDegree));
    if (given.alpha.size() > kMaxCoefficients)
      throw af::Error(where + "the scalar functions have more coefficients than are offered: " + std::to_string(kMaxCoefficients));
    if (given.periodic != constraint.scalars.periodic)
      throw af::Error(where + (constraint.scalars.periodic ? "the scalar functions of a closed side must be periodic"
                                                           : "the scalar functions of an open side cannot be periodic"));
    if (const std::string problem = toLib(given).check(); !problem.empty()) throw af::Error(where + problem);
  }
  // On a copy, so that a side that cannot be written leaves the model alone.
  std::vector<Scalars> constraints(sideCount(model));
  bool any = false;
  for (std::size_t side = 0; side < scalars.size(); ++side) {
    if (scalars[side].empty()) continue;
    assign(constraints, evaluation.constraints[side], scalars[side]);
    any = true;
  }
  if (any) {
    model.constraints = std::move(constraints);
    model.constraintStructure = sideStructure(model);
  } else {
    model.constraints.clear();
    model.constraintStructure = 0;
  }
  return Change::Interior;
}

Change elevateScalars(PatchModel& model, const Evaluation& evaluation, int side) {
  constraintOf(evaluation, side);
  libcdgbs::RibbonScalars scalars = toLib(scalarsOf(model, evaluation, side));
  if (int(scalars.degree) >= kMaxScalarDegree)
    throw af::Error("the scalar functions of the side have the highest degree offered already");
  if (!libcdgbs::elevateScalarDegree(scalars)) throw af::Error("the degree of the scalar functions could not be raised");
  if (scalars.size() > kMaxCoefficients)
    throw af::Error("the scalar functions of the side have as many coefficients as are offered already");
  return commit(model, evaluation, side, fromLib(scalars));
}

Change refineScalars(PatchModel& model, const Evaluation& evaluation, int side) {
  constraintOf(evaluation, side);
  libcdgbs::RibbonScalars scalars = toLib(scalarsOf(model, evaluation, side));
  if (!libcdgbs::refineScalars(scalars)) throw af::Error("the knots of the scalar functions could not be refined");
  if (scalars.size() > kMaxCoefficients)
    throw af::Error("the scalar functions of the side have as many coefficients as are offered already");
  return commit(model, evaluation, side, fromLib(scalars));
}

PatchModel blendedModel(const PatchModel& model, const Evaluation& evaluation) {
  PatchModel result = model;
  const bool constrained = current(model) && std::any_of(model.constraints.begin(), model.constraints.end(),
                                                         [](const Scalars& scalars) { return !scalars.empty(); });
  result.constraints.clear();
  result.constraintStructure = 0;
  if (!constrained) return result;
  // The sides of the evaluation must be those of the model, one for one.
  bool fits = evaluation.constraints.size() == sideCount(model) && evaluation.constraintStructure == sideStructure(model);
  for (std::size_t i = 0; fits && i < evaluation.constraints.size(); ++i) {
    const Evaluation::Constraint& c = evaluation.constraints[i];
    fits = c.loop >= 0 && std::size_t(c.loop) < model.loops.size() && c.side >= 0 &&
           std::size_t(c.side) < model.loops[std::size_t(c.loop)].size() && ribbonIndex(model, c.loop, c.side) == int(i);
  }
  if (!fits)
    throw af::Error("the constrained ribbons of the patch are known only while it is shown as a patch over the curved domain");
  bool changed = false;
  for (const Evaluation::Constraint& c : evaluation.constraints) {
    if (!c.blended) continue;
    Side& side = result.loops[std::size_t(c.loop)][std::size_t(c.side)];
    Side ribbon = *c.blended;
    ribbon.multiplier = side.multiplier;
    ribbon.handler = side.handler;
    ribbon.segments = side.segments;
    side = std::move(ribbon);
    changed = true;
  }
  if (changed) {
    result.templatePoints.clear();
    result.templateStructure = 0;
  }
  return result;
}

}  // namespace patch
