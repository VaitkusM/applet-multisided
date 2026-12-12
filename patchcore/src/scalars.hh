// Internal: the scalar functions of constrained ribbons between the model
// and libcdgbs.
#pragma once

#include "patch/model.hh"

#include <libcdgbs/ConstrainedRibbon.hpp>

namespace patch {

inline libcdgbs::RibbonScalars toLib(const Scalars& scalars) {
  libcdgbs::RibbonScalars result;
  result.degree = std::size_t(scalars.degree);
  result.knots = scalars.knots;
  result.alpha = scalars.alpha;
  result.beta = scalars.beta;
  result.periodic = scalars.periodic;
  return result;
}

inline Scalars fromLib(const libcdgbs::RibbonScalars& scalars) {
  Scalars result;
  result.degree = int(scalars.degree);
  result.knots = scalars.knots;
  result.alpha = scalars.alpha;
  result.beta = scalars.beta;
  result.periodic = scalars.periodic;
  return result;
}

/// alpha = 1, beta = 0 as Bezier functions of the given degree: what stands
/// in for a side without scalars when it is joined with sides that have some
/// (libcdgbs::joinScalars wants one degree).
inline libcdgbs::RibbonScalars identityPiece(std::size_t degree) {
  libcdgbs::RibbonScalars piece;
  piece.degree = degree;
  piece.knots.assign(degree + 1, 0.0);
  piece.knots.insert(piece.knots.end(), degree + 1, 1.0);
  piece.alpha.assign(degree + 1, 1.0);
  piece.beta.assign(degree + 1, 0.0);
  return piece;
}

}  // namespace patch
