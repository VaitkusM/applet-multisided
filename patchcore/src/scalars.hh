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

}  // namespace patch
