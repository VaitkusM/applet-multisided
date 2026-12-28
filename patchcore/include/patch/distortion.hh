// Distortion of a map given at the vertices of a triangle mesh in the plane.
//
// The map takes the vertex `domain[i]` to `image[i]` and is linear in every
// triangle.  There its Jacobian has the singular values s1 >= s2 >= 0: the
// largest and the smallest factor by which it stretches a length.  The
// measures are functions of these.
#pragma once

#include <af/geom/mesh.hh>

#include <array>
#include <vector>

namespace patch {

enum class Distortion {
  /// (s1 / s2 + s2 / s1) / 2: 1 where the map keeps angles, larger the more
  /// it stretches one direction against the other (the MIPS energy of
  /// Hormann and Greiner).  It does not change with the scale of the image.
  Conformal,
  /// (s1 - 1)^2 + (s2 - 1)^2 + (1 / s1 - 1)^2 + (1 / s2 - 1)^2: 0 where the
  /// map keeps lengths ("as rigid as possible"), growing both where it
  /// stretches and where it shrinks.  The image is first scaled as a whole
  /// so that its area is that of the domain: s1 and s2 are those of the map
  /// divided by sqrt(area of the image / area of the domain).  The two areas
  /// are those of the triangles that the map does not flatten (s2 / s1 above
  /// kFlattened): where a part of the domain is taken to a line -- as by the
  /// local parameters of a side far from the side -- the rest is still
  /// measured against its own size.
  SymmetricArap,
};
inline constexpr double kFlattened = 1e-6;

/// Values of a triangle above this are taken as this: a triangle that the map
/// flattens to a line or a point has an infinite distortion.
inline constexpr double kLargestDistortion = 1e6;

/// The measure at every vertex: the mean over the triangles around it, by
/// their areas in the domain.  Triangles without area in the domain are left
/// out, and a vertex with no other triangle has 0.  A fold of the image is
/// not told from its mirror image: the singular values are without sign.
/// `domain` and `image` must have one entry per vertex the triangles use;
/// throws af::Error otherwise.
std::vector<double> distortion(const std::vector<af::Vec2>& domain,
                               const std::vector<std::array<af::Index, 3>>& triangles,
                               const std::vector<af::Vec3>& image, Distortion measure);

}  // namespace patch
