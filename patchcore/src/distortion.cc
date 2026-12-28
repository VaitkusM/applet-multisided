#include <patch/distortion.hh>

#include <af/geom/types.hh>

#include <algorithm>
#include <cmath>

namespace patch {

std::vector<double> distortion(const std::vector<af::Vec2>& domain,
                               const std::vector<std::array<af::Index, 3>>& triangles,
                               const std::vector<af::Vec3>& image, Distortion measure) {
  if (image.size() != domain.size()) throw af::Error("distortion: the image has not one point per vertex");
  const std::size_t count = domain.size();
  for (const auto& t : triangles)
    for (const af::Index v : t)
      if (std::size_t(v) >= count) throw af::Error("distortion: a triangle has a vertex that does not exist");

  // Per triangle: its area in the domain and the squares of the singular
  // values, which are the eigenvalues of J^T J.
  struct Piece {
    double area = 0, large = 0, small = 0;
  };
  std::vector<Piece> pieces(triangles.size());
  double domainArea = 0, imageArea = 0;
  for (std::size_t k = 0; k < triangles.size(); ++k) {
    const auto& t = triangles[k];
    const af::Vec2 a = domain[std::size_t(t[1])] - domain[std::size_t(t[0])];
    const af::Vec2 b = domain[std::size_t(t[2])] - domain[std::size_t(t[0])];
    const double det = a.x() * b.y() - a.y() * b.x();
    // (Against the lengths of its edges: a triangle is flat at any size.)
    if (!(std::abs(det) > 1e-14 * (a.squaredNorm() + b.squaredNorm()))) continue;
    const af::Vec3 p = image[std::size_t(t[1])] - image[std::size_t(t[0])];
    const af::Vec3 q = image[std::size_t(t[2])] - image[std::size_t(t[0])];
    // J [a b] = [p q]: the columns of J.
    const af::Vec3 jx = (p * b.y() - q * a.y()) / det;
    const af::Vec3 jy = (q * a.x() - p * b.x()) / det;
    const double e = jx.squaredNorm(), f = jx.dot(jy), g = jy.squaredNorm();
    const double mean = (e + g) / 2, spread = std::sqrt((e - g) * (e - g) / 4 + f * f);
    if (!std::isfinite(mean)) continue;
    Piece& piece = pieces[k];
    piece.area = std::abs(det) / 2;
    piece.large = mean + spread;
    // (As a quotient where the difference would cancel.)
    piece.small = piece.large > 0 ? std::max((e * g - f * f) / piece.large, 0.0) : 0.0;
    // (What the map flattens has no part in the scale: see the header.)
    if (piece.small > kFlattened * kFlattened * piece.large) {
      domainArea += piece.area;
      imageArea += piece.area * std::sqrt(piece.large * piece.small);
    }
  }
  // sqrt(area of the image / area of the domain), squared.
  const double scale = domainArea > 0 && imageArea > 0 ? imageArea / domainArea : 1.0;

  std::vector<double> sum(count, 0.0), weight(count, 0.0);
  for (std::size_t k = 0; k < triangles.size(); ++k) {
    const Piece& piece = pieces[k];
    if (!(piece.area > 0)) continue;
    double value = kLargestDistortion;
    if (measure == Distortion::Conformal) {
      // (s1 / s2 + s2 / s1) / 2 = (s1^2 + s2^2) / (2 s1 s2).
      const double product = std::sqrt(piece.large * piece.small);
      if (product > 0) value = (piece.large + piece.small) / (2 * product);
    } else if (piece.small > 0) {
      const double s1 = std::sqrt(piece.large / scale), s2 = std::sqrt(piece.small / scale);
      const auto term = [](double s) { return (s - 1) * (s - 1) + (1 / s - 1) * (1 / s - 1); };
      value = term(s1) + term(s2);
    }
    if (!(value < kLargestDistortion)) value = kLargestDistortion;
    for (const af::Index v : triangles[k]) {
      sum[std::size_t(v)] += piece.area * value;
      weight[std::size_t(v)] += piece.area;
    }
  }
  // (The mean of equal values can be off them by rounding.)
  for (std::size_t i = 0; i < count; ++i) sum[i] = weight[i] > 0 ? std::min(sum[i] / weight[i], kLargestDistortion) : 0.0;
  return sum;
}

}  // namespace patch
