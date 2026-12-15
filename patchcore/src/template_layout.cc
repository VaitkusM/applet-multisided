#include "template_layout.hh"

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <memory>
#include <optional>
#include <unordered_map>

namespace patch::cdgbs {

using Geometry::Point2D;
using Geometry::Point3D;
using Geometry::Vector3D;

Layout templateLayout(const libcdgbs::MedialTemplate& tpl) {
  Layout at;
  for (const auto& vertex : tpl.vertices) at.push_back(vertex.uv);
  return at;
}

Layout blendMaxima(const libcdgbs::MedialTemplate& tpl, const libcdgbs::TemplateBlendFunctions& blends,
                   const libcdgbs::TemplateDomain& domain) {
  Layout at = templateLayout(tpl);
  for (std::size_t v = 0; v < at.size() && v < blends.interior.size(); ++v) {
    const std::vector<double>& f = blends.interior[v];
    if (f.empty() || f.size() != domain.points.size()) continue;
    const double top = *std::max_element(f.begin(), f.end());
    if (!(top > 0.0)) continue;
    Point2D sum(0, 0);
    double weight = 0;
    for (std::size_t p = 0; p < f.size(); ++p)
      if (f[p] >= 0.95 * top) {
        sum += domain.points[p] * f[p];
        weight += f[p];
      }
    at[v] = sum / weight;
  }
  return at;
}

namespace {

// A function of the side parameter given by samples, linear between them.
// `periodic`: s is taken mod 1 and the function closes on itself; else it is
// constant beyond the first and the last sample.
struct Sampled {
  std::vector<std::pair<double, Point2D>> samples;  // by increasing s
  bool periodic = false;

  void sort() {
    std::stable_sort(samples.begin(), samples.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
  }
  Point2D operator()(double s) const {
    if (samples.empty()) return Point2D(0, 0);
    if (periodic) s -= std::floor(s);
    const auto after = std::lower_bound(samples.begin(), samples.end(), s,
                                        [](const auto& sample, double value) { return sample.first < value; });
    if (!periodic) {
      if (after == samples.begin()) return samples.front().second;
      if (after == samples.end()) return samples.back().second;
    }
    // (Periodic: before the first or after the last sample, between the last and the first.)
    const auto& b = after == samples.end() ? samples.front() : *after;
    const auto& a = after == samples.begin() ? samples.back() : *(after - 1);
    double from = a.first, to = b.first;
    if (after == samples.end()) to += 1.0;
    if (after == samples.begin()) from -= 1.0;
    const double span = to - from;
    const double t = span > 0 ? (s - from) / span : 0.0;
    return a.second * (1.0 - t) + b.second * t;
  }
};

// The mesh vertex at a position that is one: by its coordinates, else the nearest.
class VertexAt {
public:
  explicit VertexAt(const std::vector<Point2D>& points) : points_(points) {
    for (std::size_t p = 0; p < points.size(); ++p) byPosition_.emplace(key(points[p]), p);
  }
  std::size_t operator()(const Point2D& q) const {
    const auto found = byPosition_.find(key(q));
    if (found != byPosition_.end()) return found->second;
    std::size_t best = 0;
    double nearest = INFINITY;
    for (std::size_t p = 0; p < points_.size(); ++p) {
      const double d = (points_[p] - q).normSqr();
      if (d < nearest) {
        nearest = d;
        best = p;
      }
    }
    return best;
  }

private:
  static std::pair<std::uint64_t, std::uint64_t> key(const Point2D& p) {
    std::pair<std::uint64_t, std::uint64_t> bits;
    const double x = p[0] + 0.0, y = p[1] + 0.0;  // (-0 and 0 alike)
    std::memcpy(&bits.first, &x, sizeof x);
    std::memcpy(&bits.second, &y, sizeof y);
    return bits;
  }
  struct Hash {
    std::size_t operator()(const std::pair<std::uint64_t, std::uint64_t>& k) const {
      return std::hash<std::uint64_t>()(k.first * 0x9e3779b97f4a7c15ull ^ k.second);
    }
  };
  const std::vector<Point2D>& points_;
  std::unordered_map<std::pair<std::uint64_t, std::uint64_t>, std::size_t, Hash> byPosition_;
};

// The boundary data of the domain as the "ribbons" of itself: per side, the
// boundary point and the derivative of the domain point with respect to the
// side's h, as functions of the side's s.
bool domainBoundary(const libcdgbs::TemplateDomain& domain, std::vector<Sampled>& point, std::vector<Sampled>& cross,
                    std::string* why) {
  const std::size_t sides = domain.sides();
  if (domain.boundary.size() != sides || domain.h.size() != sides) {
    if (why) *why = "the domain has no boundary polylines";
    return false;
  }
  std::vector<char> periodic(sides, 0);
  for (const auto& loop : domain.loops)
    if (loop.periodic)
      for (std::size_t i = loop.first; i < loop.first + loop.count && i < sides; ++i) periodic[i] = 1;

  // The neighbours of every vertex of the mesh.
  std::vector<std::vector<std::size_t>> neighbours(domain.points.size());
  for (const auto& triangle : domain.tris)
    for (int k = 0; k < 3; ++k) {
      const std::size_t a = triangle[std::size_t(k)], b = triangle[std::size_t((k + 1) % 3)];
      if (a >= neighbours.size() || b >= neighbours.size()) continue;
      neighbours[a].push_back(b);
      neighbours[b].push_back(a);
    }

  const VertexAt vertexAt(domain.points);
  point.assign(sides, {});
  cross.assign(sides, {});
  for (std::size_t i = 0; i < sides; ++i) {
    const std::vector<Point2D>& polyline = domain.boundary[i];
    const std::vector<double>& s = domain.s[i];
    const std::vector<double>& h = domain.h[i];
    if (polyline.size() < 2 || s.size() != domain.points.size() || h.size() != domain.points.size()) {
      if (why) *why = "side " + std::to_string(i) + " of the domain has no boundary or no local parameters";
      return false;
    }
    point[i].periodic = cross[i].periodic = periodic[i] != 0;
    std::vector<std::size_t> vertices;
    for (const Point2D& p : polyline) vertices.push_back(vertexAt(p));
    // s along the polyline; around a closed side it goes on beyond [0, 1).
    std::vector<double> along(vertices.size());
    for (std::size_t k = 0; k < vertices.size(); ++k) {
      along[k] = s[vertices[k]];
      if (periodic[i] && k > 0) along[k] += std::round(along[k - 1] - along[k]);
    }
    if (periodic[i] && vertices.size() > 1 && vertices.back() == vertices.front()) {
      // The polyline closes: its last point is the first one, a whole turn on.
      const double turn = along.size() > 2 ? (along[along.size() - 2] > along[0] ? 1.0 : -1.0) : 1.0;
      along.back() = along.front() + turn;
    }
    for (std::size_t k = 0; k < vertices.size(); ++k) {
      if (periodic[i] && k + 1 == vertices.size() && vertices[k] == vertices.front()) break;  // once is enough
      const double at = periodic[i] ? along[k] - std::floor(along[k]) : std::min(std::max(along[k], 0.0), 1.0);
      point[i].samples.emplace_back(at, domain.points[vertices[k]]);
    }
    // The derivative with respect to h, s kept, at every boundary vertex:
    // from the least-squares fit of
    //   p - p_a = P_s ds + P_h dh + P_ss ds^2 / 2 + P_sh ds dh + P_hh dh^2 / 2
    // to the vertices within two edges of it (one-sided as it is, a linear
    // fit would be off by the curvature of the parameter lines); the linear
    // fit where those are too few or do not determine the quadratic one.
    for (std::size_t k = 0; k < vertices.size(); ++k) {
      if (periodic[i] && k + 1 == vertices.size() && vertices[k] == vertices.front()) break;
      const std::size_t a = vertices[k];
      std::vector<std::size_t> near;
      for (std::size_t u : neighbours[a]) {
        near.push_back(u);
        near.insert(near.end(), neighbours[u].begin(), neighbours[u].end());
      }
      std::sort(near.begin(), near.end());
      near.erase(std::unique(near.begin(), near.end()), near.end());
      near.erase(std::remove(near.begin(), near.end(), a), near.end());
      if (near.size() < 2) continue;
      Eigen::MatrixXd design(long(near.size()), 5), moved(long(near.size()), 2);
      for (std::size_t q = 0; q < near.size(); ++q) {
        const std::size_t u = near[q];
        double ds = s[u] - along[k];
        if (periodic[i]) ds -= std::round(ds);
        const double dh = h[u] - h[a];
        design.row(long(q)) << ds, dh, 0.5 * ds * ds, ds * dh, 0.5 * dh * dh;
        moved.row(long(q)) << domain.points[u][0] - domain.points[a][0], domain.points[u][1] - domain.points[a][1];
      }
      // (Columns scaled to unit length, so that the rank is judged alike for s and h.)
      const auto solve = [&](long columns) -> std::optional<Point2D> {
        if (long(near.size()) < columns + 1) return std::nullopt;
        Eigen::MatrixXd part = design.leftCols(columns);
        Eigen::VectorXd scale = part.colwise().norm();
        for (long c = 0; c < columns; ++c) {
          if (!(scale[c] > 0)) return std::nullopt;
          part.col(c) /= scale[c];
        }
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(part);
        qr.setThreshold(1e-6);
        if (qr.rank() < columns) return std::nullopt;
        const Eigen::MatrixXd x = qr.solve(moved);
        const Point2D ph(x(1, 0) / scale[1], x(1, 1) / scale[1]);
        if (!std::isfinite(ph[0]) || !std::isfinite(ph[1])) return std::nullopt;
        return ph;
      };
      std::optional<Point2D> ph = solve(5);
      if (!ph) ph = solve(2);
      // (A vertex where s and h do not make a frame tells nothing: its neighbours stand in.)
      if (!ph) continue;
      cross[i].samples.emplace_back(periodic[i] ? along[k] - std::floor(along[k]) : std::min(std::max(along[k], 0.0), 1.0),
                                    *ph);
    }
    point[i].sort();
    cross[i].sort();
    if (point[i].samples.size() < 2 || cross[i].samples.empty()) {
      if (why) *why = "the boundary of side " + std::to_string(i) + " of the domain could not be read off its mesh";
      return false;
    }
  }
  return true;
}

// Mean value coordinates of a point in a closed polygon; false if the point
// is on a vertex or the coordinates are not defined.  (As in libcdgbs.)
bool meanValueCoordinates(const Point2D& x, const std::vector<Point2D>& polygon, std::vector<double>& weights) {
  const std::size_t m = polygon.size();
  std::vector<double> tangent(m, 0.0), radius(m, 0.0);
  for (std::size_t j = 0; j < m; ++j) {
    const double ux = polygon[j][0] - x[0], uy = polygon[j][1] - x[1];
    const double wx = polygon[(j + 1) % m][0] - x[0], wy = polygon[(j + 1) % m][1] - x[1];
    radius[j] = std::hypot(ux, uy);
    const double next = std::hypot(wx, wy);
    const double denom = radius[j] * next + ux * wx + uy * wy;
    if (radius[j] < 1e-12 || std::abs(denom) < 1e-12) return false;  // on a vertex, or an angle of half a turn
    tangent[j] = (ux * wy - uy * wx) / denom;                        // tan of half the angle
  }
  weights.assign(m, 0.0);
  double sum = 0;
  for (std::size_t j = 0; j < m; ++j) {
    weights[j] = (tangent[(j + m - 1) % m] + tangent[j]) / radius[j];
    sum += weights[j];
  }
  if (std::abs(sum) < 1e-12) return false;
  for (double& w : weights) w /= sum;
  return true;
}

// The cycle of vertices around v: those of its faces, in order.  Empty if
// the faces around v do not close up (a boundary vertex).  (As in libcdgbs.)
std::vector<std::size_t> ring(const libcdgbs::MedialTemplate& tpl, const std::vector<std::size_t>& faces, std::size_t v) {
  std::map<std::size_t, std::vector<std::size_t>> paths;  // keyed by their first vertex
  for (std::size_t f : faces) {
    const auto& loop = tpl.faces[f].verts;
    const std::size_t m = loop.size();
    std::size_t at = m;
    for (std::size_t q = 0; q < m; ++q)
      if (loop[q] == v) at = q;
    if (at == m) return {};
    std::vector<std::size_t> path;
    for (std::size_t q = 1; q < m; ++q) path.push_back(loop[(at + q) % m]);
    const std::size_t first = path.front();
    if (!paths.emplace(first, std::move(path)).second) return {};
  }
  if (paths.empty()) return {};
  std::vector<std::size_t> cycle;
  const std::size_t start = paths.begin()->first;
  std::size_t cur = start;
  for (std::size_t step = 0; step < faces.size(); ++step) {
    const auto it = paths.find(cur);
    if (it == paths.end()) return {};
    for (std::size_t q = 0; q + 1 < it->second.size(); ++q) cycle.push_back(it->second[q]);
    cur = it->second.back();
    paths.erase(it);
  }
  if (cur != start || !paths.empty() || cycle.size() < 3) return {};
  return cycle;
}

}  // namespace

std::optional<Layout> domainFit(const libcdgbs::MedialTemplate& tpl, const libcdgbs::TemplateLayers& layers,
                                const libcdgbs::TemplateBlendFunctions& blends, const libcdgbs::TemplateDomain& domain,
                                double regularization, std::string* why) {
  const std::size_t nv = tpl.vertices.size();
  auto point = std::make_shared<std::vector<Sampled>>();
  auto cross = std::make_shared<std::vector<Sampled>>();
  if (!domainBoundary(domain, *point, *cross, why)) return std::nullopt;

  // The domain as its own ribbons, in the plane z = 0.
  libcdgbs::TemplateBoundary boundary;
  boundary.point = [point](std::size_t side, double s) {
    const Point2D p = (*point)[side](s);
    return Point3D(p[0], p[1], 0.0);
  };
  boundary.cross = [cross](std::size_t side, double s) {
    const Point2D p = (*cross)[side](s);
    return Vector3D(p[0], p[1], 0.0);
  };
  libcdgbs::TemplateControlPoints cps;
  if (!libcdgbs::fitTemplateExterior(layers, blends, boundary, cps, nullptr, why)) return std::nullopt;
  if (cps.interior.size() != nv || layers.layer.size() != nv || layers.entries.size() != nv) {
    if (why) *why = "the rows of the template do not belong to it";
    return std::nullopt;
  }

  // The interior: the patch is to be the identity map of the domain.
  for (std::size_t v = 0; v < nv; ++v) cps.interior[v] = Point3D(tpl.vertices[v].uv[0], tpl.vertices[v].uv[1], 0.0);
  const libcdgbs::TemplateExteriorPart exterior = libcdgbs::templateExteriorPart(layers, blends, cps);
  Geometry::PointVector guide;
  for (const Point2D& p : domain.points) guide.emplace_back(p[0], p[1], 0.0);
  if (!libcdgbs::fitHybridInteriorToGuide(blends, exterior, guide, regularization, cps.interior, why)) return std::nullopt;

  Layout at(nv);
  for (std::size_t v = 0; v < nv; ++v) {
    Point3D sum = cps.interior[v];
    if (layers.layer[v] < 2) {
      // (The mean of its exterior control points, as the smoothing fixes it.)
      sum = Point3D(0, 0, 0);
      std::size_t count = 0;
      for (const auto& e : layers.entries[v])
        if (e.row <= 1) {
          sum += cps.exterior[e.side][std::size_t(e.row)][std::size_t(e.col)];
          ++count;
        }
      sum = sum / double(std::max<std::size_t>(count, 1));
    }
    at[v] = Point2D(sum[0], sum[1]);
    if (!std::isfinite(at[v][0]) || !std::isfinite(at[v][1])) {
      if (why) *why = "the fit to the domain is not finite";
      return std::nullopt;
    }
  }
  return at;
}

bool smoothInterior(const libcdgbs::MedialTemplate& tpl, const libcdgbs::TemplateLayers& layers, const Layout& at,
                    int order, const std::vector<std::pair<std::size_t, Point3D>>& fixed,
                    libcdgbs::TemplateControlPoints& cps, std::string* why, SmoothingReport* report) {
  const auto fail = [&](const std::string& reason) {
    if (why) *why = reason;
    return false;
  };
  const std::size_t nv = tpl.vertices.size();
  if (at.size() != nv || layers.layer.size() != nv || layers.entries.size() != nv || cps.interior.size() != nv ||
      cps.exterior.size() != layers.rows.size())
    return fail("the control points do not belong to the template");
  if (order < 1 || order > 3) return fail("the order of the smoothing is 1, 2 or 3");

  // The fixed positions: the mean of a vertex's exterior control points.
  std::vector<char> interior(nv, 0);
  Eigen::MatrixXd position = Eigen::MatrixXd::Zero(long(nv), 3);
  for (std::size_t v = 0; v < nv; ++v) {
    interior[v] = layers.layer[v] >= 2 ? 1 : 0;
    if (interior[v]) continue;
    std::size_t count = 0;
    for (const auto& e : layers.entries[v])
      if (e.row <= 1) {
        const Point3D& p = cps.exterior[e.side][std::size_t(e.row)][std::size_t(e.col)];
        for (int c = 0; c < 3; ++c) position(long(v), c) += p[c];
        ++count;
      }
    position.row(long(v)) /= double(std::max<std::size_t>(count, 1));
  }
  // Given interior control points are fixed data as well.
  std::vector<char> given(nv, 0);
  for (const auto& entry : fixed) {
    const std::size_t v = entry.first;
    if (v >= nv || layers.layer[v] < 2) continue;
    interior[v] = 0;
    given[v] = 1;
    for (int c = 0; c < 3; ++c) position(long(v), c) = entry.second[c];
  }
  const auto writeGiven = [&]() {
    for (std::size_t v = 0; v < nv; ++v)
      if (given[v]) cps.interior[v] = Point3D(position(long(v), 0), position(long(v), 1), position(long(v), 2));
  };

  // The Laplacian: row v is x_v - sum_u w_u x_u, with the mean value
  // coordinates of the vertex in the polygon of the vertices of its faces.
  // Vertices whose faces do not close up around them (those on the boundary)
  // have no row.
  std::vector<std::vector<std::size_t>> faces(nv), neighbours(nv);
  for (std::size_t f = 0; f < tpl.faces.size(); ++f)
    for (std::size_t v : tpl.faces[f].verts) faces[v].push_back(f);
  for (const auto& e : tpl.edges) {
    neighbours[e.a].push_back(e.b);
    neighbours[e.b].push_back(e.a);
  }
  Eigen::MatrixXd laplacian = Eigen::MatrixXd::Zero(long(nv), long(nv));
  for (std::size_t v = 0; v < nv; ++v) {
    if (layers.layer[v] == 0) continue;
    std::vector<std::size_t> around = ring(tpl, faces[v], v);
    std::vector<double> weights;
    std::vector<Point2D> polygon;
    for (std::size_t u : around) polygon.push_back(at[u]);
    if (around.empty() || !meanValueCoordinates(at[v], polygon, weights)) {
      // No polygon, or the vertex lies on it: the edge neighbours, equally weighted.
      around = neighbours[v];
      if (around.empty()) return fail("a template vertex has no neighbours");
      weights.assign(around.size(), 1.0 / double(around.size()));
      if (report) ++report->fallbacks;
    } else if (report && *std::min_element(weights.begin(), weights.end()) < 0.0) {
      ++report->negative;
    }
    laplacian(long(v), long(v)) = 1.0;
    for (std::size_t k = 0; k < around.size(); ++k) laplacian(long(v), long(around[k])) -= weights[k];
  }
  Eigen::MatrixXd power = laplacian;
  for (int k = 1; k < order; ++k) power = power * laplacian;

  // power * x = 0 in the rows of the interior vertices, the others fixed.
  std::vector<long> unknown(nv, -1);
  long count = 0;
  for (std::size_t v = 0; v < nv; ++v)
    if (interior[v]) unknown[v] = count++;
  if (count == 0) {
    writeGiven();
    return true;
  }
  Eigen::MatrixXd a = Eigen::MatrixXd::Zero(count, count);
  Eigen::MatrixXd b = Eigen::MatrixXd::Zero(count, 3);
  for (std::size_t v = 0; v < nv; ++v) {
    if (!interior[v]) continue;
    for (std::size_t u = 0; u < nv; ++u) {
      const double w = power(long(v), long(u));
      if (w == 0.0) continue;
      if (interior[u]) a(unknown[v], unknown[u]) = w;
      else b.row(unknown[v]) -= w * position.row(long(u));
    }
  }
  const Eigen::FullPivLU<Eigen::MatrixXd> lu(a);
  if (!lu.isInvertible()) return fail("the smoothing of the interior control points is singular");
  const Eigen::MatrixXd x = lu.solve(b);
  if (!x.allFinite()) return fail("the smoothing of the interior control points failed");
  for (std::size_t v = 0; v < nv; ++v)
    if (interior[v]) cps.interior[v] = Point3D(x(unknown[v], 0), x(unknown[v], 1), x(unknown[v], 2));
  writeGiven();
  return true;
}

}  // namespace patch::cdgbs
