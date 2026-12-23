// Inspector — which scalar fields of a patch are shown as iso-lines.
//
// A patch construction has, per side, the local parameters s and h and (for
// most types) a blend function; some types add a blend function per control
// point and a "deficiency" (what the blends lack to sum to 1); the implicit
// local parameters of the curved domain add the distances and weights they
// are formed from.  The user
// ticks what to see: for the per-side fields the selected side, its two
// neighbours, or all sides.  This file turns those choices into the list of
// fields to draw and the levels to draw them at; it knows nothing about
// drawing or the user interface.
#pragma once

#include <af/geom/isolines.hh>

#include <patch/evaluator.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

// The kinds of field the inspector distinguishes, in display order.  Each has
// its own colour and its own iso-line levels.
enum class FieldType { H, S, SideBlend, ControlBlend, Deficiency, Distance, ViewDistance, ViewWeight };
inline constexpr int kFieldTypes = 8;

constexpr patch::FieldId::Kind fieldKind(FieldType type) {
  constexpr patch::FieldId::Kind kinds[] = {patch::FieldId::H, patch::FieldId::S, patch::FieldId::SideBlend,
                                           patch::FieldId::ControlBlend, patch::FieldId::Deficiency,
                                           patch::FieldId::Distance,     patch::FieldId::ViewDistance,
                                           patch::FieldId::ViewWeight};
  return kinds[int(type)];
}

// Which sides a per-side field is shown for, relative to the selected side.
struct SideScope {
  bool selected = false;
  bool previous = false;  // the side before the selected one in its loop
  bool next = false;      // the side after it
  bool all = false;       // every side of every loop
  bool any() const { return selected || previous || next || all; }
};

// The iso-line levels of one field type: `count` evenly spaced ones, or the
// values listed in `list` if it holds any.
struct Levels {
  int count = 9;
  std::string list;  // numbers separated by spaces, commas or semicolons
};

// The numbers in a list such as "0.1 0.25, 0.5"; what is not a number is skipped.
inline std::vector<double> parseLevels(std::string_view text) {
  std::vector<double> values;
  std::size_t at = 0;
  while (at < text.size()) {
    const std::size_t end = std::min(text.find_first_of(" ,;\t", at), text.size());
    if (end > at) {
      // std::from_chars for double is not available on every platform we build for.
      const std::string token(text.substr(at, end - at));
      char* stop = nullptr;
      const double value = std::strtod(token.c_str(), &stop);
      if (stop == token.c_str() + token.size() && std::isfinite(value)) values.push_back(value);
    }
    at = end + 1;
  }
  return values;
}

// A side of the evaluated patch by its running number over all loops (the
// order of Evaluation::outline), as loop and side within the loop.
struct SideRef {
  int loop = 0, side = 0;
};
inline int sideCount(const patch::Evaluation& e) {
  int count = 0;
  for (int loop = 0; loop < e.loops(); ++loop) count += e.sides(loop);
  return count;
}
inline SideRef sideRef(const patch::Evaluation& e, int running) {
  for (int loop = 0; loop < e.loops(); ++loop) {
    if (running < e.sides(loop)) return {loop, running};
    running -= e.sides(loop);
  }
  return {0, 0};
}
inline int runningIndex(const patch::Evaluation& e, SideRef ref) {
  int index = ref.side;
  for (int loop = 0; loop < ref.loop; ++loop) index += e.sides(loop);
  return index;
}

struct Inspector {
  int side = 0;  // the selected side: running number over all loops of the evaluated patch
  SideScope h, s, sideBlend;
  // Of the implicit local parameters.  `distance`: the distances of the
  // sides in the scope.  `viewDistance`, `viewWeight`: what the h of the
  // SELECTED side is formed from (patch::Evaluation::implicitView) — the
  // scope then chooses among the curves of that view: the side itself, the
  // previous and the next side as that h takes them — where an h-width has
  // cut the neighbour in two, the piece next to the side, which is the
  // neighbour in the formula —, or all of them (the far pieces included).
  SideScope distance, viewDistance, viewWeight;
  bool controlBlend = false;  // blend of the control point selected for editing
  bool deficiency = false;
  // Blends of sides and of control points share their levels.
  Levels hLevels, sLevels, blendLevels, deficiencyLevels;
  // The two kinds of distance share their levels.
  Levels distanceLevels, weightLevels;
  // The field that lifts the domain to a height field ("level surface"), if any.
  std::optional<FieldType> height;

  const SideScope* scope(FieldType type) const {
    switch (type) {
      case FieldType::H: return &h;
      case FieldType::S: return &s;
      case FieldType::SideBlend: return &sideBlend;
      case FieldType::Distance: return &distance;
      case FieldType::ViewDistance: return &viewDistance;
      case FieldType::ViewWeight: return &viewWeight;
      default: return nullptr;
    }
  }
  const Levels& levels(FieldType type) const {
    switch (type) {
      case FieldType::H: return hLevels;
      case FieldType::S: return sLevels;
      case FieldType::Deficiency: return deficiencyLevels;
      case FieldType::Distance:
      case FieldType::ViewDistance: return distanceLevels;
      case FieldType::ViewWeight: return weightLevels;
      default: return blendLevels;
    }
  }
  bool shows(FieldType type) const {
    if (const SideScope* sides = scope(type)) return sides->any();
    return type == FieldType::ControlBlend ? controlBlend : deficiency;
  }

  // One field to draw.
  struct Request {
    FieldType type;
    patch::FieldId id;
    bool emphasized;  // of the selected side (or not tied to a side): drawn in the full colour
  };

  // Everything ticked that the evaluated patch has.  `controlPoint` is the
  // control point selected for editing, if one is.
  std::vector<Request> requests(const patch::Evaluation& e, const std::optional<patch::Handle>& controlPoint) const {
    std::vector<Request> result;
    const int count = sideCount(e);
    if (count == 0) return result;
    const SideRef chosen = sideRef(e, std::clamp(side, 0, count - 1));
    const int inLoop = e.sides(chosen.loop);
    for (FieldType type : {FieldType::H, FieldType::S, FieldType::SideBlend, FieldType::Distance}) {
      const SideScope& sides = *scope(type);
      if (!sides.any() || !e.has(fieldKind(type))) continue;
      // The selected side first; no side twice.
      std::vector<SideRef> shown;
      const auto add = [&](SideRef ref) {
        if (std::none_of(shown.begin(), shown.end(),
                         [&](const SideRef& r) { return r.loop == ref.loop && r.side == ref.side; }))
          shown.push_back(ref);
      };
      if (sides.selected || sides.all) add(chosen);
      if (sides.previous || sides.all) add({chosen.loop, (chosen.side + inLoop - 1) % inLoop});
      if (sides.next || sides.all) add({chosen.loop, (chosen.side + 1) % inLoop});
      if (sides.all)
        for (int i = 0; i < count; ++i) add(sideRef(e, i));
      for (const SideRef& ref : shown)
        result.push_back({type, {fieldKind(type), ref.loop, ref.side, 0, 0},
                          ref.loop == chosen.loop && ref.side == chosen.side});
    }
    // What the h of the selected side is formed from: the curves of its
    // view that the scope names.  The side's own curve counts as selected.
    for (FieldType type : {FieldType::ViewDistance, FieldType::ViewWeight}) {
      const SideScope& curves = *scope(type);
      if (!curves.any() || !e.has(fieldKind(type))) continue;
      const std::vector<patch::Evaluation::ImplicitEntry> view = e.implicitView(chosen.loop, chosen.side);
      const int previous = (chosen.side + inLoop - 1) % inLoop, next = (chosen.side + 1) % inLoop;
      for (std::size_t k = 0; k < view.size(); ++k) {
        // (All the sides of a hole have the one circle.)
        const bool sameLoop = view[k].loop == chosen.loop;
        const bool own = sameLoop && (chosen.loop > 0 || view[k].side == chosen.side);
        // The neighbour of the formula: the piece that touches the side.
        const bool before = view[k].side == previous && view[k].to == 1.0;
        const bool after = view[k].side == next && view[k].from == 0.0;
        const bool shown = curves.all || (curves.selected && own) ||
                           (chosen.loop == 0 && sameLoop && ((curves.previous && before) || (curves.next && after)));
        if (shown) result.push_back({type, {fieldKind(type), chosen.loop, chosen.side, 0, int(k)}, own});
      }
    }
    if (controlBlend && controlPoint &&
        (controlPoint->kind == patch::Handle::Control || controlPoint->kind == patch::Handle::Net) &&
        e.has(patch::FieldId::ControlBlend))
      result.push_back({FieldType::ControlBlend,
                        {patch::FieldId::ControlBlend, controlPoint->loop, controlPoint->side, controlPoint->row,
                         controlPoint->column},
                        true});
    if (deficiency && e.has(patch::FieldId::Deficiency))
      result.push_back({FieldType::Deficiency, {patch::FieldId::Deficiency, 0, 0, 0, 0}, true});
    return result;
  }

  // The levels at which a field of `type` with the given values is drawn:
  // the listed ones, or `count` evenly spaced ones — over [0, 1] for the
  // parameters, between 0 and the maximum for blends, distances and
  // weights, between the extremes for the deficiency.
  std::vector<double> levelsFor(FieldType type, const std::vector<double>& values) const {
    const Levels& chosen = levels(type);
    std::vector<double> listed = parseLevels(chosen.list);
    if (!listed.empty()) return listed;
    af::Range range{0.0, 1.0};
    if (type != FieldType::H && type != FieldType::S && !values.empty()) {
      const auto [lo, hi] = std::minmax_element(values.begin(), values.end());
      range = {type == FieldType::Deficiency ? *lo : 0.0, *hi};
    }
    return af::evenLevels(range, chosen.count);
  }
  // The levels of a distance carried on beyond its largest value in the
  // domain, in the same steps, up to `upTo`: for the iso-lines out of the
  // domain.  (Levels given as a list stay as they are.)
  std::vector<double> levelsUpTo(FieldType type, const std::vector<double>& values, double upTo) const {
    std::vector<double> result = levelsFor(type, values);
    if (result.empty() || !parseLevels(levels(type).list).empty()) return result;
    const double step = result.size() > 1 ? result[1] - result[0] : result[0];
    if (!(step > 0) || !std::isfinite(upTo)) return result;
    constexpr std::size_t kMost = 240;  // (a small domain in a wide margin)
    while (result.size() < kMost) {
      const double level = result.back() + step;
      if (!(level <= upTo)) break;
      result.push_back(level);
    }
    return result;
  }
};
