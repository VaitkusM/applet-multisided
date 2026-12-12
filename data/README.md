# Sample patches

Small examples copied unchanged from the two patch libraries; they are bundled
with the applet and used by the tests.

| File | From | What |
|---|---|---|
| `cagd86.lop` | transfinite, `models/` | loop of 5 cubic B-spline curves |
| `pocket6sided.lop` | transfinite, `models/` | loop of 6 B-spline curves |
| `cagd86.gbp` | transfinite, `models/` | 5-sided Generalized Bezier net of degree 5 |
| `cagd86.sp` | transfinite, `models/` | 5-sided S-patch net of depth 8 (495 control points) |
| `Pocket6.gbp` | libcdgbs, `examples/` | 6-sided Generalized Bezier net of degree 3 |
| `patch-1.mgbs` | libcdgbs, `examples/` | 4 cubic Bezier ribbons |
| `pd-pocket.mgbs` | libcdgbs, `examples/` | 8 cubic Bezier ribbons, two of the corners smooth |
| `DoubleVB.gbs` | libcdgbs, `examples/` | 8 cubic B-spline ribbons with two or three rows |
| `Pocket.cgb` | libcdgbs, `examples/` | 8 quintic Bezier ribbons |
| `threeloops.mlp` | libcdgbs, `examples/` | Bezier ribbons around a domain with two holes |
| `VShape_hole.mgbs` | libcdgbs, `examples/` | 6 B-spline ribbons and a hole bounded by one closed ribbon |
| `VShape.ngbs` | libcdgbs, `examples/` | 6 B-spline ribbons with the scalar functions of constrained ribbons (here `alpha = 1`, `beta = 0`) |

The formats are described in `extern/libcdgbs/doc/format_specs/` and in
`patchcore/include/patch/model.hh` (`patch::load`).  For the licences of the
two libraries see [`../LICENSES`](../LICENSES/README.md).
