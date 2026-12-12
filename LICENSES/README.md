# Third-party components

applet-multisided's own code is under the MIT licence ([../LICENSE](../LICENSE)).
It is built from, and its binaries contain, the components below.

> **Triangle restricts the whole applet.**  Triangle is *not* free software: it
> is free for private, research and institutional use, and may not be
> distributed as part of a commercial system without an arrangement with its
> author.  Since the curved-domain patches cannot be meshed without it, this
> applies to every build and deployment of applet-multisided.

| Component | Used for | Licence | Notice |
|---|---|---|---|
| [applet-framework](https://github.com/VaitkusM/applet-framework) | application, rendering, geometry kernel | MIT | [applet-framework.txt](applet-framework.txt); the components it brings into the build (Dear ImGui, nlohmann/json, stb, its environment map, the Emscripten run-time library and emscripten-glfw in the browser, GLFW and glad on the desktop): [framework-components.txt](framework-components.txt) |
| [transfinite](https://github.com/salvipeter/transfinite) | the patches over a polygonal domain: side-based, generalized Coons, midpoint, composite ribbon, C0 Coons, elastic, harmonic, Generalized Bezier, Hybrid GB, S-patch | MIT | [transfinite.txt](transfinite.txt) |
| [libgeom](https://github.com/salvipeter/libgeom) | vectors and B-splines of both patch libraries | MIT | [libgeom.txt](libgeom.txt) |
| [libcdgbs](https://github.com/VaitkusM/libcdgbs) | Generalized B-spline patches over curved domains | "MIT" according to its README; **the repository has no LICENSE file** | [libcdgbs.txt](libcdgbs.txt) |
| [OpenMesh](https://www.graphics.rwth-aachen.de/software/openmesh/) | mesh data structure of libcdgbs | BSD 3-Clause | [OpenMesh.txt](OpenMesh.txt) |
| [Eigen](https://eigen.tuxfamily.org) 3.4.1 | linear algebra | MPL 2.0 (built with `EIGEN_MPL2_ONLY`) | [Eigen.txt](Eigen.txt) |
| [Triangle](https://www.cs.cmu.edu/~quake/triangle.html), in [libigl's C++ port](https://github.com/libigl/triangle) | meshing of the patch domains | Shewchuk's licence: **non-commercial use only**, notice must be kept | [Triangle.txt](Triangle.txt) |

The biharmonic S-patch (`patchcore/src/biharmonic_spatch.cc`) is this
repository's own code, written after the method of P. Salvi, *G1 hole filling
with S-patches made easy* ([arXiv:2002.11109](http://arxiv.org/abs/2002.11109))
and following, step by step, his reference implementation
[biharmonic-spatch](https://github.com/salvipeter/biharmonic-spatch)
(`spatch.jl`), none of whose code is included.  **That repository has no
LICENSE file.**

The sample files in `data/` come from transfinite and libcdgbs; see
[../data/README.md](../data/README.md).

The build puts all of these notices into one file, `licenses.txt`, which is
published beside the applet's page; the applet's *About* window says so.
