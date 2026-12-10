# applet-multisided

A browser applet for viewing and editing **one ribbon-based multi-sided
surface patch**: side-based, generalized Coons, midpoint and Generalized
Bezier patches from [transfinite](https://github.com/salvipeter/transfinite),
and Generalized B-spline patches over curved domains, with holes, from
[libcdgbs](https://github.com/VaitkusM/libcdgbs).  Built on
[applet-framework](https://github.com/VaitkusM/applet-framework): the same
C++ runs in the browser (WebAssembly) and on the desktop.

> Not for commercial use: the domain mesher, Triangle, does not allow it.
> See [LICENSES/](LICENSES/README.md).

## Build

Needs CMake >= 3.24, Ninja and a C++20 compiler; for the browser build also
the Emscripten SDK the framework pins (`extern/applet-framework/tools/setup-emsdk.sh`).

```sh
git clone https://github.com/VaitkusM/applet-multisided && cd applet-multisided
git submodule update --init          # NOT --recursive: nested submodules are not used

cmake --preset native && cmake --build --preset native && ctest --preset native
./build/native/applet-multisided

source extern/applet-framework/tools/env.sh
cmake --preset web && cmake --build --preset web && ctest --preset web
python3 -m http.server -d build/web/dist/applet-multisided 8000
```

## Layout

| Path | What |
|---|---|
| `patchcore/` | The patch model, file formats, editing and evaluation: a library without graphics. Start with `include/patch/model.hh` and `evaluator.hh`. |
| `patchcore/cli/` | `patchcli`: evaluate a file from the command line, time it, write OBJ. |
| `patchcore/tests/` | Unit tests (doctest), also run in WebAssembly under node. |
| `src/` | The applet. |
| `data/` | Sample patches bundled with the applet. |
| `cmake/ThirdParty.cmake` | How the libraries in `extern/` are built. |
| `extern/` | Git submodules: applet-framework, transfinite, libgeom, libcdgbs, OpenMesh, triangle. |

## For developers (and coding agents)

- `patchcore`'s public headers use the framework's `af_geom` types only; the
  libraries' types stay inside `patchcore/src/`.  `src/backend.hh` is the seam
  between the `Evaluator` and the two library families (`transfinite.cc`,
  `cdgbs.cc`).
- The libraries are not modified.  Their quirks are handled in
  `cmake/ThirdParty.cmake` and noted where they matter.
- Everything is built without floating-point contraction, and the domain
  boundary is rounded before meshing, so that both builds give the same
  vertices; `tests/test_reference.cc` holds the fingerprints.
- Always build and test both presets.

```sh
./build/native/patchcore/patchcli data/cagd86.gbp --type cdgbs --res 30 --out patch.obj
node build/web/patchcore/patchcli.js data/cagd86.gbp --type cdgbs --res 30
```

## Licence

MIT for the code of this repository, see [LICENSE](LICENSE); the third-party
components and their terms are in [LICENSES/](LICENSES/README.md).
