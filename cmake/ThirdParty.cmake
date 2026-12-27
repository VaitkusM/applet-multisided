# ThirdParty.cmake — the geometry libraries behind patchcore.
#
# Each library lives in a git submodule under extern/ and is built here from an
# explicit source list; none of the upstream CMake projects is run (they demand
# CMake 4, a system Eigen, their own nested submodules or precompiled headers).
# All targets
#   * compile as C++17 with warnings off — it is not our code;
#   * use the framework's Eigen (`Eigen3::Eigen`), the only Eigen in the build;
#   * get the framework's exception and SIMD flags, which under Emscripten must
#     be the same in every translation unit (see AfFlags.cmake);
#   * are compiled without floating-point contraction (fused multiply-add), so
#     that arm64, x86-64 and WebAssembly builds compute the same numbers — the
#     meshes of the curved domains depend on the last bit.
#
# Targets: ams_libgeom, ams_transfinite, ams_transfinite_utils, ams_openmesh,
#          ams_triangle, ams_libcdgbs.

include_guard(GLOBAL)

set(AMS_EXTERN "${PROJECT_SOURCE_DIR}/extern")
foreach(module libgeom transfinite libcdgbs OpenMesh triangle)
  if(NOT EXISTS "${AMS_EXTERN}/${module}/.git")
    message(FATAL_ERROR
      "extern/${module} is missing: run `git submodule update --init` (not --recursive).")
  endif()
endforeach()

# The framework's exception and SIMD settings (which must match everywhere),
# without its language level; no warnings; and no fused multiply-adds, so that
# the desktop and the WebAssembly build compute the same numbers.
add_library(ams_thirdparty_flags INTERFACE)
target_link_libraries(ams_thirdparty_flags INTERFACE af_abi_flags)
target_compile_options(ams_thirdparty_flags INTERFACE
  $<IF:$<BOOL:${MSVC}>,/w,-w;-ffp-contract=off>)
target_compile_definitions(ams_thirdparty_flags INTERFACE
  $<$<BOOL:${WIN32}>:NOMINMAX;_USE_MATH_DEFINES>)

# ams_third_party(<target> <dir> SOURCES <file>... [INCLUDE <dir>...] [FORCE_INCLUDE <header>...])
#
# A static C++17 library from files relative to <dir> (or absolute).  INCLUDE directories
# are public and marked SYSTEM, so the headers stay silent in our own
# warning-enabled code too.  FORCE_INCLUDE names standard headers that the
# sources use without including them.
function(ams_third_party target dir)
  cmake_parse_arguments(ARG "" "" "SOURCES;INCLUDE;FORCE_INCLUDE" ${ARGN})
  add_library(${target} STATIC)
  foreach(source ${ARG_SOURCES})
    cmake_path(ABSOLUTE_PATH source BASE_DIRECTORY "${dir}")
    target_sources(${target} PRIVATE "${source}")
  endforeach()
  set_target_properties(${target} PROPERTIES
    CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
  target_include_directories(${target} SYSTEM PUBLIC ${ARG_INCLUDE})
  target_link_libraries(${target} PRIVATE ams_thirdparty_flags)
  foreach(header ${ARG_FORCE_INCLUDE})
    target_compile_options(${target} PRIVATE
      "$<IF:$<BOOL:${MSVC}>,/FI${header},SHELL:-include ${header}>")
  endforeach()
endfunction()

# --- libgeom: vectors, B-spline curves and surfaces (MIT) ---------------------
ams_third_party(ams_libgeom "${AMS_EXTERN}/libgeom"
  INCLUDE "${AMS_EXTERN}/libgeom"
  FORCE_INCLUDE iterator
  SOURCES bspline.cc matrix2x2.cc matrix3x3.cc trimesh.cc vector.cc)

# --- transfinite: ribbon-based and control-point-based n-sided patches (MIT) --
# HAVE_LIBTRIANGLE stays undefined: only surface-biharmonic's irregular mesh
# would use Triangle, and we do not use that surface.
ams_third_party(ams_transfinite "${AMS_EXTERN}/transfinite/src/transfinite"
  INCLUDE "${AMS_EXTERN}/transfinite/src"
          "${AMS_EXTERN}/transfinite/src/transfinite"   # the library includes its own headers by bare name
  FORCE_INCLUDE iterator
  SOURCES
    domain.cc domain-angular.cc domain-circle.cc domain-circular.cc domain-regular.cc
    parameterization.cc parameterization-barycentric.cc parameterization-bilinear.cc
    parameterization-circular.cc parameterization-constrained-barycentric.cc
    parameterization-interconnected.cc parameterization-overlap.cc
    parameterization-parallel.cc parameterization-perp-polar.cc
    parameterization-polar.cc parameterization-superd.cc
    ribbon.cc ribbon-compatible.cc ribbon-compatible-with-handler.cc ribbon-coons.cc
    ribbon-nsided.cc ribbon-perpendicular.cc rmf.cc
    surface.cc surface-biharmonic.cc surface-c0coons.cc surface-composite-ribbon.cc
    surface-corner-based.cc surface-elastic.cc surface-generalized-bezier.cc
    surface-generalized-bezier-corner.cc surface-generalized-coons.cc
    surface-harmonic.cc surface-hybrid.cc surface-midpoint.cc surface-midpoint-coons.cc
    surface-nsided.cc surface-polar.cc surface-side-based.cc surface-spatch.cc
    surface-superd.cc utilities.cc)
target_link_libraries(ams_transfinite PUBLIC ams_libgeom PRIVATE Eigen3::Eigen)

# Its file readers (by file name); the tests use them as the reference for our
# own in-memory parsers.
ams_third_party(ams_transfinite_utils "${AMS_EXTERN}/transfinite/src/utils"
  INCLUDE "${AMS_EXTERN}/transfinite/src/utils"
  SOURCES bezier.cc gb-fit.cc io.cc nelder-mead.cc)
target_link_libraries(ams_transfinite_utils PUBLIC ams_transfinite PRIVATE Eigen3::Eigen)

# --- OpenMesh: the halfedge mesh of libcdgbs (BSD-3-Clause) --------------------
# Only the kernel and connectivity of OpenMesh/Core; neither its IO module nor
# OpenMesh/Tools is needed.
ams_third_party(ams_openmesh "${AMS_EXTERN}/OpenMesh/src/OpenMesh/Core"
  INCLUDE "${AMS_EXTERN}/OpenMesh/src"
  SOURCES
    Mesh/ArrayKernel.cc Mesh/BaseKernel.cc Mesh/PolyConnectivity.cc Mesh/TriConnectivity.cc
    System/omstream.cc Utils/BaseProperty.cc)
target_compile_definitions(ams_openmesh PUBLIC OM_STATIC_BUILD)

# --- Triangle: constrained Delaunay meshing of the domain ----------------------
# libigl's C++ port of J. R. Shewchuk's Triangle.  NOT free software: see
# LICENSES/Triangle.txt.  Its robust predicates rely on exact IEEE double
# arithmetic: no fused multiply-add (-ffp-contract=off), never -ffast-math.
# This port's triexit() throws std::runtime_error instead of calling exit().
ams_third_party(ams_triangle "${AMS_EXTERN}/triangle"
  INCLUDE "${AMS_EXTERN}/triangle"
  SOURCES triangle.cpp)
target_compile_definitions(ams_triangle PRIVATE TRILIBRARY ANSI_DECLARATORS NO_TIMER)
if(MSVC)
  target_compile_options(ams_triangle PRIVATE /fp:strict)
else()
  target_compile_options(ams_triangle PRIVATE -ffp-contract=off -fno-fast-math)
endif()

# --- libcdgbs: Generalized B-spline patches over curved domains ----------------
# Everything in src/ except the command-line example (Example.cpp) and
# WriteOBJ.cpp, which cmake/libcdgbs_no_obj_writer.cc replaces to keep
# OpenMesh's IO module out of the build.  Upstream builds with a precompiled
# header (<Eigen/Core>, OpenMesh's MeshIO.hh) that happened to provide the
# standard headers force-included here.
ams_third_party(ams_libcdgbs "${AMS_EXTERN}/libcdgbs/src"
  INCLUDE "${AMS_EXTERN}/libcdgbs/include"
  FORCE_INCLUDE vector numeric iomanip
  SOURCES
    BaseRefinement.cpp ConstrainedRibbon.cpp CornerCompatibility.cpp EvalBiharmonic.cpp GeomUtil.cpp
    LocalParameterization.cpp LoopFlattener.cpp MatrixUtil.cpp PolygonalDomain.cpp MedialTemplate.cpp Mesh.cpp
    PeriodicBSpline.cpp PeriodicRibbon.cpp ReadCGB.cpp ReadGBP.cpp ReadGBS.cpp ReadMGBS.cpp
    ReadMLP.cpp ReadNGBS.cpp RibbonConstraints.cpp SimpleDomain.cpp SimpleDomainParameters.cpp SimpleDomainZones.cpp
    SurfGBS.cpp TemplateBlends.cpp
    TemplateControl.cpp TemplateDomain.cpp TemplateLattice.cpp TemplatePatch.cpp
    TemplateSubdivision.cpp TriangleWrapper.cpp WriteMGBS.cpp
    "${PROJECT_SOURCE_DIR}/cmake/libcdgbs_no_obj_writer.cc")
target_link_libraries(ams_libcdgbs
  PUBLIC ams_libgeom ams_openmesh Eigen3::Eigen
  PRIVATE ams_triangle)
