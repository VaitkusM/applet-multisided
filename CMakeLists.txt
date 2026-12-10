# applet-multisided — a browser viewer / editor for one ribbon-based
# multi-sided surface patch.
#
# Targets
#   patchcore           the patch model, file formats, editing and evaluation
#                       (no graphics; see patchcore/include/patch/)
#   patchcli            command-line evaluator                   (patchcore/cli)
#   patchcore_tests     unit tests, run by ctest                 (patchcore/tests)
#   applet-multisided   the applet                               (src/)
#
# Build:  cmake --preset native && cmake --build --preset native && ctest --preset native
#         (and the same with `web` after `source extern/applet-framework/tools/env.sh`)

cmake_minimum_required(VERSION 3.24)
project(applet-multisided VERSION 0.1.0 LANGUAGES C CXX)

option(AMS_BUILD_TESTS "Build patchcore's unit tests and command-line tool" ON)

# The framework is a git submodule; point AF_FRAMEWORK_DIR elsewhere to build
# against a local checkout while developing both together.
set(AF_FRAMEWORK_DIR "${PROJECT_SOURCE_DIR}/extern/applet-framework" CACHE PATH
    "applet-framework source directory")
if(NOT EXISTS "${AF_FRAMEWORK_DIR}/CMakeLists.txt")
  message(FATAL_ERROR "extern/ is empty: run `git submodule update --init` (not --recursive).")
endif()
set(AF_BUILD_TESTS OFF CACHE BOOL "" FORCE)      # the framework tests itself in its own CI
set(AF_FETCH_DOCTEST ${AMS_BUILD_TESTS} CACHE BOOL "" FORCE)   # ... but patchcore's tests need doctest
set(AF_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)

# The framework defines Eigen3::Eigen (the one Eigen of this build), doctest,
# af_flags, af_geom, af and af_add_applet().
add_subdirectory("${AF_FRAMEWORK_DIR}" applet-framework)
include(cmake/ThirdParty.cmake)

if(AMS_BUILD_TESTS)
  enable_testing()
endif()
add_subdirectory(patchcore)

if(AF_BUILD_GUI)
  af_add_applet(applet-multisided
    TITLE "Multi-sided patches"
    SOURCES src/main.cc
    DATA data
    LIBS patchcore)
endif()
