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

if(NOT EXISTS "${PROJECT_SOURCE_DIR}/extern/applet-framework/CMakeLists.txt")
  message(FATAL_ERROR "extern/ is empty: run `git submodule update --init` (not --recursive).")
endif()

# The framework defines Eigen3::Eigen (the one Eigen of this build), doctest,
# af_flags, af_geom, af and af_add_applet().
add_subdirectory(extern/applet-framework)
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
