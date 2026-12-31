# applet-multisided — a browser viewer / editor for one ribbon-based
# multi-sided surface patch.
#
# Targets
#   patchcore           the patch model, file formats, editing and evaluation
#                       (no graphics; see patchcore/include/patch/)
#   patchcli            command-line evaluator                   (patchcore/cli)
#   patchcore_tests     unit tests, run by ctest                 (patchcore/tests)
#   config_format_tests the format of configuration files, by ctest (tests/)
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

# The format of configuration files across versions (src/config_format.hh): plain JSON,
# tested by itself.
if(AMS_BUILD_TESTS)
  add_executable(config_format_tests tests/test_config_format.cc)
  target_include_directories(config_format_tests PRIVATE src)
  target_link_libraries(config_format_tests PRIVATE doctest::doctest nlohmann_json::nlohmann_json af_flags)
  af_enable_warnings(config_format_tests)
  if(EMSCRIPTEN)
    target_link_options(config_format_tests PRIVATE -sNODERAWFS=1 -sALLOW_MEMORY_GROWTH -sSTACK_SIZE=4MB)
  endif()
  add_test(NAME applet.config_format COMMAND config_format_tests)
endif()

# The licence notices of everything the applet is built from, in one file
# that is published beside the page (the About window of the applet points to
# it).  Written anew only when its text changes.
set(notices "applet-multisided\nhttps://github.com/VaitkusM/applet-multisided\n\n")
string(APPEND notices
  "NOT FREE FOR COMMERCIAL USE.  The patch domains are meshed by Triangle\n"
  "(J. R. Shewchuk), which is free for private, research and institutional\n"
  "use and may be distributed as part of a commercial system only by\n"
  "arrangement with its author; see its notice below.\n\n"
  "The applet's own code is under the MIT licence.  It is built from, and\n"
  "contains, the components whose notices follow.\n")
foreach(notice LICENSE LICENSES/applet-framework.txt LICENSES/framework-components.txt
               LICENSES/transfinite.txt LICENSES/libgeom.txt LICENSES/libcdgbs.txt
               LICENSES/OpenMesh.txt LICENSES/Eigen.txt LICENSES/Triangle.txt)
  file(READ "${PROJECT_SOURCE_DIR}/${notice}" text)
  string(APPEND notices "\n\n======================================================================\n"
                        "${notice}\n"
                        "======================================================================\n\n${text}")
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${PROJECT_SOURCE_DIR}/${notice}")
endforeach()
file(WRITE "${PROJECT_BINARY_DIR}/licenses.txt.new" "${notices}")
execute_process(COMMAND "${CMAKE_COMMAND}" -E copy_if_different
  "${PROJECT_BINARY_DIR}/licenses.txt.new" "${PROJECT_BINARY_DIR}/licenses.txt")

if(AF_BUILD_GUI)
  af_add_applet(applet-multisided
    TITLE "Multi-sided patches"
    SOURCES src/main.cc src/display.cc src/interface.cc src/commands.cc src/config.cc
    DATA data
    FILES "${PROJECT_BINARY_DIR}/licenses.txt"
    LIBS patchcore)
  # The commit the applet is built from, shown on its menu bar: a header made
  # at every build (cmake/BuildInfo.cmake), which changes only with the commit.
  add_custom_target(build_info
    COMMAND "${CMAKE_COMMAND}" "-DSOURCE_DIR=${PROJECT_SOURCE_DIR}"
            "-DOUTPUT=${PROJECT_BINARY_DIR}/generated/build_info.hh"
            -P "${PROJECT_SOURCE_DIR}/cmake/BuildInfo.cmake"
    BYPRODUCTS "${PROJECT_BINARY_DIR}/generated/build_info.hh"
    COMMENT "The commit of this build"
    VERBATIM)
  add_dependencies(applet-multisided build_info)
  target_include_directories(applet-multisided PRIVATE "${PROJECT_BINARY_DIR}/generated")
endif()
