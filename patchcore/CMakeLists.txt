# patchcore — the patch model, its file formats, editing and evaluation.
#
# The public headers (include/patch/) use only the framework's geometry kernel
# types; transfinite, libcdgbs, libgeom and OpenMesh are private to src/.

add_library(patchcore STATIC
  src/biharmonic_spatch.cc
  src/cdgbs.cc
  src/constraints.cc
  src/evaluator.cc
  src/formats.cc
  src/model.cc
  src/template_layout.cc
  src/transfinite.cc)
target_include_directories(patchcore PUBLIC include)
target_link_libraries(patchcore PUBLIC af_geom PRIVATE ams_transfinite ams_libcdgbs)
af_enable_warnings(patchcore)
if(NOT MSVC)
  # As for the libraries (cmake/ThirdParty.cmake): no fused multiply-add, so
  # that all platforms compute the same numbers.
  target_compile_options(patchcore PRIVATE -ffp-contract=off)
endif()

if(NOT AMS_BUILD_TESTS)
  return()
endif()

# Command-line programs run under node in the browser build (ctest uses
# CMAKE_CROSSCOMPILING_EMULATOR); NODERAWFS gives them the host's files.
function(patchcore_program name)
  add_executable(${name} ${ARGN})
  target_link_libraries(${name} PRIVATE patchcore)
  af_enable_warnings(${name})
  if(EMSCRIPTEN)
    target_link_options(${name} PRIVATE
      -sNODERAWFS=1 -sALLOW_MEMORY_GROWTH -sSTACK_SIZE=4MB)
  endif()
endfunction()

patchcore_program(patchcli cli/patchcli.cc)

# The tests compare against the libraries used directly, so they link them too.
patchcore_program(patchcore_tests
  tests/main.cc
  tests/test_biharmonic.cc
  tests/test_biharmonic_spatch.cc
  tests/test_constraints.cc
  tests/test_formats.cc
  tests/test_groups.cc
  tests/test_hybrid_gb.cc
  tests/test_model.cc
  tests/test_more_transfinite.cc
  tests/test_evaluation.cc
  tests/test_reference.cc
  tests/test_ribbons.cc
  tests/test_sides.cc
  tests/test_spatch.cc
  tests/test_template.cc
  tests/test_template_layout.cc)
# (test_template_layout.cc tests what is internal: src/template_layout.hh.)
target_include_directories(patchcore_tests PRIVATE src)
target_link_libraries(patchcore_tests PRIVATE
  doctest::doctest ams_transfinite_utils ams_libcdgbs)
target_compile_definitions(patchcore_tests PRIVATE
  PATCH_DATA_DIR="${PROJECT_SOURCE_DIR}/data")
add_test(NAME patchcore COMMAND patchcore_tests)
