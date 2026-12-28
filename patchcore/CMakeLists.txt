# patchcore — the patch model, its file formats, editing and evaluation.
#
# The public headers (include/patch/) use only the framework's geometry kernel
# types; transfinite, libcdgbs, libgeom and OpenMesh are private to src/.

add_library(patchcore STATIC
  src/biharmonic_spatch.cc
  src/cdgbs.cc
  src/constraints.cc
  src/distortion.cc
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
set(patchcore_test_files
  biharmonic
  biharmonic_spatch
  constraints
  distortion
  formats
  groups
  hybrid_gb
  model
  more_transfinite
  evaluation
  reference
  ribbons
  sides
  spatch
  template
  template_layout)
set(patchcore_test_sources tests/main.cc)
foreach(file IN LISTS patchcore_test_files)
  list(APPEND patchcore_test_sources tests/test_${file}.cc)
endforeach()
patchcore_program(patchcore_tests ${patchcore_test_sources})
# (test_template_layout.cc tests what is internal: src/template_layout.hh.)
target_include_directories(patchcore_tests PRIVATE src)
target_link_libraries(patchcore_tests PRIVATE
  doctest::doctest ams_transfinite_utils ams_libcdgbs)
target_compile_definitions(patchcore_tests PRIVATE
  PATCH_DATA_DIR="${PROJECT_SOURCE_DIR}/data")
# One test per source file, so that `ctest -j` runs them side by side: the suite is many
# cases of a second or so, a minute in a row.  (All of them in one go: run patchcore_tests.)
foreach(file IN LISTS patchcore_test_files)
  add_test(NAME patchcore.${file} COMMAND patchcore_tests "--source-file=*test_${file}.cc")
endforeach()
