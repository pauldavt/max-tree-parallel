cmake_minimum_required(VERSION 3.20)
project(pmt VERSION 0.1.0 LANGUAGES CXX)

# pmt as the top-level project, or added by another with add_subdirectory:
# then it leaves the build types and flags alone and builds only the library
# (pmt::pmt), unless its options are set.
string(COMPARE EQUAL "${CMAKE_SOURCE_DIR}" "${PROJECT_SOURCE_DIR}" PMT_IS_TOP_LEVEL)

if(PMT_IS_TOP_LEVEL)
  # Two build types only: Release (default) and Debug.
  # Both use the same optimization flags; Debug adds debug info and keeps
  # assert() enabled, Release defines NDEBUG.
  set(PMT_BUILD_TYPES Debug Release)
  get_property(is_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
  if(is_multi_config)
    set(CMAKE_CONFIGURATION_TYPES ${PMT_BUILD_TYPES} CACHE STRING "Build types" FORCE)
  else()
    if(NOT CMAKE_BUILD_TYPE)
      set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
    endif()
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS ${PMT_BUILD_TYPES})
    if(NOT CMAKE_BUILD_TYPE IN_LIST PMT_BUILD_TYPES)
      message(FATAL_ERROR "CMAKE_BUILD_TYPE must be Debug or Release, got '${CMAKE_BUILD_TYPE}'")
    endif()
  endif()

  # Replace CMake's per-type defaults so both builds optimize identically.
  if(MSVC)
    set(PMT_OPT_FLAGS "/O2")
    set(PMT_DEBUG_INFO "/Zi")
  else()
    set(PMT_OPT_FLAGS "-O3")
    set(PMT_DEBUG_INFO "-g")
  endif()
  set(CMAKE_CXX_FLAGS_RELEASE "${PMT_OPT_FLAGS} -DNDEBUG")
  set(CMAKE_CXX_FLAGS_DEBUG "${PMT_OPT_FLAGS} ${PMT_DEBUG_INFO}")
  set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(PMT_NATIVE "Optimize for the build machine's CPU (-march=native)" ON)
option(PMT_BUILD_TESTS "Build the tests" ${PMT_IS_TOP_LEVEL})
option(PMT_BUILD_BENCHMARKS "Build the benchmarks and the demo (only for timing work)" OFF)
option(PMT_BUILD_APPS "Build the applications that need OpenCV (if found)" ${PMT_IS_TOP_LEVEL})
option(PMT_BUILD_PYTHON "Build the Python module pypmt (if Python and pybind11 are found)" ${PMT_IS_TOP_LEVEL})
option(PMT_PYTHON_INDEX64 "pypmt: also 64-bit indices, for images of 2^32 - 1 pixels or more" OFF)

# Warnings and -march=native for this project's own targets.
include(CheckCXXCompilerFlag)
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
check_cxx_compiler_flag(-march=native PMT_HAS_MARCH_NATIVE)
if(PMT_NATIVE AND NOT PMT_HAS_MARCH_NATIVE)
  message(STATUS "PMT_NATIVE: compiler does not support -march=native, skipping")
endif()

function(pmt_set_options target)
  if(MSVC)
    target_compile_options(${target} PRIVATE /W4)
  else()
    target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
  endif()
  if(PMT_NATIVE AND PMT_HAS_MARCH_NATIVE)
    target_compile_options(${target} PRIVATE -march=native)
  endif()
endfunction()

# The library: header-only (include/pmt/), parallel loops through
# pmt/parallel/numa.hpp (ThreadPool), NUMA-aware.
find_package(Threads REQUIRED)
add_library(pmt_lib INTERFACE)
add_library(pmt::pmt ALIAS pmt_lib)
set_target_properties(pmt_lib PROPERTIES EXPORT_NAME pmt)
target_include_directories(pmt_lib INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_compile_features(pmt_lib INTERFACE cxx_std_20)
target_link_libraries(pmt_lib INTERFACE Threads::Threads)

# Install: headers, the target and a package config, for
# find_package(pmt) and target_link_libraries(... pmt::pmt).
install(DIRECTORY include/pmt DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES LICENSE DESTINATION ${CMAKE_INSTALL_DATAROOTDIR}/licenses/pmt)
install(TARGETS pmt_lib EXPORT pmtTargets)
install(EXPORT pmtTargets NAMESPACE pmt:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/pmt)
configure_package_config_file(cmake/pmtConfig.cmake.in ${CMAKE_CURRENT_BINARY_DIR}/pmtConfig.cmake
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/pmt)
write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/pmtConfigVersion.cmake
  COMPATIBILITY SameMinorVersion ARCH_INDEPENDENT)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/pmtConfig.cmake ${CMAKE_CURRENT_BINARY_DIR}/pmtConfigVersion.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/pmt)

# Code only the tests and benchmarks use (tests/support/, included as
# "support/..."): test images (noise), the references (union-find max-tree,
# sequential scans) and the checks of max-trees.
if(PMT_BUILD_TESTS OR PMT_BUILD_BENCHMARKS)
  add_library(pmt_testing STATIC tests/support/noise.cpp)
  target_include_directories(pmt_testing PUBLIC tests)
  target_link_libraries(pmt_testing PUBLIC pmt::pmt)
  pmt_set_options(pmt_testing)
endif()

if(PMT_BUILD_TESTS)
  enable_testing()
  # ctest -L quick: fewer cases and types on small images, to find bugs
  # (tests/support/quick.hpp); ctest -L full: everything. A test without a
  # quick set (QUICK off) is the same in both.
  function(pmt_add_test name source quick)
    add_executable(${name} ${source})
    target_link_libraries(${name} PRIVATE pmt_testing)
    pmt_set_options(${name})
    if(quick)
      add_test(NAME ${name}_quick COMMAND ${name} quick)
      set_tests_properties(${name}_quick PROPERTIES LABELS quick)
      add_test(NAME ${name} COMMAND ${name})
      set_tests_properties(${name} PROPERTIES LABELS full)
    else()
      add_test(NAME ${name} COMMAND ${name})
      set_tests_properties(${name} PROPERTIES LABELS "quick;full")
    endif()
  endfunction()
  pmt_add_test(test_blocks tests/test_blocks.cpp OFF)
  pmt_add_test(test_maxtree tests/test_maxtree.cpp OFF)
  pmt_add_test(test_partition tests/test_partition.cpp ON)
  pmt_add_test(test_attribute tests/test_attribute.cpp ON)
  pmt_add_test(test_filter tests/test_filter.cpp ON)
  pmt_add_test(test_radix_sort tests/test_radix_sort.cpp OFF)
  pmt_add_test(test_random tests/test_random.cpp OFF)
  pmt_add_test(test_executor tests/test_executor.cpp OFF)
endif()

# Benchmarks (off by default: only for timing work), and the demo: max-trees
# of noise, timed and checked (bench/maxtree_demo.cpp).
if(PMT_BUILD_BENCHMARKS)
  add_executable(maxtree_demo bench/maxtree_demo.cpp)
  target_link_libraries(maxtree_demo PRIVATE pmt_testing)
  pmt_set_options(maxtree_demo)

  add_executable(select_bench bench/select_bench.cpp)
  target_link_libraries(select_bench PRIVATE pmt::pmt)
  pmt_set_options(select_bench)

  add_executable(attribute_bench bench/attribute_bench.cpp)
  target_link_libraries(attribute_bench PRIVATE pmt_testing)
  pmt_set_options(attribute_bench)

  add_executable(quantile_bench bench/quantile_bench.cpp)
  target_link_libraries(quantile_bench PRIVATE pmt_testing)
  pmt_set_options(quantile_bench)

  add_executable(scan_bench bench/scan_bench.cpp)
  target_link_libraries(scan_bench PRIVATE pmt_testing)
  pmt_set_options(scan_bench)

  add_executable(filter_bench bench/filter_bench.cpp)
  target_link_libraries(filter_bench PRIVATE pmt_testing)
  pmt_set_options(filter_bench)

  add_executable(maxtree_bench bench/maxtree_bench.cpp)
  target_link_libraries(maxtree_bench PRIVATE pmt_testing)
  pmt_set_options(maxtree_bench)
endif()

# Applications on OpenCV (image input and output); skipped without it.
if(PMT_BUILD_APPS)
  find_package(OpenCV QUIET COMPONENTS core imgcodecs)
  if(OpenCV_FOUND)
    message(STATUS "Using OpenCV ${OpenCV_VERSION}: building area_filter and volume_filter_example")
    foreach(app area_filter volume_filter_example)
      add_executable(${app} apps/${app}.cpp)
      target_include_directories(${app} SYSTEM PRIVATE ${OpenCV_INCLUDE_DIRS})
      target_link_libraries(${app} PRIVATE pmt::pmt ${OpenCV_LIBS})
      pmt_set_options(${app})
    endforeach()
  else()
    message(STATUS "OpenCV not found: the apps are not built")
  endif()
endif()

# Python module pypmt (python/pypmt.cpp, pybind11; pip install pybind11): CMake
# finds pybind11 through Python; skipped without either.
if(PMT_BUILD_PYTHON)
  find_package(Python QUIET COMPONENTS Interpreter Development.Module)
  if(Python_FOUND)
    execute_process(COMMAND ${Python_EXECUTABLE} -m pybind11 --cmakedir
                    OUTPUT_VARIABLE PMT_PYBIND11_DIR OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    find_package(pybind11 CONFIG QUIET HINTS ${PMT_PYBIND11_DIR})
  endif()
endif()
if(PMT_BUILD_PYTHON AND NOT (Python_FOUND AND pybind11_FOUND))
  message(STATUS "Python or pybind11 not found: pypmt is not built")
elseif(PMT_BUILD_PYTHON)
  message(STATUS "Using Python ${Python_VERSION} and pybind11 ${pybind11_VERSION}: building pypmt")
  pybind11_add_module(pypmt python/pypmt.cpp)
  target_link_libraries(pypmt PRIVATE pmt::pmt)
  target_compile_definitions(pypmt PRIVATE PMT_PYTHON_INDEX64=$<BOOL:${PMT_PYTHON_INDEX64}>)
  pmt_set_options(pypmt)

  # pmt_jit.py (user-defined leaffix attributes compiled at run time), next
  # to the module, with this build's compiler, flags and include paths.
  if(MSVC)
    message(STATUS "pmt_jit needs GCC or Clang: not generated")
  else()
    set(PMT_JIT_FLAGS "-std=c++20 ${CMAKE_CXX_FLAGS_RELEASE}")
    if(PMT_NATIVE AND PMT_HAS_MARCH_NATIVE)
      string(APPEND PMT_JIT_FLAGS " -march=native")
    endif()
    set(PMT_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR})
    configure_file(python/pmt_jit.py.in ${CMAKE_BINARY_DIR}/pmt_jit.py @ONLY)
  endif()
endif()
