cmake_minimum_required(VERSION 3.24)

project(GaussQuad
  VERSION 1.2.0
  DESCRIPTION "Header-only C++ library for Gaussian quadrature"
  LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_BINARY_DIR)
  message(FATAL_ERROR "In-source builds are not allowed. Make a separate build "
                      "directory and run CMake from there. You may need to "
                      "remove CMakeCache.txt.")
endif()

include(GNUInstallDirs)

# Whether this is the top-level project, which decides whether the developer
# targets are defined by default.
if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  set(GAUSSQUAD_IS_TOP_LEVEL ON)
else()
  set(GAUSSQUAD_IS_TOP_LEVEL OFF)
endif()

# Collect developer binaries in one place, but only when this is the top-level
# project: setting these unconditionally would relocate a parent project's
# output too.
if(GAUSSQUAD_IS_TOP_LEVEL)
  set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
  set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
  set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
endif()

option(GAUSSQUAD_BUILD_EXAMPLES "Build the GaussQuad examples" ${GAUSSQUAD_IS_TOP_LEVEL})
option(GAUSSQUAD_BUILD_TESTS    "Build the GaussQuad tests"    ${GAUSSQUAD_IS_TOP_LEVEL})
option(GAUSSQUAD_INSTALL        "Generate the GaussQuad install rules" ${GAUSSQUAD_IS_TOP_LEVEL})
option(GAUSSQUAD_BUILD_DOCS     "Add a target building the Doxygen manual" OFF)

# The NumericConcepts revision fetched when none is installed. The default
# is a fixed revision (a release's tag, or a commit), the one every library of
# the family names for it, so that a build can be made again and does not
# depend on which library declares the dependency first. It is a cache
# variable so that another can be given from outside:
#
#   cmake -DGAUSSQUAD_NUMERICCONCEPTS_TAG=<tag or commit> ...
set(GAUSSQUAD_NUMERICCONCEPTS_TAG v1.1.0 CACHE STRING
    "The NumericConcepts revision to fetch if none is installed")
mark_as_advanced(GAUSSQUAD_NUMERICCONCEPTS_TAG)

# --- Dependencies -----------------------------------------------------------
#
# NumericConcepts is the only dependency, and is itself header-only.
# An installed NumericConcepts serves; a build tree that another project left
# in the package registry does not. Otherwise the revision above is fetched.
# A dependency fetched into this build installs itself only if its own switch
# is on; when this library is to be installed, so must it be, or the exported
# package would name one that is not there.
if(GAUSSQUAD_INSTALL)
  set(NUMERICCONCEPTS_INSTALL ON CACHE BOOL "Install NumericConcepts alongside GaussQuad")
endif()
include(FetchContent)
FetchContent_Declare(
  NumericConcepts
  GIT_REPOSITORY https://github.com/da380/NumericConcepts.git
  GIT_TAG ${GAUSSQUAD_NUMERICCONCEPTS_TAG}
  SYSTEM
  FIND_PACKAGE_ARGS NO_CMAKE_PACKAGE_REGISTRY NO_CMAKE_SYSTEM_PACKAGE_REGISTRY)
FetchContent_MakeAvailable(NumericConcepts)
if(NOT TARGET NumericConcepts::NumericConcepts)
  add_library(NumericConcepts::NumericConcepts ALIAS NumericConcepts)
endif()

# --- The library ------------------------------------------------------------

add_library(GaussQuad INTERFACE)
add_library(GaussQuad::GaussQuad ALIAS GaussQuad)

target_link_libraries(GaussQuad INTERFACE NumericConcepts::NumericConcepts)

# Set the standard on the target rather than through CMAKE_CXX_STANDARD, which
# would leak into a parent project that adds this one as a subdirectory.
target_compile_features(GaussQuad INTERFACE cxx_std_23)

target_include_directories(GaussQuad INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

# --- Install and export -----------------------------------------------------

if(GAUSSQUAD_INSTALL)
  include(CMakePackageConfigHelpers)

  install(TARGETS GaussQuad EXPORT GaussQuadTargets)

  # The headers are extensionless module files plus src/*.h, and are included
  # as <GaussQuad/All>, so the whole directory goes under the include root.
  install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/GaussQuad
          DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

  install(EXPORT GaussQuadTargets
          FILE GaussQuadTargets.cmake
          NAMESPACE GaussQuad::
          DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/GaussQuad)

  write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/GaussQuadConfigVersion.cmake
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion)

  configure_package_config_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/cmake/GaussQuadConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/GaussQuadConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/GaussQuad)

  install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/GaussQuadConfig.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/GaussQuadConfigVersion.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/GaussQuad)
endif()

# --- Developer targets ------------------------------------------------------
#
# Every target below is prefixed gaussquad_, so that none can collide with a
# target of a project that consumes this one (a "docs" or "Tests" of its own,
# say) when the options are switched on in a superbuild.

if(GAUSSQUAD_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()

if(GAUSSQUAD_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()

# The Doxygen manual, built on demand rather than as part of ALL: it is slow
# next to a header-only library that otherwise compiles nothing, and it is not
# wanted by anyone merely consuming the headers.  Off by default for the same
# reason, so that a missing Doxygen is never an error unless it was asked for.
if(GAUSSQUAD_BUILD_DOCS)
  find_package(Doxygen REQUIRED)

  set(GAUSSQUAD_DOXYGEN_OUTPUT_DIR ${CMAKE_CURRENT_BINARY_DIR}/docs)

  # Graphviz is optional; without it Doxygen falls back to text where it would
  # otherwise draw a diagram.
  if(TARGET Doxygen::dot)
    set(GAUSSQUAD_DOXYGEN_HAVE_DOT YES)
  else()
    set(GAUSSQUAD_DOXYGEN_HAVE_DOT NO)
  endif()

  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/docs/Doxyfile.in
                 ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile @ONLY)

  add_custom_target(gaussquad_docs
    COMMAND ${DOXYGEN_EXECUTABLE} ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "Building the Doxygen manual in ${GAUSSQUAD_DOXYGEN_OUTPUT_DIR}/html"
    VERBATIM)
endif()
