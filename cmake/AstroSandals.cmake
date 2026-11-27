# Sandals (ODE/DAE integration and optimal control) dependency. Defines the target Sandals::Sandals
# and, when available, the optional Sandals::CppAD (automatic differentiation) and Sandals::Ipopt
# (nonlinear programming solver) targets.
#
# The dependency is resolved, in order, from:
#   1. a local source checkout given by ASTRO_SANDALS_DIR (e.g., -DASTRO_SANDALS_DIR=../Sandals),
#   2. an installed package found by find_package,
#   3. the GitHub repository (branch ASTRO_SANDALS_TAG), downloaded in ASTRO_THIRD_PARTY_DIR.
#
# The optimal control of DAEs with automatic derivatives (used by Astro/Formation.hh) is on the
# Sandals branch ocp-second-derivatives, the default ASTRO_SANDALS_TAG.

set(SANDALS_REQUIRED_VERSION 0.0.0)
set(ASTRO_SANDALS_DIR "" CACHE PATH "Path to a local Sandals source checkout (optional)")
set(ASTRO_SANDALS_TAG "ocp-second-derivatives" CACHE STRING "Sandals git tag or branch to download (if not found)")
cmake_policy(SET CMP0135 NEW)

# Sandals' own tests, examples, and benchmarks are never built as part of Astro
set(SANDALS_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(SANDALS_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(SANDALS_BUILD_BENCHMARKS OFF CACHE BOOL "" FORCE)
set(SANDALS_ENABLE_PLOTTING OFF CACHE BOOL "" FORCE)

if(ASTRO_SANDALS_DIR)
  get_filename_component(ASTRO_SANDALS_DIR "${ASTRO_SANDALS_DIR}" ABSOLUTE)
  message(STATUS "Astro: Using the local Sandals checkout in ${ASTRO_SANDALS_DIR}")
  add_subdirectory("${ASTRO_SANDALS_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/sandals-build")
else()
  find_package(Sandals ${SANDALS_REQUIRED_VERSION} NO_MODULE QUIET)

  if(NOT TARGET Sandals::Sandals)
    message(STATUS "Astro: Did not find Sandals ${SANDALS_REQUIRED_VERSION} installed, downloading "
      "the '${ASTRO_SANDALS_TAG}' branch to ${ASTRO_THIRD_PARTY_DIR}")
    include(FetchContent)
    set(FETCHCONTENT_BASE_DIR "${ASTRO_THIRD_PARTY_DIR}")
    fetchcontent_declare(
      Sandals
      GIT_REPOSITORY "https://github.com/StoccoDavide/Sandals"
      GIT_SHALLOW    TRUE
      GIT_TAG        ${ASTRO_SANDALS_TAG}
    )
    fetchcontent_makeavailable(Sandals)
  else()
    get_target_property(SANDALS_INCLUDE_DIRS Sandals::Sandals INTERFACE_INCLUDE_DIRECTORIES)
    message(STATUS "Astro: Found Sandals installed in ${SANDALS_INCLUDE_DIRS}")
  endif()
endif()

if(TARGET Sandals::CppAD)
  message(STATUS "Astro: CppAD automatic differentiation available (Astro/Formation.hh enabled)")
else()
  message(STATUS "Astro: CppAD not available, Astro/Formation.hh cannot be used")
endif()

if(TARGET Sandals::Ipopt)
  message(STATUS "Astro: IPOPT available, the optimal control tests are enabled")
endif()
