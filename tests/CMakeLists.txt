# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                        #
#                                                                                                 #
# The Astro project is distributed under the BSD 2-Clause License.                                #
#                                                                                                 #
# Davide Stocco                                                                 Enrico Bertolazzi #
# University of Trento                                                       University of Trento #
# e-mail: davide.stocco@unitn.it                               e-mail: enrico.bertolazzi@unitn.it #
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

include(AstroGTest)

# Add a GoogleTest executable built from all the test_*.cc files of a directory, and register it
# with CTest (one CTest test per executable, as in Sandals). The recorded CppAD functions are much slower without optimization, so the tests
# are always compiled with optimizations (the assertions stay enabled in Debug builds).
function(astro_add_test NAME DIRECTORY)
  file(GLOB SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/${DIRECTORY}/test_*.cc")
  add_executable(${NAME} ${SOURCES})
  target_link_libraries(${NAME} PRIVATE Astro ${ARGN} GTest::gtest_main)
  target_compile_options(${NAME} PRIVATE $<$<CONFIG:Debug>:-O2>)
  add_test(NAME ${NAME} COMMAND ${NAME})
  set_tests_properties(${NAME} PROPERTIES TIMEOUT 1800)
endfunction()

astro_add_test(test_utilities   Utilities)
astro_add_test(test_anomaly     Anomaly)
astro_add_test(test_conversions Conversions)
astro_add_test(test_dynamics    Dynamics)
astro_add_test(test_orbit       Orbit)

if(TARGET Sandals::CppAD)
  astro_add_test(test_derivatives Derivatives Sandals::CppAD)
  astro_add_test(test_formation   Formation Sandals::CppAD)
  # The collocation stores the blocks of each interval in fixed-size matrices, which exceed the
  # default Eigen stack allocation limit (128 KiB) for formations of four satellites
  target_compile_definitions(test_formation PRIVATE EIGEN_STACK_ALLOCATION_LIMIT=1048576)
  astro_add_test(test_constellation Constellation Sandals::CppAD)
  if(TARGET Sandals::Ipopt)
    astro_add_test(test_formation_ocp FormationOCP Sandals::CppAD Sandals::Ipopt)
    # The collocation stores the blocks of each interval in fixed-size matrices, which exceed the
    # default Eigen stack allocation limit (128 KiB) for formations of four satellites
    target_compile_definitions(test_formation_ocp PRIVATE EIGEN_STACK_ALLOCATION_LIMIT=1048576)
  endif()
else()
  message(STATUS "Astro: CppAD not available, skipping the derivatives and formation tests")
endif()
