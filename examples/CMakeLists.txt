# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                        #
#                                                                                                 #
# The Astro project is distributed under the BSD 2-Clause License.                                #
#                                                                                                 #
# Davide Stocco                                                                 Enrico Bertolazzi #
# University of Trento                                                       University of Trento #
# e-mail: davide.stocco@unitn.it                               e-mail: enrico.bertolazzi@unitn.it #
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

# Demonstration programs (no assertions): they print or save the propagated orbits.

add_executable(example_body ${CMAKE_CURRENT_SOURCE_DIR}/Body/example_body.cc)
target_link_libraries(example_body PRIVATE Astro)

add_executable(example_sunearthmoon ${CMAKE_CURRENT_SOURCE_DIR}/SunEarthMoon/example_sunearthmoon.cc)
target_link_libraries(example_sunearthmoon PRIVATE Astro)

if(ASTRO_ENABLE_PLOTTING)
  add_executable(example_plotting ${CMAKE_CURRENT_SOURCE_DIR}/Plotting/example_plotting.cc)
  target_link_libraries(example_plotting PRIVATE Astro)

  add_executable(example_magneticfield ${CMAKE_CURRENT_SOURCE_DIR}/MagneticField/example_magneticfield.cc)
  target_link_libraries(example_magneticfield PRIVATE Astro)
endif()

# Optimal control of formations (needs the CppAD and IPOPT support of Sandals)
if(TARGET Sandals::CppAD AND TARGET Sandals::Ipopt)
  add_executable(example_formation_ocp ${CMAKE_CURRENT_SOURCE_DIR}/FormationOCP/example_formation_ocp.cc)
  target_link_libraries(example_formation_ocp PRIVATE Astro Sandals::CppAD Sandals::Ipopt)
  # The collocation of four satellites stores fixed-size matrices larger than the default Eigen limit
  target_compile_definitions(example_formation_ocp PRIVATE EIGEN_STACK_ALLOCATION_LIMIT=1048576)
endif()

# Optimal control of a constellation plane deployment (index-2 DAE with J2 and drag)
if(TARGET Sandals::CppAD AND TARGET Sandals::Ipopt)
  add_executable(example_constellation ${CMAKE_CURRENT_SOURCE_DIR}/Constellation/example_constellation.cc)
  target_link_libraries(example_constellation PRIVATE Astro Sandals::CppAD Sandals::Ipopt)
  target_compile_definitions(example_constellation PRIVATE EIGEN_STACK_ALLOCATION_LIMIT=1048576)
endif()

# PROBA-3-class coronagraph formation on an eccentric orbit (index-2 DAE and its baselines)
if(TARGET Sandals::CppAD AND TARGET Sandals::Ipopt)
  add_executable(example_proba3_ocp ${CMAKE_CURRENT_SOURCE_DIR}/Proba3OCP/example_proba3_ocp.cc)
  target_link_libraries(example_proba3_ocp PRIVATE Astro Sandals::CppAD Sandals::Ipopt)
  target_compile_definitions(example_proba3_ocp PRIVATE EIGEN_STACK_ALLOCATION_LIMIT=1048576)
endif()
