# GoogleTest dependency for the unit tests. Defines the targets GTest::gtest and GTest::gtest_main.

set(GTEST_REQUIRED_VERSION 1.15.2)
cmake_policy(SET CMP0135 NEW)

if(NOT TARGET GTest::gtest)
  find_package(GTest ${GTEST_REQUIRED_VERSION} NO_MODULE QUIET)
endif()

if(NOT TARGET GTest::gtest)
  message(STATUS "Astro: Did not find GTest ${GTEST_REQUIRED_VERSION} installed, downloading to "
    "${ASTRO_THIRD_PARTY_DIR}")
  include(FetchContent)
  set(FETCHCONTENT_BASE_DIR "${ASTRO_THIRD_PARTY_DIR}")
  fetchcontent_declare(
    GTest
    URL "https://github.com/google/googletest/releases/download/v${GTEST_REQUIRED_VERSION}/googletest-${GTEST_REQUIRED_VERSION}.tar.gz"
  )
  # Prevent overriding the parent project's compiler/linker settings (Windows), and skip GMock
  set(gtest_force_shared_crt ON CACHE BOOL "" FORCE)
  set(BUILD_GMOCK OFF CACHE BOOL "" FORCE)
  set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
  fetchcontent_makeavailable(GTest)
else()
  message(STATUS "Astro: Found GTest installed")
endif()

