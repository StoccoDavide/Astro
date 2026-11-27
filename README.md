# Astro

`Astro` is a library for orbital mechanics and spacecraft dynamics. This is a refactored version of the [original library](https://github.com/ebertolazzi/Astro) developed by Enrico Bertolazzi (University of Trento, Department of Industrial Engineering).

Are you looking for the online documentation? Visit [this link](https://StoccoDavide.github.io/Astro)!

## Features

- Cartesian, Keplerian, (modified) equinoctial, and **quaternionic** orbital elements. The
  quaternionic elements describe the orbital plane by the quaternion of an ideal frame and are
  nonsingular for every inclination and every eccentricity below one.
- Conversions and Gauss variational equations written once for a generic scalar type, so they
  run with `double` and with automatic differentiation scalars (`CppAD::AD<double>`).
- Closed-form Keplerian propagation and numerical integration (with thrust) in any coordinates,
  through [`Sandals`](https://github.com/StoccoDavide/Sandals).
- **Satellite formations as DAEs** (`Astro/Formation.hh`): formations (in-line, square, rhombus) of
  satellites described by orbital elements or quaternions, with the geometry imposed as holonomic
  constraints in Cartesian coordinates through Lagrange multipliers. The DAE residual
  `F(x, x', u, t)` is evaluated numerically, never in
  closed form, and CppAD provides its exact derivatives. The optimal control problems
  (formation keeping, reconfiguration with collision avoidance) are solved by `Sandals` with direct
  collocation or multiple shooting and IPOPT.

See the documentation pages *Orbital coordinates and equations of motion* and *Formation flying as
a DAE*, in `docs/markdown`.

## Installation

### Dependencies

`Astro` is a header-only C++20 library. It depends on
[`Eigen`](https://eigen.tuxfamily.org) (version >= 3.4.0) and on
[`Sandals`](https://github.com/StoccoDavide/Sandals), branch `ocp-second-derivatives`, which in
turn brings [`Optimist`](https://github.com/StoccoDavide/Optimist). CMake fetches both when they are
not found. The optional dependencies are:

- [`CppAD`](https://github.com/coin-or/CppAD), for `Astro/Formation.hh` (target `Sandals::CppAD`,
  built by `Sandals` if not found);
- [`IPOPT`](https://coin-or.github.io/Ipopt), to solve the optimal control problems (target
  `Sandals::Ipopt`, found through `pkg-config`);
- [`GoogleTest`](https://github.com/google/googletest), for the unit tests (fetched if not found);
- CERN's [`ROOT`](https://root.cern.ch) (version >= 6.34.08), to plot the results of the examples.

### Building and testing

```bash
cmake -S . -B build -DBUILD_TESTS=ON -DBUILD_EXAMPLES=ON -DCMAKE_BUILD_TYPE=Release \
  -DASTRO_SANDALS_DIR=path/to/Sandals # optional: a local Sandals checkout
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

Without `ASTRO_SANDALS_DIR`, `Sandals` is taken from an installed package or downloaded from
GitHub (branch `ASTRO_SANDALS_TAG`, default `ocp-second-derivatives`). Targets that include
`Astro/Formation.hh` must also link `Sandals::CppAD` (and `Sandals::Ipopt` to solve the optimal
control problems).

### CMake

If you are using CMake, you can add the library as a subdirectory in your project.

```cmake
add_subdirectory(path/to/Astro)
target_link_libraries(your_target PRIVATE Astro::Astro)
```

You can use `FetchContent` to download the library from GitHub.

```cmake
include(FetchContent)

# Optionally specify a custom path to fetch content to
set(FETCHCONTENT_BASE_DIR "path/to/your/dependencies")
fetchcontent_declare(
  Astro
  GIT_REPOSITORY https://github.com/StoccoDavide/Astro.git
  GIT_TAG        main
)
fetchcontent_makeavailable(Astro)
target_link_libraries(your_target PRIVATE Astro::Astro)
```

If you already have `Astro` somewhere on your system, you can use `find_pacakge` directly.

```cmake
# Optionally specify a custom path to find content from
list(APPEND CMAKE_PREFIX_PATH "path/to/your/dependencies")
find_package(
  Astro
  ${YOUR_DESIRED_ASTRO_VERSION}
  NO_MODULE
)

target_link_libraries(your_target PRIVATE Astro::Astro)
```

Since we are nice people, we also show you how to conditionally use `FetchContent` based if you already have the library or not.

```cmake
# Optionally specify a custom path to find content from
list(APPEND CMAKE_PREFIX_PATH "path/to/your/dependencies")
find_package(
  Astro
  ${YOUR_DESIRED_ASTRO_VERSION}
  NO_MODULE
)

if(NOT TARGET Astro::Astro)
  include(FetchContent)

  # Optionally specify a custom path to fetch content to
  set(FETCHCONTENT_BASE_DIR "path/to/your/dependencies")
  fetchcontent_declare(
    Astro
    GIT_REPOSITORY https://github.com/StoccoDavide/Astro.git
    GIT_TAG        main
  )

  fetchcontent_makeavailable(Astro)
endif()

target_link_libraries(your_target PRIVATE Astro::Astro)
```

## Authors

- Davide Stocco <br>
  University of Trento <br>
  Department of Industrial Engineering <br>
  email: davide.stocco@unitn.it

- Enrico Bertolazzi <br>
  University of Trento <br>
  Department of Industrial Engineering <br>
  email: enrico.bertolazzi@unitn.it

Aka...

```
▗▄▄▄  ▄   ▄  ▐▌    ▗▞▀▜▌▄▄▄▄     ▐▌    ▗▄▄▖ ▗▞▀▚▖ ▄▄▄ ▄   ▄
▐▌  █ █   █  ▐▌    ▝▚▄▟▌█   █    ▐▌    ▐▌ ▐▌▐▛▀▀▘█    █   █
▐▌  █  ▀▄▀▗▞▀▜▌         █   █ ▗▞▀▜▌    ▐▛▀▚▖▝▚▄▄▖█     ▀▀▀█
▐▙▄▄▀     ▝▚▄▟▌               ▝▚▄▟▌    ▐▙▄▞▘          ▄   █
                                                       ▀▀▀
```

## License

The `Astro` project is distributed under the BSD 2-Clause License - see the [LICENSE](https://StoccoDavide.github.io/Astro/LICENSE) file for details.

Here's what the license entails:

1. Anyone can copy, modify and distribute this software.
2. You have to include the license and copyright notice with each and every distribution.
3. You can use this software privately.
4. You can use this software for commercial purposes.
5. This software is provided without warranty.
6. The software author or license can not be held liable for any damages inflicted by the software.
