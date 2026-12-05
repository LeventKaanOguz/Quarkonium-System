cmake_minimum_required(VERSION 3.30)
project(QuarkoniumGEM VERSION 2.2.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
# the static engine also goes into the shared library libqs
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
include(GNUInstallDirs)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(QGEM_SANITIZE "Build with ASan + UBSan" OFF)
# CERN ROOT (Minuit2) is optional: AUTO uses it when found, ON requires it.
set(QGEM_WITH_ROOT AUTO CACHE STRING "Use CERN ROOT/Minuit2: AUTO, ON or OFF")
set_property(CACHE QGEM_WITH_ROOT PROPERTY STRINGS AUTO ON OFF)

# No version argument: Eigen 3.4 and 5.x both satisfy it (a "3.4" request rejects 5.x).
find_package(Eigen3 5.0 REQUIRED NO_MODULE)
find_package(GTest REQUIRED)
find_package(SQLite3 REQUIRED)  # target SQLite3::SQLite3 needs CMake >= 4.1

add_compile_options(-Wall -Wextra -Wpedantic)
# GCC reports -Wmaybe-uninitialized inside Eigen's lazy product evaluators
# (X^T A X); every frame of the report is Eigen-internal: a known false
# positive.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  add_compile_options(-Wno-maybe-uninitialized)
endif()
if(QGEM_SANITIZE)
  # -O1: the checks of the sanitizers are kept, Eigen runs several times faster
  add_compile_options(-O1 -fsanitize=address,undefined -fno-omit-frame-pointer)
  add_link_options(-fsanitize=address,undefined)
endif()

# Library: every src/**/*.cpp except apps. Header-only until the first .cpp exists.
file(GLOB_RECURSE QGEM_SOURCES CONFIGURE_DEPENDS src/*.cpp)
list(FILTER QGEM_SOURCES EXCLUDE REGEX "src/(apps|root|capi)/")
if(QGEM_SOURCES)
  add_library(qgem STATIC ${QGEM_SOURCES})
  target_include_directories(qgem PUBLIC src)
  target_link_libraries(qgem PUBLIC Eigen3::Eigen SQLite3::SQLite3)
else()
  add_library(qgem INTERFACE)
  target_include_directories(qgem INTERFACE src)
  target_link_libraries(qgem INTERFACE Eigen3::Eigen SQLite3::SQLite3)
endif()

set_source_files_properties(src/api/engine.cpp PROPERTIES
  COMPILE_DEFINITIONS "QGEM_VERSION=\"${PROJECT_VERSION}\"")

# libqs: the C interface (src/capi/qs.h) every language binding loads.
add_library(qs SHARED src/capi/qs.cpp)
target_link_libraries(qs PRIVATE qgem)
set_target_properties(qs PROPERTIES VERSION ${PROJECT_VERSION}
                                    SOVERSION ${PROJECT_VERSION_MAJOR})
# qs: the one command line
add_executable(qs_cli src/apps/qs.cpp src/apps/fit.cpp src/apps/few.cpp
                      src/apps/study.cpp)
set_target_properties(qs_cli PROPERTIES OUTPUT_NAME qs)
target_link_libraries(qs_cli PRIVATE qgem)
target_compile_definitions(qs_cli PRIVATE QGEM_SOURCE_DIR="${CMAKE_SOURCE_DIR}"
  QGEM_INSTALL_DATADIR="${CMAKE_INSTALL_FULL_DATADIR}/quarkonium-system")

# Optional ROOT bridge (Minuit2, the figures of the report): only src/root/ and
# the command lines link ROOT (ROOT itself is built as C++20, the project C++23).
if(NOT QGEM_WITH_ROOT STREQUAL "OFF" AND NOT QGEM_SANITIZE)
  set(QGEM_ROOT_COMPONENTS Minuit2 Gpad Graf Hist Tree RIO)
  if(QGEM_WITH_ROOT STREQUAL "ON")
    find_package(ROOT 6.30 CONFIG REQUIRED COMPONENTS ${QGEM_ROOT_COMPONENTS})
  else()
    find_package(ROOT 6.30 CONFIG QUIET COMPONENTS ${QGEM_ROOT_COMPONENTS})
  endif()
endif()
# Some ROOT packages built with liburing (e.g. on Arch-based systems) list
# uring::uring in the link interface of ROOT::RIO without defining it, and the
# generate step then fails. Define it from the system library; without one,
# ROOT is dropped in AUTO mode and an error is raised in ON mode.
if(ROOT_FOUND AND TARGET ROOT::RIO AND NOT TARGET uring::uring)
  get_target_property(QGEM_RIO_LINK ROOT::RIO INTERFACE_LINK_LIBRARIES)
  if(QGEM_RIO_LINK MATCHES "uring::uring")
    find_library(QGEM_URING_LIBRARY uring)
    if(QGEM_URING_LIBRARY)
      add_library(uring::uring UNKNOWN IMPORTED)
      set_target_properties(uring::uring PROPERTIES IMPORTED_LOCATION
                                                    "${QGEM_URING_LIBRARY}")
      message(STATUS "ROOT::RIO needs liburing: using ${QGEM_URING_LIBRARY}")
    elseif(QGEM_WITH_ROOT STREQUAL "ON")
      message(FATAL_ERROR "ROOT::RIO needs liburing, which was not found")
    else()
      message(STATUS "ROOT::RIO needs liburing, which was not found: ROOT not used")
      set(ROOT_FOUND FALSE)
    endif()
  endif()
endif()
if(ROOT_FOUND)
  message(STATUS "CERN ROOT ${ROOT_VERSION}: building Minuit2 and the figures")
  add_library(qgem_root STATIC src/root/minuit2_engine.cpp src/root/figures.cpp)
  target_link_libraries(qgem_root PUBLIC qgem ROOT::Minuit2
                        PRIVATE ROOT::Gpad ROOT::Graf ROOT::Hist ROOT::Tree
                                ROOT::RIO)
  target_compile_definitions(qgem_root PUBLIC QGEM_HAVE_ROOT)
  target_link_libraries(qs_cli PRIVATE qgem_root)
else()
  message(STATUS "CERN ROOT not used (QGEM_WITH_ROOT=${QGEM_WITH_ROOT})")
endif()
enable_testing()
file(GLOB TEST_SOURCES CONFIGURE_DEPENDS tests/test_*.cpp)
add_executable(qgem_tests ${TEST_SOURCES})
target_link_libraries(qgem_tests PRIVATE qgem qs GTest::gtest_main)
target_compile_definitions(qgem_tests PRIVATE QGEM_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
include(GoogleTest)
# The few-body variational tests with hundreds of correlated Gaussians take
# seconds in Release and tens of minutes in an unoptimised sanitizer build; they
# carry the label "heavy", which the asan test preset leaves out. The other
# few-body tests run every code path (three and four bodies, colour, Pauli,
# complex scaling) under the sanitizers.
set(QGEM_HEAVY_TESTS
    "FewSystem.PositroniumNegativeIon:FewSystem.PositroniumMolecule:FewSystem.SeparatedClustersGiveTheThreshold:FewComplexScaling.ThreeBodyOscillatorIsThetaIndependent:FewFive.TheStandardPentaquarkAndTheSizeLimit"
)
gtest_discover_tests(qgem_tests TEST_FILTER "-${QGEM_HEAVY_TESTS}")
gtest_discover_tests(qgem_tests TEST_FILTER "${QGEM_HEAVY_TESTS}" PROPERTIES LABELS heavy)

if(ROOT_FOUND)
  add_executable(qgem_root_tests tests/root/test_minuit2.cpp
                                 tests/root/test_figures.cpp)
  target_link_libraries(qgem_root_tests PRIVATE qgem_root ROOT::RIO ROOT::Tree
                                                GTest::gtest_main)
  target_compile_definitions(qgem_root_tests PRIVATE QGEM_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
  gtest_discover_tests(qgem_root_tests)
endif()

# Language bindings of libqs; the C++ example links the engine directly.
add_executable(qs_example_cpp bindings/cpp/example.cpp)
target_link_libraries(qs_example_cpp PRIVATE qgem)
add_test(NAME binding_cpp COMMAND qs_example_cpp)
find_program(QGEM_JULIA julia)
if(QGEM_JULIA AND NOT QGEM_SANITIZE)
  add_test(NAME binding_julia
           COMMAND ${QGEM_JULIA} --startup-file=no
                   ${CMAKE_SOURCE_DIR}/bindings/julia/test.jl)
  set_tests_properties(binding_julia PROPERTIES
                       ENVIRONMENT "QS_LIBRARY=$<TARGET_FILE:qs>")
endif()

# The Python binding, when a Python 3 interpreter is available
find_package(Python3 COMPONENTS Interpreter)
# (a sanitized libqs cannot be loaded into an uninstrumented interpreter)
if(Python3_Interpreter_FOUND AND NOT QGEM_SANITIZE)
  add_test(NAME binding_python
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/bindings/python/test_qs.py)
  set_tests_properties(binding_python PROPERTIES
                       ENVIRONMENT "QS_LIBRARY=$<TARGET_FILE:qs>")
endif()

# Slow physics validation of the statistics (bootstrap, MCMC, exact leave-one-out refits): ctest label "slow".
file(GLOB VALIDATION_SOURCES CONFIGURE_DEPENDS tests/validation/*.cpp)
if(VALIDATION_SOURCES)
  add_executable(qgem_validation ${VALIDATION_SOURCES})
  target_link_libraries(qgem_validation PRIVATE qgem GTest::gtest_main)
  target_compile_definitions(qgem_validation PRIVATE QGEM_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
  add_test(NAME validation COMMAND qgem_validation)
  set_tests_properties(validation PROPERTIES LABELS slow TIMEOUT 1800)
endif()

include(cmake/Install.cmake)
