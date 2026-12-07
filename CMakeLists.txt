cmake_minimum_required(VERSION 3.14 FATAL_ERROR)

project(
  TaylorFlow
  VERSION 0.0.1
  DESCRIPTION "Library for TaylorModel arithmetic and FlowPipe approximations")

if(NOT CMAKE_CXX_COMPILER_ID MATCHES "^(Apple)?Clang$")
  message(
    FATAL_ERROR
      "TaylorFlow requires Clang, found ${CMAKE_CXX_COMPILER_ID}. GCC reorders "
      "floating-point operations across fesetround, which breaks outward "
      "rounding.")
endif()

file(GLOB sources src/*.cpp)

# add_library(TaylorFlow SHARED ${sources})

add_library(TaylorFlow ${sources})
add_library(TaylorFlow::TaylorFlow ALIAS TaylorFlow)

set_target_properties(TaylorFlow PROPERTIES VERSION ${PROJECT_VERSION})

include(GNUInstallDirs)

target_include_directories(
  TaylorFlow PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
                    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

install(
  TARGETS TaylorFlow
  EXPORT TaylorFlowTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})

install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

install(
  EXPORT TaylorFlowTargets
  FILE TaylorFlowConfig.cmake
  NAMESPACE TaylorFlow::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/TaylorFlow)

set(CMAKE_CXX_STANDARD 20)
set_property(TARGET TaylorFlow PROPERTY CXX_STANDARD 20)

# Catch2
include(FetchContent)

FetchContent_Declare(
  Catch2
  GIT_REPOSITORY https://github.com/catchorg/Catch2.git
  GIT_TAG v3.16.1 # or a later release
)

FetchContent_MakeAvailable(Catch2)
# find_package(Catch2 3 REQUIRED)
file(GLOB test_sources tests/*.cpp)
add_executable(tests ${test_sources})
target_include_directories(tests PRIVATE ./src /opt/homebrew/include)
target_link_libraries(tests PRIVATE Catch2::Catch2WithMain)
target_link_libraries(tests PRIVATE TaylorFlow::TaylorFlow)

include(CTest)
include(Catch)
catch_discover_tests(tests)
