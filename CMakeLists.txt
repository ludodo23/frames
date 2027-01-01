cmake_minimum_required(VERSION 3.20)
file(READ "${CMAKE_CURRENT_SOURCE_DIR}/include/frames.hpp" FRAMES_HEADER)
string(REGEX MATCH [=[FRAMES_VERSION[ ]+"([^"]+)"]=] _ "${FRAMES_HEADER}")
set(FRAMES_VERSION "${CMAKE_MATCH_1}")
if(NOT FRAMES_VERSION)
    message(FATAL_ERROR "FRAMES_VERSION not found in include/frames.hpp")
endif()

project(frames VERSION "${FRAMES_VERSION}" LANGUAGES CXX)

configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile.in"
    "${CMAKE_CURRENT_BINARY_DIR}/Doxyfile"
    @ONLY
)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# -------------------------
# LIB HEADER-ONLY
# -------------------------
add_library(frames INTERFACE)
target_compile_features(frames INTERFACE cxx_std_20)
target_include_directories(frames INTERFACE include/)

if(FRAMES_WITH_EIGEN)
    find_package(Eigen3 REQUIRED)
    target_link_libraries(frames INTERFACE Eigen3::Eigen)
    target_compile_definitions(frames INTERFACE FRAMES_WITH_EIGEN)
endif()

# -------------------------
# TESTS
# -------------------------
include(CTest)
if(BUILD_TESTING)
    add_subdirectory(tests)
endif()