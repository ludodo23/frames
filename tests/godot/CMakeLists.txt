cmake_minimum_required(VERSION 3.20)
project(frames_godot_smoke LANGUAGES CXX)

set(FRAMES_ROOT "${CMAKE_CURRENT_LIST_DIR}/../.." CACHE PATH "Path to the frames repository")
set(GODOT_CPP_DIR "" CACHE PATH "Path to a godot-cpp checkout")
set(INTERPOLATION_INCLUDE_DIR "" CACHE PATH "Path to the interpolation include directory")
set(EIGEN3_INCLUDE_DIR "/usr/include/eigen3" CACHE PATH "Path to the Eigen include directory")

if(NOT EXISTS "${FRAMES_ROOT}/include/frames.hpp")
    message(FATAL_ERROR "frames.hpp not found under FRAMES_ROOT")
endif()
if(NOT EXISTS "${GODOT_CPP_DIR}/CMakeLists.txt")
    message(FATAL_ERROR "GODOT_CPP_DIR must point to a godot-cpp checkout")
endif()
if(NOT EXISTS "${INTERPOLATION_INCLUDE_DIR}/interpolation.hpp")
    message(FATAL_ERROR "interpolation.hpp not found under INTERPOLATION_INCLUDE_DIR")
endif()
if(NOT EXISTS "${EIGEN3_INCLUDE_DIR}/Eigen/Dense")
    message(FATAL_ERROR "Eigen/Dense not found under EIGEN3_INCLUDE_DIR")
endif()

set(GODOTCPP_DISABLE_EXCEPTIONS OFF CACHE BOOL "" FORCE)
set(GODOTCPP_TARGET template_debug CACHE STRING "" FORCE)
add_subdirectory("${GODOT_CPP_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/godot-cpp")

add_library(frames_godot_smoke SHARED
    src/register_types.cpp
    src/register_types.h
    src/frames_smoke.cpp
    src/frames_smoke.h
)

target_include_directories(frames_godot_smoke PRIVATE
    "${FRAMES_ROOT}/include"
    "${INTERPOLATION_INCLUDE_DIR}"
    "${EIGEN3_INCLUDE_DIR}"
)
target_link_libraries(frames_godot_smoke PRIVATE godot::cpp)
target_compile_definitions(frames_godot_smoke PRIVATE FRAMES_WITH_EIGEN)

set(GODOT_PROJECT_BINARY_DIR "${CMAKE_CURRENT_BINARY_DIR}/project")
set(FRAMES_GODOT_LIBRARY_FILE "${CMAKE_SHARED_LIBRARY_PREFIX}frames_smoke${CMAKE_SHARED_LIBRARY_SUFFIX}")

set_target_properties(frames_godot_smoke PROPERTIES
    CXX_STANDARD 20
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
    OUTPUT_NAME "frames_smoke"
    LIBRARY_OUTPUT_DIRECTORY "${GODOT_PROJECT_BINARY_DIR}/bin"
    RUNTIME_OUTPUT_DIRECTORY "${GODOT_PROJECT_BINARY_DIR}/bin"
)

foreach(config DEBUG RELEASE RELWITHDEBINFO MINSIZEREL)
    set_target_properties(frames_godot_smoke PROPERTIES
        "LIBRARY_OUTPUT_DIRECTORY_${config}" "${GODOT_PROJECT_BINARY_DIR}/bin"
        "RUNTIME_OUTPUT_DIRECTORY_${config}" "${GODOT_PROJECT_BINARY_DIR}/bin"
    )
endforeach()

file(MAKE_DIRECTORY "${GODOT_PROJECT_BINARY_DIR}/bin" "${GODOT_PROJECT_BINARY_DIR}/.godot")
configure_file(project/project.godot "${GODOT_PROJECT_BINARY_DIR}/project.godot" COPYONLY)
configure_file(project/example.gd "${GODOT_PROJECT_BINARY_DIR}/example.gd" COPYONLY)
configure_file(project/example.tscn "${GODOT_PROJECT_BINARY_DIR}/example.tscn" COPYONLY)
configure_file(
    project/bin/frames_smoke.gdextension.in
    "${GODOT_PROJECT_BINARY_DIR}/bin/frames_smoke.gdextension"
    @ONLY
)
file(WRITE "${GODOT_PROJECT_BINARY_DIR}/.godot/extension_list.cfg" "res://bin/frames_smoke.gdextension\n")
