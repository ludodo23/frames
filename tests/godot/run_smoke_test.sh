#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
: "${GODOT_BIN:?Set GODOT_BIN to the Godot 4 executable}"
: "${GODOT_CPP_DIR:?Set GODOT_CPP_DIR to a godot-cpp checkout}"
: "${INTERPOLATION_INCLUDE_DIR:?Set INTERPOLATION_INCLUDE_DIR to the interpolation include directory}"

build_dir="${BUILD_DIR:-${script_dir}/build}"
eigen_include="${EIGEN3_INCLUDE_DIR:-/usr/include/eigen3}"

cmake -S "${script_dir}" -B "${build_dir}" \
    -DCMAKE_BUILD_TYPE=Debug \
    -DGODOT_CPP_DIR="${GODOT_CPP_DIR}" \
    -DINTERPOLATION_INCLUDE_DIR="${INTERPOLATION_INCLUDE_DIR}" \
    -DEIGEN3_INCLUDE_DIR="${eigen_include}"
cmake --build "${build_dir}" --parallel "${BUILD_JOBS:-2}"

set +e
output="$("${GODOT_BIN}" --headless --path "${build_dir}/project" res://example.tscn --quit 2>&1)"
status=$?
set -e
printf '%s\n' "${output}"

if [[ ${status} -ne 0 ]] || ! grep -q 'FRAMES_SMOKE_OK' <<<"${output}"; then
    exit 1
fi
