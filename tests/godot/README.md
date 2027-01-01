# Godot 4 smoke test

This optional fixture builds a small GDExtension with C++20 and SCons, then runs it with a headless Godot 4 executable. It uses the Eigen backend and does not require Godot during the regular frames build.

The test covers:

- A custom copy-constructible strategy with `operator()` passed as an lvalue.
- `FrameGraph::add_frame`, `update`, and position evaluation.
- Independent topology after copy construction and frame removal.
- The `FRAMES_VERSION` value compiled into the extension.

## Prerequisites

- Godot 4.5 or newer.
- SCons 4.0 or newer, a C++20 compiler, and Python 3.
- A `godot-cpp` checkout, tested with the `godot-4.5-stable` tag.
- Eigen headers in a directory containing `Eigen/Dense`.
- The `interpolation.hpp` header from the interpolation repository.

No Godot executable, `godot-cpp` checkout, Eigen checkout, or interpolation checkout is committed by this fixture.

## Run

Set the external tool and dependency paths, then run the script from the repository root:

```bash
export GODOT_BIN=/path/to/Godot_v4.5.2-stable_linux.x86_64
export GODOT_CPP_DIR=/path/to/godot-cpp
export INTERPOLATION_INCLUDE_DIR=/path/to/interpolation/include
export EIGEN3_INCLUDE_DIR=/path/to/eigen

tests/godot/run_smoke_test.sh
```

If `scons` is not on `PATH`, set `SCONS_BIN` to its executable. `BUILD_DIR` can override the default `tests/godot/build` directory and `BUILD_JOBS` can override the default parallelism of 2.

A successful run prints:

```text
FRAMES_SMOKE_OK version=0.4.1 position=(1.000000, 2.000000, 3.000000) copy=independent
```

The runner fails if Godot returns a non-zero status or if the success marker is absent. The generated project, objects, and extension binary stay in the build directory.
