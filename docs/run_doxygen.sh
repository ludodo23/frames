#!/usr/bin/env sh
set -eu

root=$(CDPATH= cd "$(dirname "$0")/.." && pwd)
version=$(sed -n 's/.*FRAMES_VERSION[[:space:]]*"\([^"]*\)".*/\1/p' "$root/include/frames.hpp" | head -n 1)

if [ -z "$version" ]; then
    echo "FRAMES_VERSION not found in include/frames.hpp" >&2
    exit 1
fi

cd "$root"
FRAMES_VERSION="$version" doxygen Doxyfile
