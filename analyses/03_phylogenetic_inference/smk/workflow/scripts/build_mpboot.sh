#!/usr/bin/env bash
# Build MPBoot from the pinned submodule source.
#
# USAGE:
#   build_mpboot.sh <source_dir> <build_dir> <simd> <out_binary>
#
#   source_dir: MPBoot source (the ../mpboot submodule)
#   build_dir:  out-of-source CMake build directory (created; wiped first)
#   simd:       sse4 or avx (MPBoot's IQTREE_FLAGS). avx needs an AVX-capable CPU on every node that runs it
#   out_binary: where the built executable is copied
#
# Uses the compilers on PATH (conda's pinned GCC in envs/mpboot_build.yaml).

set -euo pipefail

src=$(cd "$1" && pwd)
build=$2
simd=$3
out=$4

if [ "$(uname -s)" != "Linux" ]; then
    echo "MPBoot is built for Linux only, not $(uname -s)" >&2
    exit 1
fi

case "$simd" in
    sse4|avx) ;;
    *) echo "simd must be sse4 or avx, got '$simd'" >&2; exit 1 ;;
esac

if [ ! -f "$src/CMakeLists.txt" ]; then
    echo "No CMakeLists.txt in $src; run: git submodule update --init analyses/03_phylogenetic_inference/mpboot" >&2
    exit 1
fi

rm -rf "$build"
mkdir -p "$build"
cd "$build"
cmake "$src" \
    -DIQTREE_FLAGS="$simd" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_C_FLAGS="-std=gnu17 -fpermissive" \
    -DCMAKE_POLICY_VERSION_MINIMUM=3.5   # MPBoot's CMakeLists predates CMake 4
make -j "${THREADS:-4}"

# sse4 builds 'mpboot', avx builds 'mpboot-avx'
bin=mpboot
[ "$simd" = "avx" ] && bin=mpboot-avx
[ -x "$bin" ] || { echo "build finished but $build/$bin was not produced" >&2; exit 1; }

cd - > /dev/null
mkdir -p "$(dirname "$out")"
cp "$build/$bin" "$out"
# Print the version line. `|| true`: under pipefail, head closing the pipe early (SIGPIPE) or a non-zero exit from
# `-h` would otherwise fail the rule after a successful build
{ "$out" -h 2>&1 || true; } | head -1
