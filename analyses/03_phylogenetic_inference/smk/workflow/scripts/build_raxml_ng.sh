#!/usr/bin/env bash
# Build current RAxML-NG (Linux) with VCF support from the pinned submodule source.
# Used only for per-site log-likelihoods (--sitelh) in the tree tests; CellPhy's own RAxML-NG fork does all inference.
#
# USAGE:
#   build_raxml_ng.sh <source_dir> <build_dir> <out_binary>
#
# Run inside envs/raxml_ng.yaml: compilers, CMake and htslib (found through $CONDA_PREFIX). The binary links htslib from
# that env, so the rules that run it use the same env.

set -euo pipefail

src=$(cd "$1" && pwd)
build=$2
out=$3

if [ "$(uname -s)" != "Linux" ]; then
    echo "RAxML-NG is built for Linux only, not $(uname -s)" >&2
    exit 1
fi
if [ ! -f "$src/CMakeLists.txt" ] || [ ! -f "$src/libs/coraxlib/CMakeLists.txt" ]; then
    echo "RAxML-NG source or its submodules are missing; run:" >&2
    echo "  git submodule update --init --recursive analyses/03_phylogenetic_inference/raxml-ng" >&2
    exit 1
fi

rm -rf "$build"
mkdir -p "$build"
cd "$build"
cmake "$src" \
    -DUSE_VCF=ON \
    -DHTSLIB_DIR="${CONDA_PREFIX:?run inside the raxml_ng conda env}" \
    -DCMAKE_BUILD_TYPE=Release
make -j "${THREADS:-4}"
[ -x bin/raxml-ng ] || { echo "build finished but $build/bin/raxml-ng was not produced" >&2; exit 1; }

cd - > /dev/null
mkdir -p "$(dirname "$out")"
cp "$build/bin/raxml-ng" "$out"
# Print the version. `|| true`: under pipefail, head closing the pipe early (SIGPIPE) would otherwise fail the rule
{ "$out" --version 2>&1 || true; } | head -2
