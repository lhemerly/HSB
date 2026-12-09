#!/usr/bin/env bash
set -eu
cd "${1:?Usage: prepare-tetgen.sh OUTPUT_DIRECTORY}"
src=${TETGEN_SOURCE:?Set TETGEN_SOURCE to the SimVascular TetGen source directory}
mkdir -p native
stage=$(mktemp -d -p "$PWD/native")
trap 'rm -rf "$stage"' EXIT
(cd "$src" && sha256sum tetgen.h tetgen.cxx predicates.cxx) > native/tetgen-source.sha256
cp "$src"/{predicates.cxx,tetgen.cxx,tetgen.h,LICENSE} "$stage/"
# Use the original TetGen CLI main compiled out by SimVascular's library define.
sed -i '/^#define TETLIBRARY$/d' "$stage/tetgen.h"
c++ -O2 -ffp-contract=off -fno-fast-math "$stage/tetgen.cxx" "$stage/predicates.cxx" -o "$stage/tetgen"
mv "$stage/tetgen" native/tetgen
cp "$stage/LICENSE" native/LICENSE-tetgen
sha256sum native/tetgen > native/tetgen.sha256
