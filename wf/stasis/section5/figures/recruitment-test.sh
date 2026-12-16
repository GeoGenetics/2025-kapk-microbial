#!/usr/bin/env bash
# Run from the private figure directory. Array counts are little-endian uint32.
set -euo pipefail
export TMPDIR="$PWD" TEMP="$PWD" TMP="$PWD" LC_ALL=C
sha256sum --quiet -c extension/inputs.sha256
mkdir -p extension/tables
build=$(mktemp -d "$PWD/.build-recruitment.XXXXXXXX")
trap 'unlink "$build/test" 2>/dev/null || true; rmdir "$build" 2>/dev/null || true' EXIT
${CXX:-g++} -std=c++17 -O3 recruitment-test.cpp -o "$build/test"
"$build/test"
Rscript --vanilla recruitment-test.R
