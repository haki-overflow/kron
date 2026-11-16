#!/bin/bash
# Build kron.exe for 64-bit Windows on Linux, as one file with nothing else to ship, and put
# the download together in dist/kron-windows-x64/.
#
#   tools/build_windows.sh SUITESPARSE_SOURCE_DIR
#
# Needs: mingw-w64 (sudo apt-get install mingw-w64) and a SuiteSparse source tree, for
# example  git clone --depth 1 --branch v7.8.3 https://github.com/DrTimothyAldenDavis/SuiteSparse
# KLU and the three small libraries it uses are compiled into the program.
set -e
SS=$(realpath "${1:?give the SuiteSparse source directory}")
cd "$(dirname "$0")/.."
cmake -S . -B build-windows -DCMAKE_TOOLCHAIN_FILE=cmake/mingw-w64.cmake -DCMAKE_BUILD_TYPE=Release \
      -DKRON_KLU_SOURCE="$SS" -DKRON_STATIC=ON > /dev/null
cmake --build build-windows -j4 --target kron
OUT=dist/kron-windows-x64
rm -rf "$OUT" && mkdir -p "$OUT"
cp build-windows/kron.exe "$OUT/"
x86_64-w64-mingw32-strip "$OUT/kron.exe"
cp tests/data/case118.m "$OUT/example-case118.m"
cp LICENSE "$OUT/LICENSE-kron.txt"
cp "$SS/KLU/Doc/License.txt" "$OUT/LICENSE-KLU.txt"
cp "$SS/KLU/Doc/lesser.txt" "$OUT/LICENSE-LGPL-2.1.txt"
sed 's/$/\r/' > "$OUT/README.txt" <<'TXT'
Kron for Windows
================

Kron runs an exact AC N-1 contingency analysis on a power grid: every line and
transformer is taken out in turn and the load flow is solved again for each.

The quick way
-------------
Drag a MATPOWER case file (for example example-case118.m) onto kron.exe.

Kron runs the study (every line, transformer and generator out in turn),
writes two files beside the case and opens the first in your browser:

    <case>.n1.html   the report: what happens for every outage, the worst ones,
                     and a table to search and sort
    <case>.n1.csv    one row per outage, for a spreadsheet

The first time, Windows may show "Windows protected your PC" because the
program is not signed. Choose "More info", then "Run anyway".

From a terminal
---------------
    kron.exe n1 case.m --report report.html --out results.csv
    kron.exe help

More
----
Source, validation against MATPOWER and benchmarks:
https://github.com/haki-overflow/kron

Licences
--------
Kron is under the BSD 3-Clause licence (LICENSE-kron.txt). kron.exe contains
KLU, BTF, AMD and COLAMD from SuiteSparse (https://github.com/DrTimothyAldenDavis/SuiteSparse).
KLU and BTF are under the GNU LGPL 2.1 or later (LICENSE-KLU.txt,
LICENSE-LGPL-2.1.txt); AMD and COLAMD are under the BSD 3-Clause licence.
Kron's source is public, so the program can be rebuilt with another version
of those libraries: tools/build_windows.sh in the repository does it.
TXT
(cd dist && rm -f kron-windows-x64.zip && zip -q -r kron-windows-x64.zip kron-windows-x64)
ls -la "$OUT" dist/kron-windows-x64.zip
