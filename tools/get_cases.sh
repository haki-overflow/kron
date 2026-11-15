#!/bin/bash
# Download the large MATPOWER test cases into cases/ (they are not kept in this repository:
# MATPOWER's case files have their own terms; see the header of each file for its source and
# the papers to cite).
#
#   tools/get_cases.sh              # case1354pegase, case2383wp, case2869pegase, case9241pegase
#   tools/get_cases.sh case13659pegase ...
set -e
cd "$(dirname "$0")/.."
mkdir -p cases
for c in ${@:-case1354pegase case2383wp case2869pegase case9241pegase}; do
  if [ ! -s "cases/$c.m" ]; then
    curl -fsSL -o "cases/$c.m" "https://raw.githubusercontent.com/MATPOWER/matpower/8.0/data/$c.m"
  fi
  echo "cases/$c.m"
done
