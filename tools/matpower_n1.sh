#!/bin/bash
# MATPOWER's answer to every branch outage of a case, in parallel (see matpower_n1.m).
#
#   tools/matpower_n1.sh MATPOWER_DIR OUT_DIR CASE [PARTS [FIRST LAST]]
#
# MATPOWER_DIR  an unpacked MATPOWER release (matpower8.0)
# PARTS         the outages are shared between this many Octave runs (default 1), four
#               at a time. Use about one part per 150 outages: Octave's memory grows
#               with every load flow, and a fresh run per part keeps it small.
# WHAT=gen in the environment: every generator outage, not every branch outage
# FIRST LAST    run only these parts (default all), to spread a large case over time
# PART_LIST="3 7 12" in the environment runs just those parts (after an interrupted run)
set -e
MP=$(realpath "$1"); OUT=$(realpath "$2"); CASE=$3; PARTS=${4:-1}; FIRST=${5:-1}; LAST=${6:-$PARTS}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
{ if [ -n "$PART_LIST" ]; then tr " " "\n" <<< "$PART_LIST"; else seq "$FIRST" "$LAST"; fi; } | xargs -P "${JOBS:-4}" -I{} octave-cli --quiet --eval "
  addpath('$MP/lib', '$MP/data', '$MP/mips/lib', '$MP/mp-opt-model/lib', '$MP/mptest/lib', '$HERE');
  warning('off', 'all');
  matpower_n1('$MP/data/$CASE.m', '$OUT', {}, $PARTS, '${WHAT:-branch}');" > /dev/null
echo "$CASE: parts $FIRST to $LAST of $PARTS done"
