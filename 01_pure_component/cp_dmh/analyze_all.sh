#!/bin/bash
# Run analyze_replicates.py for every species in species.txt (after all runs finish).
# The cp_fluctuations_* files are read from data/ if present there (raw-data layout), else from this folder (run output).
cd "$(dirname "$0")" || exit 1
DIR=.; ls data/cp_fluctuations_*.txt >/dev/null 2>&1 && DIR=data
while read -r COMP TEMP _; do
    case "$COMP" in ""|\#*) continue;; esac
    ls $DIR/cp_fluctuations_liquid_${COMP}_r*.txt >/dev/null 2>&1 || { echo "== $COMP: no output yet"; continue; }
    echo "== $COMP (T = $TEMP K)"; python3 analyze_replicates.py --comp $COMP --T $TEMP --dir $DIR
done < species.txt
