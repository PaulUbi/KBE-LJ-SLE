#!/bin/bash
# Submit the 82.5 K preparation, then the 80-85 K DC sweep held until the preparation ends.
# Run on a front-end node:  bash run_prep_and_dc.sh
cd "$(dirname "$0")" || exit 1
prep=$(qsub -cwd -terse submit_prep.sh) || { echo "preparation submission failed"; exit 1; }
prep=${prep%%.*}
dc=$(qsub -cwd -terse -hold_jid "$prep" submit_dc.sh)
echo "preparation job $prep, DC sweep job ${dc%%.*} (80-85 K, 10 ns; held until $prep ends)"
