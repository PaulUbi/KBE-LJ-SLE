#!/bin/bash
# Finite-size study (SI Table S4). For each case in sizes.txt: make its folder (A1_6x6x14, ...),
# copy the inputs into it, submit the 82.5 K preparation, then the 80-85 K DC sweep held on it.
#   bash run_size_effect.sh             all cases
#   bash run_size_effect.sh A2 A3       only these cases
#   bash run_size_effect.sh --dry-run   show what would be submitted, change nothing
# Run on a front-end node of the cluster.
DRY=0; WANT=()
for a in "$@"; do [ "$a" = "--dry-run" ] && DRY=1 || WANT+=("$a"); done
cd "$(dirname "$0")" || exit 1
FILES=(1_in.crystal.lmp 2_in.liquid.lmp 3_join.py 4_in.dc.lmp submit_prep.sh submit_dc.sh)
for f in "${FILES[@]}" sizes.txt; do [ -f "$f" ] || { echo "missing $f"; exit 1; }; done
while read -r CASE NX NZ CORES _; do
    case "$CASE" in ""|\#*) continue;; esac
    if [ ${#WANT[@]} -gt 0 ]; then keep=0; for w in "${WANT[@]}"; do [ "$w" = "$CASE" ] && keep=1; done; [ $keep -eq 0 ] && continue; fi
    dir="${CASE}_${NX}x${NX}x${NZ}"
    if [ -e "$dir/dc_start.data" ] || ls "$dir"/ar_simulation_*.txt >/dev/null 2>&1; then
        echo "$dir: already has output, skipped (rename the folder to submit it again)"; continue
    fi
    prep=(qsub -cwd -terse -pe smp $CORES -N SE_${CASE}_prep -v NX=$NX,NZ=$NZ submit_prep.sh)
    dc=(qsub -cwd -terse -pe smp $CORES -N SE_${CASE}_Tm -hold_jid SE_${CASE}_prep submit_dc.sh)
    if [ $DRY -eq 1 ]; then
        echo "$dir  ($((8*NX*NX*NZ)) atoms, $CORES cores)"; echo "    ${prep[*]}"; echo "    ${dc[*]}"; continue
    fi
    mkdir -p "$dir" && cp "${FILES[@]}" "$dir"/
    id=$(cd "$dir" && "${prep[@]}") || { echo "$dir: preparation submission failed"; continue; }
    dcid=$(cd "$dir" && qsub -cwd -terse -pe smp $CORES -N SE_${CASE}_Tm -hold_jid "${id%%.*}" submit_dc.sh)
    echo "$dir: preparation job ${id%%.*}, DC sweep job ${dcid%%.*} (80-85 K, held until ${id%%.*} ends)"
done < sizes.txt
[ $DRY -eq 1 ] || echo -e "\nCheck progress with:  qstat -u \$USER"
