#!/bin/bash
# Submit the Delta_m h / Delta_m c_p replicates for every species in species.txt.
#   bash run_all_cp.sh                 all species
#   bash run_all_cp.sh r11 r06         only these labels
#   bash run_all_cp.sh --dry-run       print the qsub commands, submit nothing
# Each species = one array job of 10 tasks (5 crystal + 5 liquid), 64 cores per task.
DRY=0; WANT=()
for a in "$@"; do [ "$a" = "--dry-run" ] && DRY=1 || WANT+=("$a"); done
cd "$(dirname "$0")" || exit 1
for f in species.txt submit_cp_species.sh in.cp_crystal.lmp in.cp_liquid.lmp; do
    [ -f "$f" ] || { echo "missing $f"; exit 1; }
done
while read -r COMP TEMP EPS SIG LATC LATL THOT _; do
    case "$COMP" in ""|\#*) continue;; esac
    if [ ${#WANT[@]} -gt 0 ]; then
        keep=0; for w in "${WANT[@]}"; do [ "$w" = "$COMP" ] && keep=1; done
        [ $keep -eq 0 ] && continue
    fi
    cmd=(qsub -cwd -terse -N cp_${COMP} -v TEMP=$TEMP,COMP=$COMP,EPS=$EPS,SIG=$SIG,LATC=$LATC,LATL=$LATL,THOT=$THOT submit_cp_species.sh)
    if [ $DRY -eq 1 ]; then echo "${cmd[*]}"; else id=$("${cmd[@]}"); echo "$COMP  T=$TEMP K  job $id"; fi
done < species.txt
