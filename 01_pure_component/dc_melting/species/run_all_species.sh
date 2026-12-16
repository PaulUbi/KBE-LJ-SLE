#!/bin/bash
# =====================================================================
# run_all_species.sh -- submit the DC melting-point sweep for every species folder (Table 4, SI Fig. S4).
#
# For each folder it submits the preparation job (crystal -> liquid -> join) and then the
# DC temperature sweep, held until that folder's preparation job has ended. If a preparation
# fails, its DC tasks stop immediately with a message instead of running.
#
#   bash run_all_species.sh                 # comp2 and all species_r* folders next to this script
#   bash run_all_species.sh species_r11     # only the folders named
#   bash run_all_species.sh --dry-run       # show what would be submitted
#
# Run it on the cluster front end, from the folder that contains the species_r* folders.
# =====================================================================
set -u
DRY=false; DIRS=()
for a in "$@"; do
    case "$a" in
        --dry-run) DRY=true ;;
        *) DIRS+=("$a") ;;
    esac
done
HERE="$(cd "$(dirname "$0")" && pwd)"
[ ${#DIRS[@]} -eq 0 ] && DIRS=("$HERE"/comp2 "$HERE"/species_r*)

for d in "${DIRS[@]}"; do
    [ -d "$d" ] || d="$HERE/$d"
    name=$(basename "$d")
    if [ ! -f "$d/submit_prep.sh" ] || [ ! -f "$d/submit_dc.sh" ]; then
        echo "$name: submit scripts not found, skipped"; continue
    fi
    if [ -f "$d/dc_start.data" ]; then
        echo "$name: dc_start.data already exists, preparation skipped"
        if $DRY; then echo "$name: would submit DC sweep"; else (cd "$d" && qsub -cwd submit_dc.sh); fi
        continue
    fi
    if $DRY; then
        echo "$name: would submit preparation, then DC sweep held on it  ($(grep '^#\$ -t' "$d/submit_dc.sh" | awk '{print $3}') K)"
        continue
    fi
    prep_id=$(cd "$d" && qsub -cwd -terse submit_prep.sh) || { echo "$name: preparation submission failed"; continue; }
    prep_id=${prep_id%%.*}
    dc_id=$(cd "$d" && qsub -cwd -terse -hold_jid "$prep_id" submit_dc.sh)
    echo "$name: preparation job $prep_id, DC sweep job ${dc_id%%.*} (held until $prep_id ends)"
done
$DRY || echo; $DRY || echo "Check progress with:  qstat -u \$USER"
