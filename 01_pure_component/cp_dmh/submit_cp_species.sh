#!/bin/bash
#$ -q *@@maginn          # site-specific queue
#$ -pe smp 64
#$ -t 1-10               # tasks 1-5: crystal replicates 1-5; tasks 6-10: liquid replicates 1-5
# One species: Delta_m h and Delta_m c_p at its melting temperature, 5 replicates per phase.
# Do not submit directly. Use:  bash run_all_cp.sh
# (settings arrive through qsub -v: TEMP COMP EPS SIG LATC LATL THOT)

for v in TEMP COMP EPS SIG LATC LATL THOT; do
    [ -z "${!v}" ] && { echo "missing $v - submit through run_all_cp.sh"; exit 1; }
done
SEEDS=(0 48291 173645 902317 564738 331207)     # index 1-5

module load lammps
if [ ${SGE_TASK_ID} -le 5 ]; then
    R=${SGE_TASK_ID}
    mpirun -np $NSLOTS lmp_mpi -in in.cp_crystal.lmp -var TEMP $TEMP -var SEED ${SEEDS[$R]} \
        -var EPS $EPS -var SIG $SIG -var LAT $LATC -var TAG ${COMP}_r${R} -log log.crystal_${COMP}_r${R}
else
    R=$((SGE_TASK_ID - 5))
    mpirun -np $NSLOTS lmp_mpi -in in.cp_liquid.lmp -var TEMP $TEMP -var SEED ${SEEDS[$R]} \
        -var EPS $EPS -var SIG $SIG -var LAT $LATL -var THOT $THOT -var TAG ${COMP}_r${R} -log log.liquid_${COMP}_r${R}
fi
