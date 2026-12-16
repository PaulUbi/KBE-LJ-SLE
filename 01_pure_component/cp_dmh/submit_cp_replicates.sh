#!/bin/bash
#$ -q *@@maginn          # site-specific queue
#$ -pe smp 64
#$ -N cp_dmh_rep
#$ -t 1-10               # tasks 1-5: crystal replicates 1-5; tasks 6-10: liquid replicates 1-5
# Delta_m h and Delta_m c_p of one component at its melting temperature (Table 4), 5 independent
# replicates (different velocity seeds) per phase. Submit with:   qsub submit_cp_replicates.sh
# Set up for component 1; edit the block below for another component, or use run_all_cp.sh for all species.

TEMP=82.5                # K: DC melting temperature of this component
COMP=comp1               # label
EPS=0.238122             # kcal/mol
SIG=3.405                # A
LAT_CRYSTAL=5.44         # A   (component 2: 6.40)
LAT_LIQUID=5.40          # A   (component 2: 6.35)
SEEDS=(0 48291 173645 902317 564738 331207)     # index 1-5

module load lammps
if [ ${SGE_TASK_ID} -le 5 ]; then
    R=${SGE_TASK_ID}
    mpirun -np $NSLOTS lmp_mpi -in in.cp_crystal.lmp -var TEMP $TEMP -var SEED ${SEEDS[$R]} \
        -var EPS $EPS -var SIG $SIG -var LAT $LAT_CRYSTAL -var TAG ${COMP}_r${R} -log log.crystal_${COMP}_r${R}
else
    R=$((SGE_TASK_ID - 5))
    mpirun -np $NSLOTS lmp_mpi -in in.cp_liquid.lmp -var TEMP $TEMP -var SEED ${SEEDS[$R]} \
        -var EPS $EPS -var SIG $SIG -var LAT $LAT_LIQUID -var TAG ${COMP}_r${R} -log log.liquid_${COMP}_r${R}
fi
