#!/bin/bash
#$ -q *@@maginn          # site-specific queue
#$ -t 80-85              # one task per temperature (K)
# Size study: DC sweep 80-85 K, 10 ns, for one box size. Use:  bash run_size_effect.sh
module load lammps
[ -f dc_start.data ] || { echo "dc_start.data not found: the preparation job did not finish; DC run not started"; exit 1; }
mpirun -np $NSLOTS lmp_mpi -in 4_in.dc.lmp -var TEMP ${SGE_TASK_ID} -var NRUN ${NRUN:-10000000} -log log.dc_${SGE_TASK_ID}
