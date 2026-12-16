#!/bin/bash
#$ -q *@@maginn          # site-specific queue
#$ -pe smp 64
#$ -N DC_r06_Tm
#$ -t 134-142
# Component 2 with eps11/eps22 = 0.6: DC sweep 134-142 K. 10 ns per run (override: -v NRUN=...).   qsub submit_dc.sh
module load lammps
[ -f dc_start.data ] || { echo "dc_start.data not found: the preparation job did not finish; DC run not started"; exit 1; }
mpirun -np $NSLOTS lmp_mpi -in 4_in.dc.lmp -var TEMP ${SGE_TASK_ID} -var NRUN ${NRUN:-10000000} -var EPS 0.39687000 -var SIG 4.00588235 -log log.dc_${SGE_TASK_ID}
