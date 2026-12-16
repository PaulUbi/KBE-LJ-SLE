#!/bin/bash
#$ -q *@@maginn          # site-specific queue
#$ -pe smp 64
#$ -N DC_r16_Tm
#$ -t 48-56
# Component 2 with eps11/eps22 = 1.6: DC sweep 48-56 K. 10 ns per run (override: -v NRUN=...).   qsub submit_dc.sh
module load lammps
[ -f dc_start.data ] || { echo "dc_start.data not found: the preparation job did not finish; DC run not started"; exit 1; }
mpirun -np $NSLOTS lmp_mpi -in 4_in.dc.lmp -var TEMP ${SGE_TASK_ID} -var NRUN ${NRUN:-10000000} -var EPS 0.14882625 -var SIG 4.00588235 -log log.dc_${SGE_TASK_ID}
