#!/bin/bash
#$ -q *@@maginn          # site-specific queue
#$ -pe smp 64
#$ -N LJ_DC2_Tm
#$ -t 79-85            # one task per temperature (K)
# Component 2 direct-coexistence sweep. Submit with:  qsub submit_dc.sh   10 ns per run (override: -v NRUN=...)
module load lammps
EPS=0.238122
SIG=4.00588235
mpirun -np $NSLOTS lmp_mpi -in 4_in.dc.lmp -var TEMP ${SGE_TASK_ID} -var NRUN ${NRUN:-10000000} -var EPS $EPS -var SIG $SIG -log log.dc_${SGE_TASK_ID}
