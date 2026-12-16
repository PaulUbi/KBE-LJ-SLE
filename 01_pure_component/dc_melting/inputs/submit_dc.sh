#!/bin/bash
#$ -q *@@maginn          # site-specific queue
#$ -pe smp 64            # cores
#$ -N LJ_DC825_Tm        # job name
#$ -t 80-85              # one task per temperature (K)
# Pure Ar DC sweep, 80-85 K, from the 82.5 K starting cell (Fig. 5, Table 4). 10 ns per run;
# override with -v NRUN=...
module load lammps
[ -f dc_start.data ] || { echo "dc_start.data not found: the preparation job did not finish; DC run not started"; exit 1; }
mpirun -np 64 lmp_mpi -in 4_in.dc.lmp -var TEMP ${SGE_TASK_ID} -var NRUN ${NRUN:-10000000} -log log.dc_${SGE_TASK_ID}
