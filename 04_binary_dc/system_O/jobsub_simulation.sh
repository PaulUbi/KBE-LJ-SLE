#!/bin/bash
# System O binary DC run (Fig. 11): runs in.lmp.simulation.txt, a copy of the branch*/in.lmp.simulation_x2_0.X.txt
# input of the composition, placed next to its data file (see README.md). Submit with:  qsub jobsub_simulation.sh

#$ -q *@@maginn		 # site-specific queue
#$ -pe smp 64    # Specify parallel environment and legal core size
#$ -N LJ_DC_sysO             # Specify job name

module load lammps
mpirun -np 64 lmp_mpi -in in.lmp.simulation.txt


