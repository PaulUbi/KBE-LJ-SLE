#!/bin/bash
# Binary-DC start cells, step 1 of ../README.md: fcc crystal slab of component 1 (in.lmp.crystal.txt).
# For step 3 (liquid) use jobsub_liquid.sh. Submit with:  qsub jobsub.sh

#$ -q *@@maginn		 # site-specific queue
#$ -pe smp 64     # Specify parallel environment and legal core size
#$ -N LJ_DC_start_crystal    # Specify job name

module load lammps
mpirun -np 64 lmp_mpi -in in.lmp.crystal.txt
