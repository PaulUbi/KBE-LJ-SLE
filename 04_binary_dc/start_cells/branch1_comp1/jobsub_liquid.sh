#!/bin/bash
# Binary-DC start cells, step 3 of ../README.md: binary liquid slab (in.lmp.liquid_melt_start.txt; set read_data
# to the LJ_liquid_Ar_XX.data of the composition). Submit with:  qsub jobsub_liquid.sh

#$ -q *@@maginn		 # site-specific queue
#$ -pe smp 64     # Specify parallel environment and legal core size
#$ -N LJ_DC_start_liquid     # Specify job name

module load lammps
mpirun -np 64 lmp_mpi -in in.lmp.liquid_melt_start.txt
