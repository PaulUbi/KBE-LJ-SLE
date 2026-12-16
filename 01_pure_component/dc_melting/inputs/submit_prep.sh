#!/bin/bash
#$ -q *@@maginn          # site-specific queue
#$ -pe smp 64
#$ -N LJ_DC825_prep
# Pure Ar starting cell, prepared at 82.5 K (the DC melting point of component 1).
# The crystal sets the x-y cross-section of every DC run, so preparing it at T_m avoids
# starting the DC runs with a laterally expanded (superheated-lattice) crystal.
# Crystal -> liquid -> join. Submit with:  bash run_prep_and_dc.sh  (or qsub submit_prep.sh)
module load lammps
T=82.5
mpirun -np 64 lmp_mpi -in 1_in.crystal.lmp -var TCRYST $T -log log.crystal
mpirun -np 64 lmp_mpi -in 2_in.liquid.lmp  -var TLIQ   $T -log log.liquid
python3 3_join.py crystal.data liquid.data -o dc_start.data --gap 2.0
