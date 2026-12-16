#!/bin/bash
#$ -q *@@maginn          # site-specific queue
#$ -pe smp 64
#$ -N LJ_DC2_prep
# Component 2 starting cell: crystal -> liquid -> join. Submit with:  qsub submit_prep.sh
module load lammps
T=84                 # K: preparation temperature (near the expected melting point)
EPS=0.238122         # kcal/mol
SIG=4.00588235       # A
LAT=6.35             # A, starting lattice constant
mpirun -np $NSLOTS lmp_mpi -in 1_in.crystal.lmp -var TCRYST $T -var EPS $EPS -var SIG $SIG -var LAT $LAT -log log.crystal
mpirun -np $NSLOTS lmp_mpi -in 2_in.liquid.lmp  -var TLIQ   $T -var EPS $EPS -var SIG $SIG -log log.liquid
python3 3_join.py crystal.data liquid.data -o dc_start.data --gap 2.0
