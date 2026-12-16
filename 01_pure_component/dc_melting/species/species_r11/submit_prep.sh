#!/bin/bash
#$ -q *@@maginn          # site-specific queue
#$ -pe smp 64
#$ -N DC_r11_prep
# Component 2 with eps11/eps22 = 1.1: crystal -> liquid -> join.   qsub submit_prep.sh
module load lammps
T=75               # K: preparation temperature (scaled estimate of T_m)
EPS=0.21647455       # kcal/mol  (= 0.238122 / 1.1)
SIG=4.00588235       # A
LAT=6.35             # A
THOT=180             # K: melting temperature for the liquid slab (about 2.4 x T_m)
mpirun -np $NSLOTS lmp_mpi -in 1_in.crystal.lmp -var TCRYST $T -var EPS $EPS -var SIG $SIG -var LAT $LAT -log log.crystal
mpirun -np $NSLOTS lmp_mpi -in 2_in.liquid.lmp  -var TLIQ   $T -var EPS $EPS -var SIG $SIG -var THOT $THOT -log log.liquid
python3 3_join.py crystal.data liquid.data -o dc_start.data --gap 2.0
