#!/bin/bash
#$ -q *@@maginn          # site-specific queue
# Size study: build the DC starting cell for one box size (crystal -> liquid -> join) at 82.5 K.
# Do not submit directly. Use:  bash run_size_effect.sh   (NX and NZ arrive through qsub -v)
for v in NX NZ; do [ -z "${!v}" ] && { echo "missing $v - submit through run_size_effect.sh"; exit 1; }; done
module load lammps
T=82.5
mpirun -np $NSLOTS lmp_mpi -in 1_in.crystal.lmp -var TCRYST $T -var NX $NX -var NZ $NZ -log log.crystal
mpirun -np $NSLOTS lmp_mpi -in 2_in.liquid.lmp  -var TLIQ   $T -log log.liquid
python3 3_join.py crystal.data liquid.data -o dc_start.data --gap 2.0
