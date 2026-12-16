#!/bin/bash
# KBI liquid simulations (RDFs in 02_kbi/data): SGE array job running lj_argon_run.in for
# 3 LJ parameter sets x 9 compositions x 3 replicates. Copy liquid_boxes/LJ_liquid_XX.data next to this script
# and lj_argon_run.in, then:  qsub submit_array.sh   (one working folder per task, e.g. xi101_comp01_run1/)

#$ -q *@@colon                       # site-specific queue
#$ -pe smp 64                         # Cores per job (adjust to your needs)
#$ -N LJ_argon_array                  # Job name
#$ -t 1-81                            # Array: 3 LJ sets × 9 compositions × 3 replicates
#$ -tc 81                              # Max concurrent tasks at one time
#$ -o logs/job_$TASK_ID.out           # Stdout per task
#$ -e logs/job_$TASK_ID.err           # Stderr per task
#$ -cwd                               # Run from the current directory

# ─────────────────────────────────────────────────────────────────────────────
# LJ parameter sets
#
# All three sets share the same sigma values and eps_11.
# Only eps_22 and eps_12 (the cross term, xi × eps_11) vary.
#
# Set 1 (xi101): eps_12 = 0.238122 × 1.01 = 0.24050322
# Set 2 (xi103): eps_12 = 0.238122 × 1.03 = 0.24526566
# Set 3 (xi105): eps_12 = 0.238122 × 1.05 = 0.25002810
#
# Other systems: take eps/sigma from systems.csv, edit the arrays below, and set
# the task range (#$ -t) to 1-(number of sets x 9 compositions x 3 replicates).
#
# Fields per entry:  label  eps_11     sig_11  eps_22     sig_22      eps_12      sig_12
# ─────────────────────────────────────────────────────────────────────────────
LJ_LABELS=(xi101         xi103         xi105        )
EPS_11=(   0.238122      0.238122      0.238122     )
SIG_11=(   3.405         3.405         3.405        )
EPS_22=(   0.238122      0.238122      0.238122     )
SIG_22=(   4.00588235    4.00588235    4.00588235   )
EPS_12=(   0.24050322    0.24526566    0.25002810   )
SIG_12=(   3.70544118    3.70544118    3.70544118   )

# ─────────────────────────────────────────────────────────────────────────────
# Compositions and seeds
# ─────────────────────────────────────────────────────────────────────────────
COMPS=(01 02 03 04 05 06 07 08 09)
SEEDS=(175778 152775 152878)

# ─────────────────────────────────────────────────────────────────────────────
# Map SGE_TASK_ID (1–81) → LJ set, composition, replicate
#
# Layout (tasks advance fastest over replicates, then compositions, then LJ sets):
#   Tasks  1–27  : LJ set 1 (xi101),  comps 01–09,  runs 1–3
#   Tasks 28–54  : LJ set 2 (xi103),  comps 01–09,  runs 1–3
#   Tasks 55–81  : LJ set 3 (xi105),  comps 01–09,  runs 1–3
# ─────────────────────────────────────────────────────────────────────────────
TASK_ID=${SGE_TASK_ID}

LJ_IDX=$(( (TASK_ID - 1) / 27 ))            # 0, 1, 2
REMAINDER=$(( (TASK_ID - 1) % 27 ))
COMP_IDX=$(( REMAINDER / 3 ))               # 0 – 8
RUN_IDX=$((  REMAINDER % 3 ))               # 0 – 2

LJ_LABEL="${LJ_LABELS[$LJ_IDX]}"
COMP="${COMPS[$COMP_IDX]}"
RUN_ID=$(( RUN_IDX + 1 ))
SEED="${SEEDS[$RUN_IDX]}"

E11="${EPS_11[$LJ_IDX]}"
S11="${SIG_11[$LJ_IDX]}"
E22="${EPS_22[$LJ_IDX]}"
S22="${SIG_22[$LJ_IDX]}"
E12="${EPS_12[$LJ_IDX]}"
S12="${SIG_12[$LJ_IDX]}"

echo "==================================================="
echo "  SGE task    : ${TASK_ID}"
echo "  LJ set      : ${LJ_LABEL}  (eps_12=${E12})"
echo "  Composition : ${COMP}  (LJ_liquid_${COMP}.data)"
echo "  Replicate   : ${RUN_ID}"
echo "  Seed        : ${SEED}"
echo "  Host        : $(hostname)"
echo "  Date        : $(date)"
echo "==================================================="

# ─────────────────────────────────────────────────────────────────────────────
# Environment
# ─────────────────────────────────────────────────────────────────────────────
module load lammps

# ─────────────────────────────────────────────────────────────────────────────
# Per-task working directory  (keeps 81 sets of output files separate)
# ─────────────────────────────────────────────────────────────────────────────
WORKDIR="${LJ_LABEL}_comp${COMP}_run${RUN_ID}"
mkdir -p "${WORKDIR}"
mkdir -p logs

ln -sf "$(pwd)/lj_argon_run.in"          "${WORKDIR}/lj_argon_run.in"
ln -sf "$(pwd)/LJ_liquid_${COMP}.data"   "${WORKDIR}/LJ_liquid_${COMP}.data"

cd "${WORKDIR}" || exit 1

# ─────────────────────────────────────────────────────────────────────────────
# Run LAMMPS
# ─────────────────────────────────────────────────────────────────────────────
NCORES=${NSLOTS:-16}

mpirun -np ${NCORES} lmp_mpi \
    -in lj_argon_run.in    \
    -var comp      "${COMP}"      \
    -var run_id    "${RUN_ID}"    \
    -var vel_seed  "${SEED}"      \
    -var lj_label  "${LJ_LABEL}"  \
    -var eps_11    "${E11}"       \
    -var sig_11    "${S11}"       \
    -var eps_22    "${E22}"       \
    -var sig_22    "${S22}"       \
    -var eps_12    "${E12}"       \
    -var sig_12    "${S12}"       \
    -log log.lammps

echo "Task ${TASK_ID} finished at $(date)"
