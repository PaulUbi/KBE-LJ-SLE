#!/usr/bin/env bash
# =====================================================================
# run_dc_sweep.sh -- set up (and optionally launch) the binary DC sweep
# for (1-k) = 1.01, 1.03, 1.05 (systems F, H, J; Figs. 10, S14, S15) on an
# SGE cluster (qsub; site-specific queue in QUEUE, 64 cores per run).
#
# Two liquidus branches, selected with BRANCH=1 (default) or BRANCH=2:
#
#   BRANCH=1  component-1 crystal, x2 = 0.1, 0.2, 0.3
#             template in.dc_template.lmp, data_file_01/02/03, 70 ns
#   BRANCH=2  component-2 crystal, x2 = 0.7, 0.8, 0.9
#             template in.dc_template_comp2.lmp, data_file_07/08/09, 100 ns
#
# One directory per run:  comp<B>/k<1-k>/x<xx>/T<T>/
#
# Output per run:
#   density_<T>.txt, density_1_<T>.txt, density_2_<T>.txt
#   Temp_profile_<T>_final_check.txt      (branch 1 only)
#   ar_simulation_<T>.txt
#   traj_<T>.lammpstrj                    (OVITO trajectory)
#   log.lammps
#
# Usage:
#   bash run_dc_sweep.sh                     # branch 1, generate only
#   BRANCH=2 bash run_dc_sweep.sh            # branch 2, generate only
#   SUBMIT=1 BRANCH=2 bash run_dc_sweep.sh   # branch 2, generate + qsub
#   TSTEP=2 ... bash run_dc_sweep.sh         # coarser 2 K sweep
#   XLIST_ENV="02 03" TMIN_02=78 TMAX_02=82 TMIN_03=74 TMAX_03=79 SUBMIT=1 bash run_dc_sweep.sh
#                                            # second pass: only x=02,03 in new windows
#   KLIST_ENV="1.00" ... bash run_dc_sweep.sh # a different (1-k) set, e.g. the reference system
# Directories that already contain a log.lammps are never regenerated or
# resubmitted, so a second pass is safe to run on top of a finished sweep.
# =====================================================================
set -euo pipefail

# --------------------------- settings --------------------------------
BRANCH="${BRANCH:-1}"
LMP="${LMP:-lmp_mpi}"             # LAMMPS executable on the cluster
NPROC=64                          # every run uses 64 cores (fixed)
QUEUE="${QUEUE:-*@@colon}"         # site-specific queue
EMAIL="${EMAIL:-your_email@example.edu}"   # placeholder: set EMAIL for SGE job notifications
MAILOPT="${MAILOPT:-abe}"         # SGE -m option
SUBMIT="${SUBMIT:-0}"
TSTEP="${TSTEP:-1}"               # temperature spacing, K
NDUMP="${NDUMP:-100000}"          # trajectory frame interval (steps)

# Cross well depth: eps12 = (1-k) * sqrt(eps11*eps22) = (1-k) * 0.238122
# (eps11 = eps22 = 0.238122 kcal/mol); systems A, F, H, J of Table 1.
declare -A EPS12=( ["1.00"]="0.23812200" ["1.01"]="0.24050322" ["1.03"]="0.24526566" ["1.05"]="0.25002810" )
# (1-k) values to run; override with KLIST_ENV, e.g. KLIST_ENV="1.00" for the
# reference system A (sigma ratio 0.85, epsilon ratio 1.0, eps12 = 0.238122).
KLIST=(1.01 1.03 1.05)
if [[ -n "${KLIST_ENV:-}" ]]; then read -r -a KLIST <<< "$KLIST_ENV"; fi
for k in "${KLIST[@]}"; do
  [[ -n "${EPS12[$k]:-}" ]] || { echo "no eps12 defined for (1-k)=$k (add it to EPS12)"; exit 1; }
done

# --------------------------- branch definitions ----------------------
# Temperature windows (K, inclusive) of the first pass; they bracket the
# expected liquidus with a few K of margin (negative deviations from
# ideality at (1-k) > 1 lower the liquidus). Extend them with the
# per-composition overrides below where needed.
if [[ "$BRANCH" == "1" ]]; then
  TEMPLATE="in.dc_template.lmp"
  NSTEPS="${NSTEPS:-70000000}"
  XLIST=(01 02 03)
  declare -A DATAFILE=( ["01"]="data_file_01.data" ["02"]="data_file_02.data" ["03"]="data_file_03.data" )
  declare -A TMIN=( ["01"]="74" ["02"]="67" ["03"]="60" )
  declare -A TMAX=( ["01"]="82" ["02"]="76" ["03"]="70" )
elif [[ "$BRANCH" == "2" ]]; then
  TEMPLATE="in.dc_template_comp2.lmp"
  NSTEPS="${NSTEPS:-100000000}"
  XLIST=(09 08 07)
  declare -A DATAFILE=( ["09"]="data_file_09.data" ["08"]="data_file_08.data" ["07"]="data_file_07.data" )
  declare -A TMIN=( ["09"]="73" ["08"]="66" ["07"]="59" )
  declare -A TMAX=( ["09"]="81" ["08"]="75" ["07"]="69" )
else
  echo "BRANCH must be 1 or 2"; exit 1
fi

# --------------------------- optional overrides ----------------------
# Restrict to some compositions and/or change a window for a second pass,
# e.g. the all-liquid extension for branch 1:
#   XLIST_ENV="02 03" TMIN_02=78 TMAX_02=82 TMIN_03=74 TMAX_03=79 SUBMIT=1 bash run_dc_sweep.sh
if [[ -n "${XLIST_ENV:-}" ]]; then read -r -a XLIST <<< "$XLIST_ENV"; fi
for x in "${XLIST[@]}"; do
  v="TMIN_$x"; [[ -n "${!v:-}" ]] && TMIN[$x]="${!v}"
  v="TMAX_$x"; [[ -n "${!v:-}" ]] && TMAX[$x]="${!v}"
done

# --------------------------- checks ----------------------------------
[[ -f "$TEMPLATE" ]] || { echo "missing $TEMPLATE"; exit 1; }
for x in "${XLIST[@]}"; do [[ -f "${DATAFILE[$x]}" ]] || { echo "missing data file ${DATAFILE[$x]}"; exit 1; }; done

# --------------------------- generate --------------------------------
total=0; skipped=0
for k in "${KLIST[@]}"; do
  for x in "${XLIST[@]}"; do
    for (( T=${TMIN[$x]}; T<=${TMAX[$x]}; T+=TSTEP )); do
      dir="comp${BRANCH}/k${k}/x${x}/T${T}"
      # already run (or running) in either layout -> leave untouched
      if [[ -f "$dir/log.lammps" || -f "k${k}/x${x}/T${T}/log.lammps" ]]; then
        skipped=$((skipped+1)); continue
      fi
      mkdir -p "$dir"
      cp "$TEMPLATE" "$dir/"
      cp "${DATAFILE[$x]}" "$dir/"
      tag="c${BRANCH}_k${k}_x${x}_T${T}"

      cat > "$dir/run.sh" <<EOF
#!/usr/bin/env bash
cd "\$(dirname "\$0")"
mpirun -np ${NPROC} ${LMP} -in ${TEMPLATE} \\
    -var TEMP ${T} \\
    -var DATAFILE ${DATAFILE[$x]} \\
    -var EPS12 ${EPS12[$k]} \\
    -var TAG ${tag} \\
    -var NSTEPS ${NSTEPS} \\
    -var NDUMP ${NDUMP} \\
    -log log.lammps
EOF
      chmod +x "$dir/run.sh"

      # SGE job script (64 cores)
      cat > "$dir/job.sge" <<EOF
#!/bin/bash
#$ -M ${EMAIL}
#$ -m ${MAILOPT}
#$ -q ${QUEUE}
#$ -pe smp ${NPROC}
#$ -N ${tag}
#$ -cwd

module load lammps
mpirun -np ${NPROC} ${LMP} -in ${TEMPLATE} \\
    -var TEMP ${T} -var DATAFILE ${DATAFILE[$x]} -var EPS12 ${EPS12[$k]} \\
    -var TAG ${tag} -var NSTEPS ${NSTEPS} -var NDUMP ${NDUMP} -log log.lammps
EOF

      total=$((total+1))
      if [[ "$SUBMIT" == "1" ]]; then
        ( cd "$dir" && qsub job.sge )
      fi
    done
  done
done

echo "Branch ${BRANCH}: prepared $total new run directories under comp${BRANCH}/k*/x*/T*/ (skipped $skipped that already have a log.lammps)."
[[ "$SUBMIT" == "1" ]] || echo "Nothing submitted (set SUBMIT=1 to qsub all jobs, or qsub job.sge in any run directory)."
