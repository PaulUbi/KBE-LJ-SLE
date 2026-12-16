# System O: binary direct-coexistence inputs

LAMMPS inputs for the system O binary DC runs (liquidus points in Fig. 11; values in
`../dc_liquidus_brackets.csv`).

| Pair | ε (kcal/mol) | σ (Å) |
|---|---|---|
| 1–1 (Ar) | 0.238122 | 3.405 |
| 2–2 | 0.21647455 (ε₁₁/ε₂₂ = 1.10) | 4.00588235 |
| 1–2 | 0.24293325 ((1−k) = 1.07) | 3.70544118 |

- `branch1_comp1/in.lmp.simulation_x2_0.{1,2,3}.txt`: component-1 (Ar) crystal branch; read
  `../branch1_comp1/data_file_01..03.data`.
- `branch2_comp2/in.lmp.simulation_x2_0.{7,8,9}.txt`: component-2 crystal branch; read
  `../branch2_comp2/data_file_07..09.data`. Atom types are swapped (type 1 = component 2, the crystal component),
  so `pair_coeff 1 1` carries the component-2 parameters and the type-2 density profile is component 1.
- `jobsub_simulation.sh`: SGE job script (64 MPI ranks). It runs `in.lmp.simulation.txt`: copy the input for the
  composition to that name, next to its data file.

Run settings: NPzzT (`fix npt ... z 1.0 1.0 1000 tchain 3 pchain 3`), 1 fs time step, 200 ns (200,000,000 steps).
One run per temperature: set `variable TEMP` (the value in each file is the last temperature run).
Temperatures run (1 K steps): x₂ = 0.1, 72–80 K; x₂ = 0.2, 55–80 K; x₂ = 0.3, 55–70 K; x₂ = 0.7, 55–70 K;
x₂ = 0.8, 64–74 K; x₂ = 0.9, 67–75 K. Thermodynamic output was kept for every run; density profiles were kept for all
temperatures at x₂ = 0.2 and 0.7 and only near the liquidus at the other compositions (x₂ = 0.1, 77–78 K;
x₂ = 0.3, 63–65 K; x₂ = 0.8, 68–69 K; x₂ = 0.9, 72–73 K). The liquid compositions of Fig. 11
(`liquid_composition_summary.csv`) come from these profiles.

Outputs per temperature: `ar_simulation_${TEMP}.txt` (step, volume, density, T, P, KE, PE, total energy, enthalpy
every 1000 steps), `density_${TEMP}.txt`, `density_1_${TEMP}.txt`, `density_2_${TEMP}.txt` (number-density profiles
along z, 100 bins for branch 1 and 250 for branch 2, averaged every 10,000 steps), and the final configuration
`ar_simulation_final_${TEMP}.xyz` (branch 1 also writes a temperature profile,
`Temp_profile_${TEMP}_final_check.txt`). These raw outputs (about 14 GB) are not in this repository (see Raw data in the top-level README).
