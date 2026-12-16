# 02_kbi – Kirkwood–Buff integrals

| File / folder | Contents | Paper items |
|---|---|---|
| `data/` | TRAVIS RDFs (g₁₁, g₂₂, g₁₂; one CSV per pair and composition) and the first frame of each KBI trajectory (box volume, species counts) for every system; folder per system as listed in `simulation/systems.csv` | input of all KBIs |
| `kbi_recompute_core.py` | RDFs → closed-system (Ganguly–van der Vegt) and finite-volume (Krüger) corrected KBIs, linear 1/L extrapolation; writes `kbi_recomputed.json` | KBIs of all systems |
| `kbi_recomputed.json` | KBIs (cm³/mol) and MD number densities (mol/cm³) of every system, replicate and method; `core_gvdv` is the method of the paper | input of `03_activity_sle/` |
| `kbi_si_analysis.py` | fit-window and closed-system-correction sensitivity, partial-molar-volume check, KBI figures | Fig. 8, SI Figs. S7, S8, S9, Table S7 |
| `figS6_rdf_triptych.py` | RDFs at x₂ = 0.1, 0.5, 0.9 for (1−k) = 1.0–1.8 | SI Fig. S6 |
| `simulation/` | LAMMPS inputs of the KBI runs (`lj_argon_run.in`: 10 ns NPT + 7 ns NVT at 88 K and 1 atm, 10,000 atoms; the two-stage form `in.lmp.liquid_melt_start*.txt`), SGE array job `submit_array.sh`, example TRAVIS input, `systems.csv` (LJ parameters of every system, Table 1), `liquid_boxes/` (PACKMOL start boxes, see its README) | Table 1; simulation protocol |

The box volumes of system K (no trajectory dumps kept) are in `data/sig_ratio=0.85(eps_ratio=1)/K=-0.1/box_volumes.csv`; `data/sig_ratio=0.85(eps_ratio=1)/K=0/clean_replicates/README.md` describes the system A replicates.
