# Δ_m h and Δ_m c_p at the DC melting points (Table 4, SI Table S5)

For each species (`species.txt`: label, T_m, ε, σ, lattice constants, melt temperature
THOT), 5 crystal + 5 liquid NPT runs at T_m (5 ns equilibration + 20 ns production, 6,912 atoms), different
velocity seeds. T_m is the DC result of `../dc_melting/`.

- `run_all_cp.sh [--dry-run] [labels]` submits one SGE array job per species (`submit_cp_species.sh`).
- `in.cp_crystal.lmp`, `in.cp_liquid.lmp` – LAMMPS inputs (liquid melted at THOT, then cooled to T_m).
- `analyze_all.sh` → `analyze_replicates.py --comp <label> --T <T_m>`: Δ_m h = ⟨H⟩_l − ⟨H⟩_s and Δ_m c_p from
  enthalpy fluctuations (Eq. 9 of the paper; Aimoli et al., Eq. 5), first 10 % of samples discarded; prints mean, SD, SE and 95 %
  half-width. The paper reports mean ± SD.

`Table4_replicates.csv` lists the per-replicate results behind Table 4 and Table S5 (Δ_m h, residual c_p of each
phase, Δ_m c_p and the phase densities; 8 species × 5 replicates). The raw `cp_fluctuations_*` files are not in this repository (see Raw data in the top-level README).

Check that each liquid replicate really is liquid (ρ_liq ≈ 0.0132 atoms/Å³ for the comp-2 species, liquid
cp_res ≈ 23); a replicate with ρ_liq = ρ_sol has not melted and must be repeated. All replicates in
`Table4_replicates.csv` pass this check.
