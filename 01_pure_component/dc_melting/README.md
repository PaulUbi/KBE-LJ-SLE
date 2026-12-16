# Pure-component direct coexistence (Fig. 4, Fig. 5, Table 4, SI Figs. S3, S4, Table S4)

LJ potential with r_c = 10 Å and tail correction; LAMMPS, real units, 1 fs time step. Cell construction (`inputs/`):

1. `inputs/1_in.crystal.lmp` – fcc crystal (9 × 9 × 14 unit cells) relaxed at 1 atm and 82.5 K (anisotropic barostat, x–y coupled).
2. `inputs/2_in.liquid.lmp` – copy of the crystal melted at 200 K at constant volume, cooled to 82.5 K and equilibrated with the crystal's cross-section fixed (z-only barostat).
3. `inputs/3_join.py` – stacks crystal + liquid with 2 Å gaps → `dc_start.data` (9,072 atoms for Ar).
4. `inputs/4_in.dc.lmp` – NPT (z only) DC run, 10 ns, one per temperature from 80 to 85 K (`submit_dc.sh`, array job over T).
5. `inputs/5_check_order.py` – order check of the end state (OVITO); `6_render.py` – quick snapshot.

`submit_prep.sh` runs steps 1–3 on SGE and `submit_dc.sh` step 4; `bash run_prep_and_dc.sh` submits both, the DC sweep
held until the preparation ends. T_m is the midpoint between the highest T at which the crystal grows and the lowest at
which it melts, both read by inspection of the PE traces (±0.5 K with 1 K steps).

`species/` holds the same four inputs written for a general LJ species (ε, σ and lattice constant from the command line) and,
for each component-2 species, the `submit_prep.sh`/`submit_dc.sh` used (`run_all_species.sh` submits them all).
`size_effect/` holds the finite-size study of SI Table S4 (cross-sections 6 × 6, 12 × 12 and 16 × 16 unit cells, and a
9 × 9 cell with the slab length doubled to 28 unit cells; `run_size_effect.sh`, `analyze_size_effect.py`, results in
`Tm_size_effect.csv`).

| Species (ε11/ε22) | T_m (K) |
|---|---|
| comp 1 (Ar) | 82.5 |
| 0.6 / 0.8 / 0.9 / 1.0 / 1.1 / 1.2 / 1.6 | 138.5 / 103.5 / 92.5 / 82.5 / 75.5 / 68.5 / 51.5 |

`data/` holds the pure-Ar DC data behind Figs. 4, 5 and S3: `dc_start_82p5K_ovito.data` (the starting cell of the DC
runs, Fig. 4; `3_join.py` writes the same cell as `dc_start.data`, which `4_in.dc.lmp` reads),
`ar_simulation_81..84.txt` (thermodynamic output of the 81–84 K runs from that cell, first 5 ns as plotted in Fig. 5),
`dc_final_82/83.data` (end states of the 82 and 83 K runs from that cell, after 10 ns; Fig. 5 insets),
`snap_82/83.lammpstrj` (snapshots every 0.5 ns of a repeat sweep from an independently prepared cell, same T_m
bracket; Fig. S3) and `rdf_Ar_82K.csv`, `rdf_Ar_83K.csv` (g(r) of Fig. S3).

`figures_scripts/`:

| Script | Paper item | Needs |
|---|---|---|
| `render_fig4.py`, `fig4_add_interface_outline.py` | Fig. 4 (`dc_slab_3d.jpg`) | OVITO ≥ 3.10; `data/dc_start_82p5K_ovito.data` |
| `make_fig5_raw.py` | Fig. 5 (`PE_traces_glossy.pdf`) | OVITO ≥ 3.10; `data/ar_simulation_81..84.txt`, `data/dc_final_82/83.data` |
| `make_figS3_rdf.py` | SI Fig. S3 (`rdf_82.pdf`, `rdf_83.pdf`) | `data/snap_82/83.lammpstrj` (or `--final`: `data/dc_final_82/83.data`) |
| `make_figS4_Tm_paperstyle.py`, `make_figS4_dmh_paperstyle.py` | SI Fig. S4 (`si_Tm_vs_eps_rerun.pdf`, `si_dmh_vs_eps_rerun.pdf`, the file names used in the SI) | matplotlib only; values of Table 4 in the scripts |
