# 04_binary_dc – binary direct coexistence

DC simulations of binary LJ mixtures used to validate the KBE phase diagrams: a crystal slab of one component in
contact with a binary liquid, NPzzT at 1 atm, one run per temperature (1 K steps).

| File / folder | Contents | Paper items |
|---|---|---|
| `start_cells/` | how the starting cells were built (crystal slab + PACKMOL liquid, 9,072 atoms); see its README | – |
| `branch1_comp1/`, `branch2_comp2/` | LAMMPS templates (component-1 crystal, x₂ = 0.1–0.3, 70 ns; component-2 crystal, x₂ = 0.7–0.9, 100 ns), sweep set-up `run_dc_sweep.sh`, sweep summaries (`summaries/`); analysis scripts `plot_dc_sweep.py` and `plot_si_density.py` in `branch1_comp1/` (they handle both branches) | DC points of Fig. 10 (systems F, H, J) and Fig. S5 (system A); SI Figs. S14, S15 |
| `system_O/` | LAMMPS inputs and job script of the system O runs (200 ns) and their liquid compositions | DC points of Fig. 11 |
| `dc_liquidus_brackets.csv`, `dc_liquidus_points.py` | DC liquidus points (temperature bounds read by inspection of the potential-energy traces, liquid composition from the density profiles) and the script that recomputes the compositions | Figs. 10, 11 |
| `make_figS5_hh.py` | Hitchcock–Hall benchmark for system A (literature, DC, KBE) | SI Fig. S5 |
| `si_density_k1.01/` | time-averaged density profiles of the six runs shown in Fig. S15 | SI Fig. S15 |

The raw thermo and density output of the sweeps is not in this repository (see Raw data in the top-level README); point
`plot_dc_sweep.py --root` to it.
