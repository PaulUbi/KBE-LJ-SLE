# 01_pure_component – pure-component melting properties

T_m, Δ_m h and Δ_m c_p of component 1 (Ar) and of the component-2 species (σ₂₂ = 4.006 Å, ε₁₁/ε₂₂ = 0.6–1.6).

| Folder | Contents | Paper items |
|---|---|---|
| `dc_melting/` | Direct-coexistence (DC) inputs and job scripts (cell preparation at 82.5 K, 80–85 K sweep, 10 ns runs), component-2 species sweeps (`species/`), finite-size study (`size_effect/`), pure-Ar DC data (`data/`) and figure scripts (`figures_scripts/`) | Fig. 4, Fig. 5, T_m in Tables 2–4 and S5; SI Figs. S3, S4, Table S4 |
| `cp_dmh/` | NPT inputs and job scripts for 5 crystal + 5 liquid replicates per species at T_m; `analyze_replicates.py` (Δ_m h, Δ_m c_p from enthalpy fluctuations); per-replicate results `Table4_replicates.csv` | Δ_m h, Δ_m c_p in Tables 3, 4 and S5 |
| `lattice_rdf/` | fcc and bcc lattice test: LAMMPS and TRAVIS inputs, RDF CSVs, `plot_rdfs.py` | SI Fig. S2 |
| `eos/` | `sk_eos_dh_dcp.py`: Δ_m h and Δ_m c_p of the full LJ potential from the Schultz–Kofke equation of state (downloads the etomica fit files) | Table 3 (full-potential EOS row, footnote b) |

See `dc_melting/README.md` and `cp_dmh/README.md` for the protocols and the top-level README for the commands.
