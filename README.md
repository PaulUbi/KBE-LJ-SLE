# KBE-LJ-SLE

Code, simulation inputs and processed data for

> P. U. C. Amagada, Y. J. Colón, E. J. Maginn, *Kirkwood–Buff Eutectic Method for Predicting Binary
> Solid–Liquid Equilibrium Phase Diagrams from Molecular Dynamics Simulations* (submitted).

The Kirkwood–Buff Eutectic (KBE) method predicts binary eutectic solid–liquid equilibrium (SLE) phase
diagrams from (i) pure-component melting properties (T_m, Δ_m h, Δ_m c_p) and (ii) activity coefficients
obtained from Kirkwood–Buff integrals (KBIs) of single-phase liquid molecular dynamics (MD) simulations.
The repository contains the LAMMPS inputs of all simulation types used in the paper (pure-component and binary
direct coexistence, Δ_m h/Δ_m c_p replicates, KBI liquid runs), the processed simulation data (RDFs, density
profiles, per-replicate results), and the Python scripts that turn them into every table and computed figure of the
paper. `reproduce_paper.ipynb` runs all scripts and checks each result against the value or figure file in the paper.

---

## Requirements

| Package | Version | Used for |
|---|---|---|
| Python | 3.12 | all scripts |
| numpy | 1.26.4 | all scripts |
| scipy | 1.13.1 | fits, integration, statistics |
| pandas | 2.2.2 | tables |
| matplotlib | 3.9.2 | all figures |
| pillow | 10.4 | image handling |
| pymupdf | 1.28 | figure comparison (`verify_figures.py`) |
| numba | 0.60.0 | required by sgtpy |
| openpyxl | any | required by sgtpy |
| sgtpy | 0.0.23 | SAFT-VR Mie comparison curves, Fig. S11 |
| jupyter | any | `reproduce_paper.ipynb` |
| OVITO (optional) | ≥ 3.10 | rendered Figs. 4 and 5 |
| LAMMPS | 10 Sep 2025 | the simulations (not needed to reproduce the figures and tables) |

## Installation

```bash
conda env create -f environment.yml
conda activate kbe-lj-sle
pip install --no-deps sgtpy==0.0.23
```

sgtpy 0.0.23 declares `numpy>=2`, but the paper's results were computed with numpy 1.26.4; a plain `pip install sgtpy`
upgrades numpy to 2.x, which changes some Monte Carlo values in the last printed digit and figures by up to about 1 %
of pixels. Install it with `--no-deps` as above. With these versions (matplotlib 3.9), all tables reproduce to the
printed digit and the figures are byte- or pixel-identical to those of the paper, apart from small rendering
differences in a few panels (anti-aliasing, a one-pixel offset or font rendering; the underlying data are identical). Figs. 4 and 5 (renders) also need [OVITO](https://www.ovito.org) ≥ 3.10 (`pip install ovito`,
in a separate environment if preferred; point `OVITO_PYTHON` to its Python). The simulations were run with LAMMPS
(`lmp_mpi`) on an SGE cluster; the queue names in the job scripts are site-specific settings.

## Quick start

```bash
jupyter nbconvert --to notebook --execute reproduce_paper.ipynb   # all tables and figures, about 40 min on a laptop
python verify_figures.py                                          # regenerated figures vs. the paper's figure files
```

`reproduce_paper_executed.ipynb` is the same notebook with the outputs of a complete run in this environment
(without the raw data, so Fig. S14 is not regenerated; local paths in its output are shown as `<repo>`). Run both from the repository root. The scripts write to `figures/` unless their command below names another output folder. The notebook ends with a summary table of all
automatic checks (tables and figures) and the items compared visually.
`verify_figures.py` compares every file in `figures/` with the file used in the manuscript
(the 53 files listed in `reference_figures/PUBLISHED_FIGURES.txt`, copied unchanged from the paper) and reports
IDENTICAL, PIXEL-IDENTICAL (same rendered pixels; PDFs differ only in their creation date), DIFF or MISSING.

## Repository layout

```
01_pure_component/        pure-component melting properties (README.md in the folder)
  dc_melting/             direct coexistence (DC): inputs, start cell, data and scripts of Figs. 4, 5, S3, S4;
                          species/ (DC sweeps of the component-2 species, Table 4), size_effect/ (Table S4)
  cp_dmh/                 Δ_m h and Δ_m c_p (5 replicates per phase and species; Table 4, Table S5)
  lattice_rdf/            fcc/bcc lattice test (Fig. S2)
  eos/                    Schultz–Kofke LJ equation of state (Table 3)
02_kbi/                   RDFs → finite-size-corrected KBIs (kbi_recomputed.json); KBI diagnostics (Fig. 8,
                          Figs. S6–S9, Table S7); simulation/: LAMMPS inputs, job script and start boxes of the KBI runs,
                          systems.csv (LJ parameters of every system, Table 1, and its RDF folder in data/)
03_activity_sle/          KBIs → thermodynamic factor → γ_i → Margules → eutectic (Figs. 9–11, S10, S12, S13, S16, S17;
                          Tables 5, S8, S9); Fig. S11 (SAFT-VR Mie, temperature dependence)
04_binary_dc/             binary DC: start cells, LAMMPS templates, sweep scripts and summaries (DC points of
                          Figs. 10, 11, S5; Figs. S14, S15); system_O/: inputs of the system O runs
05_background_figures/    Figs. 1, 2, 3, 6, 7, S1; Tables S1, S2, S6
figures/                  output folder (all scripts write here); workflow_panels/ holds the two image panels of Fig. 3
reference_figures/        the figure files used in the manuscript (for verify_figures.py)
reproduce_paper.ipynb     runs everything and checks each result against the paper
reproduce_paper_executed.ipynb  the same notebook with the outputs of a complete run
verify_figures.py         compares figures/ with reference_figures/
environment.yml           conda environment
LICENSE, LICENSE-DATA, CITATION.cff
```

Some output file names do not follow the figure numbers of the paper (for example `fig10_*.pdf` is Fig. 9,
`fig11_*.pdf` Fig. 10, `fig12_O.pdf` Fig. 11, `figS9_*.pdf` Fig. S10, `figS8_sym.pdf` Fig. S9); the table below and the
folder READMEs use the numbering of the paper, and `reference_figures/` the file names of the paper.

## Paper item → script

| Paper item | Script (run from the repository root) |
|---|---|
| Fig. 1, Fig. 7 (A, B), Fig. S1, Tables S1, S6 | `python 05_background_figures/fig_ideal_sle.py` |
| Fig. 2, Table S2 | `python 05_background_figures/fig2_dcp_effect.py --out figures/dcp_effect.pdf` |
| Fig. 3 | `python 05_background_figures/make_workflow_panels.py --root 02_kbi/data --json 02_kbi/kbi_recomputed.json`, then `cd 05_background_figures && python fig_workflow_cycle.py --out ../figures/KBE_workflow_v20` |
| Fig. 4 | `cd figures && SHINE=20 SPEC=0.8 TAG=_B python ../01_pure_component/dc_melting/figures_scripts/render_fig4.py 8000`, then `TAG=_B python ../01_pure_component/dc_melting/figures_scripts/fig4_add_interface_outline.py` (OVITO; `render_fig4.py` defaults: 2 samples per pixel, 4 iterations; the result is `dc_slab_3d.jpg` in the paper) |
| Fig. 5 | `python 01_pure_component/dc_melting/figures_scripts/make_fig5_raw.py` (OVITO; raw DC output in `dc_melting/data/`) |
| Fig. 6 | `python 05_background_figures/fig6_sysD.py` |
| Fig. 8, Figs. S7, S8, S9, Table S7 | `python 02_kbi/kbi_si_analysis.py` |
| Figs. 9–11, S10, S12, S13, S16, S17; Tables 5, S8, S9 | `python 03_activity_sle/kbe_gamma_sle_density.py` |
| KBIs (all systems) | `python 02_kbi/kbi_recompute_core.py --root 02_kbi/data --out 02_kbi/kbi_recomputed.json` |
| Table 2 (Koschke et al. row) | literature value, converted: T = T* ε/k_B = 0.694(1) × 119.83 K = 83.2 ± 0.1 K; their P* = 0.002387 ε/σ³ is 1.000 bar for argon (σ = 3.405 Å) |
| Table 3 (full-potential EOS row and footnote b) | `cd 01_pure_component/eos && python sk_eos_dh_dcp.py` (downloads the etomica EOS fit files) |
| Table S3 (Δ_m c_p and Δ_m s of common compounds) | literature values; sources are cited in the SI table |
| Fig. S2 | `python 01_pure_component/lattice_rdf/plot_rdfs.py` |
| Fig. S3 | `python 01_pure_component/dc_melting/figures_scripts/make_figS3_rdf.py` (DC snapshots `snap_82/83.lammpstrj` and the g(r) values in `dc_melting/data/`) |
| Fig. S4 | `cd figures && python ../01_pure_component/dc_melting/figures_scripts/make_figS4_{Tm,dmh}_paperstyle.py` |
| Fig. S5 | `python 04_binary_dc/make_figS5_hh.py` |
| Fig. S6 | `python 02_kbi/figS6_rdf_triptych.py` |
| Fig. S11 | `python 03_activity_sle/figS12_T_dependence.py` (sgtpy, a few minutes) |
| Figs. S14, S15 | `python 04_binary_dc/branch1_comp1/plot_dc_sweep.py --alt --root <raw data>/02_binary_dc/systems_A_F_H_J` and `python 04_binary_dc/branch1_comp1/plot_si_density.py --root 04_binary_dc/si_density_k1.01 --temps1 69 72 79 --temps2 69 75 79` (time-averaged profiles of the six runs shown; the Fig. S14 panels are written to `figure_alternative/` next to the folder given by `--out`) |
| Table 4, Table S5 (T_m, Δ_m h, Δ_m c_p) | `cd 01_pure_component/cp_dmh && bash analyze_all.sh` ; per-replicate values in `01_pure_component/cp_dmh/Table4_replicates.csv` |
| Table S4 (finite-size test) | `python 01_pure_component/dc_melting/size_effect/analyze_size_effect.py` (needs the raw DC output of the five box sizes unpacked next to it as `base_9x9x14/`, `A1_6x6x14/`, …; it does not overwrite the results otherwise; inputs and `run_size_effect.sh` in the same folder; results in `Tm_size_effect.csv`) |

Units: KBIs G_ij in cm³/mol and MD number densities `rho_md` in mol/cm³ (`02_kbi/kbi_recomputed.json`);
RDF CSVs are TRAVIS output (r in pm, `;`-separated, header line starting with `#`); temperatures in K and energies in
kJ/mol unless a column name says otherwise. Exception: the LAMMPS thermo output `ar_simulation_<T>.txt` (`fix print`, no
header line) is in LAMMPS real units, with columns step, volume (Å³), density (g/cm³), T (K), P (atm), kinetic energy,
potential energy, total energy and enthalpy (kcal/mol, whole box).

Configuration of the KBI → SLE step used in the paper (script defaults): Ganguly–van der Vegt closed-system correction
followed by the Krüger finite-volume correction, integral from r = 0, linear 1/L extrapolation over
L = 4–8 s_ij (`core_gvdv`), mixture densities from the KBI runs, 1000 Monte Carlo realizations including the
pure-component uncertainties of Table 4 (`--kbi-only` switches the latter off).

## Raw data

Raw simulation output (LAMMPS logs, thermo, density and trajectory files) is not included here; it will be archived on
Zenodo (DOI to be added). This repository holds the inputs, scripts and processed data; the computed figures and
tables of the paper are reproduced from it. Exceptions: Fig. S14 and Table S4 need the raw DC output
(`plot_dc_sweep.py --root`, or set the environment variable `KBE_RAW` to the raw-data folder for the notebook; Table S4,
see below), Fig. 4 is a rendering whose script and input cell are included, and some values were read by inspection
(see below).

| Raw output | Place it in | Read by | Paper item |
|---|---|---|---|
| Binary DC sweeps of systems A, F, H, J (thermo and density profiles) | any folder; pass it with `--root`, or set `KBE_RAW` to its parent (layout `02_binary_dc/systems_A_F_H_J/`) | `04_binary_dc/branch1_comp1/plot_dc_sweep.py`, notebook | Fig. S14 |
| Binary DC runs of system O (thermo and density profiles, 200 ns) | — | (summarized in `04_binary_dc/system_O/liquid_composition_summary.csv`) | Fig. 11 |
| Pure-component replicate runs (`cp_fluctuations_{liquid,crystal}_<species>_r<n>.txt`) | `01_pure_component/cp_dmh/data/` | `01_pure_component/cp_dmh/analyze_all.sh`, notebook | Table 4 (Δ_m h, Δ_m c_p), Table S5 |
| Pure-Ar DC sweep, 80–85 K, 10 ns (the runs of Fig. 5) | `01_pure_component/dc_melting/size_effect/base_9x9x14/` | `analyze_size_effect.py` | Table S4 (the first 5 ns of the 81–84 K runs are in `dc_melting/data/` for Fig. 5) |
| Finite-size DC sweeps | `01_pure_component/dc_melting/size_effect/<case>/` (`A1_6x6x14`, `A2_12x12x14`, `A3_16x16x14`, `B1_9x9x28`) | `analyze_size_effect.py` | Table S4 |
| DC sweeps of the component-2 species | `01_pure_component/dc_melting/species/<species>/` | read by inspection (below) | Table 4 (T_m), Fig. S4 |

Read by inspection, not by a script: the melting temperatures of Table 4 (the highest temperature at which the crystal
grew and the lowest at which it melted, from the potential-energy traces), the DC liquidus brackets of Figs. 10 and 11
(`04_binary_dc/dc_liquidus_brackets.csv`), and the wall times of Table 6 (from the LAMMPS logs).

## License

Code (`*.py`, `*.sh`, `*.ipynb`, LAMMPS inputs): MIT license (`LICENSE`).
Data (RDFs, processed results, start configurations, figures): CC BY 4.0 (`LICENSE-DATA`).
`01_pure_component/eos/sk_eos_dh_dcp.py` downloads third-party code (etomica, MPL-2.0).

## Citation

Please cite the article above (see `CITATION.cff`; journal reference and DOI to be added on publication).
