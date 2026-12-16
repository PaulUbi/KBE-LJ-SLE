# 03_activity_sle – activity coefficients and SLE phase diagrams

| File | Contents | Paper items |
|---|---|---|
| `kbe_gamma_sle_density.py` | KBIs (`02_kbi/kbi_recomputed.json`) → thermodynamic factor (MD mixture densities) → ln γ_i → three-suffix Margules fit → eutectic equation with and without Δ_m c_p; Bayesian Monte Carlo propagation (1000 realizations) for the systems with three replicates; DC points of Figs. 10 and 11 as constants (`04_binary_dc/dc_liquidus_brackets.csv`) | Figs. 9, 10, 11; SI Figs. S10, S12, S13, S16, S17; Tables 5, S8, S9 (`figures/results_gamma_sle.json`) |
| `figS12_T_dependence.py` | SAFT-VR Mie (sgtpy) activity coefficients of system J between 50 and 100 K | SI Fig. S11 (`Constant_T_justify.png`) |

Output file names and paper numbers: `fig10_*` = Fig. 9, `fig11_*` = Fig. 10, `fig12_O` = Fig. 11, `figS9_*` = Fig. S10,
`figS_kbe_ideal` = Fig. S12, `figS11_lnratio` = Fig. S13, `figS13_*` = Fig. S16, `figS_family_a/b` = Fig. S17.

## Uncertainty propagation (SI section "Uncertainty Propagation")

Implemented in `kbe_gamma_sle_density.py` (`niw_draw`, `run_system`). Systems A, F, H, J and O (three replicate KBI
runs per composition): the replicate KBI triplets (G11, G22, G12) at each composition are modelled with a
Normal–Inverse–Wishart posterior. Prior: mean 0 with weight κ₀ = 10⁻³ equivalent observations (posterior mean equal to
the replicate mean to within 0.05 %), ν₀ = 5 degrees of freedom (the smallest value with a finite prior covariance for
three variables) and scale matrix Ψ₀ = I (cm³/mol)² (prior standard deviation 1 cm³/mol, comparable to the median
replicate standard deviation of 1.2 cm³/mol). Each of the 1000 Monte Carlo realizations (seed 42) draws a KBI triplet
per composition from the posterior predictive distribution, fits the Margules model and redraws (A12, A21) from the
fit covariance, samples T_m (uniform within ±0.5 K) and Δ_m h, Δ_m c_p (normal, replicate SD of Table 4), and solves the
eutectic equation. Reported values are realization means with 95 % credible intervals (2.5th–97.5th percentiles).
Systems G, I, K and L (single run) use the least-squares Margules fit and its standard error.
