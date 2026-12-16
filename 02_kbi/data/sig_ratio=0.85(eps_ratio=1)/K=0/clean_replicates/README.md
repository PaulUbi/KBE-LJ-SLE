# System A, (1-k) = 1.00: the three replicates used in the paper

These three replicate data sets are the system A input of `02_kbi/kbi_recompute_core.py` (`SETS["A"]`). RDFs are
TRAVIS output; trajectories are reduced to their first frame, as elsewhere in this repository.

They were selected from four independent replicate runs (runs 1–4) of system A:
- rep1 = run 1 (all nine compositions)
- rep2 = run 3 (all nine compositions)
- rep3 = run 2, except x2 = 0.3, which is taken from run 4
  (in run 2 the x2 = 0.3 files duplicate x2 = 0.2; run 4 has no x2 = 0.6 RDFs)

The data set one level up (`K=0/*.csv`, `*.lmp`) is a separate single run of system A. Its x2 = 0.7 RDFs and
trajectory are byte-identical copies of x2 = 0.6 and its densities are about 3 % lower than those of every other
system, so it is not used for the KBE results; only its x2 = 0.1, 0.5 and 0.9 RDFs (not affected) are shown in
SI Fig. S6 (`02_kbi/figS6_rdf_triptych.py`).
