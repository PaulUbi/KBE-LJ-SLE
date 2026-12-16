# Density profiles behind SI Fig. S15

Time-averaged number-density profiles of the six DC runs shown in Fig. S15, (1-k) = 1.01:
component-1 crystal, liquid x2 = 0.2, at 69, 72 and 79 K (`comp1/k1.01/x02/T*/`), and component-2 crystal,
liquid x2 = 0.8, at 69, 75 and 79 K (`comp2/k1.01/x08/T*/`). Each file is the mean of the frames in the second
half of the run (the average `plot_si_density.py` takes), written as a single frame in the LAMMPS `fix ave/chunk`
format so the plotting script reads it unchanged; the full time series (about 60 MB per file) are not in this repository (see Raw data in the top-level README).
In the comp2 runs LAMMPS type 1 is component 2.

    python 04_binary_dc/branch1_comp1/plot_si_density.py --root 04_binary_dc/si_density_k1.01 --temps1 69 72 79 --temps2 69 75 79
