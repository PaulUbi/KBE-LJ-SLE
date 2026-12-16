# Starting configurations of the KBI liquid simulations

`LJ_liquid_01.data` … `LJ_liquid_09.data` are the starting boxes of the KBI runs (`../lj_argon_run.in` reads
`LJ_liquid_${comp}.data`): 10,000 atoms at x₂ = 0.1 … 0.9 (type 1 = component 1, type 2 = component 2), placed at
random in a 140 Å cubic box. The same nine boxes were used for every system; the LJ parameters of each system are
set by `pair_coeff` in the LAMMPS input, which overrides the coefficients in the data-file header.

How the boxes were built:

1. PACKMOL with `liquid_mixture.inp` and the one-atom templates `type_1mix.pdb` (Ar1) and `type_2mix.pdb` (He1),
   2.0 Å minimum separation → `LJ_liquid.pdb`. The `number` entries are 10,000 (1 − x₂) and 10,000 x₂; the file here is
   set for x₂ = 0.1 (9,000 / 1,000).
2. `LJ_liquid.pdb` → `LJ_liquid.txt` (copy) → `Processing.ipynb`, section "Pdb to data file xyz" → `LJ_mix.txt`
   (atom ID, type, x, y, z).
3. `LJ_mix.txt` under the LAMMPS data-file header → `LJ_liquid.data` → `LJ_liquid_XX.data`.

`pdb_to_lammps_data.py LJ_liquid.pdb LJ_liquid_XX.data` performs steps 2–3 in one command. `LJ_liquid.pdb`,
`LJ_liquid.txt`, `LJ_mix.txt` and `LJ_liquid.data` are the intermediate files of one build; `t1_mixture.maffa` and
`t2_mixture.maffa` are the force-field files of the two atom types.

The data-file header line `# 4536 LJ_FLUID molecules` is a PACKMOL leftover and does not describe these boxes.
