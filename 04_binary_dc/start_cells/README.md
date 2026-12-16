# Starting cells of the binary DC simulations

The DC runs start from `../branch1_comp1/data_file_01…03.data` (component-1 crystal + liquid at x₂ = 0.1, 0.2, 0.3) and
`../branch2_comp2/data_file_07…09.data` (component-2 crystal + liquid at x₂ = 0.7, 0.8, 0.9): 9,072 atoms, half in an fcc
crystal slab (9 × 9 × 14 unit cells) and half in a binary liquid, stacked along z. This folder holds the files used to
build them.

One set of start cells was built per branch and used for every system: the unlike interaction of each system,
ε₁₂ = (1 − k) √(ε₁₁ε₂₂), is applied when its DC runs start (`EPS12` in `../branch*/run_dc_sweep.sh`). The archived runs
confirm this: at each composition all (1 − k) values start from the same, byte-identical cell.

## Worked example: branch 1 (`branch1_comp1/`)

1. `in.lmp.crystal.txt`: fcc crystal slab of component 1, NPT at 50 K and 1 atm → `ar_crystal.xyz`.
2. PACKMOL `liquid_mixture.inp` (templates `type_1mix.pdb`, `type_2mix.pdb` as in `../../02_kbi/simulation/liquid_boxes/`)
   and `Processing.ipynb` → `LJ_liquid_Ar_XX.data`: 4,536 atoms in a 49 × 49 × 78 Å box. The PACKMOL input here is set
   for 4,082 type-1 and 454 type-2 atoms; `LJ_liquid_Ar_01…09.data` are the nine liquids (type-2 fraction 0.1…0.9).
3. `in.lmp.liquid_melt_start.txt`: the liquid, NPT at 95 K and 1 atm → `ar_crystal_melt_start_final.xyz`.
4. PACKMOL `interface_data_file_01.inp`: crystal at −75.5 < z < 0 Å and liquid at 2 < z < 86.2 Å
   → `LJ_interface_box.xyz`.
5. `Processing.ipynb` (section "Preparing the Lammps Data file"): the stacked box → `data_file_XX.data`.

`jobsub.sh` (step 1) and `jobsub_liquid.sh` (step 3) are the SGE job scripts. The DC sweeps that use these cells are
set up by `../branch*/run_dc_sweep.sh`.

## Branch 2 (`branch2_comp2/`)

Same procedure and files, with the LJ parameters swapped so that atom type 1 is always the crystal component.
In branch 2, type 1 is component 2 (σ = 4.006 Å) and type 2 is component 1 (σ = 3.405 Å), so the same nine liquids
serve both branches (e.g. `LJ_liquid_Ar_03.data`, 70 % type 1, gives the x₂ = 0.7 cell). Only the two LAMMPS inputs
differ and are given here:

- `in.lmp.crystal.txt`: component-2 crystal, 6.36 Å starting lattice.
- `in.lmp.liquid_melt_start.txt`: type-1/type-2 σ swapped.

The PACKMOL interface bounds follow the larger equilibrated cell: 58 × 58 Å in x and y, crystal at −89.1 < z < 0 Å and
liquid at 2 < z < 96.0 Å.
