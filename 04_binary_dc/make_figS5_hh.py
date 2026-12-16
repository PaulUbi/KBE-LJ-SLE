"""SI Fig. S5 (si_kbe_dc_hitchcock_k1p00.pdf/.png): binary SLE of system A [(1-k) = 1.00].
Literature (Hitchcock and Hall, GDI; red squares) + DC (blue squares, 1 K sweep crossings from
branch*_comp*/summaries/figures_dc_dc_sweep_summary.csv) + KBE (green line, markers every 0.1 in x2; KBIs of the three
system A replicates in 02_kbi/kbi_recomputed.json), pure-component properties of Table 4.
Usage: python3 04_binary_dc/make_figS5_hh.py   (writes figures/si_kbe_dc_hitchcock_k1p00.pdf/.png)
Inputs: 02_kbi/kbi_recomputed.json (KBIs and MD densities), branch*/summaries/figures_dc_dc_sweep_summary.csv, the Hitchcock-Hall data in
branch1_comp1/plot_hh_benchmark.py.
"""

import sys, os, numpy as np

REPO = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, os.path.join(REPO, '03_activity_sle'))
sys.path.insert(0, os.path.join(REPO, '04_binary_dc', 'branch1_comp1'))
import kbe_gamma_sle_density as K
import plot_hh_benchmark as H  # sets the plot rcParams (serif, cm, linewidth 3)
import matplotlib.pyplot as plt

tabs = K.load_tables(os.path.join(REPO, '02_kbi', 'kbi_recomputed.json'))  # system A: three replicates
r = K.run_system(tabs, 'A', 'saft')
x, T = r['xgrid'], r['cp']['T']
base = os.path.join(REPO, '04_binary_dc')
M, _ = H.derive_markers(
    H.load_summary(
        [f'{base}/branch{b}/summaries/figures_dc_dc_sweep_summary.csv' for b in ('1_comp1', '2_comp2')], '1.00'
    )
)
ok = M['T_cross'].notna()
xdc = np.r_[0.0, M.loc[ok, 'x2'], 1.0]
Tdc = np.r_[K.COMP1[0], M.loc[ok, 'T_cross'], K.COMP2[1.0][0]]

fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
ax.plot(
    H.X1,
    H.T1 * H.EPS_OVER_KB,
    ls='None',
    marker='s',
    ms=9,
    mfc='crimson',
    mec='black',
    mew=2.2,
    label=r'$\mathrm{Literature}$',
    zorder=5,
)
ax.plot(xdc, Tdc, ls='None', marker='s', ms=9, mfc='royalblue', mec='black', mew=2.2, label=r'$\mathrm{DC}$', zorder=6)
mk = np.isclose((x * 10) % 1, 0) | np.isclose((x * 10) % 1, 1)
xm = x[mk]
Tm = T[mk]
ax.plot(x, T, color='forestgreen', lw=3, zorder=4)
ax.plot(xm, Tm, ls='None', marker='o', ms=7, mfc='forestgreen', mec='black', mew=1.2, zorder=7)
ax.plot(
    [],
    [],
    color='forestgreen',
    lw=3,
    marker='o',
    ms=7,
    mfc='forestgreen',
    mec='black',
    mew=1.2,
    label=r'$\mathrm{KBE}\ (1-k = 1.0)$',
)
ax.set_xlabel(r'$x_{2}$', fontsize=35, labelpad=10)
ax.set_ylabel(r'$T\ \mathrm{(K)}$', fontsize=35, labelpad=10)
ax.set_xlim(0.0, 1.0)
ax.set_xticks(np.arange(0.0, 1.01, 0.2))
ax.set_ylim(40, 90)
ax.set_yticks([50, 60, 70, 80])
ax.tick_params(axis='both', which='major', labelsize=20, pad=8, direction='out', width=2.5, length=7)
for sp in ax.spines.values():
    sp.set_linewidth(2.5)
ax.legend(loc='lower left', fontsize=15, frameon=False, ncol=1, handlelength=2.0, handletextpad=0.6)
plt.tight_layout()
OUT = os.path.join(REPO, 'figures', 'si_kbe_dc_hitchcock_k1p00')
os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT + '.png', dpi=300, bbox_inches='tight')
fig.savefig(OUT + '.pdf', bbox_inches='tight')
print(f"wrote {OUT}.png/.pdf (KBE eutectic: x2 = {r['cp']['xe']:.3f}, T_e = {r['cp']['Te']:.2f} K)")
