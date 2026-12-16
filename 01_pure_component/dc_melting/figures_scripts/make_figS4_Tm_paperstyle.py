"""SI Fig. S4 (left panel, si_Tm_vs_eps_rerun.pdf, the file name used in the SI): pure-component T_m against
LJ well depth eps_22, DC values of Table 4 (component 2 species, eps11/eps22 = 0.6-1.6).
Dashed line: proportional fit T_m = a * eps_22 (through the origin), as corresponding states requires.
Usage: cd figures && python3 ../01_pure_component/dc_melting/figures_scripts/make_figS4_Tm_paperstyle.py
Inputs: T_m values of Table 4 (in the script). Outputs (current folder): si_Tm_vs_eps_rerun.pdf/.png.
"""

import numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "axes.linewidth": 2.2, "pdf.fonttype": 42})
eps_kcal = np.array(
    [0.14882625, 0.198435, 0.21647455, 0.238122, 0.26458, 0.2976525, 0.39687]
)  # eps11/eps22 = 1.6 ... 0.6
Tm = np.array([51.5, 68.5, 75.5, 82.5, 92.5, 103.5, 138.5])
err = 0.5
eps = eps_kcal * 4.184
a = (eps * Tm).sum() / (eps**2).sum()
res = Tm - a * eps
print(
    f"slope {a:.3f} K/(kJ/mol) -> k_B T_m/eps = {a * 8.314462618e-3:.4f};  max |residual| {abs(res).max():.2f} K, rms {np.sqrt((res**2).mean()):.2f} K"
)
fig, ax = plt.subplots(figsize=(5.0, 3.56))
x = np.linspace(0.5, 1.75, 50)
ax.plot(x, a * x, "--", color="0.45", lw=2.6, label=r"$T_m \propto \varepsilon_{22}$", zorder=1)
ax.errorbar(
    eps,
    Tm,
    yerr=err,
    fmt="s",
    ms=10,
    mfc="#DAA520",
    mec="#8B6508",
    mew=1.4,
    ecolor="#8B6508",
    capsize=0,
    label="DC simulations",
    zorder=3,
)
ax.set_xlim(0.52, 1.72)
ax.set_ylim(42, 152)
ax.set_yticks([60, 80, 100, 120, 140])
ax.set_xticks([0.6, 0.8, 1.0, 1.2, 1.4, 1.6])
ax.set_xlabel(r"$\varepsilon_{22}$ (kJ/mol)", fontsize=23)
ax.set_ylabel(r"$T_m$ (K)", fontsize=23)
ax.tick_params(labelsize=16, width=1.8, length=5)
for t in ax.get_xticklabels() + ax.get_yticklabels():
    t.set_fontweight("bold")
    ax.grid(ls="--", color="0.85", lw=0.8)
    ax.legend(fontsize=14, frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig("si_Tm_vs_eps_rerun.pdf")
fig.savefig("si_Tm_vs_eps_rerun.png", dpi=300)
