"""SI Fig. S4 (right panel, si_dmh_vs_eps_rerun.pdf, the file name used in the SI): Delta_m h against eps_22,
Table 4 values (mean of 5 replicates at the DC T_m of each species); same size as the left panel.
Dashed line: proportional fit Delta_m h = b * eps_22 (through the origin).
Usage: cd figures && python3 ../01_pure_component/dc_melting/figures_scripts/make_figS4_dmh_paperstyle.py
Inputs: Delta_m h values of Table 4 (in the script). Outputs (current folder): si_dmh_vs_eps_rerun.pdf/.png.
"""

import numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "axes.linewidth": 2.2, "pdf.fonttype": 42})
eps_kcal = np.array(
    [0.14882625, 0.198435, 0.21647455, 0.238122, 0.26458, 0.2976525, 0.39687]
)  # eps11/eps22 = 1.6 ... 0.6
dmh = np.array([0.68663, 0.91418, 1.00350, 1.09943, 1.22818, 1.37741, 1.84057])  # kJ/mol
eps = eps_kcal * 4.184
b = (eps * dmh).sum() / (eps**2).sum()
res = dmh - b * eps
print(
    f"slope {b:.4f} (Delta_m h / eps_22);  max |residual| {abs(res).max()*1000:.1f} J/mol, rms {np.sqrt((res**2).mean())*1000:.1f} J/mol"
)
fig, ax = plt.subplots(figsize=(5.0, 3.56))
x = np.linspace(0.5, 1.75, 50)
ax.plot(x, b * x, "--", color="0.5", lw=2.6, label=r"$\Delta_m h \propto \varepsilon_{22}$", zorder=1)
ax.plot(eps, dmh, "o", ms=10, mfc="#1f3a68", mec="#0f1f3a", mew=1.4, label="MD (this work)", zorder=3)
ax.set_xlim(0.52, 1.72)
ax.set_ylim(0.58, 2.0)
ax.set_yticks([0.75, 1.00, 1.25, 1.50, 1.75, 2.00])
ax.set_xticks([0.6, 0.8, 1.0, 1.2, 1.4, 1.6])
ax.set_xlabel(r"$\varepsilon_{22}$ (kJ/mol)", fontsize=23)
ax.set_ylabel(r"$\Delta_m h$ (kJ/mol)", fontsize=23)
ax.tick_params(labelsize=16, width=1.8, length=5)
for t in ax.get_xticklabels() + ax.get_yticklabels():
    t.set_fontweight("bold")
ax.grid(ls="--", color="0.85", lw=0.8)
ax.legend(fontsize=14, frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig("si_dmh_vs_eps_rerun.pdf")
fig.savefig("si_dmh_vs_eps_rerun.png", dpi=300)
