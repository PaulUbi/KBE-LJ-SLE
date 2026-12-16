"""Fig. 6 (fig6_sysD.pdf/.png): ideal SLE phase diagram of system D (sigma11/sigma22 = 0.85, eps11/eps22 = 1.1,
(1-k) = 1), eutectic equation with and without Delta_m c_p, gamma_i = 1, pure-component properties of Table 4.
Prints the eutectic coordinates. Usage: python3 05_background_figures/fig6_sysD.py (writes to figures/).
Inputs: pure-component properties of Table 4 (in the script).
"""

import numpy as np, matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq

R = 8.314462618
TM1, H1, CP1 = 82.5, 1102.82, 7.612  # component 1
TM2, H2, CP2 = 75.5, 1003.50, 7.758  # component 2, eps11/eps22 = 1.1


def rhs(T, Tm, H, cp):
    return -(H / R) * (1 / T - 1 / Tm) + (cp / R) * (Tm / T - np.log(Tm / T) - 1)


def Tl(x, Tm, H, cp):
    """first root below Tm (scanning down): branch continuous with the dcp = 0 solution"""
    if x >= 1:
        return Tm
    f = lambda T: rhs(T, Tm, H, cp) - np.log(x)
    Ts = np.arange(Tm - 1e-9, 1.0, -0.05)
    v = f(Ts)
    k = np.nonzero(np.sign(v[1:]) != np.sign(v[:-1]))[0][0]
    return brentq(f, Ts[k + 1], Ts[k])


x2 = np.linspace(0, 1, 1001)
xx = np.clip(x2, 1e-9, 1 - 1e-9)
res = {}
for tag, c1, c2 in (('no', 0.0, 0.0), ('cp', CP1, CP2)):
    T1 = np.array([Tl(1 - a, TM1, H1, c1) for a in xx])
    T2 = np.array([Tl(a, TM2, H2, c2) for a in xx])
    xe = brentq(lambda x: Tl(1 - x, TM1, H1, c1) - Tl(x, TM2, H2, c2), 0.05, 0.95)
    Te = Tl(1 - xe, TM1, H1, c1)
    res[tag] = (np.maximum(T1, T2), xe, Te)
    print(
        f'system D ideal ({tag}): x2e = {xe:.3f}, Te = {Te:.2f} K, below Tm2 {TM2 - Te:.1f} K, below Tm1 {TM1 - Te:.1f} K'
    )
plt.rcParams.update({"text.usetex": False, "font.family": "serif", "mathtext.fontset": "cm", "axes.linewidth": 2.5})
fig, ax = plt.subplots(figsize=(7, 5), dpi=300)
for tag, col, ls, lab in (
    ('no', 'black', '-', r'$\mathrm{Without}\ \Delta_m c_p$'),
    ('cp', 'crimson', '-', r'$\mathrm{With}\ \Delta_m c_p$'),
):
    env, xe, Te = res[tag]
    ax.plot(x2, env, color=col, ls=ls, lw=3, label=lab)
    ax.plot(xe, Te, 'o', ms=9, mfc=col, mec='black', zorder=5)
from matplotlib.lines import Line2D

ax.legend(
    handles=[
        Line2D(
            [],
            [],
            color='black',
            lw=3,
            marker='o',
            ms=9,
            mfc='black',
            mec='black',
            label=r'$\mathrm{Without}\ \Delta_m c_p$',
        ),
        Line2D(
            [],
            [],
            color='crimson',
            lw=3,
            marker='o',
            ms=9,
            mfc='crimson',
            mec='black',
            label=r'$\mathrm{With}\ \Delta_m c_p$',
        ),
    ],
    loc='upper center',
    fontsize=23,
    frameon=False,
    handlelength=2.4,
)
ax.set_xlabel(r'$x_2$', fontsize=35, labelpad=10)
ax.set_ylabel(r'$T\ \mathrm{(K)}$', fontsize=35, labelpad=10)
ax.set_xlim(0, 1)
ax.set_xticks(np.arange(0, 1.01, 0.2))
ax.set_ylim(45, 100)
ax.set_yticks([50, 60, 70, 80, 90, 100])
ax.tick_params(axis='both', which='major', labelsize=20, pad=8, direction='out', width=2.5, length=7)
plt.tight_layout()
import os

_out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figures', 'fig6_sysD')
fig.savefig(_out + '.pdf', bbox_inches='tight')
fig.savefig(_out + '.png', dpi=300, bbox_inches='tight')
