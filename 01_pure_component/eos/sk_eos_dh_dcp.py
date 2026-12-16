#!/usr/bin/env python3
"""
Enthalpy of fusion and heat-capacity change upon melting of the full
Lennard-Jones (LJ) potential, from the equation of state (EOS) of
Schultz and Kofke, J. Chem. Phys. 149, 204508 (2018),
doi:10.1063/1.5053714.

Used for the "Full-potential EOS" row and footnote (b) of Table 3 of the
manuscript. Schultz and Kofke do not tabulate these two quantities; this
script evaluates them from their published EOS code and fit files
(https://www.etomica.org/apps/lj_eos/), which are downloaded on first use.

Three results are printed:
  1. fcc-liquid coexistence at the triple point, checked against the
     paper's Table II (rho_fcc = 0.960765, rho_liq = 0.84535).
  2. Delta_m h* = (U + P/rho)_liq - (U + P/rho)_fcc at coexistence, and
     the Clausius-Clapeyron cross-check Delta_m h* = T* Delta v* dP/dT
     using only numbers printed in the paper (Table I correlation 1 for
     the melting pressure, Table II for the densities).
  3. Delta_m c_p* = (dh/dT)_P,liq - (dh/dT)_P,fcc by central difference
     at the triple point.

The EOS "U" is the residual (configurational) energy; the kinetic
contribution is identical in both phases at equal T and cancels in both
differences.

Conversion to argon units: eps/k_B = 119.83 K, eps = 0.238122 kcal/mol
  Delta_m h [kJ/mol]     = Delta_m h*   x 0.238122 x 4.184 = Delta_m h* x 0.99630
  Delta_m c_p [J/(mol K)] = Delta_m c_p* x 8.3145

Usage:
  python3 sk_eos_dh_dcp.py            # downloads EOS files into ./sk_eos/ if absent
Outputs: printed only (no files besides the downloaded EOS files in ./sk_eos/).
"""

import argparse
import os
import hashlib
import sys
import urllib.request

EOS_URL = "https://www.etomica.org/apps/lj_eos/"
EOS_FILES = [
    "LJ_EOS.py",
    "EOS_util.py",
    "fft.py",
    "transformUtil.py",
    "virialLJ.py",
    "v2yN4000.fit",
    "v2Y_FCC.fit",
    "cLatFCC.dat",
    "AharmResFCC.fit",
    "daVacAnhFCC.fit",
    "daVacHarmFCC.fit",
    "daVacLatFCC.fit",
]

# SHA-256 of the files as retrieved on 2026-11-25 (the versions used for Table 3). fetch_eos warns if a file differs.
EOS_SHA256 = {
    "AharmResFCC.fit": "191f3106f13cd8f5f305bdf144339a851d9c349bdbe95d14f3dd7e47dd2f38b7",
    "EOS_util.py": "ac11fd0b5ad8502425042cc061ae044d234bc7f6304c058af68a64196dbffa58",
    "LJ_EOS.py": "347053694aeb583f15b17e92ee49c832f602d9f97e7e941e2bb43ae0281142b8",
    "cLatFCC.dat": "a5fd0f03430bfddb1739480919e1c0817689ad30bdc8646e476756014309f659",
    "daVacAnhFCC.fit": "a8908492da09aa4c239bb57684be90e82f083e212a2a065a514870db9f19e49f",
    "daVacHarmFCC.fit": "9e611bd32f28f0e6afd6843d055f696d5992eb0429f454b99bdd2952a25c59c3",
    "daVacLatFCC.fit": "eec4cbca267e80f9b99487fd42e1491698fff02e584ff6143d284a75b142f3bf",
    "fft.py": "63edcd00a13dd508bd6b8d15a8af63950772e2bce1230af385992d6cf1ddbe94",
    "transformUtil.py": "1ab3b942ee49c856ac233aafef02e98e1df3446e0f7e70491eac07d397f63a32",
    "v2Y_FCC.fit": "3dfb6bf6e5b264056cda428563496265133f58d525e4c7c0189e89e3443f85fd",
    "v2yN4000.fit": "3ec639f98431c0334c9fbfa335465ea4b8bbd95c7a5151399aa48e27ff3f18e3",
    "virialLJ.py": "0936494d85f34af5f1e2a5c221e49086303c326ae34b10b607662d755d9a808e",
}

EPS_KCAL = 0.238122  # kcal/mol
EPS_K = 119.83  # eps/k_B, K
H_CONV = EPS_KCAL * 4.184  # Delta h* -> kJ/mol
R_J = 8.314462618  # J/(mol K)
T_TP = 0.69455  # Schultz & Kofke Table II (with vacancies)
RHO_LIQ_TP, RHO_FCC_TP = 0.84535, 0.960765


def fetch_eos(eos_dir):
    """Download the Schultz-Kofke EOS code and fit files into `eos_dir` if they are not there yet."""
    os.makedirs(eos_dir, exist_ok=True)
    for f in EOS_FILES:
        path = os.path.join(eos_dir, f)
        if not os.path.exists(path):
            print(f"downloading {f} ...")
            urllib.request.urlretrieve(EOS_URL + f, path)
        with open(path, "rb") as fh:
            digest = hashlib.sha256(fh.read()).hexdigest()
        if digest != EOS_SHA256.get(f):
            print(f"WARNING: {f} differs from the version used for the paper (retrieved 2026-11-25); results may differ")


def melting_pressure(T):
    """Schultz & Kofke Table I, correlation 1: P_liq/fcc(T), LJ units."""
    b = 1.0 / T
    return b**-1.25 * (
        16.50077
        - 7.89468 * b**0.5
        - 3.80391 * b
        - 0.55658 * b**1.5
        - 0.96639 * b**2
        + 1.38543 * b**2.5
        - 1.07794 * b**3
        + 0.33176 * b**3.5
    )


def main():
    """Triple-point coexistence, Delta_m h* and Delta_m c_p* from the EOS; print them in reduced and argon units."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--eos-dir", default="sk_eos")
    a = ap.parse_args()

    fetch_eos(a.eos_dir)
    sys.path.insert(0, a.eos_dir)
    import LJ_EOS as E  # noqa: E402

    d = os.path.abspath(a.eos_dir) + "/"
    fcc = E.FCC(myDir=d, vac=True)  # fcc with vacancies (paper's preferred)
    liq = E.Liquid(lfitFile=d + "v2yN4000.fit")

    def h(eos, T, P):  # residual enthalpy per particle
        rho = eos.rhoForProps(T, {"P": P})
        return eos.eval(T, rho)["U"] + P / rho

    def dcp(T, P, dT=1e-3):  # (dh/dT)_P by central difference
        """Residual c_p of the fcc and liquid phases, (dh/dT)_P by central difference."""
        cps = (h(fcc, T + dT, P) - h(fcc, T - dT, P)) / (2 * dT)
        cpl = (h(liq, T + dT, P) - h(liq, T - dT, P)) / (2 * dT)
        return cps, cpl

    # 1. coexistence at the triple point
    s, l = E.findCoexistence(T_TP, fcc, liq, 0.0012)
    P_tp = s["P"]
    print("1. fcc-liquid coexistence at T* = %.5f" % T_TP)
    print(
        "   EOS:      P* = %.7f  rho_fcc = %.6f  rho_liq = %.6f  (G_fcc - G_liq = %.1e)"
        % (P_tp, s["rho"], l["rho"], s["G"] - l["G"])
    )
    print("   Table II: P* = 0.0012637  rho_fcc = %.6f  rho_liq = %.5f" % (RHO_FCC_TP, RHO_LIQ_TP))

    # 2. enthalpy of fusion
    dh_eos = (l["U"] + P_tp / l["rho"]) - (s["U"] + P_tp / s["rho"])
    dPdT = (melting_pressure(T_TP + 1e-4) - melting_pressure(T_TP - 1e-4)) / 2e-4
    dv = 1 / RHO_LIQ_TP - 1 / RHO_FCC_TP
    dh_cc = T_TP * dv * dPdT
    print("\n2. enthalpy of fusion at the triple point")
    print("   EOS:                Delta_m h* = %.4f  -> %.4f kJ/mol" % (dh_eos, dh_eos * H_CONV))
    print(
        "   Clausius-Clapeyron: dP/dT = %.3f, Delta v* = %.4f -> Delta_m h* = %.4f  -> %.4f kJ/mol"
        % (dPdT, dv, dh_cc, dh_cc * H_CONV)
    )

    # 3. heat-capacity change upon melting
    print("\n3. heat-capacity change upon melting")
    rows = [("triple point", T_TP, P_tp)]
    for label, T, P in rows:
        cps, cpl = dcp(T, P)
        dh = h(liq, T, P) - h(fcc, T, P)
        print(
            "   %-48s P* = %.5f  c_p,res fcc = %.3f  liq = %.3f  "
            "Delta_m c_p* = %.3f -> %.2f J/(mol K)   Delta_m h* = %.4f -> %.4f kJ/mol"
            % (label, P, cps, cpl, cpl - cps, (cpl - cps) * R_J, dh, dh * H_CONV)
        )


if __name__ == "__main__":
    main()
