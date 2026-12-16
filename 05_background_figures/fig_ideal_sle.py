#!/usr/bin/env python3
"""
fig_ideal_sle.py -- ideal / hypothetical SLE figures of the Background and Results sections,
all using the computed pure-component melting properties of Table 4 (component 1: T_m = 82.5 K,
Delta_m h = 1.1028 kJ/mol).

  figures/hypothetical_sle.png/.pdf          main-text Fig. 1 (cases A-D; symmetric reference, lower T_m1,
                                             lower Delta_m h_1, Margules A = -2.5)
  figures/si_hypothetical_combined.png/.pdf  SI Fig. S1 / Table S1 (cases I-IV)
  figures/si_dcp_ideal_A.png/.pdf, _B        main-text Fig. 7 (interaction asymmetry, systems A-E) and SI
                                             Table S6: ideal SLE with and without Delta_m c_p, Table 4 data

Prints the eutectic coordinates used in the tables.
Usage: python3 05_background_figures/fig_ideal_sle.py
Inputs: pure-component properties of Table 4 and the case parameters of Table S1 (in the script).
"""
import os

FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
AR_TM, AR_DMH = 82.5, 1.10282  # K, kJ/mol (Table 4, component 1)
C2_TM, C2_DMH = 82.5, 1.0994  # K, kJ/mol (Table 4, component 2, eps11/eps22 = 1.0; system A)


def fig1():
    """Main-text Fig. 1: four hypothetical binary SLE phase diagrams (cases A-D); prints the eutectics."""
    import numpy as np
    import matplotlib.pyplot as plt

    # ============================================================
    # Publication-ready plotting style
    # ============================================================
    plt.rcParams.update(
        {
            "text.usetex": False,
            "font.family": "serif",
            "mathtext.fontset": "cm",
            "axes.edgecolor": "black",
            "axes.linewidth": 2.5,
            "xtick.color": "black",
            "ytick.color": "black",
            "text.color": "black",
            "figure.dpi": 300,
        }
    )

    # ============================================================
    # Constants
    # ============================================================

    # Gas constant in kJ/mol/K
    R = 8.314462618e-3

    TINY = 1e-14

    # ============================================================
    # SLE solver
    # ============================================================
    def calculate_sle(
        component_1,
        component_2,
        activity_model="ideal",
        A12=0.0,
        A21=0.0,
        npts=5001,
    ):
        """
        Binary SLE calculation.

        component_i = (DeltaH_fus [kJ/mol], Tm [K])

        SLE equation:

            T_i = DeltaH_fus,i /
                  [DeltaH_fus,i/Tm_i - R ln(x_i gamma_i)]

        Activity models
        ---------------

        Ideal:
            gamma_1 = gamma_2 = 1

        Three-suffix Margules:
            ln(gamma_1)
                = x_2^2 [A12 + 2(A21 - A12)x_1]

            ln(gamma_2)
                = x_1^2 [A21 + 2(A12 - A21)x_2]

        For A12 = A21 = A:

            ln(gamma_1) = A*x_2^2
            ln(gamma_2) = A*x_1^2
        """

        Hfus1, Tm1 = component_1
        Hfus2, Tm2 = component_2

        x2 = np.linspace(0.0, 1.0, npts)
        x1 = 1.0 - x2

        # ========================================================
        # Activity coefficients
        # ========================================================
        if activity_model == "ideal":

            ln_gamma1 = np.zeros_like(x1)
            ln_gamma2 = np.zeros_like(x2)

        elif activity_model == "margules":

            ln_gamma1 = x2**2 * (A12 + 2.0 * (A21 - A12) * x1)

            ln_gamma2 = x1**2 * (A21 + 2.0 * (A12 - A21) * x2)

        else:
            raise ValueError("activity_model must be 'ideal' or 'margules'.")

        gamma1 = np.exp(ln_gamma1)
        gamma2 = np.exp(ln_gamma2)

        a1 = np.maximum(x1 * gamma1, TINY)

        a2 = np.maximum(x2 * gamma2, TINY)

        # ========================================================
        # Liquidus branches
        # ========================================================
        T1 = Hfus1 / (Hfus1 / Tm1 - R * np.log(a1))

        T2 = Hfus2 / (Hfus2 / Tm2 - R * np.log(a2))

        # Exact pure-component endpoints
        T1[0] = Tm1
        T2[-1] = Tm2

        # ========================================================
        # Eutectic intersection
        # ========================================================
        diff = T1 - T2

        crossing = np.where(np.sign(diff[:-1]) != np.sign(diff[1:]))[0]

        if len(crossing) > 0:

            i = crossing[0]

            xL = x2[i]
            xR = x2[i + 1]

            dL = diff[i]
            dR = diff[i + 1]

            xe = xL - dL * (xR - xL) / (dR - dL)

            Te1 = np.interp(xe, x2, T1)

            Te2 = np.interp(xe, x2, T2)

            Te = 0.5 * (Te1 + Te2)

        else:

            i = np.nanargmin(np.abs(diff))

            xe = x2[i]

            Te = 0.5 * (T1[i] + T2[i])

        # ========================================================
        # Keep only physical liquidus legs
        # ========================================================
        left_mask = x2 < xe
        right_mask = x2 > xe

        x_left = np.append(x2[left_mask], xe)

        T_left = np.append(T1[left_mask], Te)

        x_right = np.insert(x2[right_mask], 0, xe)

        T_right = np.insert(T2[right_mask], 0, Te)

        return {
            "x2": x2,
            "x1": x1,
            "gamma1": gamma1,
            "gamma2": gamma2,
            "x_left": x_left,
            "T_left": T_left,
            "x_right": x_right,
            "T_right": T_right,
            "x_e": float(xe),
            "T_e": float(Te),
            "Tm1": float(Tm1),
            "Tm2": float(Tm2),
            "Hfus1": float(Hfus1),
            "Hfus2": float(Hfus2),
            "A12": float(A12),
            "A21": float(A21),
        }

    # ============================================================
    # Symmetric baseline
    #
    # Both hypothetical components begin with identical
    # Ar-like melting properties.
    # ============================================================

    Tm_base = AR_TM  # K

    # Computed Ar (component 1) value, Table 4 of the main text
    Hfus_base = AR_DMH  # kJ/mol

    print(f"Baseline Tm = {Tm_base:.1f} K")

    print(f"Baseline DeltaH_fus = " f"{Hfus_base:.4f} kJ/mol")

    # ============================================================
    # CASE A
    # Symmetric ideal reference system
    # ============================================================

    baseline = calculate_sle(
        component_1=(Hfus_base, Tm_base),
        component_2=(C2_DMH, C2_TM),
        activity_model="ideal",
    )

    # ============================================================
    # CASE B
    # Lower melting temperature of component 1 ONLY
    #
    # Everything else remains at baseline values.
    # ============================================================

    lower_Tm1 = calculate_sle(
        component_1=(Hfus_base, 70.0),
        component_2=(C2_DMH, C2_TM),
        activity_model="ideal",
    )

    # ============================================================
    # CASE C
    # Lower fusion enthalpy of component 1 ONLY
    #
    # 0.140 kcal/mol = 0.58576 kJ/mol
    # ============================================================

    Hfus1_low = 0.140 * 4.184

    lower_Hfus1 = calculate_sle(
        component_1=(Hfus1_low, Tm_base),
        component_2=(C2_DMH, C2_TM),
        activity_model="ideal",
    )

    # ============================================================
    # CASE D
    # Negative liquid-phase nonideality
    #
    # Pure-component properties remain identical to Case A.
    #
    # Three-suffix Margules:
    #
    # A12 = A21 = -2.5
    #
    # Therefore:
    #
    # ln(gamma_1) = -2.5*x_2^2
    # ln(gamma_2) = -2.5*x_1^2
    #
    # Across the complete mathematical composition domain:
    #
    # exp(-2.5) <= gamma_i <= 1
    #
    # 0.0821 <= gamma_i <= 1
    #
    # At x1 = x2 = 0.5:
    #
    # gamma_1 = gamma_2 = exp[-2.5*(0.5)^2]
    #                   = 0.535
    # ============================================================

    A12_case_D = -2.5
    A21_case_D = -2.5

    negative_nonideal = calculate_sle(
        component_1=(Hfus_base, Tm_base),
        component_2=(C2_DMH, C2_TM),
        activity_model="margules",
        A12=A12_case_D,
        A21=A21_case_D,
    )

    # ============================================================
    # Activity-coefficient range for Case D
    # ============================================================

    gamma1_min = np.min(negative_nonideal["gamma1"])

    gamma1_max = np.max(negative_nonideal["gamma1"])

    gamma2_min = np.min(negative_nonideal["gamma2"])

    gamma2_max = np.max(negative_nonideal["gamma2"])

    gamma_equimolar = np.exp(-2.5 * 0.5**2)

    # ============================================================
    # Common y-axis range
    #
    # Ensures the strongly depressed eutectic in Case D remains
    # completely visible.
    # ============================================================

    all_results = [
        baseline,
        lower_Tm1,
        lower_Hfus1,
        negative_nonideal,
    ]

    lowest_Te = min(result["T_e"] for result in all_results)

    highest_Tm = max(max(result["Tm1"], result["Tm2"]) for result in all_results)

    temperature_range = highest_Tm - lowest_Te

    YMIN = lowest_Te - 0.12 * temperature_range

    YMAX = highest_Tm + 0.10 * temperature_range

    # ============================================================
    # Publication panel plotting helper
    # ============================================================

    def plot_case(
        ax,
        result,
        color,
        panel_label,
        show_reference=None,
        baseline_panel=False,
    ):

        # ========================================================
        # Dashed baseline reference
        # ========================================================

        """Draw one case (liquidus, eutectic, labels) into `ax`, optionally with the dashed reference."""
        if show_reference is not None:

            ax.plot(
                show_reference["x_left"],
                show_reference["T_left"],
                color="black",
                linestyle="--",
                linewidth=2.5,
                alpha=0.80,
            )

            ax.plot(
                show_reference["x_right"],
                show_reference["T_right"],
                color="black",
                linestyle="--",
                linewidth=2.5,
                alpha=0.80,
            )

        # ========================================================
        # Main liquidus
        #
        # Case A itself is dashed.
        # Cases B-D are solid.
        # ========================================================

        linestyle = "--" if baseline_panel else "-"

        ax.plot(
            result["x_left"],
            result["T_left"],
            color=color,
            linewidth=3.0,
            linestyle=linestyle,
        )

        ax.plot(
            result["x_right"],
            result["T_right"],
            color=color,
            linewidth=3.0,
            linestyle=linestyle,
        )

        # ========================================================
        # Eutectic point
        # ========================================================

        ax.plot(
            result["x_e"],
            result["T_e"],
            marker="o",
            markersize=8,
            markerfacecolor=color,
            markeredgecolor="black",
            markeredgewidth=1.3,
            linestyle="None",
            zorder=10,
        )

        # ========================================================
        # Eutectic guide lines
        # ========================================================

        ax.vlines(
            result["x_e"],
            ymin=YMIN,
            ymax=result["T_e"],
            linestyle=":",
            linewidth=1.4,
            color="black",
            alpha=0.75,
        )

        ax.hlines(
            result["T_e"],
            xmin=0.0,
            xmax=result["x_e"],
            linestyle=":",
            linewidth=1.4,
            color="black",
            alpha=0.75,
        )

        # ========================================================
        # x_e label
        # ========================================================

        ax.text(
            result["x_e"],
            YMIN - 0.025 * (YMAX - YMIN),
            r"$x_e$",
            fontsize=19,
            ha="center",
            va="top",
            clip_on=False,
        )

        # ========================================================
        # Symbolic temperature labels
        # ========================================================

        yaxis_transform = ax.get_yaxis_transform()

        # --------------------------------------------------------
        # Te
        # --------------------------------------------------------

        ax.text(
            -0.025,
            result["T_e"],
            r"$T_e$",
            transform=yaxis_transform,
            fontsize=18,
            ha="right",
            va="center",
            clip_on=False,
        )

        ax.plot(
            [-0.012, 0.0],
            [result["T_e"], result["T_e"]],
            transform=yaxis_transform,
            color="black",
            linewidth=1.8,
            clip_on=False,
        )

        # --------------------------------------------------------
        # Tm1
        # --------------------------------------------------------

        ax.text(
            -0.025,
            result["Tm1"],
            r"$T_{m,1}$",
            transform=yaxis_transform,
            fontsize=19,
            ha="right",
            va="center",
            clip_on=False,
        )

        ax.plot(
            [-0.012, 0.0],
            [result["Tm1"], result["Tm1"]],
            transform=yaxis_transform,
            color="black",
            linewidth=1.8,
            clip_on=False,
        )

        # --------------------------------------------------------
        # Tm2
        # --------------------------------------------------------

        ax.text(
            1.025,
            result["Tm2"],
            r"$T_{m,2}$",
            transform=yaxis_transform,
            fontsize=19,
            ha="left",
            va="center",
            clip_on=False,
        )

        ax.plot(
            [1.0, 1.012],
            [result["Tm2"], result["Tm2"]],
            transform=yaxis_transform,
            color="black",
            linewidth=1.8,
            clip_on=False,
        )

        # ========================================================
        # Panel label only
        #
        # No subplot titles: panel meaning is explained entirely
        # in the manuscript figure caption.
        # ========================================================

        ax.text(
            0.025,
            0.97,
            panel_label,
            transform=ax.transAxes,
            fontsize=22,
            fontweight="bold",
            ha="left",
            va="top",
        )

        # ========================================================
        # Axes
        # ========================================================

        ax.set_xlim(0.0, 1.0)

        ax.set_ylim(YMIN, YMAX)

        ax.set_xlabel(
            r"$x_{2}$",
            fontsize=28,
            labelpad=8,
            fontweight="bold",
        )

        ax.set_ylabel(
            r"$T\ \mathrm{(K)}$",
            fontsize=28,
            labelpad=52,
            fontweight="bold",
        )

        # Only pure-component composition endpoints
        ax.set_xticks([0.0, 1.0])

        ax.set_xticklabels(
            [r"$0$", r"$1$"],
            fontsize=17,
        )

        # No numerical temperature ticks
        ax.set_yticks([])

        ax.tick_params(
            axis="both",
            which="major",
            direction="out",
            width=2.0,
            length=6,
        )

        for spine in ax.spines.values():
            spine.set_linewidth(2.2)

        ax.grid(False)

    # ============================================================
    # 2 x 2 hypothetical illustration
    #
    # A: symmetric ideal reference
    # B: Tm1 lowered only
    # C: DeltaHfus1 lowered only
    # D: symmetric negative nonideality
    # ============================================================

    fig, axs = plt.subplots(
        2,
        2,
        figsize=(14, 10),
        dpi=300,
    )

    # ============================================================
    # A
    # Symmetric ideal reference
    # ============================================================

    plot_case(
        axs[0, 0],
        baseline,
        color="black",
        panel_label="(A)",
        baseline_panel=True,
    )

    # ============================================================
    # B
    # Lower Tm of component 1 only
    # ============================================================

    plot_case(
        axs[0, 1],
        lower_Tm1,
        color="royalblue",
        panel_label="(B)",
        show_reference=baseline,
    )

    # ============================================================
    # C
    # Lower DeltaH_fus of component 1 only
    # ============================================================

    plot_case(
        axs[1, 0],
        lower_Hfus1,
        color="forestgreen",
        panel_label="(C)",
        show_reference=baseline,
    )

    # ============================================================
    # D
    # Negative liquid-phase nonideality
    # ============================================================

    plot_case(
        axs[1, 1],
        negative_nonideal,
        color="crimson",
        panel_label="(D)",
        show_reference=baseline,
    )

    # ============================================================
    # Layout
    # ============================================================

    plt.tight_layout(
        pad=2.0,
        w_pad=4.5,
        h_pad=3.0,
    )

    fig.savefig(os.path.join(FIG, "hypothetical_sle.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(FIG, "hypothetical_sle.pdf"), bbox_inches="tight")
    plt.close(fig)

    # ============================================================
    # Print parameters and eutectic coordinates
    # ============================================================

    cases = {
        "A - Symmetric ideal reference": baseline,
        "B - Lower Tm1": lower_Tm1,
        "C - Lower Hfus1": lower_Hfus1,
        "D - Negative nonideality": negative_nonideal,
    }

    print()
    print("=" * 72)
    print("HYPOTHETICAL SLE SYSTEMS")
    print("=" * 72)

    for name, result in cases.items():

        print(f"\n{name}")

        print(f"Tm1 = {result['Tm1']:.2f} K")

        print(f"Tm2 = {result['Tm2']:.2f} K")

        print(f"DeltaHfus1 = " f"{result['Hfus1']:.4f} kJ/mol")

        print(f"DeltaHfus2 = " f"{result['Hfus2']:.4f} kJ/mol")

        print(f"x_e = {result['x_e']:.4f}")

        print(f"T_e = {result['T_e']:.2f} K")

    # ============================================================
    # Case D information for manuscript
    # ============================================================

    print()
    print("=" * 72)
    print("CASE D: MARGULES ACTIVITY-COEFFICIENT MODEL")
    print("=" * 72)

    print(f"A12 = {A12_case_D:.2f}")

    print(f"A21 = {A21_case_D:.2f}")

    print("\nThree-suffix Margules model:")

    print("ln(gamma_1) = " "x_2^2 [A12 + 2(A21-A12)x_1]")

    print("ln(gamma_2) = " "x_1^2 [A21 + 2(A12-A21)x_2]")

    print("\nFor A12 = A21 = -2.5:")

    print("ln(gamma_1) = -2.5*x_2^2")

    print("ln(gamma_2) = -2.5*x_1^2")

    print(f"\ngamma_1 range = " f"{gamma1_min:.4f} to " f"{gamma1_max:.4f}")

    print(f"gamma_2 range = " f"{gamma2_min:.4f} to " f"{gamma2_max:.4f}")

    print(f"gamma_1 = gamma_2 at " f"x1 = x2 = 0.5: " f"{gamma_equimolar:.4f}")


def figS1():
    """SI Fig. S1 and Table S1: hypothetical SLE phase diagrams of cases I-IV; prints the eutectics."""
    import numpy as np
    import matplotlib.pyplot as plt

    # ============================================================
    # Publication-ready plotting style
    # ============================================================
    plt.rcParams.update(
        {
            "text.usetex": False,
            "font.family": "serif",
            "mathtext.fontset": "cm",
            "axes.edgecolor": "black",
            "axes.linewidth": 2.5,
            "xtick.color": "black",
            "ytick.color": "black",
            "text.color": "black",
            "figure.dpi": 300,
        }
    )

    R = 1.987e-3  # kcal/mol/K
    TINY = 1e-14

    # ============================================================
    # SLE solver
    # ============================================================
    def calculate_sle(
        component_1,
        component_2,
        activity_model="ideal",
        A=0.0,
        npts=5001,
    ):
        """
        component_i = (DeltaH_fus [kcal/mol], Tm [K])

        Uses:
            T_i = DeltaH_fus,i /
                  [DeltaH_fus,i/Tm_i - R ln(x_i gamma_i)]

        activity_model:
            "ideal":
                gamma_1 = gamma_2 = 1

            "margules":
                ln(gamma_1) = A*x_2^2
                ln(gamma_2) = A*x_1^2

        A < 0 gives negative deviations from ideality.
        """

        Hm1, Tm1 = component_1
        Hm2, Tm2 = component_2

        x2 = np.linspace(0.0, 1.0, npts)
        x1 = 1.0 - x2

        # --------------------------------------------------------
        # Activity coefficients
        # --------------------------------------------------------
        if activity_model == "ideal":
            gamma1 = np.ones_like(x1)
            gamma2 = np.ones_like(x2)

        elif activity_model == "margules":
            gamma1 = np.exp(A * x2**2)
            gamma2 = np.exp(A * x1**2)

        else:
            raise ValueError("activity_model must be 'ideal' or 'margules'.")

        a1 = np.maximum(x1 * gamma1, TINY)
        a2 = np.maximum(x2 * gamma2, TINY)

        # --------------------------------------------------------
        # Liquidus branches
        # --------------------------------------------------------
        T1 = Hm1 / (Hm1 / Tm1 - R * np.log(a1))

        T2 = Hm2 / (Hm2 / Tm2 - R * np.log(a2))

        # Exact pure-component endpoints
        T1[0] = Tm1
        T2[-1] = Tm2

        # --------------------------------------------------------
        # Eutectic intersection
        # --------------------------------------------------------
        diff = T1 - T2

        crossing = np.where(np.sign(diff[:-1]) != np.sign(diff[1:]))[0]

        if len(crossing) > 0:
            i = crossing[0]

            xL = x2[i]
            xR = x2[i + 1]
            dL = diff[i]
            dR = diff[i + 1]

            xe = xL - dL * (xR - xL) / (dR - dL)

            Te1 = np.interp(xe, x2, T1)
            Te2 = np.interp(xe, x2, T2)
            Te = 0.5 * (Te1 + Te2)

        else:
            i = np.argmin(np.abs(diff))
            xe = x2[i]
            Te = 0.5 * (T1[i] + T2[i])

        # --------------------------------------------------------
        # Stable liquidus legs only
        # --------------------------------------------------------
        left_mask = x2 < xe
        right_mask = x2 > xe

        x_left = np.append(x2[left_mask], xe)

        T_left = np.append(T1[left_mask], Te)

        x_right = np.insert(x2[right_mask], 0, xe)

        T_right = np.insert(T2[right_mask], 0, Te)

        return {
            "x_left": x_left,
            "T_left": T_left,
            "x_right": x_right,
            "T_right": T_right,
            "x_e": xe,
            "T_e": Te,
            "Tm1": Tm1,
            "Tm2": Tm2,
            "Hfus1": Hm1,
            "Hfus2": Hm2,
            "A": A,
            "gamma1": gamma1,
            "gamma2": gamma2,
        }

    # ============================================================
    # Baseline system
    # ============================================================

    baseline = calculate_sle(
        component_1=(AR_DMH / 4.184, AR_TM),
        component_2=(C2_DMH / 4.184, C2_TM),
        activity_model="ideal",
    )

    # ============================================================
    # Hypothetical systems with combined parameter changes
    # ============================================================

    # ------------------------------------------------------------
    # Case B
    #
    # Lower Tm1
    # Higher Tm2
    # Smaller Hfus1
    # Larger Hfus2
    # Ideal liquid
    #
    # Expected:
    # strong asymmetry and eutectic shifted away from x2 = 0.5
    # ------------------------------------------------------------
    case_B = calculate_sle(
        component_1=(0.160, 72.0),
        component_2=(0.280, 92.0),
        activity_model="ideal",
    )

    # ------------------------------------------------------------
    # Case C
    #
    # Higher Tm1
    # Lower Tm2
    # Larger Hfus1
    # Smaller Hfus2
    # Moderate negative nonideality
    #
    # Expected:
    # opposite asymmetry plus additional liquidus depression
    # ------------------------------------------------------------
    case_C = calculate_sle(
        component_1=(0.300, 95.0),
        component_2=(0.140, 78.0),
        activity_model="margules",
        A=-0.8,
    )

    # ------------------------------------------------------------
    # Case D
    #
    # Similar melting temperatures to baseline
    # Unequal fusion enthalpies
    # Strong negative nonideality
    #
    # Expected:
    # pronounced eutectic depression
    # ------------------------------------------------------------
    case_D = calculate_sle(
        component_1=(0.180, 82.5),
        component_2=(0.270, 82.5),
        activity_model="margules",
        A=-2.5,
    )

    # ============================================================
    # Common y-range
    # ============================================================

    all_results = [
        baseline,
        case_B,
        case_C,
        case_D,
    ]

    lowest_Te = min(result["T_e"] for result in all_results)

    highest_Tm = max(max(result["Tm1"], result["Tm2"]) for result in all_results)

    temperature_span = highest_Tm - lowest_Te

    YMIN = lowest_Te - 0.12 * temperature_span
    YMAX = highest_Tm + 0.08 * temperature_span

    # ============================================================
    # Panel plotting function
    # ============================================================

    def plot_case(
        ax,
        result,
        color,
        panel_label,
        panel_title,
        reference=None,
        baseline_panel=False,
    ):

        # --------------------------------------------------------
        # Baseline/reference curve
        # --------------------------------------------------------
        """Draw one case (liquidus, eutectic, labels, title) into `ax`, optionally with the reference curve."""
        if reference is not None:

            ax.plot(
                reference["x_left"],
                reference["T_left"],
                color="black",
                linestyle="--",
                linewidth=2.4,
                alpha=0.75,
            )

            ax.plot(
                reference["x_right"],
                reference["T_right"],
                color="black",
                linestyle="--",
                linewidth=2.4,
                alpha=0.75,
            )

        # --------------------------------------------------------
        # Main system
        # --------------------------------------------------------
        linestyle = "--" if baseline_panel else "-"

        ax.plot(
            result["x_left"],
            result["T_left"],
            color=color,
            linewidth=3.0,
            linestyle=linestyle,
        )

        ax.plot(
            result["x_right"],
            result["T_right"],
            color=color,
            linewidth=3.0,
            linestyle=linestyle,
        )

        # --------------------------------------------------------
        # Eutectic point
        # --------------------------------------------------------
        ax.plot(
            result["x_e"],
            result["T_e"],
            marker="o",
            markersize=8,
            markerfacecolor=color,
            markeredgecolor="black",
            markeredgewidth=1.3,
            linestyle="None",
            zorder=10,
        )

        # --------------------------------------------------------
        # Eutectic guides
        # --------------------------------------------------------
        ax.vlines(
            result["x_e"],
            ymin=YMIN,
            ymax=result["T_e"],
            linestyle=":",
            linewidth=1.3,
            color="black",
            alpha=0.75,
        )

        ax.hlines(
            result["T_e"],
            xmin=0.0,
            xmax=result["x_e"],
            linestyle=":",
            linewidth=1.3,
            color="black",
            alpha=0.75,
        )

        # --------------------------------------------------------
        # x_e label
        # --------------------------------------------------------
        ax.text(
            result["x_e"],
            YMIN - 0.025 * (YMAX - YMIN),
            r"$x_e$",
            fontsize=18,
            ha="center",
            va="top",
            clip_on=False,
        )

        # --------------------------------------------------------
        # Symbolic temperature labels
        # --------------------------------------------------------
        yaxis_transform = ax.get_yaxis_transform()

        # T_e
        ax.text(
            -0.025,
            result["T_e"],
            r"$T_e$",
            transform=yaxis_transform,
            fontsize=17,
            ha="right",
            va="center",
            clip_on=False,
        )

        # Tm1
        ax.text(
            -0.025,
            result["Tm1"],
            r"$T_{m,1}$",
            transform=yaxis_transform,
            fontsize=18,
            ha="right",
            va="center",
            clip_on=False,
        )

        # Tm2
        ax.text(
            1.025,
            result["Tm2"],
            r"$T_{m,2}$",
            transform=yaxis_transform,
            fontsize=18,
            ha="left",
            va="center",
            clip_on=False,
        )

        # --------------------------------------------------------
        # Panel label
        # --------------------------------------------------------
        ax.text(
            0.14 if panel_label == "(C)" else 0.025,  # (C): keep the label clear of the liquidus
            0.97,
            panel_label,
            transform=ax.transAxes,
            fontsize=22,
            fontweight="bold",
            ha="left",
            va="top",
        )

        # --------------------------------------------------------
        # Title
        # --------------------------------------------------------
        ax.set_title(
            panel_title,
            fontsize=19,
            fontweight="bold",
            pad=10,
        )

        # --------------------------------------------------------
        # Axes
        # --------------------------------------------------------
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(YMIN, YMAX)

        ax.set_xlabel(
            r"$x_{2}$",
            fontsize=28,
            labelpad=8,
            fontweight="bold",
        )

        ax.set_ylabel(
            r"$T\ \mathrm{(K)}$",
            fontsize=28,
            labelpad=52,
            fontweight="bold",
        )

        ax.set_xticks([0.0, 1.0])

        ax.set_xticklabels(
            [r"$0$", r"$1$"],
            fontsize=17,
        )

        ax.set_yticks([])

        ax.tick_params(
            axis="both",
            which="major",
            direction="out",
            width=2.0,
            length=6,
        )

        for spine in ax.spines.values():
            spine.set_linewidth(2.2)

        ax.grid(False)

    # ============================================================
    # 2 x 2 combined-parameter figure
    # ============================================================

    fig, axs = plt.subplots(
        2,
        2,
        figsize=(14, 10),
        dpi=300,
    )

    # ------------------------------------------------------------
    # A: baseline
    # ------------------------------------------------------------
    plot_case(
        axs[0, 0],
        baseline,
        color="black",
        panel_label="(A)",
        panel_title=r"$\mathrm{Baseline\ ideal\ system}$",
        baseline_panel=True,
    )

    # ------------------------------------------------------------
    # B: asymmetric pure-component properties
    # ------------------------------------------------------------
    plot_case(
        axs[0, 1],
        case_B,
        color="royalblue",
        panel_label="(B)",
        panel_title=(
            r"$T_{m,1}\downarrow,\ " r"T_{m,2}\uparrow,\ " r"\Delta_m h_{1}\downarrow,\ " r"\Delta_m h_{2}\uparrow$"
        ),
        reference=baseline,
    )

    # ------------------------------------------------------------
    # C: opposite asymmetry + moderate negative nonideality
    # ------------------------------------------------------------
    plot_case(
        axs[1, 0],
        case_C,
        color="forestgreen",
        panel_label="(C)",
        panel_title=(
            r"$T_{m,1}\uparrow,\ "
            r"T_{m,2}\downarrow,\ "
            r"\Delta_m h_{1}\uparrow,\ "
            r"\Delta_m h_{2}\downarrow,\ "
            r"\gamma_i<1$"
        ),
        reference=baseline,
    )

    # ------------------------------------------------------------
    # D: similar Tm but strong nonideality
    # ------------------------------------------------------------
    plot_case(
        axs[1, 1],
        case_D,
        color="crimson",
        panel_label="(D)",
        panel_title=(r"$\Delta_m h_{1}\neq" r"\Delta_m h_{2},\ " r"\gamma_i\ll1$"),
        reference=baseline,
    )

    # ============================================================
    # Layout
    # ============================================================

    plt.tight_layout(
        pad=2.0,
        w_pad=4.5,
        h_pad=3.0,
    )

    fig.savefig(os.path.join(FIG, "si_hypothetical_combined.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(FIG, "si_hypothetical_combined.pdf"), bbox_inches="tight")
    plt.close(fig)

    # ============================================================
    # Print system parameters and eutectic coordinates
    # ============================================================

    cases = {
        "A - Baseline": baseline,
        "B - Asymmetric ideal": case_B,
        "C - Asymmetric + moderate nonideality": case_C,
        "D - Strong negative nonideality": case_D,
    }

    print("\nHypothetical SLE systems")
    print("=" * 95)

    for name, result in cases.items():

        print(f"\n{name}")

        print(f"  Tm1 = {result['Tm1']:.1f} K, " f"Tm2 = {result['Tm2']:.1f} K")

        print(f"  Hfus1 = {result['Hfus1']:.3f} kcal/mol, " f"Hfus2 = {result['Hfus2']:.3f} kcal/mol")

        print(f"  Margules A = {result['A']:.2f}")

        print(f"  x_e = {result['x_e']:.4f}, " f"T_e = {result['T_e']:.2f} K")


def fig_systems_AE():
    """Fig. 7 and SI Table S6: ideal SLE of systems A-E with and without Delta_m c_p."""
    import numpy as np
    from scipy.optimize import brentq
    import matplotlib.pyplot as plt

    R = 8.314462618

    # component: (Tm K, dmh J/mol, dmcp J/mol/K), Table 4
    COMP1 = (82.5, 1102.82, 7.612)
    COMP2 = {
        "1.0": (82.5, 1099.43, 7.771),
        "0.9": (92.5, 1228.18, 7.819),
        "0.8": (103.5, 1377.41, 7.799),
        "1.1": (75.5, 1003.50, 7.758),
        "1.2": (68.5, 914.18, 8.086),
    }

    def leg_T(x, Tm, dmh, dmcp, with_cp):
        """Solve the liquidus leg T(x) numerically."""
        if x >= 1.0:
            return Tm

        def f(T):
            """Ideal solubility equation ln x - RHS(T) (root = liquidus temperature)."""
            rhs = (dmh / R) * (1.0 / Tm - 1.0 / T)
            if with_cp:
                rhs += (dmcp / R) * (Tm / T - np.log(Tm / T) - 1.0)
            return np.log(x) - rhs

        return brentq(f, 0.5, 300.0)

    def liquidus(x2, comp2, with_cp):
        """Ideal liquidus (envelope) and both branch temperatures on `x2`."""
        T1 = np.array([leg_T(1 - x, *COMP1, with_cp) for x in x2])
        T2 = np.array([leg_T(x, *comp2, with_cp) for x in x2])
        return np.fmax(T1, T2), T1, T2

    def eutectic(comp2, with_cp, n=20001):
        """Eutectic (x2e, Te) as the grid point where the two ideal branches cross."""
        x2 = np.linspace(1e-5, 1 - 1e-5, n)
        _, T1, T2 = liquidus(x2, comp2, with_cp)
        i = np.argmin(np.abs(T1 - T2))
        return x2[i], max(T1[i], T2[i])

    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm"})

    def style_axis(ax):
        """Spine widths and tick style of the panels."""
        for s in ax.spines.values():
            s.set_linewidth(2.5)
        ax.tick_params(axis="both", which="major", width=2.0, length=6, labelsize=19)

    LS = ["-", "--", "-."]
    X2 = np.linspace(1e-4, 1 - 1e-4, 801)

    def make_panel(fname, letter, ratios, ylim):
        """One panel of Fig. 7: ideal liquidus with and without Delta_m c_p for the given eps11/eps22 ratios."""
        fig, ax = plt.subplots(figsize=(7, 5), dpi=300, facecolor="white")
        style_axis(ax)
        for ls, r in zip(LS, ratios):
            T_no, _, _ = liquidus(X2, COMP2[r], False)
            T_cp, _, _ = liquidus(X2, COMP2[r], True)
            ax.plot(X2, T_no, ls=ls, lw=3.0, color="black")
            ax.plot(X2, T_cp, ls=ls, lw=3.0, color="crimson")
            xe0, Te0 = eutectic(COMP2[r], False)
            xe1, Te1 = eutectic(COMP2[r], True)
            ax.plot(xe0, Te0, "o", ms=8, mfc="black", mec="black", zorder=6)
            ax.plot(xe1, Te1, "o", ms=8, mfc="crimson", mec="black", zorder=6)
            print(
                f"  {letter} {r}: no-dCp  xe={xe0:.3f} Te={Te0:.2f} K | "
                f"with-dCp xe={xe1:.3f} Te={Te1:.2f} K | dTe={Te1-Te0:+.2f} K"
            )
        # legend: line styles for ratios (neutral), colors for the two models
        from matplotlib.lines import Line2D

        handles = [
            Line2D([], [], color="0.45", ls=ls, lw=3.0, label=rf"$\varepsilon_{{11}}/\varepsilon_{{22}} = {r}$")
            for ls, r in zip(LS, ratios)
        ]
        handles += [
            Line2D(
                [],
                [],
                color="black",
                ls="-",
                lw=3.0,
                marker="o",
                ms=8,
                mfc="black",
                mec="black",
                label=r"$\mathrm{Without}\ \Delta_m c_p$",
            ),
            Line2D(
                [],
                [],
                color="crimson",
                ls="-",
                lw=3.0,
                marker="o",
                ms=8,
                mfc="crimson",
                mec="black",
                label=r"$\mathrm{With}\ \Delta_m c_p$",
            ),
        ]
        ax.set_xlabel(r"$x_2$", fontsize=31)
        ax.set_ylabel(r"$T$ (K)", fontsize=31)
        ax.set_xlim(0, 1)
        ax.set_ylim(*ylim)
        ax.text(0.03, 0.955, letter, transform=ax.transAxes, fontsize=27, fontweight="bold", va="top", ha="left")
        ax.set_yticks(range(50, 121, 10))
        ax.legend(
            handles=handles,
            frameon=False,
            fontsize=18,
            loc="upper center",
            bbox_to_anchor=(0.54, 1.02),
            handlelength=2.4,
            handletextpad=0.7,
            labelspacing=0.4,
            ncol=1,
        )
        fig.subplots_adjust(left=0.19, right=0.965, bottom=0.185, top=0.95)
        fig.savefig(fname, dpi=300)
        fig.savefig(os.path.splitext(fname)[0] + '.pdf')  # vector copy used in the manuscript
        plt.close(fig)

    print("Eutectics with vs without dCp:")
    YLIM = (45, 130)  # same temperature range in both panels
    make_panel(os.path.join(FIG, "si_dcp_ideal_A.png"), "(A)", ["1.0", "0.9", "0.8"], YLIM)
    make_panel(os.path.join(FIG, "si_dcp_ideal_B.png"), "(B)", ["1.0", "1.1", "1.2"], YLIM)


if __name__ == "__main__":
    import matplotlib

    matplotlib.use("Agg")
    print("== Fig. 1 ==")
    fig1()
    print("== Fig. S1 / Table S1 ==")
    figS1()
    print("== Systems A-E (Table S6) ==")
    fig_systems_AE()
