#!/usr/bin/env python3
"""Generate publication-quality figures for PC-90037 paper.pdf and report.html."""
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import verify_proof as vp


def family2_eps_min(Om, T, L, D, delta, gamma):
    """Best achievable eps by Family 2 (pulsed) over admissible ell >= 1."""
    if Om * T < math.pi + gamma - 1e-12:
        return None
    T_rot = T - gamma / Om
    if T_rot <= 0:
        return None
    # max ell such that min(Om, L/ell) * T_rot >= pi
    if Om * T_rot < math.pi - 1e-12:
        return None
    ell_max = L * T_rot / math.pi
    if ell_max < 1.0 - 1e-12:
        return None
    best = 1.0
    cands = list(np.linspace(1.0, max(1.0, min(ell_max, 50.0)), 400))
    if delta > 0 and 1.0 <= math.pi / (2.0 * delta) <= ell_max:
        cands.append(math.pi / (2.0 * delta))
    if 1.0 <= L / Om <= ell_max:
        cands.append(L / Om)
    for ell in cands:
        w = min(Om, L / ell)
        e = math.cos(0.5 * min(math.pi, w * D)) * math.cos(min(ell * delta, 0.5 * math.pi))
        if e < best:
            best = e
    return best


def family3_eps_min(Om, T, L, D, delta, gamma):
    """Best achievable eps by Family 3 (concentrated flat-band) for gamma > pi/2."""
    if Om * T < math.pi + gamma - 1e-12 or gamma <= 0.5 * math.pi:
        return None
    ell_max = L * T / gamma
    if ell_max < 1.0 - 1e-12:
        return None
    best = 1.0
    cands = list(np.linspace(1.0, max(1.0, min(ell_max, 50.0)), 400))
    if delta > 0 and 1.0 <= math.pi / (2.0 * delta) <= ell_max:
        cands.append(math.pi / (2.0 * delta))
    for ell in cands:
        w = min(Om, L / ell)
        s_val = max(math.sin(gamma), math.cos(0.5 * min(math.pi, w * D)))
        e = s_val * math.cos(min(ell * delta, 0.5 * math.pi))
        if e < best:
            best = e
    return best


def static_eps_min(Om, T, L, D, delta, gamma):
    if Om * T < math.pi + gamma - 1e-12:
        return None
    ell = L * T / gamma
    if ell < 1.0 - 1e-12:
        return None
    if gamma <= 0.5 * math.pi:
        s_star = math.sin(gamma)
    else:
        s_star = max(math.sin(gamma), math.cos(gamma * D / (2.0 * T)))
    return s_star * math.cos(min(ell * delta, 0.5 * math.pi))


def main():
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
    os.makedirs(out_dir, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
    })

    # -----------------------------------------------------------------------
    # Figure 1: Exact delta -> 0+ Phase Diagram (Theorem 4) + Finite-delta Pulsed Gain
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3), dpi=220)

    # Left panel: (Omega*D, beta) exact phase diagram for L >= Omega, delta -> 0+, gamma = pi/3
    ax = axes[0]
    gamma = math.pi / 3.0
    od = np.linspace(0, 3.5, 400)
    beta_id = np.minimum(2.0 * gamma, np.maximum(0.0, math.pi - od))
    ax.fill_between(od, 0, beta_id, color="#1d6fa5", alpha=0.22, label="Identified (Thm 2 / Thm 4)")
    ax.fill_between(od, beta_id, math.pi, color="#d94e34", alpha=0.18, label="Ambiguous: Family 1 & Family 2 (Thm 3–4)")
    ax.plot(od, beta_id, color="#0f3d5e", lw=2.3, label=r"Exact boundary: $\beta = \min(2\gamma, (\pi - \Omega D)_+)$")
    ax.axhline(2.0 * gamma, color="#8c2d19", ls="--", lw=1.2, alpha=0.8, label=r"Static flat-band alone ($\beta = 2\gamma$)")
    # Mark benchmarks C2 and C1-analog
    ax.scatter([math.pi], [0.0], color="#c0392b", s=55, zorder=6)
    ax.annotate("C2 (ε=0, ΩD=π)", xy=(math.pi, 0.05), xytext=(2.22, 0.92),
                arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.1), fontsize=8.3, fontweight="bold", color="#901e14",
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#e6b0aa", lw=0.7, alpha=0.92))
    ax.set_xlim(0, 3.5)
    ax.set_ylim(0, math.pi)
    ax.set_xlabel(r"Dimensionless time step $\Omega D$")
    ax.set_ylabel(r"Noise angle $\beta = 2\arcsin(\varepsilon)$")
    ax.set_title(r"(a) Exact $\delta\to 0^+$ Phase Diagram ($\gamma=\pi/3$, $L\geq\Omega$, $\Omega T\geq\pi+\gamma$)")
    ax.legend(loc="lower left", fontsize=7.6, framealpha=0.92)

    # Right panel: (delta, eps) slice at gamma = 3*pi/4, Om=6, L=6, T=1, D=0.4
    ax = axes[1]
    gamma2 = 0.75 * math.pi
    Om, T, L, D = 6.0, 1.0, 6.0, 0.4
    deltas = np.linspace(0.0, 0.55, 220)
    eps_prop = []
    eps_ours = []
    eps_stat = []
    eps_f2 = []
    for d in deltas:
        # Proposer max eps: beta + 2*L*T*d + Om*D < pi  &  beta + 2*L*T*d < 2*gamma
        b_p = min(2.0 * gamma2 - 2.0 * L * T * d, math.pi - Om * D - 2.0 * L * T * d)
        eps_prop.append(math.sin(0.5 * max(0.0, min(math.pi, b_p))) if b_p > 0 else 0.0)
        # Our Theorem 2 max eps via binary search on exact LP
        lo, hi = 0.0, 1.0
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            ok = vp.exact_lp_primal_dual(Om, T, L, D, float(d), mid, gamma2)["identifies"]
            if ok:
                lo = mid
            else:
                hi = mid
        eps_ours.append(lo)
        eps_stat.append(static_eps_min(Om, T, L, D, float(d), gamma2))
        eps_f2.append(family2_eps_min(Om, T, L, D, float(d), gamma2))

    ax.fill_between(deltas, 0, eps_prop, color="#95a5a6", alpha=0.35, label="Proposer sufficient bound")
    ax.fill_between(deltas, eps_prop, eps_ours, color="#1d6fa5", alpha=0.32, label="NEW identified (Thm 2 forward–backward)")
    ax.fill_between(deltas, eps_stat, 1.0, color="#e67e22", alpha=0.18, label="Proposer static flat-band obstruction")
    ax.fill_between(deltas, eps_f2, eps_stat, color="#d94e34", alpha=0.28, label="NEW ambiguous: Family 2 pulsed (Thm 3)")
    ax.plot(deltas, eps_ours, color="#0f3d5e", lw=2.0)
    ax.plot(deltas, eps_f2, color="#b03a2e", lw=2.0)
    ax.plot(deltas, eps_stat, color="#d35400", ls="--", lw=1.3)
    ax.scatter([0.1], [math.cos(1.2)*math.cos(0.1)], color="#c0392b", s=50, zorder=6)
    ax.annotate("C3 (ε=0.3605 vs static 0.891)", xy=(0.1, 0.3605), xytext=(0.17, 0.48),
                arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.1), fontsize=7.9, fontweight="bold", color="#901e14",
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.82))
    ax.set_xlim(0, 0.55)
    ax.set_ylim(0, 1.0)
    ax.set_xlabel(r"Momentum net radius $\delta$")
    ax.set_ylabel(r"Noise threshold $\varepsilon$")
    ax.set_title(r"(b) Finite-$\delta$ Slice ($\gamma=3\pi/4$, $\Omega=L=6$, $T=1$, $D=0.4$)")
    ax.legend(loc="upper right", fontsize=7.2, framealpha=0.92)

    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig1_phase_diagrams.png"), dpi=220)
    plt.close(fig)

    # -----------------------------------------------------------------------
    # Figure 2: Spatial-Lipschitz Triviality (Thm 1) & gamma-Dependence at eps=0, Delta->0
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.1), dpi=220)

    # Left panel: (gamma, L*T) triviality diagram at large Omega*T >= pi + gamma
    ax = axes[0]
    gs = np.linspace(0.05, math.pi, 200)
    lt_thm1 = 2.0 * gs / math.pi
    lt_stat = gs
    ax.fill_between(gs, 0, lt_thm1, color="#1d6fa5", alpha=0.28, label=r"NEW Universal $W=0$ (Thm 1: $LT < 2\gamma/\pi$)")
    ax.fill_between(gs, lt_stat, 3.6, color="#d94e34", alpha=0.18, label=r"Non-trivial $W=1$ exists ($LT \geq \gamma$)")
    ax.plot(gs, lt_thm1, color="#0f3d5e", lw=2.2)
    ax.plot(gs, lt_stat, color="#b03a2e", lw=2.0, ls="--")
    ax.annotate("Open narrow band\n(2/π ≈ 0.637 to 1.0)", xy=(2.25, 1.90), xytext=(2.35, 1.05),
                arrowprops=dict(arrowstyle="->", color="#555", lw=0.9), fontsize=8.0, ha="center", color="#444",
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.82))
    ax.set_xlim(0, math.pi)
    ax.set_ylim(0, 3.6)
    ax.set_xlabel(r"Endpoint gap $\gamma$")
    ax.set_ylabel(r"Dimensionless spatial Lipschitz $L T$")
    ax.set_title(r"(a) Universal Spatial-Lipschitz Triviality (any $\Omega T \geq \pi+\gamma$)")
    ax.legend(loc="upper left", fontsize=8.0, framealpha=0.92)

    # Right panel: Recoverable L*T*delta vs gamma at eps=0, Delta->0 (Proposer vs Our Thm 2 vs Static CE)
    ax = axes[1]
    ltd_prop = np.minimum(gs, 0.5 * math.pi)
    ltd_ours = gs  # Thm 2 C3 at eps=0, D->0: LT*delta < gamma for ALL gamma in (0, pi]!
    ltd_ce = 0.5 * math.pi * gs  # Static flat-band ell*delta = pi/2 <=> LT*delta = (pi/2)*gamma
    ax.fill_between(gs, 0, ltd_prop, color="#95a5a6", alpha=0.32, label=r"Proposer ($LT\delta < \min(\gamma, \pi/2)$)")
    ax.fill_between(gs, ltd_prop, ltd_ours, color="#1d6fa5", alpha=0.35, label=r"NEW identified (Thm 2: $LT\delta < \gamma$, up to $2\times$!)")
    ax.fill_between(gs, ltd_ce, 5.4, color="#d94e34", alpha=0.18, label=r"Explicit ambiguity ($LT\delta \geq \frac{\pi}{2}\gamma$)")
    ax.plot(gs, ltd_ours, color="#0f3d5e", lw=2.2)
    ax.plot(gs, ltd_prop, color="#555", ls=":", lw=1.4)
    ax.plot(gs, ltd_ce, color="#b03a2e", ls="--", lw=1.8)
    ax.scatter([math.pi], [3.0], color="#0f3d5e", s=50, zorder=6)
    ax.annotate("I1 (LTδ=3.0 vs prop 1.57)", xy=(math.pi, 3.0), xytext=(1.55, 2.25),
                arrowprops=dict(arrowstyle="->", color="#0f3d5e", lw=1.1), fontsize=8.0, fontweight="bold", color="#0f3d5e",
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
    ax.set_xlim(0, math.pi)
    ax.set_ylim(0, 5.4)
    ax.set_xlabel(r"Endpoint gap $\gamma$")
    ax.set_ylabel(r"Spatial sampling product $L T \delta$")
    ax.set_title(r"(b) Zero-Noise Continuous-Time Limit ($\varepsilon=0$, $\Delta\to 0^+$)")
    ax.legend(loc="upper left", fontsize=7.6, framealpha=0.92)

    plt.tight_layout()
    fig.savefig(os.path.join(out_dir, "fig2_lipschitz_and_spatial.png"), dpi=220)
    plt.close(fig)
    print("Generated fig1_phase_diagrams.png and fig2_lipschitz_and_spatial.png")


if __name__ == "__main__":
    main()
