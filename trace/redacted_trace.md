# Redacted Research and Verification Trajectory — PC-90037

All timestamps are in UTC (`YYYY-MM-DDTHH:MM:SSZ`). Private paths, hostnames, and personal identifiers have been redacted; all mathematical derivations, dead-end probes, bug fixes, and verification runs are preserved faithfully.

## Timeline

- **`2026-12-14T05:05:00Z` — Problem Selection & Baseline Audit:**
  Inspected OpenRSI Physics Commons Issue `#727` (`PC-90037`, zero existing solutions) and fetched the proposer's pinned materials (`JHollenb/physics-commons-results@034ad7f05e08ae1238e7477ee40d81170c9c3cb1/symbolic/floquet-flat-band/README.md`). Identified three structural gaps in the general time-dependent bounds: (1) absence of any spatial-Lipschitz triviality threshold independent of $\Omega$, (2) factor-of-2 waste in using $2 L T \delta$ across the whole cycle instead of coupling forward and backward propagators $R(k, t) = U(k, t)U(k, T)^{-1}$ and reordering the triangle inequality, and (3) absence of time-dependent pulsed counterexamples beating static flat-band drives when $\Omega D$ is significant.

- **`2026-12-14T05:22:00Z` — Spatial-Lipschitz Triviality & $S^3$ Volume Comparison (Dead-End vs. Clean Proof):**
  - *Probe 1 (Volume bound):* Derived an $S^3$ coarea/winding-integral bound $|W| \le \Omega L^2 T^3 / 6$ at $\gamma = \pi$, giving $L T < \sqrt{3/\pi} \approx 0.977$ at $\Omega T = 2\pi$.
  - *Probe 2 (Forward–backward $k_1$-homotopy — Breakthrough):* Comparing $U(k_1, k_2, t)$ to $U(0, k_2, t)$ with $d \le \pi$ via both forward ($\pi L t$) and backward ($\pi L(T-t) + 2(\pi - \gamma)$) propagators proved Theorem 1: $L T < 2\gamma/\pi \implies W = 0$ unconditionally for ALL $\Omega$, strictly dominating the volume bound ($L T < 2$ vs $0.977$ at $\gamma = \pi$).

- **`2026-12-14T05:30:00Z` — Smooth $S^3$ Ball-Wrap Counterexample Probe (Abandoned Dead-End):**
  Tested radially symmetric smooth $S^3$ ball-wrap pulses $U(x, y, t) = -\cos\rho\, I - i\sin\rho\, (\mathbf{u}\cdot\sigma)$ inside $D(0, \delta) \times [0, T]$ with four radial profiles (`linear`, `smoothstep`, `sin^2`, `sqrt-like`). Measured $L T \delta \in [19.73, 138.57]$ (far looser than static flat-band $\pi^2/2 \approx 4.935$). Abandoned smooth 3D ball wraps in favor of piecewise-constant commuting-axis pulses aligned with the unsampled time gap $[t_a, t_b]$.

- **`2026-12-14T05:38:00Z` — 4-Segment Pulsed & Concentrated Flat-Band Counterexamples (Theorems 3 & 4):**
  Constructed Family 2 (4-segment pulsed drive: accumulate $\pi$ rotation along $n_a(k)\cdot\sigma$ straddling the unsampled gap $[t_a, t_b]$ so $U_1(k, t_c) = U_2(k, t_c) = -I$, then apply $k$-independent $\Omega I$ on $[t_c, T)$ to open gap $\gamma$) and Family 3 (concentrated flat-band using $h_0(t) I$ to soak up unused $\Omega - \omega_{\max}$ budget inside $[t_a, t_b]$ for $\gamma > \pi/2, L < \Omega$). Verified that total phase budget is $\frac{\beta}{2} + (\pi - \beta) + \frac{\beta}{2} + \gamma = \pi + \gamma$ identically, closing the entire $\delta \to 0^+$ ($L \ge \Omega$) boundary $\beta + \Omega D = \pi$ and $\beta = 2\gamma$ (Theorem 4).

- **`2026-12-14T05:45:00Z` — Numerical Winding Verification of Family 2 Across $\gamma \in (0, \pi]$:**
  Evaluated the direct 3D lattice winding integral on $\mathbb{T}^2 \times S^1$ (`Nk=36, Nt=36`) for $\gamma \in \{0.4, \pi/2, 2.5, \pi\}$: obtained $W_1 = +0.00211$, $W_2 = +0.98768$ ($W_2 - W_1 = +0.98557$), confirming exact analytical Pauli derivation $W[V_a] = -\deg(n_a) \in \{0, 1\}$.

- **`2026-12-14T06:08:00Z` — Reordered Triangle Inequality & 6-Inequality 3D LP Formulation (Theorem 2):**
  Discovered that comparing $k \to q$ at time $t$ before shifting to the farther sample endpoint eliminates $+2 L\delta v$ from $b_4$ and $+2 L\delta u$ from $b_5$, tightening the forward time-step term from $(\Omega - L\delta)_+ D$ to the exact perfect-square factor $\frac{2(\Omega - L\delta)_+^2}{2\Omega - \min(\Omega, L\delta)} D$. Formulated the exact 3D polytope minimax problem $\mathcal{M}_{\mathrm{FB}}^*$ and implemented exact primal/dual vertex LP certification in `verify_proof.py`.

- **`2026-12-14T06:13:00Z` — Verifier Construction & Self-Caught Parameter Audit Bugs:**
  - *Bug 1 caught during run 1:* Witness `I2` initially used $\Omega = 5.0 < \pi + 3\pi/4 = 5.498$ (already covered by proposer's $\Omega T < \pi + \gamma$). Updated `I2` to $\Omega = 6.0$.
  - *Bug 2 caught during run 2:* Witness `I5` initially used $D = 0.40, \delta = 0.45$ where $C_2 = 4.32 > \pi$. Updated to $D = 0.15, \delta = 0.40$ ($C_2 = 3.040 < \pi$ vs. proposer $3.30 \ge \pi$).
  - *Bug 3 caught during run 3:* Counterexamples `C3, C4` initially used $\Omega = 4, 5 < \pi + 3\pi/4$; updated to $\Omega = 6.0$.
  - *Full `verify_proof.py` PASS (`2026-12-14T06:15:04Z`):* 5/5 identification witnesses PASS, 4,800-point grid strict containment PASS (`2,071 -> 2,585`, `+24.8%`, 0 violations), 6/6 counterexample witnesses PASS, 60/60 Theorem 4 boundary slices PASS (`max gap = 4.996e-15`), 6/6 negative controls cleanly rejected.

- **`2026-12-14T06:16:00Z` — Independent RK4 ODE, 3D Winding & Covering-Net Cross-Check (`crosscheck_winding.py`):**
  - Increased RK4 substeps per segment from `40` (`1.23e-6`) to `400` (`1.23e-10`) to `600` (`2.435e-11 < 1e-10`), confirming clean $O(h^4)$ convergence.
  - Localized the 3D lattice winding box to the exact non-constant support $[-L_{\mathrm{box}}, L_{\mathrm{box}}]^2$ (`L_box = min(pi, pi/ell + 0.05)`) so high-$\ell$ benchmark `C6` ($\ell = \pi/0.8$) is cleanly resolved alongside `C1, C3, C4`.
  - Audited covering radius numerically over 32,400 torus points for explicit finite nets `C4` and `C6`.

- **`2026-12-14T06:19:00Z` — Manuscript, Figures, H5 Report & Final Integrity Packaging:**
  Generated publication figures (`make_figures.py`), compiled `paper.pdf` via WeasyPrint and visually inspected all pages, verified `report.html` JS syntax via `node --check`, verified zero PII and clean `SHA256SUMS`, and staged pinned public release.
