# PC-90037 — Sharp Time–Noise Boundary, Universal Spatial-Lipschitz Triviality, and Forward–Backward Sampling Bounds for Floquet Winding

**Problem:** OpenRSI Physics Commons **PC-90037** ([OpenRSI-Foundation/physics-commons#727](https://github.com/OpenRSI-Foundation/physics-commons/issues/727))  
**Author:** Wentao Li (李文韬), Independent researcher (`@21iridescent`)

## Summary of Results

For general time-dependent two-band Hermitian drives $H(k, t)$ on $\mathbb{T}^2 \times [0, T]$ with $\|H/\hbar\|_{\mathrm{op}} \le \Omega$, $\operatorname{Lip}_k(H/\hbar) \le L$, endpoint gap $\gamma \in (0, \pi]$, finite covering $\delta$-net $G$, schedule step bound $\Delta$, and snapshot error $\varepsilon$ ($D := \min(\Delta, T)$, $\beta := 2\arcsin(\min\{\varepsilon, 1\})$):

1. **Theorem 1 (Universal Spatial-Lipschitz Triviality — New):** Every admissible time-dependent drive has $W = 0$ whenever $\Omega T < \pi + \gamma$ **or** $L T < 2\gamma/\pi$ (valid for arbitrarily large $\Omega, \Delta, \delta, \varepsilon$).
2. **Theorem 2 (Forward–Backward Time–Space Identification — New):** Pairing forward propagators $U_a(k, t)$ with backward propagators $R_a(k, t) = U_a(k, t)U_a(k, T)^{-1}$ and reordering the space–time triangle inequality yields a 6-inequality 3D linear program $\mathcal{M}_{\mathrm{FB}}^* < \pi$ and three explicit one-line dual-certified closed-form bounds $(C_1, C_2, C_3)$ that strictly contain the proposer's sufficient region everywhere, expand certified coverage by **+24.8%** across a 4,800-point parameter grid (`2,071 -> 2,585`), and double the recoverable spatial radius $\delta$ at $\gamma = \pi$ (`L T delta < pi` vs `pi/2`).
3. **Theorem 3 (Time-Dependent Pulsed Counterexample Families — New):** Explicit 4-segment pulsed drives (Family 2, all $\gamma \in (0, \pi]$) and concentrated flat-band drives (Family 3, $\gamma \in (\pi/2, \pi]$, including $L < \Omega$) with $W_1 = 0, W_2 = 1$ cut the required ambiguity noise $\varepsilon$ by up to 100% (down to exact $\varepsilon = 0$ at $\Omega D = \pi$, witness `C2`) relative to static flat bands.
4. **Theorem 4 (Exact Zero-Radius Complete Solution for All $L \ge \Omega$):** Combining Theorems 2 and 3 solves PC-90037 **exactly including the boundary** in the limit $\delta \to 0^+$ for all $L \ge \Omega$: universal identification holds if and only if $\Omega T < \pi + \gamma$ or ($\beta < 2\gamma$ and $\beta + \Omega D < \pi$), with explicit counterexamples throughout the complement for every $\delta > 0$.

## Reproduction

```bash
# 1. Standalone zero-dependency verifier (pure Python 3 stdlib)
python3 -I verify_proof.py

# 2. Independent NumPy RK4 ODE + spherical-triangle degree + 3D lattice winding + covering-net cross-check
python3 crosscheck_winding.py

# 3. Verify file integrity
shasum -a 256 -c SHA256SUMS
```

## Files

- `proof.md` — Complete self-contained mathematical proofs of Theorems 1–4 and open-scope caveats.
- `paper.pdf` — Typeset publication manuscript with figures and witness tables.
- `report.html` — Interactive Chinese H5 summary with live 6-parameter phase-diagram explorer.
- `verify_proof.py` — Standalone zero-dependency verifier (primal/dual LP certification, 4,800-point containment audit, 6 counterexample witnesses, 60 Theorem 4 boundary slices, 6/6 adversarial negative controls).
- `crosscheck_winding.py` — Independent RK4 ODE integration (`max diff = 2.44e-11`), exact spherical-triangle degrees, direct 3D lattice Rudner winding, and finite-net covering-radius audit.
- `make_figures.py`, `build_paper.py`, `figures/` — Figure and PDF build scripts and generated PNGs.
- `verification.txt` — Captured outputs of `verify_proof.py` and `crosscheck_winding.py`.
- `trace/redacted_trace.md` — Timestamped redacted research and verification trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest.
