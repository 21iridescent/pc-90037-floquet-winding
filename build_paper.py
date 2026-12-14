#!/usr/bin/env python3
"""Render PC-90037 publication manuscript paper.pdf via WeasyPrint (zero raw $)."""
import os
import weasyprint

BASE = os.path.dirname(os.path.abspath(__file__))
FIG1 = os.path.join(BASE, "figures", "fig1_phase_diagrams.png")
FIG2 = os.path.join(BASE, "figures", "fig2_lipschitz_and_spatial.png")

HTML = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>PC-90037: Sharp Time–Noise Boundary and Forward–Backward Sampling Bounds for Floquet Winding</title>
<style>
  @page {
    size: A4;
    margin: 15mm 16mm 17mm 16mm;
    @bottom-center { content: counter(page) " / " counter(pages); font-size: 8.5pt; color: #666; }
  }
  body {
    font-family: "Georgia", "Times New Roman", serif;
    font-size: 9.4pt;
    line-height: 1.42;
    color: #1c242b;
  }
  header {
    border-bottom: 2px solid #0f3d5e;
    padding-bottom: 10px;
    margin-bottom: 14px;
  }
  h1 {
    font-family: -apple-system, "Helvetica Neue", Arial, sans-serif;
    font-size: 15.5pt;
    line-height: 1.25;
    color: #0f3d5e;
    margin: 0 0 6px 0;
  }
  .meta {
    font-family: -apple-system, "Helvetica Neue", Arial, sans-serif;
    font-size: 8.8pt;
    color: #4a5968;
  }
  .abstract {
    background: #f4f8fb;
    border-left: 3.5px solid #1d6fa5;
    padding: 9px 13px;
    margin: 12px 0 14px 0;
    font-size: 9.3pt;
  }
  h2 {
    font-family: -apple-system, "Helvetica Neue", Arial, sans-serif;
    font-size: 11.4pt;
    color: #0f3d5e;
    border-bottom: 1px solid #d5e0e8;
    padding-bottom: 3px;
    margin: 15px 0 7px 0;
    page-break-after: avoid;
  }
  h3 {
    font-family: -apple-system, "Helvetica Neue", Arial, sans-serif;
    font-size: 10.1pt;
    color: #1d4e72;
    margin: 10px 0 4px 0;
    page-break-after: avoid;
  }
  .thm {
    background: #fafbfc;
    border: 1px solid #cfdbe4;
    border-radius: 4px;
    padding: 8px 11px;
    margin: 8px 0;
    page-break-inside: avoid;
  }
  .thm-title {
    font-family: -apple-system, "Helvetica Neue", Arial, sans-serif;
    font-weight: 700;
    color: #0f3d5e;
  }
  .eq {
    text-align: center;
    margin: 7px 0;
    font-family: "Georgia", serif;
    font-size: 9.7pt;
  }
  table {
    width: 100%;
    border-collapse: collapse;
    margin: 8px 0 10px 0;
    font-size: 8.4pt;
    font-family: -apple-system, "Helvetica Neue", Arial, sans-serif;
    page-break-inside: avoid;
  }
  th {
    background: #0f3d5e;
    color: #fff;
    text-align: left;
    padding: 5px 6px;
    font-weight: 600;
  }
  td {
    border-bottom: 1px solid #dde4ea;
    padding: 3.2px 5.5px;
  }
  tr:nth-child(even) td { background: #f8fafc; }
  .num { text-align: right; font-variant-numeric: tabular-nums; }
  .fig {
    text-align: center;
    margin: 10px 0 12px 0;
    page-break-inside: avoid;
  }
  .fig img {
    width: 100%;
    border: 1px solid #dde4ea;
    border-radius: 3px;
  }
  .caption {
    font-family: -apple-system, "Helvetica Neue", Arial, sans-serif;
    font-size: 8.2pt;
    color: #4a5968;
    margin-top: 4px;
    text-align: left;
  }
  code {
    font-family: "Menlo", "Consolas", monospace;
    font-size: 8.4pt;
    background: #eef3f7;
    padding: 1px 3px;
    border-radius: 2px;
  }
  ul { margin: 4px 0 8px 18px; padding: 0; }
  li { margin-bottom: 3px; }
</style>
</head>
<body>

<header>
  <h1>Sharp Time–Noise Boundary, Universal Spatial-Lipschitz Triviality, and Forward–Backward Sampling Bounds for Floquet Winding (PC-90037)</h1>
  <div class="meta">
    <strong>Wentao Li (李文韬)</strong> · Independent researcher · OpenRSI Physics Commons <code>PC-90037</code> (Issue #727) · December 2026
  </div>
</header>

<div class="abstract">
  <strong>Abstract.</strong> We establish four new general theorems for the adversarial finite-snapshot Floquet winding identifiability problem <code>PC-90037</code> on the flat torus <b>T</b><sup>2</sup> = (<b>R</b>/2π<b>Z</b>)<sup>2</sup> over general time-dependent two-band Hermitian drives <i>H</i>(<i>k</i>, <i>t</i>) with speed bound Ω, spatial Lipschitz constant <i>L</i>, period <i>T</i>, endpoint quasienergy gap γ ∈ (0, π], covering net radius δ, schedule step bound Δ, and arbitrary complex snapshot error ε. First, we prove the first <em>universal spatial-Lipschitz triviality threshold</em> for general time-dependent drives: <i>LT</i> &lt; 2γ/π forces <i>W</i> = 0 unconditionally for arbitrarily large Ω, Δ, δ, ε (Theorem 1). Second, by pairing forward propagators with backward propagators <i>R</i>(<i>k</i>, <i>t</i>) = <i>U</i>(<i>k</i>, <i>t</i>)<i>U</i>(<i>k</i>, <i>T</i>)<sup>−1</sup> and reordering the space–time triangle inequality, we prove a strictly larger universal identification region (Theorem 2) characterized by a 6-inequality 3D linear program <i>M</i><sub>FB</sub>* &lt; π and three explicit one-line dual-certified closed-form bounds that expand certified coverage by <b>+24.8%</b> across a 4,800-point grid and double the recoverable spatial radius δ at γ = π. Third, we construct two explicit time-dependent pulsed counterexample families (4-segment pulsed drives for all γ ∈ (0, π] and concentrated flat-band drives for γ &gt; π/2, Theorem 3) that cut the required ambiguity noise ε by up to 100% (down to ε = 0 at Ω<i>D</i> = π) relative to the proposer's static flat-band construction. Fourth, combining Theorems 2 and 3 yields an <em>exact, boundary-complete solution</em> of <code>PC-90037</code> in the spatial-resolution limit δ → 0<sup>+</sup> for all <i>L</i> ≥ Ω: universal identification holds if and only if Ω<i>T</i> &lt; π + γ or (β &lt; 2γ and β + Ω<i>D</i> &lt; π), with explicit counterexamples throughout the complement for every δ &gt; 0 (Theorem 4). All bounds, LP dual certificates, explicit drives, finite nets, RK4 propagators, spherical-triangle degrees, 3D lattice Rudner windings, and six adversarial negative controls are independently verified.
</div>

<h2>1. Problem Formulation and Baseline Gap</h2>
<p>
  Let <i>T</i> &gt; 0, <b>T</b><sup>2</sup> = (<b>R</b>/2π<b>Z</b>)<sup>2</sup> with flat Euclidean quotient distance <i>d</i>, and let ‖·‖<sub>op</sub> denote the spectral norm on <b>C</b><sup>2×2</sup>. An admissible drive <i>H</i>(<i>k</i>, <i>t</i>) is a bounded, jointly measurable, <i>T</i>-periodic 2×2 Hermitian matrix function obeying ‖<i>H</i>(<i>k</i>, <i>t</i>)‖<sub>op</sub>/ℏ ≤ Ω and ‖<i>H</i>(<i>k</i>, <i>t</i>) − <i>H</i>(<i>k'</i>, <i>t</i>)‖<sub>op</sub>/ℏ ≤ <i>L</i> <i>d</i>(<i>k</i>, <i>k'</i>) for all <i>k</i>, <i>k'</i> ∈ <b>T</b><sup>2</sup> and a.e. <i>t</i> ∈ [0, <i>T</i>]. Its propagator satisfies <i>i</i>∂<sub><i>t</i></sub><i>U</i>(<i>k</i>, <i>t</i>) = <i>H</i>(<i>k</i>, <i>t</i>)<i>U</i>(<i>k</i>, <i>t</i>)/ℏ with <i>U</i>(<i>k</i>, 0) = <i>I</i>, and every eigenvalue of <i>U</i>(<i>k</i>, <i>T</i>) has angular distance at least γ ∈ (0, π] from −1 (i.e., <i>U</i>(<i>k</i>, <i>T</i>) ∈ 𝒰<sub>γ</sub>). Periodizing via <i>K</i>(<i>k</i>) = <i>i</i> log<sub>−1</sub>(<i>U</i>(<i>k</i>, <i>T</i>))/<i>T</i> and <i>V</i>(<i>k</i>, <i>t</i>) = <i>U</i>(<i>k</i>, <i>t</i>)<i>e</i><sup><i>itK</i>(<i>k</i>)</sup> defines the Rudner degree-three winding number <i>W</i>[<i>V</i>] = (24π<sup>2</sup>)<sup>−1</sup> ∫ tr[(<i>V</i><sup>−1</sup><i>dV</i>)<sup>3</sup>] with orientation (<i>k</i><sub>1</sub>, <i>k</i><sub>2</sub>, <i>t</i>).
</p>
<p>
  Given δ, Δ &gt; 0 and ε ≥ 0, put <i>D</i> := min(Δ, <i>T</i>) and β := 2 arcsin(min{ε, 1}) ∈ [0, π]. Two drives share an ε-record on a finite covering δ-net <i>G</i> and admissible schedule 0 = <i>t</i><sub>0</sub> &lt; … &lt; <i>t</i><sub><i>m</i></sub> = <i>T</i> (max<sub>ℓ</sub>(<i>t</i><sub>ℓ+1</sub> − <i>t</i><sub>ℓ</sub>) ≤ Δ) if there exist arbitrary <i>Y</i>(<i>q</i>, <i>t</i><sub>ℓ</sub>) ∈ <b>C</b><sup>2×2</sup> with ‖<i>U</i><sub><i>a</i></sub>(<i>q</i>, <i>t</i><sub>ℓ</sub>) − <i>Y</i>(<i>q</i>, <i>t</i><sub>ℓ</sub>)‖<sub>op</sub> ≤ ε (<i>a</i> = 1, 2), which is exact-equivalent (via <i>Y</i> = (<i>U</i><sub>1</sub> + <i>U</i><sub>2</sub>)/2) to <i>d</i><sub>ang</sub>(<i>U</i><sub>1</sub>(<i>q</i>, <i>t</i><sub>ℓ</sub>), <i>U</i><sub>2</sub>(<i>q</i>, <i>t</i><sub>ℓ</sub>)) ≤ β, where <i>d</i><sub>ang</sub>(<i>U</i>, <i>W</i>) ∈ [0, π] is the bi-invariant maximum principal eigenangle of <i>U</i><sup>†</sup><i>W</i>.
</p>
<p>
  The proposer's baseline (Issue #727) established an exact threshold only for the <em>static flat-band subclass</em> <i>TH</i>(<i>k</i>)/ℏ = π<i>I</i> + γ <i>n</i>(<i>k</i>)·σ, while for general time-dependent drives it gave only the sufficient conditions Ω<i>T</i> &lt; π + γ or (<i>A</i> &lt; 2γ and <i>A</i> + Ω<i>D</i> &lt; π) with <i>A</i> = β + 2<i>LT</i>δ, leaving no general spatial-Lipschitz triviality threshold, no backward-propagator coupling, and no time-dependent counterexamples beyond static flat bands.
</p>

<h2>2. Main Theorems</h2>

<div class="thm">
  <span class="thm-title">Theorem 1 (Universal Spatial-Lipschitz Triviality).</span>
  For every admissible time-dependent drive <i>H</i>(<i>k</i>, <i>t</i>) on <b>T</b><sup>2</sup> × [0, <i>T</i>] and arbitrarily large Ω, Δ, δ, ε,
  <div class="eq"><i>W</i>[<i>V</i>] = 0 &nbsp;&nbsp;whenever&nbsp;&nbsp; Ω<i>T</i> &lt; π + γ &nbsp;&nbsp;or&nbsp;&nbsp; <i>LT</i> &lt; 2γ/π.</div>
</div>
<p>
  <em>Proof sketch.</em> Compare <i>U</i>(<i>k</i><sub>1</sub>, <i>k</i><sub>2</sub>, <i>t</i>) with the <i>k</i><sub>1</sub>-independent propagator <i>U</i><sub>0</sub>(<i>k</i><sub>1</sub>, <i>k</i><sub>2</sub>, <i>t</i>) := <i>U</i>(0, <i>k</i><sub>2</sub>, <i>t</i>). Because <i>d</i>((<i>k</i><sub>1</sub>, <i>k</i><sub>2</sub>), (0, <i>k</i><sub>2</sub>)) ≤ π, the forward interaction-picture bound gives <i>d</i><sub>ang</sub>(<i>U</i>, <i>U</i><sub>0</sub>) ≤ π<i>Lt</i>. For γ ≤ π/2, <i>LT</i> &lt; 2γ/π directly yields <i>d</i><sub>ang</sub>(<i>U</i>, <i>U</i><sub>0</sub>) ≤ π<i>LT</i> &lt; 2γ ≤ π, keeping the shortest geodesic homotopy continuous and avoiding −1 at <i>t</i> = <i>T</i>. For γ &gt; π/2, every <i>U</i> ∈ 𝒰<sub>γ</sub> lies within π − γ of <i>I</i>, so <i>d</i><sub>ang</sub>(<i>U</i>(<i>k</i>, <i>T</i>), <i>U</i><sub>0</sub>(<i>k</i>, <i>T</i>)) ≤ 2(π − γ) &lt; π and the endpoint geodesic maintains margin ≥ 2γ − π &gt; 0 from −1. Introducing the backward propagator <i>R</i>(<i>k</i>, <i>t</i>) := <i>U</i>(<i>k</i>, <i>t</i>)<i>U</i>(<i>k</i>, <i>T</i>)<sup>−1</sup> (which satisfies <i>i</i>∂<sub><i>t</i></sub><i>R</i> = <i>HR</i>/ℏ, <i>R</i>(<i>k</i>, <i>T</i>) = <i>I</i>, hence <i>d</i><sub>ang</sub>(<i>R</i>, <i>R</i><sub>0</sub>) ≤ π<i>L</i>(<i>T</i> − <i>t</i>)) gives <i>d</i><sub>ang</sub>(<i>U</i>, <i>U</i><sub>0</sub>) ≤ min(π<i>Lt</i>, π<i>L</i>(<i>T</i> − <i>t</i>) + 2(π − γ)) ≤ π<i>LT</i>/2 + (π − γ) &lt; π. In both cases <i>V</i> is homotopic to the <i>k</i><sub>1</sub>-independent loop <i>V</i><sub>0</sub>, which factors through <i>S</i><sup>1</sup> × <i>S</i><sup>1</sup> and has <i>W</i>[<i>V</i><sub>0</sub>] = 0.
</p>

<div class="thm">
  <span class="thm-title">Theorem 2 (Forward–Backward Time–Space Identification Bound).</span>
  Set <i>E</i><sub><i>q</i></sub> := min(β, 2(π − γ)), <i>E</i><sub><i>T</i></sub> := min(β + 2<i>LT</i>δ, 2(π − γ)), and 𝒫 := {(<i>t</i>, <i>u</i>, <i>v</i>) : <i>u</i>, <i>v</i> ≥ 0, <i>u</i> + <i>v</i> ≤ <i>D</i>, <i>u</i> ≤ <i>t</i> ≤ <i>T</i> − <i>v</i>}. Define on 𝒫 the six affine bounds:
  <div class="eq">
    <i>b</i><sub>1</sub> = 2Ω<i>t</i>, &nbsp;&nbsp; <i>b</i><sub>2</sub> = <i>E</i><sub><i>T</i></sub> + 2Ω(<i>T</i> − <i>t</i>), &nbsp;&nbsp; <i>b</i><sub>3</sub> = β + 2<i>Lt</i>δ + 2(Ω − <i>L</i>δ)<i>u</i>, &nbsp;&nbsp; <i>b</i><sub>4</sub>* = β + 2<i>Lt</i>δ + 2Ω<i>v</i>,<br>
    <i>b</i><sub>5</sub>* = β + <i>E</i><sub><i>q</i></sub> + <i>E</i><sub><i>T</i></sub> + 2<i>L</i>(<i>T</i> − <i>t</i>)δ + 2Ω<i>u</i>, &nbsp;&nbsp; <i>b</i><sub>6</sub> = β + <i>E</i><sub><i>q</i></sub> + <i>E</i><sub><i>T</i></sub> + 2<i>L</i>(<i>T</i> − <i>t</i>)δ + 2(Ω − <i>L</i>δ)<i>v</i>.
  </div>
  Then universal identification holds whenever <i>E</i><sub><i>T</i></sub> &lt; 2γ and <i>M</i><sub>FB</sub>* := max<sub>𝒫</sub> min{<i>b</i><sub>1</sub>, <i>b</i><sub>2</sub>, <i>b</i><sub>3</sub>, <i>b</i><sub>4</sub>*, <i>b</i><sub>5</sub>*, <i>b</i><sub>6</sub>} &lt; π. In particular, identification holds under the elementary dual-certified closed-form criterion: (γ &gt; π/2 or β + 2<i>LT</i>δ &lt; 2γ) and min(<i>C</i><sub>1</sub>, <i>C</i><sub>2</sub>, <i>C</i><sub>3</sub>) &lt; π, where
  <div class="eq">
    <i>C</i><sub>1</sub> = Ω<i>T</i> + <i>E</i><sub><i>T</i></sub>/2, &nbsp;&nbsp; <i>C</i><sub>2</sub> = β + 2<i>LT</i>δ + [2(Ω − <i>L</i>δ)<sub>+</sub><sup>2</sup> / (2Ω − min(Ω, <i>L</i>δ))]<i>D</i>, &nbsp;&nbsp; <i>C</i><sub>3</sub> = β + <i>LT</i>δ + (<i>E</i><sub><i>q</i></sub> + <i>E</i><sub><i>T</i></sub>)/2 + (Ω − <i>L</i>δ)<sub>+</sub><i>D</i>.
  </div>
</div>
<p>
  <em>Key mechanism.</em> Two structural refinements drive Theorem 2: (i) in <i>b</i><sub>4</sub>* and <i>b</i><sub>5</sub>*, comparing <i>k</i> to <i>q</i> at time <i>t</i> <em>before</em> moving to the farther sample time removes +2<i>L</i>δ<i>v</i> and +2<i>L</i>δ<i>u</i>, yielding the perfect-square time-step reduction in <i>C</i><sub>2</sub> (and eliminating the Ω<i>D</i> penalty whenever <i>L</i>δ ≥ Ω); (ii) routing through the backward propagator <i>R</i><sub><i>a</i></sub>(<i>k</i>, <i>t</i>) yields <i>b</i><sub>6</sub>, whose average ½(<i>b</i><sub>3</sub> + <i>b</i><sub>6</sub>) cancels <i>t</i> identically and produces <i>C</i><sub>3</sub>, halving the spatial term from 2<i>LT</i>δ to <i>LT</i>δ at γ = π.
</p>

<div class="thm">
  <span class="thm-title">Theorem 3 (Time-Dependent Pulsed Ambiguity Families).</span>
  Assume Ω<i>T</i> ≥ π + γ and set ω<sub>max</sub>(ℓ) := min(Ω, <i>L</i>/ℓ). Explicit admissible time-dependent drives (<i>H</i><sub>1</sub>, <i>H</i><sub>2</sub>) with <i>W</i><sub>1</sub> = 0, <i>W</i><sub>2</sub> = 1, exact gap γ, finite covering δ-net <i>G</i>, and admissible schedule {<i>t</i><sub><i>j</i></sub>} share a common ε-record in each regime:
  <ul>
    <li><b>Family 2 (4-segment pulsed drive, all γ ∈ (0, π]):</b> for any ℓ ≥ 1 with ω<sub>max</sub>(ℓ)(<i>T</i> − γ/Ω) ≥ π and ε ≥ cos(min(π, ω<sub>max</sub>(ℓ)<i>D</i>)/2) cos(min(ℓδ, π/2)).</li>
    <li><b>Family 3 (concentrated flat-band drive, γ ∈ (π/2, π]):</b> for any ℓ ≥ 1 with <i>LT</i> ≥ ℓγ and ε ≥ max{sin γ, cos(min(π, ω<sub>max</sub>(ℓ)<i>D</i>)/2)} cos(min(ℓδ, π/2)).</li>
    <li><b>Family 1 (static flat-band, proposer):</b> for ℓ = <i>LT</i>/γ ≥ 1 and ε ≥ <i>s</i><sub>*</sub> cos(min(ℓδ, π/2)).</li>
  </ul>
</div>
<p>
  In Family 2, <i>H</i><sub><i>a</i></sub>/ℏ = ω(<i>t</i>) <i>n</i><sub><i>a</i></sub>(<i>k</i>)·σ runs over [0, <i>T</i> − γ/Ω) with total angle π (concentrated at speed ω<sub>max</sub> across the unsampled gap [<i>t</i><sub><i>a</i></sub>, <i>t</i><sub><i>b</i></sub>] of width ≤ <i>D</i> so <i>U</i><sub>1</sub>(<i>k</i>, <i>t</i><sub><i>c</i></sub>) = <i>U</i><sub>2</sub>(<i>k</i>, <i>t</i><sub><i>c</i></sub>) = −<i>I</i> identically), followed by the <i>k</i>-independent scalar pulse Ω<i>I</i> on [<i>T</i> − γ/Ω, <i>T</i>) to open the exact gap γ with zero endpoint discrepancy. In Family 3, the commuting scalar term <i>h</i><sub>0</sub>(<i>t</i>)<i>I</i> fills the unused budget Ω − ω<sub>max</sub> inside [<i>t</i><sub><i>a</i></sub>, <i>t</i><sub><i>b</i></sub>] while canceling identically in <i>U</i><sub>1</sub> − <i>U</i><sub>2</sub>, requiring only <i>LT</i> ≥ ℓγ even when <i>L</i> &lt; Ω.
</p>

<div class="thm">
  <span class="thm-title">Theorem 4 (Exact Zero-Radius Threshold for All <i>L</i> ≥ Ω).</span>
  Fix (Ω, <i>T</i>, <i>L</i>, Δ, ε, γ) with <i>L</i> ≥ Ω ≥ 0. (1) If Ω<i>T</i> &lt; π + γ or (β &lt; 2γ and β + Ω<i>D</i> &lt; π), there exists an explicit δ<sub>0</sub> &gt; 0 such that universal identification holds for every δ ∈ (0, δ<sub>0</sub>]. (2) Conversely, if Ω<i>T</i> ≥ π + γ and (β ≥ 2γ or β + Ω<i>D</i> ≥ π), then for <em>every</em> δ &gt; 0 universal identification fails via Family 1 (when β ≥ 2γ) or Family 2 at ℓ = 1 (when β + Ω<i>D</i> ≥ π).
</div>

<div class="fig">
  <img src="file://__FIG1__" alt="Phase Diagrams">
  <div class="caption"><strong>Figure 1.</strong> (a) Exact δ → 0<sup>+</sup> phase diagram for γ = π/3, <i>L</i> ≥ Ω, Ω<i>T</i> ≥ π + γ (Theorem 4): Family 2 closes the entire slanted boundary β + Ω<i>D</i> = π down to ε = 0 (witness C2), where static flat bands fail. (b) Finite-δ slice at γ = 3π/4, Ω = <i>L</i> = 6, <i>T</i> = 1, <i>D</i> = 0.4: Theorem 2 strictly expands the certified identification region while Family 2 cuts the ambiguity noise threshold at δ = 0.1 from 0.891 to 0.3605 (−59.5%, witness C3).</div>
</div>

<div class="fig">
  <img src="file://__FIG2__" alt="Lipschitz Triviality and Spatial Product">
  <div class="caption"><strong>Figure 2.</strong> (a) Universal spatial-Lipschitz triviality region <i>LT</i> &lt; 2γ/π (Theorem 1), valid for arbitrarily large Ω, Δ, δ, ε. (b) Zero-noise continuous-time limit (ε = 0, Δ → 0<sup>+</sup>): Theorem 2 lifts the recoverable product <i>LT</i>δ from min(γ, π/2) to γ across all γ ∈ (0, π], doubling the recoverable radius at γ = π (witness I1).</div>
</div>

<h2>3. Verification Summary and Concrete Witnesses</h2>
<p>
  Every theorem and construction is verified by two independent scripts: (1) <code>verify_proof.py</code> (zero external dependencies, run under <code>python3 -I</code>), which solves the exact primal and dual LP of Theorem 2 with rigorous conservative residual accounting, checks strict containment over a 4,800-point grid (+514 newly certified points, +24.8% expansion, zero containment violations), verifies all 6 explicit counterexample witnesses C1–C6 and 60 Theorem 4 boundary slices (max gap 5.0 × 10<sup>−15</sup> at δ = 10<sup>−7</sup>), and rejects 6/6 adversarial negative controls; and (2) <code>crosscheck_winding.py</code> (independent NumPy RK4 ODE integrator, never calling closed-form matrix exponentials), which agrees with the exact propagators to 2.44 × 10<sup>−11</sup>, confirms exact spherical-triangle texture degrees 0.000000000000 and −1.000000000000, directly evaluates the 3D lattice Rudner winding (<i>W</i><sub>1</sub> = 0, <i>W</i><sub>2</sub> = 1), and numerically audits the covering radius of the explicit finite nets <i>G</i>.
</p>

<table>
  <thead>
    <tr>
      <th>Witness</th>
      <th>Type / Family</th>
      <th>Parameters (<i>T</i> = 1)</th>
      <th class="num">Proposer</th>
      <th class="num">Ours</th>
      <th>Verified Outcome</th>
    </tr>
  </thead>
  <tbody>
    <tr><td><code>I1</code></td><td>Identification (Thm 2 <i>C</i><sub>3</sub>)</td><td>Ω=7, <i>L</i>=6, Δ=0.01, δ=0.5, ε=0, γ=π</td><td class="num">FAIL (6.07 ≥ π)</td><td class="num"><b>3.040 &lt; π</b></td><td>IDENTIFIED (2× δ gain)</td></tr>
    <tr><td><code>I2</code></td><td>Identification (Thm 2 <i>C</i><sub>3</sub>)</td><td>Ω=6, <i>L</i>=4, Δ=0.15, δ=0.35, ε=0.05, γ=3π/4</td><td class="num">FAIL (3.80 ≥ π)</td><td class="num"><b>3.025 &lt; π</b></td><td>IDENTIFIED</td></tr>
    <tr><td><code>I3</code></td><td>Triviality (Thm 1)</td><td>Ω=100, <i>L</i>=1.9, Δ=1, δ=3, ε=1, γ=π</td><td class="num">FAIL (100 ≥ 2π)</td><td class="num"><b>1.90 &lt; 2.00</b></td><td><i>W</i> = 0 unconditionally</td></tr>
    <tr><td><code>I5</code></td><td>Identification (Thm 2 <i>C</i><sub>2</sub>)</td><td>Ω=6, <i>L</i>=3, Δ=0.15, δ=0.4, ε=0, γ=π/2</td><td class="num">FAIL (3.30 ≥ π)</td><td class="num"><b>3.040 &lt; π</b></td><td>IDENTIFIED (reordered Δ)</td></tr>
    <tr><td><code>C1</code></td><td>Counterex. (Family 2)</td><td>Ω=<i>L</i>=4, Δ=π/6, δ=10<sup>−3</sup>, γ=π/4</td><td class="num">static ε ≥ 0.707</td><td class="num"><b>ε = 0.500000</b></td><td><i>W</i><sub>1</sub>=0, <i>W</i><sub>2</sub>=1 (RK4 ✓)</td></tr>
    <tr><td><code>C2</code></td><td>Counterex. (Family 2)</td><td>Ω=<i>L</i>=5, Δ=π/5, δ=10<sup>−4</sup>, γ=π/3</td><td class="num">static ε ≥ 0.866</td><td class="num"><b>ε = 0.000000</b></td><td>Zero-noise time-blind ✓</td></tr>
    <tr><td><code>C3</code></td><td>Counterex. (Family 2)</td><td>Ω=<i>L</i>=6, Δ=0.4, δ=0.1, γ=3π/4</td><td class="num">static ε ≥ 0.891</td><td class="num"><b>ε = 0.360547</b></td><td>−59.5% noise threshold ✓</td></tr>
    <tr><td><code>C4</code></td><td>Counterex. (Family 3)</td><td>Ω=6, <i>L</i>=4 &lt; Ω, Δ=0.4, δ=0.2, γ=3π/4</td><td class="num">static ε ≥ 0.873</td><td class="num"><b>ε = 0.693012</b></td><td>Sub-Ω regime, |<i>G</i>|=2031 ✓</td></tr>
    <tr><td><code>C5</code></td><td>Counterex. (Family 2)</td><td>Ω=<i>L</i>=3π/2, Δ=2/3, δ=10<sup>−4</sup>, γ=π/2</td><td class="num">static ε ≥ 1.000</td><td class="num"><b>ε = 0.000000</b></td><td>Exact Ω<i>T</i>=π+γ &amp; Ω<i>D</i>=π ✓</td></tr>
    <tr><td><code>C6</code></td><td>Counterex. (Family 2)</td><td>Ω=10, <i>L</i>=20, Δ=0.05, δ=0.4, γ=π/2</td><td class="num">—</td><td class="num"><b>ε = 0.000000</b></td><td>Momentum-blind, |<i>G</i>|=535 ✓</td></tr>
  </tbody>
</table>

<h2>4. Scope and Remaining Open Questions</h2>
<p>
  This submission resolves the full time–noise–gap boundary of <code>PC-90037</code> in the spatial-resolution limit δ → 0<sup>+</sup> for all <i>L</i> ≥ Ω (Theorem 4) and strictly narrows the general finite-δ and sub-Ω gaps from both sides (Theorems 1–3). Two focused sub-regimes remain open for a complete 6-parameter sharp characterization: (i) the exact finite-δ factor between Theorem 2 (<i>LT</i>δ &lt; γ at ε = 0, Δ → 0<sup>+</sup>) and Theorem 3 (<i>LT</i>δ ≥ (π/2)γ), and (ii) the Lipschitz-limited regime <i>L</i> &lt; Ω, including the narrow band <i>LT</i> ∈ [2γ/π, γ) between Theorem 1 and non-trivial textures.
</p>

<h2>References</h2>
<ul>
  <li>J. Hollenbeck, <em>Sharp joint time and momentum sampling threshold for Floquet winding</em>, OpenRSI Physics Commons Issue #727 (<code>PC-90037</code>) and pinned materials <code>JHollenb/physics-commons-results@034ad7f0</code> (2026).</li>
  <li>M. S. Rudner, N. H. Lindner, E. Berg, and M. Levin, <em>Anomalous edge states and the bulk-edge correspondence for periodically-driven two-dimensional systems</em>, Phys. Rev. X 3, 031005 (2013), arXiv:1212.3324.</li>
  <li>J. T. Cole, C. Jörg, T. A. Loring, and A. Cerjan, <em>Time-resolved topology of aperiodically driven systems</em>, arXiv:2609.19348 (2026).</li>
</ul>

</body>
</html>
"""

html_path = os.path.join(BASE, "paper.html")
pdf_path = os.path.join(BASE, "paper.pdf")
with open(html_path, "w") as f:
    f.write(HTML.replace("__FIG1__", FIG1).replace("__FIG2__", FIG2))
weasyprint.HTML(html_path, base_url=BASE).write_pdf(pdf_path)
os.remove(html_path)
print("Rendered", pdf_path)
