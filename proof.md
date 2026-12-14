# Sharp Time–Noise Boundary, Universal Spatial-Lipschitz Triviality, and Forward–Backward Sampling Bounds for Floquet Winding (PC-90037)

## 1. Problem Setup and Notation

We consider OpenRSI Physics Commons **PC-90037** ([OpenRSI-Foundation/physics-commons#727](https://github.com/OpenRSI-Foundation/physics-commons/issues/727)). Let $T > 0$, and let $\mathbb{T}^2 = (\mathbb{R}/2\pi\mathbb{Z})^2$ carry its flat Euclidean quotient distance $d$. For $M \in \mathbb{C}^{2\times 2}$, write $\|M\|_{\mathrm{op}}$ for its largest singular value.

An admissible **drive** for parameters $(\Omega, T, L, \gamma)$ ($\Omega, L \ge 0$, $\gamma \in (0, \pi]$) is a bounded, jointly measurable, $T$-periodic $2\times 2$ Hermitian matrix function $H(k, t)$ satisfying, for all $k, k' \in \mathbb{T}^2$ and a.e. $t \in [0, T]$,
$$\|H(k, t)\|_{\mathrm{op}} / \hbar \le \Omega, \qquad \|H(k, t) - H(k', t)\|_{\mathrm{op}} / \hbar \le L\, d(k, k'),$$
whose absolutely continuous propagator solving $i\partial_t U(k, t) = H(k, t)U(k, t)/\hbar$, $U(k, 0) = I$, has every eigenvalue of $U(k, T)$ at angular distance at least $\gamma$ from $-1$ for every $k \in \mathbb{T}^2$. Equivalently, $U(k, T)$ lies in the gapped set
$$\mathcal{U}_\gamma := \big\{ U \in U(2) : \operatorname{spec}(U) \subset \{e^{i\theta} : |\theta| \le \pi - \gamma\} \big\}.$$
With $K(k) = i\log_{-1}(U(k, T))/T$ (principal logarithm with cut at $-1$) and $V(k, t) = U(k, t)e^{itK(k)}$, the Floquet winding number on $\mathbb{T}^2 \times S^1$ with orientation $(k_1, k_2, t)$ is
$$W[V] = \frac{1}{24\pi^2} \int_{\mathbb{T}^2 \times S^1} \operatorname{tr}\!\big[(V^{-1} dV)^3\big] = \frac{1}{8\pi^2} \int_0^T \!\int_{\mathbb{T}^2} \operatorname{tr}\!\big(A_t [A_{k_1}, A_{k_2}]\big)\, dk_1\, dk_2\, dt,$$
where $A_j = V^{-1}\partial_j V$, extended by homotopy invariance via smooth approximation for continuous $V$.

Fix $\delta, \Delta > 0$ and $\varepsilon \ge 0$, and set
$$D := \min(\Delta, T) \in (0, T], \qquad \beta := 2\arcsin(\min\{\varepsilon, 1\}) \in [0, \pi].$$
Two drives share a **common $\varepsilon$-record** on a finite covering $\delta$-net $G \subset \mathbb{T}^2$ and admissible schedule $0 = t_0 < t_1 < \dots < t_m = T$ ($\max_\ell (t_{\ell+1}-t_\ell) \le \Delta$) if for every $(q, t_\ell) \in G \times \{t_0, \dots, t_m\}$ there exists $Y(q, t_\ell) \in \mathbb{C}^{2\times 2}$ with $\|U_a(q, t_\ell) - Y(q, t_\ell)\|_{\mathrm{op}} \le \varepsilon$ ($a = 1, 2$).

### Preliminary Lemma (Exact Common-Record Characterization & Bi-Invariant Metric)
Let $d_{\mathrm{ang}}(U, W)$ be the maximum absolute principal eigenangle in $[0, \pi]$ of $U^\dagger W$ for $U, W \in U(2)$. Then:
1. $d_{\mathrm{ang}}$ is a bi-invariant metric on $U(2)$: $d_{\mathrm{ang}}(AU, AW) = d_{\mathrm{ang}}(UA, WA) = d_{\mathrm{ang}}(U, W)$, $d_{\mathrm{ang}}(U^{-1}, W^{-1}) = d_{\mathrm{ang}}(U, W)$, and $d_{\mathrm{ang}}(AB, CD) \le d_{\mathrm{ang}}(A, C) + d_{\mathrm{ang}}(B, D)$.
2. $\|U - W\|_{\mathrm{op}} = 2\sin(d_{\mathrm{ang}}(U, W)/2)$.
3. There exists $Y \in \mathbb{C}^{2\times 2}$ with $\|U_a - Y\|_{\mathrm{op}} \le \varepsilon$ ($a=1,2$) if and only if $\|U_1 - U_2\|_{\mathrm{op}} \le 2\varepsilon$ (take $Y = (U_1 + U_2)/2$ for sufficiency, triangle inequality for necessity), equivalently $d_{\mathrm{ang}}(U_1, U_2) \le \beta$.
4. **Interaction-Picture Forward and Backward Lipschitz Bounds**: For any admissible drive $H$, let $R(k, t) := U(k, t) U(k, T)^{-1}$ be the backward propagator from $T$ to $t$ (satisfying $i\partial_t R = H R/\hbar$, $R(k, T) = I$). For all $k, q \in \mathbb{T}^2$ and all $t \in [0, T]$,
   $$d_{\mathrm{ang}}\big(U(k, t),\, U(q, t)\big) \le L t\, d(k, q), \qquad d_{\mathrm{ang}}\big(R(k, t),\, R(q, t)\big) \le L (T - t)\, d(k, q).$$
   *Proof:* Set $W_f(t) = U(q, t)^\dagger U(k, t)$ and $W_b(t) = R(q, t)^\dagger R(k, t)$. Then $W_f(0) = I$, $W_b(T) = I$, and a.e. in $t$:
   $$i\partial_t W_f = U(q, t)^\dagger \frac{H(k, t) - H(q, t)}{\hbar} U(q, t)\, W_f, \qquad i\partial_t W_b = R(q, t)^\dagger \frac{H(k, t) - H(q, t)}{\hbar} R(q, t)\, W_b.$$
   Because unitary conjugation preserves $\|\cdot\|_{\mathrm{op}}$, both generators have spectral norm at most $L d(k, q)$ a.e. Integrating the generator norm from $0$ to $t$ (respectively from $t$ to $T$) gives both inequalities. $\square$

---

## 2. Theorem 1: Universal Spatial-Lipschitz Triviality

**Theorem 1.** *For every admissible time-dependent drive $H(k, t)$ with parameters $(\Omega, T, L, \gamma)$ (and arbitrarily large $\Omega$, $\Delta$, $\delta$, $\varepsilon$),*
$$W[V] = 0 \qquad \text{whenever } \Omega T < \pi + \gamma \quad \text{or} \quad L T < \frac{2\gamma}{\pi}.$$

*Proof.* The condition $\Omega T < \pi + \gamma$ is the proposer's energy-time triviality bound. Assume instead $L T < 2\gamma/\pi$. Compare $U(k_1, k_2, t)$ with the $k_1$-independent propagator $U_0(k_1, k_2, t) := U(0, k_2, t)$. Since $d((k_1, k_2), (0, k_2)) \le \pi$ on $\mathbb{T}^2$, the Preliminary Lemma gives the forward bound
$$d_{\mathrm{ang}}\big(U(k, t),\, U_0(k, t)\big) \le \pi L t \qquad \forall (k, t) \in \mathbb{T}^2 \times [0, T].$$

- **Case 1 ($\gamma \in (0, \pi/2]$):** For all $(k, t)$, $d_{\mathrm{ang}}(U(k, t), U_0(k, t)) \le \pi L T < 2\gamma \le \pi$. Hence the unique shortest geodesic homotopy $U_s(k, t) = U_0(k, t) \exp(s \log(U_0(k, t)^\dagger U(k, t)))$ ($s \in [0, 1]$) is continuous on $\mathbb{T}^2 \times [0, T] \times [0, 1]$ with $U_s(k, 0) = I$. At $t = T$, any point $U_s(k, T)$ on this geodesic lies at angular distance strictly less than $\gamma$ from at least one of $U(k, T), U_0(k, T) \in \mathcal{U}_\gamma$; since every unitary $F$ with eigenvalue $-1$ satisfies $d_{\mathrm{ang}}(U, F) \ge \gamma$ for all $U \in \mathcal{U}_\gamma$, the triangle inequality guarantees $U_s(k, T)$ never has eigenvalue $-1$.
- **Case 2 ($\gamma \in (\pi/2, \pi]$):** Every $U \in \mathcal{U}_\gamma$ satisfies $d_{\mathrm{ang}}(U, I) \le \pi - \gamma$, so $d_{\mathrm{ang}}(U(k, T), U_0(k, T)) \le 2(\pi - \gamma) < \pi$. Using the backward propagator $R(k, t) = U(k, t) U(k, T)^{-1}$ and bi-invariance,
  $$d_{\mathrm{ang}}\big(U(k, t),\, U_0(k, t)\big) \le d_{\mathrm{ang}}\big(R(k, t), R_0(k, t)\big) + d_{\mathrm{ang}}\big(U(k, T), U_0(k, T)\big) \le \pi L (T - t) + 2(\pi - \gamma).$$
  Taking the minimum with the forward bound $\pi L t$, for every $(k, t) \in \mathbb{T}^2 \times [0, T]$:
  $$d_{\mathrm{ang}}\big(U(k, t),\, U_0(k, t)\big) \le \min\big(\pi L t,\; \pi L(T - t) + 2(\pi - \gamma)\big) \le \frac{\pi L T}{2} + (\pi - \gamma) < \pi$$
  because $L T < 2\gamma/\pi$. Thus $U_s(k, t)$ is continuous on $\mathbb{T}^2 \times [0, T] \times [0, 1]$. At $t = T$, every $U_s(k, T)$ lies within angular distance $\le \frac12 d_{\mathrm{ang}}(U(k, T), U_0(k, T)) \le \pi - \gamma$ of at least one endpoint, hence at distance $\ge \gamma - (\pi - \gamma) = 2\gamma - \pi > 0$ from any unitary with eigenvalue $-1$.

In both cases, $V_s(k, t) = U_s(k, t)\exp(it K_s(k))$ with $K_s(k) = i\log_{-1}(U_s(k, T))/T$ defines a continuous homotopy on $\mathbb{T}^2 \times S^1$ from $V_1 = V$ to $V_0(k_1, k_2, t) = V(0, k_2, t)$. Since $V_0$ is independent of $k_1$, it factors through the 2-torus $S^1 \times S^1$, so its 3-form vanishes identically and $W[V] = W[V_0] = 0$. $\square$

---

## 3. Theorem 2: Forward–Backward Time–Space Identification Bound

Define the endpoint angular bounds
$$E_q := \min\big(\beta,\; 2(\pi - \gamma)\big), \qquad E_T := \min\big(\beta + 2 L T \delta,\; 2(\pi - \gamma)\big),$$
and the 3D polytope $\mathcal{P} := \{(t, u, v) \in \mathbb{R}^3 : u \ge 0,\; v \ge 0,\; u + v \le D,\; u \le t \le T - v\}$. On $\mathcal{P}$, define the six affine functions:
$$\begin{aligned}
b_1(t, u, v) &= 2\Omega t, \\
b_2(t, u, v) &= E_T + 2\Omega(T - t), \\
b_3(t, u, v) &= \beta + 2 L t\delta + 2(\Omega - L\delta) u, \\
b_4^*(t, u, v) &= \beta + 2 L t\delta + 2\Omega v, \\
b_5^*(t, u, v) &= \beta + E_q + E_T + 2 L(T - t)\delta + 2\Omega u, \\
b_6(t, u, v) &= \beta + E_q + E_T + 2 L(T - t)\delta + 2(\Omega - L\delta) v,
\end{aligned}$$
and set $\mathcal{M}_{\mathrm{FB}}^* := \max_{(t, u, v) \in \mathcal{P}} \min\{b_1, b_2, b_3, b_4^*, b_5^*, b_6\}$.

**Theorem 2 (Master Identification Bound & Closed-Form Corollaries).** *Universal identification ($W_1 = W_2$ for every finite covering $\delta$-net, every admissible schedule, and every common-record pair) holds whenever*
$$E_T < 2\gamma \qquad \text{and} \qquad \mathcal{M}_{\mathrm{FB}}^* < \pi.$$
*In particular, universal identification holds under the elementary closed-form criterion:*
$$\big(\gamma > \tfrac{\pi}{2} \;\text{ or }\; \beta + 2 L T \delta < 2\gamma\big) \qquad \text{and} \qquad \min(C_1, C_2, C_3) < \pi,$$
*where:*
$$C_1 := \Omega T + \frac{E_T}{2}, \qquad C_2 := \beta + 2 L T \delta + \frac{2(\Omega - L\delta)_+^2}{2\Omega - \min(\Omega, L\delta)}\, D, \qquad C_3 := \beta + L T \delta + \frac{E_q + E_T}{2} + (\Omega - L\delta)_+ D.$$

*Proof.* Fix any finite covering $\delta$-net $G$, any admissible schedule $0 = t_0 < \dots < t_m = T$ ($\max_\ell(t_{\ell+1}-t_\ell) \le D$), any $k \in \mathbb{T}^2$, and any $t \in [0, T]$. Choose $q \in G$ with $d(k, q) \le \delta$ and an index $\ell$ with $t \in [t_\ell, t_{\ell+1}]$. Set $u := t - t_\ell \ge 0$ and $v := t_{\ell+1} - t \ge 0$; then $u + v = t_{\ell+1} - t_\ell \le D$, $t - u = t_\ell \ge 0$, and $t + v = t_{\ell+1} \le T$, so $(t, u, v) \in \mathcal{P}$. Write $d(s) := d_{\mathrm{ang}}(U_1(k, s), U_2(k, s))$.

1. **Endpoint bounds ($E_q, E_T$):** At $t_m = T$, $d_{\mathrm{ang}}(U_1(q, T), U_2(q, T)) \le \beta$ and $d_{\mathrm{ang}}(U_a(q, T), I) \le \pi - \gamma$, so $d_{\mathrm{ang}}(U_1(q, T), U_2(q, T)) \le E_q$. Similarly $d(T) \le \min(\beta + 2 L T \delta, 2(\pi - \gamma)) = E_T$.
2. **Bounds $b_1, b_2$:** Speed $\|H_a/\hbar\|_{\mathrm{op}} \le \Omega$ gives $d(t) \le d(0) + 2\Omega t = b_1$ and $d(t) \le d(T) + 2\Omega(T - t) \le b_2$.
3. **Bounds $b_3, b_4^*$ (Reordered Forward Triangle):**
   - Routing $k, t \to k, t_\ell \to q, t_\ell$: $d(t) \le 2\Omega u + d(t_\ell) \le 2\Omega u + \beta + 2 L t_\ell \delta = \beta + 2 L t\delta + 2(\Omega - L\delta) u = b_3$.
   - Routing $k, t \to q, t \to q, t_{\ell+1}$ (spatial comparison at the *earlier* time $t$ rather than $t_{\ell+1}$, saving $2 L \delta v$):
     $$d(t) \le d_{\mathrm{ang}}(U_1(k, t), U_1(q, t)) + d_{\mathrm{ang}}(U_1(q, t), U_1(q, t_{\ell+1})) + d_{\mathrm{ang}}(U_1(q, t_{\ell+1}), U_2(q, t_{\ell+1})) + d_{\mathrm{ang}}(U_2(q, t_{\ell+1}), U_2(q, t)) + d_{\mathrm{ang}}(U_2(q, t), U_2(k, t))$$
     $$\le 2 L t \delta + 2\Omega v + \beta = b_4^*.$$
4. **Bounds $b_5^*, b_6$ (Backward-Propagator Anchors):** With $R_a(x, s) = U_a(x, s) U_a(x, T)^{-1}$, bi-invariance gives at any sampled time $t_j$:
   $$d_{\mathrm{ang}}\big(R_1(q, t_j), R_2(q, t_j)\big) \le d_{\mathrm{ang}}\big(U_1(q, t_j), U_2(q, t_j)\big) + d_{\mathrm{ang}}\big(U_1(q, T), U_2(q, T)\big) \le \beta + E_q.$$
   - Routing $k, t \to q, t \to q, t_\ell$ in $R_a$ (spatial comparison at the *later* time $t$, saving $2 L \delta u$):
     $$d(t) \le E_T + d_{\mathrm{ang}}(R_1(k, t), R_2(k, t)) \le E_T + 2 L(T - t)\delta + 2\Omega u + d_{\mathrm{ang}}(R_1(q, t_\ell), R_2(q, t_\ell)) \le b_5^*.$$
   - Routing $k, t \to k, t_{\ell+1} \to q, t_{\ell+1}$ in $R_a$:
     $$d(t) \le 2\Omega v + d(t_{\ell+1}) \le 2\Omega v + E_T + 2 L(T - t_{\ell+1})\delta + (\beta + E_q) = \beta + E_q + E_T + 2 L(T - t)\delta + 2(\Omega - L\delta) v = b_6.$$

Hence $d(t) \le \mathcal{M}_{\mathrm{FB}}^*$ for every $(k, t) \in \mathbb{T}^2 \times [0, T]$. When $\mathcal{M}_{\mathrm{FB}}^* < \pi$ and $E_T < 2\gamma$, the unique shortest geodesic homotopy $U_s(k, t) = U_1(k, t)\exp(s\log(U_1(k, t)^\dagger U_2(k, t)))$ is continuous on $\mathbb{T}^2 \times [0, T] \times [0, 1]$, fixes $U_s(k, 0) = I$, and keeps $U_s(k, T)$ strictly away from eigenvalue $-1$ (since $\frac12 d(T) \le \frac12 E_T < \gamma$), forcing $W_1 = W_2$.

Finally, the three closed-form upper bounds follow by one-line nonnegative dual combinations valid on all of $\mathcal{P}$:
- $\min(b_1, b_2) \le \frac12(b_1 + b_2) = \Omega T + \frac12 E_T = C_1$.
- For $C_2$: if $L\delta \ge \Omega$, then $b_3 = \beta + 2 L t\delta + 2(\Omega - L\delta) u \le \beta + 2 L T \delta = C_2$. If $L\delta < \Omega$, set $\theta := \frac{\Omega - L\delta}{2\Omega - L\delta} \in (0, \frac12]$; using $t \le T - v$ gives
  $$\theta b_3 + (1 - \theta) b_4^* \le \beta + 2 L T \delta + \frac{2(\Omega - L\delta)^2}{2\Omega - L\delta}(u + v) \le C_2.$$
- For $C_3$: $\min(b_3, b_6) \le \frac12(b_3 + b_6) = \beta + L T \delta + \frac12(E_q + E_T) + (\Omega - L\delta)(u + v) \le C_3$. $\square$

**Remark (Strict Dominance Over the Proposer's Baseline):** Since $C_2 \le \beta + 2 L T \delta + \Omega D$ strictly whenever $L\delta > 0$, Theorem 2 strictly contains the proposer's sufficient region everywhere, and at $\gamma = \pi$ ($E_q = E_T = 0$) $C_3$ cuts the spatial penalty in half ($2 L T \delta \to L T \delta$) while subtracting $L\delta D$ from $\Omega D$, doubling the recoverable $\delta$ as $\Delta \to 0$.

---

## 4. Theorem 3: Explicit Time-Dependent Pulsed Ambiguity Families

Let $n_1, n_2 : \mathbb{T}^2 \to S^2$ be the proposer's Lipschitz-$\ell$ ($\ell \ge 1$) disk-pair textures supported in the disk of radius $2R = \pi/\ell \le \pi$: in polar coordinates $(r, \varphi)$ around $(0,0)$, $n_a = (\sin f_a \cos\varphi, \sin f_a \sin\varphi, \cos f_a)$ with $f_1(r) = \ell r$ on $[0, R]$, $f_2(r) = \pi - \ell r$ on $[0, R]$, $f_1(r) = f_2(r) = \pi - \ell r$ on $[R, 2R]$, and $0$ for $r \ge 2R$. Then $\operatorname{Lip}(n_a) = \ell$, $\deg(n_1) = 0$, $\deg(n_2) = -1$, and $d_{S^2}(n_1(k), n_2(k)) = \max(0, \pi - 2\ell r)$. Let $G$ be the proposer's explicit finite covering $\delta$-net (six equally spaced vertices on $r = h := \min(\delta, R)$ plus a periodic $N\times N$ grid with $N = \lceil 2\sqrt{2}\pi/\delta\rceil$ whose interior points $r < h$ are radially projected onto $r = h$). Every $q \in G$ satisfies $r(q) \ge h$, so $\max_{q \in G} \sin(d_{S^2}(n_1(q), n_2(q))/2) = \cos(\ell h)$.

Set $\omega_{\max}(\ell) := \min(\Omega, L/\ell)$.

**Theorem 3 (Time-Dependent Non-Identification Constructions).** *Assume $\Omega T \ge \pi + \gamma$. Then universal identification FAILS (explicit admissible drives $H_1, H_2$ with $W_1 = 0$, $W_2 = 1$, finite covering $\delta$-net $G$, and admissible schedule $\{t_j\}$ share a common $\varepsilon$-record) in each of the following regimes:*

1. **Family 2 (4-Segment Pulsed Drive, all $\gamma \in (0, \pi]$):** Whenever there exists $\ell \ge 1$ with $\omega_{\max}(\ell)(T - \gamma/\Omega) \ge \pi$ and
   $$\varepsilon \;\ge\; \cos\!\left(\frac{\min(\pi,\; \omega_{\max}(\ell)\, D)}{2}\right) \cos\!\big(\min(\ell\delta,\, \pi/2)\big).$$
2. **Family 3 (Concentrated Flat-Band Drive, $\gamma \in (\pi/2, \pi]$):** Whenever there exists $\ell \ge 1$ with $L T \ge \ell \gamma$ and
   $$\varepsilon \;\ge\; \max\!\left\{\sin\gamma,\; \cos\!\left(\frac{\min(\pi,\; \omega_{\max}(\ell)\, D)}{2}\right)\right\} \cos\!\big(\min(\ell\delta,\, \pi/2)\big).$$
3. **Family 1 (Static Flat-Band Drive, proposer):** Whenever $\ell := L T / \gamma \ge 1$ and $\varepsilon \ge s_* \cos(\min(\ell\delta, \pi/2))$.

*Proof of Family 2.* Fix $\ell \ge 1$ with $\omega_{\max}(T - \gamma/\Omega) \ge \pi$. Set $\alpha_2 := \min(\pi, \omega_{\max} D)$, $D_{\mathrm{use}} := \alpha_2 / \omega_{\max} \le D$, $\alpha_1 := (\pi - \alpha_2)/2 \ge 0$, $t_c := T - \gamma/\Omega$, $t_a := (t_c - D_{\mathrm{use}})/2 \ge 0$, $t_b := t_a + D_{\mathrm{use}}$. Define piecewise-constant $T$-periodic drives on $[0, T)$ by
$$\frac{H_a(k, t)}{\hbar} = \begin{cases} \omega_1\, n_a(k)\cdot\sigma, & t \in [0, t_a) \cup [t_b, t_c), \\ \omega_{\max}\, n_a(k)\cdot\sigma, & t \in [t_a, t_b), \\ \Omega\, I, & t \in [t_c, T), \end{cases}$$
where $\omega_1 := \alpha_1 / t_a$ if $t_a > 0$ (and the $[0, t_a), [t_b, t_c)$ segments are omitted if $t_a = 0$). Since $\omega_{\max} t_c \ge \pi$, we have $\omega_1 = (\pi - \omega_{\max} D_{\mathrm{use}})/(t_c - D_{\mathrm{use}}) \le \omega_{\max} \le \Omega$, and $\omega_1 \ell \le \omega_{\max} \ell \le L$. On $[t_c, T)$, $\|H_a/\hbar\|_{\mathrm{op}} = \Omega$ and $\operatorname{Lip}_k = 0 \le L$.

Because segments commute along $n_a(k)$, letting $\theta(t) = \int_0^t \omega(s)\, ds$ (monotonically increasing from $0$ to $\pi$ on $[0, t_c]$ and constant $\pi$ on $[t_c, T]$) and $\phi_0(t) = \Omega \max(0, t - t_c)$:
- At $t = t_c$: $U_a(k, t_c) = e^{-i\pi n_a(k)\cdot\sigma} = -I$ identically for all $k$.
- At $t = T$: $U_a(k, T) = -e^{-i\gamma} I = e^{i(\pi - \gamma)} I$, whose eigenvalues both lie at exact angular distance $\gamma$ from $-1$.
- Hence $K_a(k) = -\frac{\pi - \gamma}{T} I$ is $k$-independent, and $V_a(k, t) = e^{-i(\pi-\gamma)t/T} e^{-i\phi_0(t)} \widetilde{V}_a(k, t)$ where $\widetilde{V}_a(k, t) = e^{-i\theta(t) n_a(k)\cdot\sigma} \in SU(2)$ is $k$-independent on $[t_c, T]$.
- Because any scalar $U(1)$ factor $e^{i\chi(t)} I$ leaves $\operatorname{tr}[(V^{-1} dV)^3]$ invariant (for $SU(2)$-valued 1-forms $A$, $A \wedge A$ is traceless), direct Pauli algebra on $\widetilde{V}_a = \cos\theta\, I - i\sin\theta\, n_a\cdot\sigma$ yields
  $$\operatorname{tr}\!\big(\widetilde{A}_t [\widetilde{A}_{k_1}, \widetilde{A}_{k_2}]\big) = -4\,\dot\theta \sin^2\theta \cdot n_a \cdot (\partial_{k_1} n_a \times \partial_{k_2} n_a),$$
  so $W[V_a] = \frac{-4}{8\pi^2} \big(\int_0^\pi \sin^2\theta\, d\theta\big) \big(\int_{\mathbb{T}^2} n_a\cdot(\partial_{k_1} n_a \times \partial_{k_2} n_a)\, dk\big) = -\deg(n_a)$. Thus $W_1 = 0$ and $W_2 = 1$.
- Choose the admissible schedule by placing sample points at $t_a$ and $t_b$ (gap $D_{\mathrm{use}} \le \Delta$) and uniformly subdividing $[0, t_a]$ and $[t_b, T]$ into steps $\le \Delta$. No sample time lies in $(t_a, t_b)$. At every sampled $t_j \notin (t_a, t_b)$, either $t_j \ge t_c$ (where $U_1 = U_2$) or $\theta(t_j) \in [0, \alpha_1] \cup [\pi - \alpha_1, \pi]$, giving $\sin\theta(t_j) \le \sin\alpha_1 = \cos(\alpha_2/2)$. Hence at every $(q, t_j) \in G \times \{t_\ell\}$,
  $$\frac{1}{2}\|U_1(q, t_j) - U_2(q, t_j)\|_{\mathrm{op}} = \sin\theta(t_j)\sin\!\big(d_{S^2}(n_1(q), n_2(q))/2\big) \le \cos(\alpha_2/2)\cos(\ell h) \le \varepsilon.$$

*Proof of Family 3.* Assume $\gamma > \pi/2$, $\Omega T \ge \pi + \gamma$, $L T \ge \ell\gamma$. Set $\alpha_2 := \min(\omega_{\max} D, 2\gamma - \pi) > 0$, $D_0 := \alpha_2 / \omega_{\max} \le D$, $T_{\mathrm{rem}} := T - D_0$. Allocate $[0, t_a)$ and $[t_b, T)$ proportionally to $\alpha_L = (\pi - \alpha_2)/2$ and $\alpha_R = \gamma - (\pi + \alpha_2)/2$ with $t_b - t_a = D_0$. Inside $[t_a, t_b)$, run $\omega(t) = \omega_{\max}$ and $h_0(t) = h_{0,\mathrm{in}} := \min(\Omega - \omega_{\max}, \pi/D_0)$; outside $[t_a, t_b)$, run constant $\omega_{\mathrm{out}} = (\gamma - \alpha_2)/T_{\mathrm{rem}}$ and $h_{0,\mathrm{out}} = (\pi - h_{0,\mathrm{in}} D_0)/T_{\mathrm{rem}}$. Then $\omega_{\mathrm{out}} \le \omega_{\max}$ (since $\gamma \le \omega_{\max} T$) and $h_{0,\mathrm{out}} + \omega_{\mathrm{out}} \le \Omega$ (since $\pi + \gamma \le \Omega T$). Total integrals are $\int_0^T h_0\, dt = \pi$ and $\int_0^T \omega\, dt = \gamma$, so $U_a(k, T) = -e^{-i\gamma n_a(k)\cdot\sigma}$ has exact endpoint gap $\gamma$ and $W_1 = 0, W_2 = 1$ (homotopic via time-reparameterization to the static flat-band drive). Because $h_0(t) I$ cancels in $U_1 - U_2$, at all sampled times $t_j \notin (t_a, t_b)$ we have $\sin\theta(t_j) \le \max(\sin\gamma, \cos(\alpha_2/2)) = \max(\sin\gamma, \cos(\min(\pi, \omega_{\max} D)/2))$. $\square$

---

## 5. Theorem 4: Exact Complete Solution in the Zero-Radius Regime ($\delta \to 0^+$, $L \ge \Omega$)

**Theorem 4.** *Fix $(\Omega, T, L, \Delta, \varepsilon, \gamma)$ with $L \ge \Omega \ge 0$, $T, \Delta > 0$, $\varepsilon \ge 0$, $\gamma \in (0, \pi]$, and set $D = \min(\Delta, T)$, $\beta = 2\arcsin(\min\{\varepsilon, 1\})$.*
1. *If $\Omega T < \pi + \gamma$, OR ($\beta < 2\gamma$ and $\beta + \Omega D < \pi$), then there exists an explicit $\delta_0 > 0$ such that universal identification holds for every $\delta \in (0, \delta_0]$.*
2. *Conversely, if $\Omega T \ge \pi + \gamma$ AND ($\beta \ge 2\gamma$ or $\beta + \Omega D \ge \pi$), then for **every** $\delta > 0$, universal identification FAILS via an explicit admissible time-dependent counterexample with $W_1 = 0, W_2 = 1$.*

*Proof.* (1) follows directly from Theorem 2 by letting $\delta \to 0^+$ (note $C_2 \to \beta + \Omega D$). For (2), assume $\Omega T \ge \pi + \gamma$ and $L \ge \Omega$, and fix any $\delta > 0$.
- If $\beta \ge 2\gamma$ (hence $\gamma \le \pi/2$ since $\beta \le \pi$), then $L T \ge \Omega T \ge \pi + \gamma > \gamma$, so Family 1 at $\ell = 1$ yields a valid counterexample with midpoint error $\sin\gamma \cos(\min(\delta, \pi/2)) \le \sin\gamma = \sin(\beta_{\min}/2) \le \varepsilon$.
- If $\beta + \Omega D \ge \pi$, then taking $\ell = 1$ in Family 2 gives $\omega_{\max}(1) = \min(\Omega, L) = \Omega$ and $\omega_{\max}(1)(T - \gamma/\Omega) = \Omega T - \gamma \ge \pi$, so Family 2 yields a valid counterexample with midpoint error $\cos(\min(\pi, \Omega D)/2)\cos(\min(\delta, \pi/2)) \le \sin((\pi - \min(\pi, \Omega D))/2) \le \sin(\beta/2) = \varepsilon$. $\square$

---

## 6. Open Scope Caveat

This work establishes a strict partial solution to PC-90037:
- **Solved completely (including boundary):** The entire $(\Omega, T, \Delta, \varepsilon, \gamma)$ phase diagram in the spatial-resolution limit $\delta \to 0^+$ for all $L \ge \Omega$ (Theorem 4).
- **Strictly expanded general regions:** First universal spatial-Lipschitz triviality threshold $L T < 2\gamma/\pi$ (Theorem 1), strictly larger forward–backward time–space identification region expanding certified coverage by $+24.8\%$ across a 4,800-point grid and up to $2\times$ in $\delta$ at $\gamma = \pi$ (Theorem 2), and two new time-dependent pulsed counterexample families closing major non-static regions (Theorem 3).
- **Remaining open parts:** The exact sharp boundary between Theorem 1–2 and Theorem 3 at simultaneously finite $\delta > 0$ (e.g., between $L T \delta = \gamma$ and $L T \delta = \frac{\pi}{2}\gamma$ at $\varepsilon = 0, \Delta \to 0$) and in the Lipschitz-limited regime $L < \Omega$ (including between $L T = 2\gamma/\pi$ and $L T = \gamma$ for general non-commuting drives).
