# Mathematical Specification & Completeness Proof of the `tcpyPI` v2 Solver

This document states and proves the mathematical properties of the eyewall fixed-point solver in [`src/tcpyPI/_batch.py`](../src/tcpyPI/_batch.py). Every root-isolation, non-existence, and multi-equilibrium step is reduced to an explicit analytical inequality or interval-enclosure theorem—eliminating empirical gates and unimodality assumptions.

---

## 1. Problem Formulation and Why Heuristic Root-Finding Fails

### 1.1 The Discrete BE02 Fixed-Point Map

Given a validated surface-first atmospheric sounding $(p_j, T_j, r_j)_{j=0}^{N-1}$ with $p_0 > p_1 > \dots > p_{N-1} \ge p_{\mathrm{top}} > 0$, sea surface temperature $T_s \in (100, 373.15)\,\mathrm{K}$, and mean sea-level pressure $p_{\mathrm{msl}} > 0$, define:

- Sea-surface saturation vapor pressure $e_s(T_s)$, surface-air saturation vapor pressure $e_s(T_0)$, and ambient surface vapor pressure $e_{v0} = \frac{r_0 p_{\mathrm{msl}}}{\varepsilon + r_0}$.
- Effective parcel launch cap $p_{\mathrm{cap}} = \min(p_{\mathrm{launch\_cap}}, p_0)$ and candidate launch pressure $p_{\mathrm{par}}(p) = \min(p, p_{\mathrm{cap}})$.
- Domain floor (`compute_p_floor`):
  $$p_{\mathrm{floor}} = \max\!\Bigl(p_{\mathrm{rmw,min}},\; 1.02 \max\bigl(e_s(T_s),\, e_s(T_0),\, e_{v0}\bigr),\; 1.001\, p_{N-1}\Bigr).$$

For every candidate eyewall pressure $p \in [p_{\mathrm{floor}}, p_{\mathrm{msl}}]$ (when $p_{\mathrm{floor}} < p_{\mathrm{msl}}$ and $\max(e_s(T_s), e_s(T_0), e_{v0}) < \min(p_{\mathrm{msl}}, p_{\mathrm{cap}})$), two parcels are lifted through $(p_j, T_j, r_j)_{j=0}^{N-1}$ via `lift_parcel_prepared`:

1. **Boundary-layer parcel ($m$):** launched at $(T_0,\, r_m(p),\, p_{\mathrm{par}}(p))$ with $r_m(p) = \frac{\varepsilon e_{v0}}{p_{\mathrm{par}}(p) - e_{v0}}$, yielding $\mathrm{CAPE}_m(p)$.
2. **Sea-surface saturated parcel ($*$):** launched at $(T_s,\, r^*(p),\, p_{\mathrm{par}}(p))$ with $r^*(p) = \frac{\varepsilon e_s(T_s)}{p_{\mathrm{par}}(p) - e_s(T_s)}$, yielding $\mathrm{CAPE}^*(p)$ and—when $\mathrm{CAPE}^*(p) > 0$—winning outflow pressure $p_{\mathrm{out}}(p)$ and temperature $T_{\mathrm{out}}(p)$.

With ambient environmental $\mathrm{CAPE}_a = \mathrm{CAPE}(T_0, r_0, p_0)$ and mean surface virtual temperature
$$\overline{T_v}(p) = \frac{1}{2}\!\left(T_{v0} + T_s \frac{p_{\mathrm{par}}(p)}{p_{\mathrm{par}}(p) - (1 - \varepsilon) e_s(T_s)}\right),$$
the BE02 eyewall pressure map $G(p)$ and fixed-point residual $F(p)$ (BE02 Eqs. 4 & 12) are:
$$\alpha(p) = \frac{1}{2}\frac{C_k}{C_D}\,\mathrm{rat}(p), \qquad \mathrm{rat}(p) = \begin{cases} 1, & \text{if \texttt{dissipative\_heating = False}}, \\ T_s / T_0, & \text{if \texttt{dissipative\_heating = True} and } \mathrm{CAPE}^*(p) = 0, \\ T_s / T_{\mathrm{out}}(p), & \text{if \texttt{dissipative\_heating = True} and } \mathrm{CAPE}^*(p) > 0, \end{cases}$$
$$\mathrm{CAT}(p) = \bigl(\mathrm{CAPE}_m(p) - \mathrm{CAPE}_a\bigr) + \alpha(p)\bigl(\mathrm{CAPE}^*(p) - \mathrm{CAPE}_m(p)\bigr) = \alpha(p)\,\mathrm{CAPE}^*(p) + \bigl(1 - \alpha(p)\bigr)\,\mathrm{CAPE}_m(p) - \mathrm{CAPE}_a,$$
$$G(p) = p_{\mathrm{msl}} \exp\!\left(-\frac{\max\bigl(0,\, \mathrm{CAT}(p)\bigr)}{R_d\,\overline{T_v}(p)}\right), \qquad F(p) = G(p) - p.$$

### 1.2 Complete Catalog of Non-Regular and Non-Unimodal Phenomena

Global adversarial optimization (`scipy.optimize.differential_evolution`) against earlier solver iterations revealed five distinct analytical structures in $F(p)$ that defeat standard secant, Brent/Chandrupatla, heuristic-gated, or unimodal golden-section methods:

1. **$C^{-1}$ Jump Discontinuities (`dissipative_heating=True`):** Across a multi-plume work tie $W_1(p_*) = W_2(p_*)$ (or buoyancy onset $\mathrm{CAPE}^*(p_*) = 0^+$ with $\mathrm{CAPE}_m(p_*) > 0$), $\mathrm{CAPE}^*(p)$ is $C^0$ continuous, but $T_{\mathrm{out}}(p)$ jumps discontinuously:
   $$\Delta_{\downarrow}\mathrm{CAT}(p_*) = \frac{1}{2}\frac{C_k}{C_D} T_s \left(\frac{1}{T_{\mathrm{out}}^-} - \frac{1}{T_{\mathrm{out}}^+}\right)\bigl(\mathrm{CAPE}^*(p_*) - \mathrm{CAPE}_m(p_*)\bigr).$$
   - *Downward jump ($\Delta_{\downarrow} F < 0$, Mechanism I):* Colder upper plume overtakes warmer lower plume, producing either shallow-vs-deep bistability (2 stable classical roots) or a narrow sawtooth wedge $(p_*, r_{\mathrm{upper}}]$.
   - *Upward jump ($\Delta_{\downarrow} F > 0$, Mechanisms II & III):* Upper temperature inversion ($T_{\mathrm{out}}^- > T_{\mathrm{out}}^+$) or subcritical warm air over cold water ($\mathrm{CAPE}^* < \mathrm{CAPE}_m$) makes $F(p)$ jump upward across zero ($F(p_*^-) > 0 > F(p_*^+)$) with **zero classical roots** (trapping Picard iteration $p_{n+1} = G(p_n)$ in a period-2 limit cycle).
2. **All Five $C^0$ Derivative Kinks:** Even away from jumps, $F'(p)$ jumps across:
   - the launch cap $p = p_{\mathrm{cap}}$,
   - sounding grid levels $p = p_j$ (where first-layer index $j_{\min}(p)$ increments),
   - lifting condensation level (LCL) crossings $s_0(p) = S_{\mathrm{sat}}(T_{\mathrm{sat}}(e_{v,j}(p)), p_j, r_0(p))$ at sounding levels $p_j$,
   - LNB layer transitions and plume-overtake ties (even when `dissipative_heating=False`), and
   - the clamping kink $\mathrm{CAT}(p) = 0$ inside $\max(0, \mathrm{CAT}(p))$, where $G'(p)$ jumps from $> 0$ to $0$.
3. **Smooth $C^\infty$ Non-Unimodality (Reversible S-Inflections):** Even on a single knot-free, constant-LNB-regime, $\mathrm{CAT}(p) > 0$ real-analytic cell, reversible condensate loading $T_{\rho,j}(p) = \frac{T_j(p)(1 + r_{v,j}(p)/\varepsilon)}{1 + r_0(p)}$ pits decreasing parcel temperature $T_j(p)$ against decreasing condensate load $1 + r_0(p)$, allowing $F''(p)$ to change sign and $F'(p)$ to change sign **twice** on a single smooth span.
4. **Reversible Interior CAPE Peaks Near the Vapor Pole:** Under `pseudo_adiabatic=False`, as $p \to e_s(T_s)^+$, $r^*(p) \to +\infty$ in the denominator $1 + r^*(p)$, so $\mathrm{CAPE}^*(p)$ need not take its extrema on $[a, b]$ at the endpoints $\{a, b\}$.
5. **Failure of Dry Carnot-Gain Gates:** Screening deeper equilibria via the dry ratio $\frac{1}{2}\frac{C_k}{C_D}\mathrm{rat}_{\max}\frac{T_s - T_{\min}}{T_{\min}}$ omits both the Clausius-Clapeyron latent-heat factor $(1 + \frac{L_v r^*}{R_d T_s})\frac{p}{p - e_s}$ in $|ds^*/d\ln p|$ and the negative $(1 - \alpha)\,\mathrm{CAPE}_m(p)$ feedback when $\alpha > 1$ (`SST < T[0]`, large `ck_cd`).

---

## 2. Generalized `[+, -]` Equilibria and Exact Stratification

**Definition 1 (Generalized `[+, -]` Equilibrium Set $\mathcal{E}_{+-}$).**
Because $G(p_{\mathrm{msl}}) \le p_{\mathrm{msl}}$, $F(p_{\mathrm{msl}}) \le 0$. A pressure $r_* \in [p_{\mathrm{floor}}, p_{\mathrm{msl}}]$ is a *generalized `[+, -]` (attracting-orientation) equilibrium* if either:
1. $r_* = p_{\mathrm{msl}}$ and $|F(p_{\mathrm{msl}})| \le \epsilon_{\mathrm{root}}$ (`1e-8 Pa`), or
2. $r_*$ is a classical root $F(r_*) = 0$ or discontinuous jump crossing satisfying
   $$\limsup_{p \to r_*^-} F(p) \ge 0 \ge \liminf_{p \to r_*^+} F(p)$$
   with $F(p) < 0$ immediately above $r_*$ (excluding pure unstable `[-, +]` crossings where $F$ increases strictly from $< 0$ below $r_*$ to $> 0$ above $r_*$).

**Proposition 1 (Piecewise-$C^1$ / Lipschitz Continuity Characterization).**
Let $[a, b] \subseteq [p_{\mathrm{floor}}, p_{\mathrm{cap}}]$ satisfy:
1. Either parcel has zero buoyancy across all $[a, b]$, or a single LNB layer $j_{\mathrm{out}}$ (strictly above $[a, b]$, i.e. $j_{\mathrm{out}} > j_{\min}(a)$, or $j_{\mathrm{out}} = j_{\min}(a)$ when $j_{\min}(b) = j_{\min}(a)$) or top truncation maintains $b_{\mathrm{lo}}(p) > 0 \ge b_{\mathrm{up}}(p)$ and strictly dominates every other candidate plume $\max_{k \ne j_{\mathrm{out}}} W_k(p) < W_{j_{\mathrm{out}}}(p)$ across all $p \in [a, b]$; and
2. Either $\mathrm{CAT}(p) < 0$ for all $p \in [a, b]$ or $\mathrm{CAT}(p) > 0$ for all $p \in [a, b]$.

Then $G(p)$ and $F(p) = G(p) - p$ are **$C^0$ continuous and piecewise-$C^\infty$** on $[a, b]$ (smooth away from the finite set $K$ of sounding-level crossings $p = p_k$ and LCL crossings $\psi_j(p) = 0$). By the Fundamental Theorem of Calculus for absolutely continuous functions, if $F'(p) \in [\Delta_{\mathrm{lo}}, \Delta_{\mathrm{hi}}]$ for all $p \in [a, b] \setminus K$, then $\Delta_{\mathrm{lo}}(y - x) \le F(y) - F(x) \le \Delta_{\mathrm{hi}}(y - x)$ holds for all $a \le x \le y \le b$ **without splitting at sounding levels or LCL crossings**. Moreover, for $p \in [p_{\mathrm{cap}}, p_{\mathrm{msl}}]$, $p_{\mathrm{par}}(p) \equiv p_{\mathrm{cap}}$ is constant, so $G(p) \equiv G(p_{\mathrm{msl}})$ is constant and $F'(p) \equiv -1$.

---

## 3. Parcel Monotonicity and Zeroth-Order Interval Enclosures

### 3.1 Level-Wise Parcel Monotonicity Across Dry and Moist Branches

Fix parcel launch parameters $(T_{\mathrm{par}}, e_{\mathrm{par}})$ with $p > e_{\mathrm{par}} \ge 0$, so $r_0(p) = \frac{\varepsilon e_{\mathrm{par}}}{p - e_{\mathrm{par}}}$ satisfies $r_0'(p) = -\frac{\varepsilon e_{\mathrm{par}}}{(p - e_{\mathrm{par}})^2} \le 0$.

**Lemma 1 (Strict Level-Wise Monotonicity of $(T_j(p), r_{v,j}(p))$ and LCL Uniqueness).**
At every fixed sounding pressure $p_j < p_a \le p_b$ on the validated domain $T \in (100, 400)\,\mathrm{K}$:
1. *Unsaturated branch ($\psi_j(p) \ge 0$, where $e_{\mathrm{par}} \le e_s(T_{\mathrm{par}})$):* Using $e_{v,j}(p) = \frac{r_0(p) p_j}{\varepsilon + r_0(p)} = \frac{e_{\mathrm{par}} p_j}{p}$ and $p_j - e_{v,j}(p) = \frac{p_j(p - e_{\mathrm{par}})}{p}$, the dry-air pressure terms $-R_d \ln(p - e_{\mathrm{par}})$ in $S_{\mathrm{unsat}}(T_j, p_j, r_0(p)) = s_0(p)$ cancel identically, leaving:
   $$c_{pd} \ln\!\left(\frac{T_j}{T_{\mathrm{par}}}\right) + \bigl(R_d + r_0(p) R_v\bigr)\ln\!\left(\frac{p}{p_j}\right) + r_0(p)\bigl[H(T_j) - H(T_{\mathrm{par}})\bigr] = 0,$$
   where $H(T) = c_l \ln T + \frac{L_v(T)}{T} + R_v \frac{a_B(T - T_f)}{b_B + T - T_f}$ has derivative $H'(T) = \frac{c_{pv}}{T} + R_v \frac{d\ln e_s}{dT}(T) - \frac{L_v(T)}{T^2} > 0$. Implicit differentiation with respect to $p$ yields:
   $$\left[\frac{c_{pd}}{T_j} + r_0(p) H'(T_j)\right] T_j'(p) = -\frac{R_d + r_0(p) R_v}{p} - r_0'(p)\left[R_v \ln\!\left(\frac{p}{p_j}\right) + H(T_j) - H(T_{\mathrm{par}})\right] < 0,$$
   and $r_{v,j}'(p) = r_0'(p) \le 0$. Furthermore, because adiabatic expansion cools $T_j(p)$ faster than $e_{v,j}(p) \propto 1/p$ decreases, $\psi_j'(p) < 0$, so $\psi_j(p) = 0$ has **at most one root** on $(p_j, p_{\mathrm{cap}}]$; checking $\operatorname{sgn}\psi_j(a) = \operatorname{sgn}\psi_j(b)$ therefore certifies zero LCL crossings in $[a, b]$.
2. *Saturated branch ($\psi_j(p) < 0$):* Implicit differentiation of $S_{\mathrm{sat}}(T_j, p_j, r_0(p)) = s_0(p)$ gives:
   $$\left(\frac{\partial S_{\mathrm{sat}}}{\partial T_j}\right)_{p_j, r_0} T_j'(p) = -\frac{R_d}{p - e_{\mathrm{par}}} + r_0'(p)\!\left[c_l \ln\!\left(\frac{T_{\mathrm{par}}}{T_j}\right) + \frac{L_v(T_{\mathrm{par}})}{T_{\mathrm{par}}} - R_v \ln(\mathrm{rh})\right] < 0,$$
   with $\partial S_{\mathrm{sat}}/\partial T_j > 0$ and $r_{v,j}'(p) = r_s(T_j, p_j)\frac{p_j}{p_j - e_s(T_j)}\frac{d\ln e_s}{dT}(T_j)\,T_j'(p) < 0$.
3. *Continuity at LCL:* Since $S_{\mathrm{unsat}}(T_{\mathrm{sat}}(e_{v,j}), p_j, r_0) \equiv S_{\mathrm{sat}}(T_{\mathrm{sat}}(e_{v,j}), p_j, r_0)$, $(T_j(p), r_{v,j}(p))$ are continuous across $\psi_j(p) = 0$ and strictly non-increasing on all of $[p_a, p_b]$:
   $$T_j(p) \in \bigl[T_j(p_b),\, T_j(p_a)\bigr], \qquad r_{v,j}(p) \in \bigl[r_{v,j}(p_b),\, r_{v,j}(p_a)\bigr].$$

### 3.2 Density-Temperature and CAPE Enclosures (`parcel_cape_and_tout_bounds`)

**Lemma 2 (Exact Density-Temperature Enclosure `_reversible_trho_bounds`).**
At fixed pressure $p_j \le p_a$, for $p \in [p_a, p_b]$:
1. Under `pseudo_adiabatic=True`, $T_\rho(T, r_v, r_v) = T \frac{1 + r_v/\varepsilon}{1 + r_v}$ has $\frac{\partial T_\rho}{\partial T} > 0$ and $\frac{\partial T_\rho}{\partial r_v} = T\frac{1/\varepsilon - 1}{(1 + r_v)^2} > 0$ (since $\varepsilon = R_d/R_v < 1$), so $T_{\rho,j}(p) \in [T_{\rho,j}(p_b),\, T_{\rho,j}(p_a)]$ unconditionally.
2. Under `pseudo_adiabatic=False` (reversible condensate loading):
   - On the unsaturated subset ($r_{v,j} = r_0$), $T_{\rho,j}'(p) < 0$ unconditionally.
   - On the saturated subset, $\frac{T_{\rho,j}'(p)}{T_{\rho,j}(p)} = \frac{T_j'(p)}{T_j(p)} + \frac{r_{v,j}'(p)}{\varepsilon + r_{v,j}(p)} - \frac{r_0'(p)}{1 + r_0(p)} \le \frac{\mathrm{rhs\_hi}}{\mathrm{dsdt\_hi}\cdot T_j(p_a)} + \frac{|r_0'(p_a)|}{1 + r_0(p_b)}$. Whenever this upper bound is $\le 0$ (which holds across Earth atmospheric temperatures), $T_{\rho,j}(p) \in [T_{\rho,j}(p_b),\, T_{\rho,j}(p_a)]$.
   - Otherwise (e.g., extreme near-boiling hypercane regimes), positive numerator monotonicity $N_j(p) = T_j(p)(1 + r_{v,j}(p)/\varepsilon) \in [N_j(p_b), N_j(p_a)]$ divided by positive denominator $[1 + r_0(p_b), 1 + r_0(p_a)]$ yields the unconditional enclosure
     $$T_{\rho,j}(p) \in \left[\frac{N_j(p_b)}{1 + r_0(p_a)},\; \frac{N_j(p_a)}{1 + r_0(p_b)}\right].$$

**Lemma 3 (Discrete Piecewise-Quadratic CAPE & Outflow Enclosure).**
In `integrate_layer_buoyancy`, both $W_{\mathrm{next}}(W, b_{\mathrm{lo}}, b_{\mathrm{up}}) = W + \frac{1}{2} R_d \Delta\ln p (b_{\mathrm{lo}} + b_{\mathrm{up}})$ and the LNB peak $W + \frac{1}{2} R_d \Delta\ln p \frac{b_{\mathrm{lo}}^2}{b_{\mathrm{lo}} - b_{\mathrm{up}}}$ (for $b_{\mathrm{lo}} > 0 \ge b_{\mathrm{up}}$, since $\frac{\partial}{\partial b_{\mathrm{lo}}}\frac{b_{\mathrm{lo}}^2}{b_{\mathrm{lo}}-b_{\mathrm{up}}} = \frac{b_{\mathrm{lo}}(b_{\mathrm{lo}} - 2b_{\mathrm{up}})}{(b_{\mathrm{lo}}-b_{\mathrm{up}})^2} > 0$ and $\frac{\partial}{\partial b_{\mathrm{up}}}\frac{b_{\mathrm{lo}}^2}{b_{\mathrm{lo}}-b_{\mathrm{up}}} = \frac{b_{\mathrm{lo}}^2}{(b_{\mathrm{lo}}-b_{\mathrm{up}})^2} > 0$) are strictly increasing in $(W, b_{\mathrm{lo}}, b_{\mathrm{up}})$. Moreover, if $b_{j-1}(p) \ge b_{\mathrm{lo},\min} > 0$ at layer $j$:
- if $b_j(p) \le 0$, layer $j$ is an LNB candidate with peak $\ge \mathrm{pk}_{\min,j}$;
- if $b_j(p) > 0$, running work satisfies $W_j(p) > \mathrm{pk}_{\min,j}$ and remains strictly above $\mathrm{pk}_{\min,j}$ up to either the first higher index $k > j$ with $b_k(p) \le 0$ (an LNB candidate with peak $> W_{k-1}(p) \ge W_j(p) > \mathrm{pk}_{\min,j}$) or top truncation at $N - 1$.

Consequently, propagating $[W_{\min}, W_{\max}]$ across $[p_a, p_b]$ yields rigorous bounds $[\mathrm{CAPE}_{\min}, \mathrm{CAPE}_{\max}]$, and restricting $T_{\mathrm{out}}$ to candidate layers $j$ satisfying $b_{j-1,\max} > 0$, $b_{j,\min} \le 0$, and $\mathrm{pk}_{\max,j} \ge \mathrm{CAPE}_{\min}$ (plus top-truncation if $b_{N-1,\max} > 0, W_{\max} \ge \mathrm{CAPE}_{\min}$ and sentinel $T_0$ if $\mathrm{CAPE}_{\min} = 0$) encloses $T_{\mathrm{out}}(p) \in [T_{\mathrm{out},\min}, T_{\mathrm{out},\max}]$.

### 3.3 Universal Tarski Fixed-Point Inclusion Theorem

Combining bilinear extrema of $\alpha\,\mathrm{CAPE}^* + (1 - \alpha)\,\mathrm{CAPE}_m - \mathrm{CAPE}_a$ over $\alpha \in [\alpha_{\min}, \alpha_{\max}]$ (accounting for the sign flip of $1 - \alpha$ across $\alpha = 1$) with monotone $\overline{T_v}(p) \in [\overline{T_v}(p_b), \overline{T_v}(p_a)]$ gives `exact_g_interval_bounds` $[G_{\min}(a, b), G_{\max}(a, b)]$ (and single-ascent `fast_g_lower_bound` when $\alpha_{\max} \le 1$, where $1 - \alpha \ge 0$ makes $\mathrm{CAT}$ increasing in both $\mathrm{CAPE}^*$ and $\mathrm{CAPE}_m$).

**Theorem 1 (Universal Fixed-Point Inclusion).**
Let $[G_{\min}(a, b), G_{\max}(a, b)]$ satisfy $G_{\min}(a, b) \le G(p) \le G_{\max}(a, b)$ for all $p \in [a, b]$. Then **every** classical root $G(r_*) = r_*$ and **every** discontinuous jump equilibrium $\limsup_{p \to r_*^-} G(p) \ge r_* \ge \liminf_{p \to r_*^+} G(p)$ (and even any upward jump $\lim_{r_*^-} G < r_* < \lim_{r_*^+} G$) in $[a, b]$ satisfies:
$$r_* \in \bigl[\max\bigl(a,\, G_{\min}(a, b)\bigr),\; \min\bigl(b,\, G_{\max}(a, b)\bigr)\bigr].$$
In particular, if $G_{\min}(a, b) > b$ (so $F(p) > 0$ on $[a, b]$) or $G_{\max}(a, b) < a$ (so $F(p) < 0$ on $[a, b]$), then $[a, b]$ contains **zero equilibria** of any kind.

---

## 4. First-Order Slope Enclosures and Hansen-Moore Pruning

On any candidate interval $[a, b] \subseteq [p_{\mathrm{floor}}, p_{\mathrm{cap}}]$, `parcel_dcape_dtout_bounds_smooth` verifies all preconditions of Proposition 1 ($b_{\mathrm{lo},\min} > 0 \ge b_{\mathrm{up},\max}$ at $j_{\mathrm{out}}$ and $\max_{k \ne j_{\mathrm{out}}} W_k^{\max} < \mathrm{CAPE}_{\min}$ across all layers $0 \dots N-1$) and propagates Clarke generalized derivative bounds via exact interval arithmetic (`_iv_mul`, `_iv_div_pos`), taking the hull across unsaturated/saturated branches at any LCL crossing (`_level_state_and_deriv_bounds`, using the shared `bolton_saturation_threshold` helper) and across active sub-layers $k \in [j_{\min}(b), j_{\min}(a)]$ so evaluation count remains **$O(1)$ in the number of vertical sounding levels $N$**:

- **Parcel temperature & mixing-ratio derivatives:** enclosed directly from the implicit derivative equations in Lemma 1 (including supersaturated launch equilibration when $e_{\mathrm{par}} > e_s(T_{\mathrm{par}})$).
- **Trapezoid & LNB peak derivatives:** for $f = \frac{b_{\mathrm{lo}}}{b_{\mathrm{lo}} - b_{\mathrm{up}}} \in [f_{\mathrm{lo}}, f_{\mathrm{hi}}] \subseteq (0, 1]$,
  $$\frac{d}{dp}\!\left(\frac{b_{\mathrm{lo}}^2}{b_{\mathrm{lo}} - b_{\mathrm{up}}}\right) = f(2 - f)\,b_{\mathrm{lo}}'(p) + f^2\,b_{\mathrm{up}}'(p), \qquad f'(p) = \frac{-b_{\mathrm{up}}\,b_{\mathrm{lo}}'(p) + b_{\mathrm{lo}}\,b_{\mathrm{up}}'(p)}{(b_{\mathrm{lo}} - b_{\mathrm{up}})^2},$$
  plus the first-layer variable-depth term $+\frac{R_d}{2p}(b_{\mathrm{lo}} + b_{\mathrm{up}})$ (or $+\frac{R_d}{2p} f b_{\mathrm{lo}}$ when $j_{\mathrm{out}} = j_{\min}$).
- **Fixed-point map derivative (`exact_dg_dp_bounds_smooth`):** when $\mathrm{CAT}_{\min} > 0$,
  $$G'(p) = \frac{G(p)}{R_d\,\overline{T_v}(p)}\left(-\mathrm{CAT}'(p) + \frac{\mathrm{CAT}(p)}{\overline{T_v}(p)}\,\overline{T_v}'(p)\right) \in [G_{\min}',\, G_{\max}'],$$
  where $\overline{T_v}'(p) = -\frac{1}{2} T_s \frac{(1 - \varepsilon)e_s(T_s)}{(p - (1 - \varepsilon)e_s(T_s))^2}$. (When $\mathrm{CAT}_{\max} \le 0$, $G'(p) \equiv 0$; when $\mathrm{CAT}_{\min} \le 0 < \mathrm{CAT}_{\max}$, `ok = False` forces subdivision across the $\mathrm{CAT} = 0$ kink.)

**Theorem 2 (First-Order Monotone Certificates & Linear Cone Pruning).**
Suppose `exact_dg_dp_bounds_smooth` returns $(G_{\min}', G_{\max}', \mathrm{True})$ on $[a, b]$, so $F \in C^1([a, b])$ with $F'(p) \in [\Delta_{\mathrm{lo}}, \Delta_{\mathrm{hi}}] \equiv [G_{\min}' - 1,\, G_{\max}' - 1]$:
1. **Strictly Decreasing Certificate ($\Delta_{\mathrm{hi}} < 0$, i.e. $G_{\max}' < 1$):** $F$ is strictly decreasing on $[a, b]$.
   - If $F(a) < 0$, then $F(p) \le F(a) < 0$ on $[a, b]$ (**0 roots**).
   - If $F(b) > 0$, then $F(p) \ge F(b) > 0$ on $[a, b]$ (**0 roots**).
   - If $F(a) \ge 0 > F(b)$, $[a, b]$ contains a **unique** root $r_* \in [a, b)$, which is strictly attracting ($F'(r_*) < 0$) and globally isolated by safeguarded Chandrupatla iteration (`_refine_eyewall_root`). If $b > p_{\mathrm{excl}}$ and $F(b) + (-\Delta_{\mathrm{hi}})(b - p_{\mathrm{excl}}) > 0$, then $r_* \in (p_{\mathrm{excl}}, b]$ (**0 roots in $[a, p_{\mathrm{excl}}]$**).
2. **Strictly Increasing Certificate ($\Delta_{\mathrm{lo}} > 0$, i.e. $G_{\min}' > 1$):** $F$ is strictly increasing on $[a, b]$, so $[a, b]$ can contain at most an unstable `[-, +]` saddle crossing and **zero `[+, -]` equilibria**.
3. **Two-Sided Mean-Value Cone Pruning ($0 \in [\Delta_{\mathrm{lo}}, \Delta_{\mathrm{hi}}]$, Non-Unimodal Safe):** By the Mean Value Theorem from both endpoints, for every $p \in [a, b]$,
   $$\max\bigl(F(a) + \Delta_{\mathrm{lo}}(p - a),\; F(b) - \Delta_{\mathrm{hi}}(b - p)\bigr) \le F(p) \le \min\bigl(F(a) + \Delta_{\mathrm{hi}}(p - a),\; F(b) - \Delta_{\mathrm{lo}}(b - p)\bigr).$$
   Intersecting the two upper (resp. lower) tangent rays gives exact linear-programming bounds:
   $$\max_{p \in [a, b]} F(p) \le \frac{\Delta_{\mathrm{hi}} F(b) - \Delta_{\mathrm{lo}} F(a) + \Delta_{\mathrm{hi}}(-\Delta_{\mathrm{lo}})(b - a)}{\Delta_{\mathrm{hi}} - \Delta_{\mathrm{lo}}}, \qquad \min_{p \in [a, b]} F(p) \ge \frac{\Delta_{\mathrm{hi}} F(a) - \Delta_{\mathrm{lo}} F(b) - \Delta_{\mathrm{hi}}(-\Delta_{\mathrm{lo}})(b - a)}{\Delta_{\mathrm{hi}} - \Delta_{\mathrm{lo}}}.$$
   If $F(a) < 0, F(b) < 0$ and the upper cone vertex is $< 0$, then $F < 0$ on $[a, b]$; if $F(a) > 0, F(b) \ge 0$ and the lower cone vertex is $> 0$, then $F > 0$ on $[a, b]$. This prunes smooth negative peaks and positive dips quadratically ($O((b-a)^2)$ error) **without assuming unimodality**. Any remaining interval with $0 \in [\Delta_{\mathrm{lo}}, \Delta_{\mathrm{hi}}]$ is bisected at $(a+b)/2$.

---

## 5. End-to-End Completeness, Termination, and Stack Bounds

**Theorem 3 (Solver Completeness & Bounded Stack Termination).**
Let $\delta_{\mathrm{sep}} = 1.0\,\mathrm{Pa}$ (`_DISTINCT_ROOT_SEP_PA`) and $\epsilon_{\mathrm{leaf}} = 10^{-4}\,\mathrm{Pa}$ (`_CERT_LEAF_TOL_PA`). In `solve_pi_column`:
1. **Upper-Equilibrium Completeness (Phase A):**
   - If $|F(p_{\mathrm{msl}})| \le 10^{-8}\,\mathrm{Pa}$, $r_{\mathrm{upper}} = p_{\mathrm{msl}} = \max \mathcal{E}_{+-}$.
   - Otherwise, if the fast top-down predictor `_bracket_eyewall_pressure` finds $r_0 \in \mathcal{E}_{+-}$, Phase A2 certifies $(r_0 + \frac{1}{2}\delta_{\mathrm{sep}}, p_{\mathrm{msl}}]$ via `exact_dg_dp_bounds_smooth` (when smooth decreasing) or `interval_newton_search(want_highest=True)`. Because `want_highest=True` pops upper subintervals $[p_m, b]$ before $[a, p_m]$, any equilibrium $> r_0 + \delta_{\mathrm{sep}}$ (up to leaf width $\epsilon_{\mathrm{leaf}}$) is guaranteed to be found in descending pressure order.
   - If the predictor finds no bracket, Phase A3 runs `interval_newton_search` over the entire $[p_{\mathrm{floor}}, p_{\mathrm{msl}}]$; `HYPERCANE_NO_EQUILIBRIUM` (`30`) is returned **if and only if** every subinterval down to width $\epsilon_{\mathrm{leaf}}$ is proven equilibrium-free by Theorems 1–2.
2. **Deeper-Equilibrium & `multiple_equilibria` Completeness (Phase B):**
   - When $r_{\mathrm{upper}} - p_{\mathrm{floor}} > \delta_{\mathrm{sep}}$, `interval_newton_search(want_highest=False, exclude_above=r_{\mathrm{upper}} - \delta_{\mathrm{sep}})` runs unconditionally on $[p_{\mathrm{floor}}, r_{\mathrm{upper}}]$ with **zero heuristic gates**.
   - Because `want_highest=False` pops lower subintervals $[a, p_m]$ before $[p_m, b]$, the first equilibrium returned (if any) is the **global minimum** $r_{\mathrm{lower}} = \min\{r_* \in \mathcal{E}_{+-} : r_* \le r_{\mathrm{upper}} - \delta_{\mathrm{sep}}\}$ up to $\epsilon_{\mathrm{leaf}}$, setting `multiple_equilibria = True` identically under both `equilibrium="upper"` and `equilibrium="lower"`.
3. **Strict Stack-Depth Bound (`sp <= 76 < 128`):**
   - Every subdivision point $p_m$ in `_find_split_point` satisfies $p_m \in [a + \frac{1}{4}(b - a),\, b - \frac{1}{4}(b - a)]$, so both children have width $\le \frac{3}{4}(b - a)$.
   - For $p_{\mathrm{msl}} \le 2 \times 10^5\,\mathrm{Pa}$ and $\epsilon_{\mathrm{leaf}} = 10^{-4}\,\mathrm{Pa}$, any root-to-leaf path has length at most $\lceil \ln(2 \times 10^9) / \ln(4/3) \rceil = 75$, independent of the number of sounding levels $N$. Since each split pops 1 interval and pushes at most 2, active stack occupancy satisfies $\mathrm{sp} \le 76 < 128 = \text{\texttt{\_BNB\_STACK\_CAPACITY}}$, and any defensive overflow returns `SOLVER_NONCONVERGENCE` (`32`) rather than silently dropping intervals.
