# Mathematics of the `tcpyPI` v2 Eyewall Solver

The solver predicts one equilibrium, then tries to prove it is the only one. When the proof is inconclusive, the solver searches the remaining pressure interval in both directions. Each stage reuses the ranges already excluded. Section 5 describes this decision and the numerical resolution of the search.

| Module | Content | Sections |
| --- | --- | --- |
| [`_column.py`](../src/tcpyPI/_column.py) | one evaluation of $F$, the root predictor and the root refinement | 1, 2 |
| [`_bounds.py`](../src/tcpyPI/_bounds.py) | bounds on $G$ and on its slope over an interval of pressures | 3, 4 |
| [`_parcel_bounds.py`](../src/tcpyPI/_parcel_bounds.py) | launch states, interval operations and bounds on parcel work and outflow temperature | 3 |
| [`_parcel_slopes.py`](../src/tcpyPI/_parcel_slopes.py) | parcel derivatives, competing work peaks and the single-switch test | 4 |
| [`_equilibria.py`](../src/tcpyPI/_equilibria.py) | the uniqueness proof and the two sweeps that use those bounds | 5 |
| [`_batch.py`](../src/tcpyPI/_batch.py) | the per-column driver and the batch kernels | 5.4 |

The arguments below use real arithmetic. The implementation uses `float64` and pads pressure bounds by a relative $10^{-12}$ and slope bounds by $10^{-11}(1+\max |G'|)$, where the maximum is taken over both endpoints of the slope enclosure. These pads mitigate rounding. They do not guarantee outward rounding of every intermediate operation. See Section 5.2 for the consequences near the resolution limit.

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

## 3. Parcel Monotonicity and Bounds over a Range of Eyewall Pressures

### 3.1 Level-Wise Parcel Monotonicity Across Dry and Moist Branches

Fix parcel launch parameters $(T_{\mathrm{par}}, e_{\mathrm{par}})$ with $p > e_{\mathrm{par}} \ge 0$, so $r_0(p) = \frac{\varepsilon e_{\mathrm{par}}}{p - e_{\mathrm{par}}}$ satisfies $r_0'(p) = -\frac{\varepsilon e_{\mathrm{par}}}{(p - e_{\mathrm{par}})^2} \le 0$.

**Lemma 1 (Strict Level-Wise Monotonicity of $(T_j(p), r_{v,j}(p))$ and LCL Uniqueness).**
At every fixed sounding pressure $p_j < p_a \le p_b$ on the validated domain $T \in (100, 400)\,\mathrm{K}$:
1. *Unsaturated branch ($\psi_j(p) \ge 0$, where $e_{\mathrm{par}} \le e_s(T_{\mathrm{par}})$):* Using $e_{v,j}(p) = \frac{r_0(p) p_j}{\varepsilon + r_0(p)} = \frac{e_{\mathrm{par}} p_j}{p}$ and $p_j - e_{v,j}(p) = \frac{p_j(p - e_{\mathrm{par}})}{p}$, the dry-air pressure terms $-R_d \ln(p - e_{\mathrm{par}})$ in $S_{\mathrm{unsat}}(T_j, p_j, r_0(p)) = s_0(p)$ cancel identically, leaving:
   $$c_{pd} \ln\!\left(\frac{T_j}{T_{\mathrm{par}}}\right) + \bigl(R_d + r_0(p) R_v\bigr)\ln\!\left(\frac{p}{p_j}\right) + r_0(p)\bigl[H(T_j) - H(T_{\mathrm{par}})\bigr] = 0,$$
   where $H(T) = c_l \ln T + \frac{L_v(T)}{T} + R_v \frac{a_B(T - T_f)}{b_B + T - T_f}$ has derivative $H'(T) = \frac{c_{pv}}{T} + R_v \frac{d\ln e_s}{dT}(T) - \frac{L_v(T)}{T^2} > 0$. Implicit differentiation with respect to $p$ yields:
   $$\left[\frac{c_{pd}}{T_j} + r_0(p) H'(T_j)\right] T_j'(p) = -\frac{R_d + r_0(p) R_v}{p} - r_0'(p)\left[R_v \ln\!\left(\frac{p}{p_j}\right) + H(T_j) - H(T_{\mathrm{par}})\right] < 0,$$
   and $r_{v,j}'(p) = r_0'(p) \le 0$. Furthermore, because adiabatic expansion cools $T_j(p)$ faster than $e_{v,j}(p) \propto 1/p$ decreases, $\psi_j'(p) < 0$, so $\psi_j(p) = 0$ has **at most one root** on $(p_j, p_{\mathrm{cap}}]$; equal signs $\operatorname{sgn}\psi_j(a) = \operatorname{sgn}\psi_j(b)$ therefore mean that no LCL crossing lies in $[a, b]$.
2. *Saturated branch ($\psi_j(p) < 0$):* Implicit differentiation of $S_{\mathrm{sat}}(T_j, p_j, r_0(p)) = s_0(p)$ gives:
   $$\left(\frac{\partial S_{\mathrm{sat}}}{\partial T_j}\right)_{p_j, r_0} T_j'(p) = -\frac{R_d}{p - e_{\mathrm{par}}} + r_0'(p)\!\left[c_l \ln\!\left(\frac{T_{\mathrm{par}}}{T_j}\right) + \frac{L_v(T_{\mathrm{par}})}{T_{\mathrm{par}}} - R_v \ln(\mathrm{rh})\right] < 0,$$
   with $\partial S_{\mathrm{sat}}/\partial T_j > 0$ and $r_{v,j}'(p) = r_s(T_j, p_j)\frac{p_j}{p_j - e_s(T_j)}\frac{d\ln e_s}{dT}(T_j)\,T_j'(p) < 0$.
3. *Continuity at LCL:* Since $S_{\mathrm{unsat}}(T_{\mathrm{sat}}(e_{v,j}), p_j, r_0) \equiv S_{\mathrm{sat}}(T_{\mathrm{sat}}(e_{v,j}), p_j, r_0)$, $(T_j(p), r_{v,j}(p))$ are continuous across $\psi_j(p) = 0$ and strictly non-increasing on all of $[p_a, p_b]$:
   $$T_j(p) \in \bigl[T_j(p_b),\, T_j(p_a)\bigr], \qquad r_{v,j}(p) \in \bigl[r_{v,j}(p_b),\, r_{v,j}(p_a)\bigr].$$
4. *Supersaturated launch ($e_{\mathrm{par}} > e_s(T_{\mathrm{par}})$):* $s_0(p)$ is evaluated with the relative humidity clamped at one, and the parcel starts from the equilibrium state of entropy $s_0(p)$ and total water $r_0(p)$ at the launch pressure, chosen by the same test as at the levels (`equilibrate_parcel_launch`). Let $e_s(T_{\mathrm{sat}}) = e_{\mathrm{par}}$, which does not depend on $p$, and $K(T) = c_l \ln T + L_v(T)/T$, which decreases in $T$. Then
   $$\psi_0(p) = s_0(p) - S_{\mathrm{sat}}(T_{\mathrm{sat}}, p, r_0(p)) = -c_{pd} \ln\frac{T_{\mathrm{sat}}}{T_{\mathrm{par}}} + r_0(p)\,\bigl[K(T_{\mathrm{par}}) - K(T_{\mathrm{sat}})\bigr]$$
   increases with $r_0$ and therefore decreases in $p$. The launch state is saturated, with the excess vapor condensed, above the single pressure where $\psi_0 = 0$ (a few times $e_{\mathrm{par}}$), and unsaturated and warmer than $T_{\mathrm{par}}$ below it. The signs of $\psi_0$ at $a$ and $b$ decide which branches occur on $[a, b]$. On the unsaturated branch item 1 holds with $H(T_{\mathrm{par}})$ replaced by $H(T_{\mathrm{par}}) + R_v \ln\frac{e_{\mathrm{par}}}{e_s(T_{\mathrm{par}})}$; at the launch level itself the pressure terms cancel, leaving
   $$\left[\frac{c_{pd}}{T} + r_0(p) H'(T)\right] T'(p) = -r_0'(p)\left[H(T) - H(T_{\mathrm{par}}) - R_v \ln\frac{e_{\mathrm{par}}}{e_s(T_{\mathrm{par}})}\right] < 0,$$
   because the bracket equals $-c_{pd} \ln(T / T_{\mathrm{par}}) / r_0(p) < 0$ by the entropy balance.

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

The first trapezoid of an ascent runs from the launch itself to the next sounding level. Over a launch interval both its depth and the buoyancy at its lower node (the launch density temperature against the environment *at the launch*) are therefore intervals; it must not be split at $p_a$, where the trapezoid interpolates the buoyancy linearly and the parcel does not.

Consequently, propagating $[W_{\min}, W_{\max}]$ across $[p_a, p_b]$ yields rigorous bounds $[\mathrm{CAPE}_{\min}, \mathrm{CAPE}_{\max}]$, and restricting $T_{\mathrm{out}}$ to candidate layers $j$ satisfying $b_{j-1,\max} > 0$, $b_{j,\min} \le 0$, and $\mathrm{pk}_{\max,j} \ge \mathrm{CAPE}_{\min}$ (plus top-truncation if $b_{N-1,\max} > 0, W_{\max} \ge \mathrm{CAPE}_{\min}$ and sentinel $T_0$ if $\mathrm{CAPE}_{\min} = 0$) encloses $T_{\mathrm{out}}(p) \in [T_{\mathrm{out},\min}, T_{\mathrm{out},\max}]$.

### 3.3 Bounds on $G$ and Exclusion

Combining bilinear extrema of $\alpha\,\mathrm{CAPE}^* + (1 - \alpha)\,\mathrm{CAPE}_m - \mathrm{CAPE}_a$ over $\alpha \in [\alpha_{\min}, \alpha_{\max}]$ (accounting for the sign flip of $1 - \alpha$ across $\alpha = 1$) with monotone $\overline{T_v}(p) \in [\overline{T_v}(p_b), \overline{T_v}(p_a)]$ gives `exact_g_interval_bounds` $[G_{\min}(a, b), G_{\max}(a, b)]$, at the cost of two ascents per parcel. `fast_g_lower_bound` gives a lower bound alone from one ascent per parcel (valid when $\alpha_{\max} \le 1$, where $1 - \alpha \ge 0$ makes $\mathrm{CAT}$ increasing in both CAPEs; it defers to the two-sided bound otherwise). It takes the coldest outflow candidate whether or not that candidate can win, so unlike the two-sided bound it need not tighten onto $G$ as the interval shrinks.

The one ascent is that of the launch at $p_a$, which by Lemma 1 is the warmest at every level. Lemma 2 also asks how cold the other launches can be there, and the single-ascent bound takes that from the dry adiabat.

**Lemma 2a (Dry-Adiabat Temperature Floor, `_dry_adiabat_is_coldest`).**
Let $c_{\mathrm{eff}}(T) = c_{pv} + R_v T\,(\ln e_s)'(T) - L_v(T)/T$, and let $T_{\mathrm{hot}} = T_{\mathrm{par}} \max\bigl(1,\, e_{\mathrm{par}}/e_s(T_{\mathrm{par}})\bigr)^{R_d/c_{pd}}$. If
$$c_{\mathrm{eff}}(T) \ge \frac{c_{pd} R_v}{R_d} \qquad \text{and} \qquad T\,(\ln e_s)'(T) \ge \frac{c_{pd}}{R_d} \qquad \text{for all } T \le T_{\mathrm{hot}},$$
then a reversible ascent has $\mathrm{d}\ln T / \mathrm{d}\ln p \le R_d / c_{pd}$ on both of its branches, and $T_j(p) \ge T_{\mathrm{par}}\,(p_j / p_b)^{R_d / c_{pd}}$ for every launch $p \in [p_a, p_b]$.

*Proof.* Below the LCL the entropy at fixed $r$ gives $(c_{pd} + r\,c_{\mathrm{eff}})\,\mathrm{d}\ln T = (R_d + r R_v)\,\mathrm{d}\ln p$; $c_{\mathrm{eff}}$ stands in the place of $c_{pv}$ because Bolton's $e_s$ does not satisfy the Clausius-Clapeyron relation with $L_v(T)$ exactly. The exponent $(R_d + r R_v)/(c_{pd} + r\,c_{\mathrm{eff}})$ lies between $R_d/c_{pd}$ and $R_v/c_{\mathrm{eff}}$, and the first condition puts the latter below the former. Above the LCL, with $r_s$ the saturation mixing ratio and $r_t$ the total water, $\mathrm{d}\ln T/\mathrm{d}\ln p = N/D$ with $N = (R_d + r_s R_v)\bigl(1 + L_v r_s/(R_d T)\bigr)$ and $D = c_{pd} + (r_t - r_s)c_l + r_s c_{\mathrm{eff}} + L_v r_s (1 + r_s R_v/R_d)(\ln e_s)'$, so that
$$R_d D - c_{pd} N = R_d (r_t - r_s) c_l + r_s \bigl(R_d c_{\mathrm{eff}} - c_{pd} R_v\bigr) + L_v r_s (R_d + r_s R_v)\Bigl((\ln e_s)' - \frac{c_{pd}}{R_d T}\Bigr) \ge 0.$$
No state of an ascent is warmer than $T_{\mathrm{hot}}$. The parcel cools as it rises, so this is a statement about the launch, and only a supersaturated launch is warmer than $T_{\mathrm{par}}$. Write $\sigma = e_{\mathrm{par}}/e_s(T_{\mathrm{par}}) > 1$. If it equilibrates to a saturated state at $T$, then $e_s(T) \le e_{\mathrm{par}}$, so $\ln\sigma \ge \int_{T_{\mathrm{par}}}^{T} T'(\ln e_s)'\,\mathrm{d}\ln T' \ge (c_{pd}/R_d)\ln(T/T_{\mathrm{par}})$ by the second condition. If it equilibrates to an unsaturated state at $T$, the entropy balance of Lemma 1.4 gives $H(T) - H(T_{\mathrm{par}}) \le R_v \ln\sigma$, and $H' = c_{\mathrm{eff}}/T$, so $(c_{pd} R_v/R_d)\ln(T/T_{\mathrm{par}}) \le R_v\ln\sigma$ by the first. Either way $T \le T_{\mathrm{par}}\,\sigma^{R_d/c_{pd}}$. Equilibration only warms the launch (Lemma 1.4) and no launch starts above $p_b$, so integrating the exponent from the launch to $p_j$ gives the floor. $\blacksquare$

With $c = T_f - b$ the pole of Bolton's formula ($29.65\,\mathrm{K}$) and $A = L_{v0} - (c_{pv} - c_l) T_f > 0$, $T\,(\ln e_s)' = a b\,T/(T - c)^2$ decreases in $T$, and $c_{\mathrm{eff}}'(T) = -R_v a b\,(T + c)/(T - c)^3 + A/T^2$ is non-positive exactly where $(T - c)^3/\bigl((T + c)T^2\bigr) \le R_v a b/A$, whose left side increases in $T$. So $c_{\mathrm{eff}}$ falls to a single minimum at some $T_m$ and rises after it, and both conditions need testing only at $T_{\mathrm{hot}}$ and, if $T_{\mathrm{hot}} > T_m$, at $T_m$, which the code finds by bisection on the sign of $c_{\mathrm{eff}}'$. With the constants of `PHYSICAL_THERMO` the conditions hold at every temperature ($c_{\mathrm{eff}} \ge 1861$ against $c_{pd} R_v / R_d = 1617\,\mathrm{J/(kg\,K)}$). With Emanuel's they hold up to $371.6\,\mathrm{K}$: above it $c_{\mathrm{eff}}$ drops as low as $1608$ at $T_m = 407\,\mathrm{K}$, and sampled ascents of moist parcels launched between $372$ and $399\,\mathrm{K}$ run up to $0.03\,\mathrm{K}$ below the dry adiabat. A parcel that fails the test gets the unconditional quotient of Lemma 2 instead, which needs no floor.

**Theorem 1 (Exclusion by Bounds).**
Let $G_{\min} \le G(p) \le G_{\max}$ for all $p \in [a, b]$. Then $F > 0$ on $[a, G_{\min})$ and $F < 0$ on $(G_{\max}, b]$. Every classical root and every jump equilibrium in $[a, b]$ therefore lies in $[\max(a, G_{\min}),\, \min(b, G_{\max})]$, and $[a, b]$ holds no equilibrium of any kind if $G_{\min} > b$ or $G_{\max} < a$.

*Proof.* For $p < G_{\min}$, $F(p) = G(p) - p \ge G_{\min} - p > 0$; for $p > G_{\max}$, $F(p) \le G_{\max} - p < 0$. $\blacksquare$

**Corollary (Exclusion Chain).** If $F > 0$ on $[p_{\mathrm{floor}}, a_k)$ and $t \ge a_k$, then $a_{k+1} = \min(t, G_{\min}(a_k, t))$ extends this to $[p_{\mathrm{floor}}, a_{k+1})$. The mirror image $b_{k+1} = \max(t, G_{\max}(t, b_k))$ extends $F < 0$ downward. Near a root $r$ these are Picard iterations: the remaining gap shrinks by about $G'(r)$ per step, so a chain closes in on a root only linearly. No bound on the values of $G$ alone does better, which is why the proof of Section 5 ends with a bound on the slope.

### 3.4 A Bound Without Any Ascent

**Lemma 4 (Ascent-Free CAPE Bound, `_work_upper_bound`).**
Let a parcel family be launched from $p \in [a, b]$, and let $\theta = T\,\frac{1 + r_v/\varepsilon}{1 + r_v}$ be evaluated at the launch state for $p = a$ (after equilibrating a supersaturated launch, Lemma 1.4). Then
$$\mathrm{CAPE}(p) \le \sum_{j:\, p_j \le b} R_d\,\Delta_j \ln p\;\max\bigl(0,\; \theta - \min(T_{v,j-1}, T_{v,j})\bigr) \qquad \text{for all } p \in [a, b],$$
where the first layer starts at $b$.

*Proof.* A lifted parcel never exceeds its launch temperature or its launch vapor mixing ratio, and by Lemma 1 both are largest for the launch at $a$. The expression $T(1 + r_v/\varepsilon)/(1 + r_v)$ increases in $T$ and in $r_v$ (Lemma 2.1), and condensate loading only lowers the density temperature, so $T_{\rho,j}(p) \le \theta$ at every level. The buoyancy at either end of a layer is then at most $\theta$ minus the colder end of the environment, which bounds the trapezoid and the LNB peak of that layer. Summing from $b$ instead of from the launch only adds non-negative terms. $\blacksquare$

With $T_{\mathrm{out}}$ between the coldest and the warmest sounding temperature, Lemma 4 for both parcels gives a lower bound on $G$ over $[a, b]$ (`g_lower_bound_without_ascent`) at about a twentieth of the cost of one evaluation of $F$. It is crude near the surface but clears the deep part of the column, where parcels launched at low pressure would need unphysically large CAPE.

---

## 4. A Bound on the Slope That Needs No Regime

`g_slope_bounds` bounds the slope of $G$ on $[a, b] \subseteq [p_{\mathrm{floor}}, p_{\mathrm{cap}}]$ from the ascents of the two end launches. It does not need to know which plume wins.

**Derivatives of one candidate.** The implicit derivative equations of Lemma 1 enclose $T_j'(p)$ and $r_{v,j}'(p)$ at every level (taking the hull of both branches at an LCL crossing), and from them the buoyancy slopes $b_j'(p)$. For an LNB in layer $j$ with crossing fraction $f = \frac{b_{\mathrm{lo}}}{b_{\mathrm{lo}} - b_{\mathrm{up}}} \in (0, 1]$,
$$\frac{d}{dp}\!\left(\frac{b_{\mathrm{lo}}^2}{b_{\mathrm{lo}} - b_{\mathrm{up}}}\right) = f(2 - f)\,b_{\mathrm{lo}}'(p) + f^2\,b_{\mathrm{up}}'(p), \qquad f'(p) = \frac{(1 - f)\,b_{\mathrm{lo}}'(p) + f\,b_{\mathrm{up}}'(p)}{b_{\mathrm{lo}} - b_{\mathrm{up}}},$$
plus the term $\frac{R_d}{2p}(\dots)$ of the first layer, whose depth moves with the launch. This encloses the slope $W_k'(p)$ of the peak work of every outflow candidate $k$, and the slope of its outflow temperature $T_{\mathrm{out},k} = (1 - f)\,T_{j-1} + f\,T_j$.

**Lemma 5 (Regime-Free Slope Bound, `parcel_cape_slope_bounds`).**
Let $K$ be the set of candidates whose peak-work upper bound reaches $\mathrm{CAPE}_{\min}$, the largest lower bound on the running work at any level and on any peak (Lemma 3).
1. $\mathrm{CAPE}$ is Lipschitz on $[a, b]$ and its slope lies in the hull of the slopes $W_k'$, $k \in K$ (together with $0$ if $\mathrm{CAPE}_{\min} = 0$).
2. $T_{\mathrm{out}}$ is continuous on $[a, b]$, with its slope in the hull of the $T_{\mathrm{out},k}'$, if $\mathrm{CAPE}_{\min} > 0$ and $K$ consists of the LNB candidates of a contiguous block of layers above every launch, in each of which the buoyancy drop $b_{\mathrm{lo}} - b_{\mathrm{up}}$ is positive for every launch.

*Proof.* (1) $\mathrm{CAPE}(p) = \max(0, \max_z W(z; p))$ is the largest running work along the ascent, attained at an LNB or at the sounding top. $W$ is Lipschitz in $p$ uniformly in $z$, so the maximum is Lipschitz, and wherever it is differentiable its derivative is that of a maximizing candidate. A candidate outside $K$ stays below $\mathrm{CAPE}_{\min}$ and never maximizes. (2) Positive drops across a contiguous block make the buoyancy decrease strictly from the bottom of the block to its top, for every launch. Each launch therefore has exactly one neutral level in the block, which holds its outflow since no candidate outside the block can win and $\mathrm{CAPE} > 0$. That level moves continuously with the launch, through sounding levels included, and so does the temperature read off there. $\blacksquare$

The running CAPE lower bound can only increase as layers are added. If a candidate's upper bound plus the work margin of $10^{-9}\,\mathrm{J/kg}$ is already below the current lower bound, it cannot enter $K$ later. The solver skips that peak's derivatives and tests the surviving candidates against the final lower bound. Equality retains the candidate.

Condition 2 fails where two separated plumes compete (Section 1.2, item 1): $T_{\mathrm{out}}$ can then jump, and `g_slope_bounds` reports that no slope bound exists. Without dissipative heating $T_{\mathrm{out}}$ does not enter $G$ and only part 1 is needed.

**Lemma 6 (Single Outflow Switch, `g_slope_bounds_by_outflow`).**
Let $\mathrm{CAPE}_{\min} > 0$, and let $K$ consist of the LNB candidates of two blocks of layers, $A$ below and $B$ above, with at least one layer between them. Suppose that in each block the buoyancy drop across every layer is positive for every launch, that every launch is buoyant at the base of the block, and that none is buoyant at its top. If the hull of the slopes $W_k'$ over $A$ and the hull over $B$ are disjoint, then
1. the outflow level changes block at most once on $[a, b]$: it lies in one block for the launches below some pressure $p_\ast$ and in the other above it;
2. over the launches of either block, Lemma 5.2 and the slope bound on $G$ hold with the candidates of that block alone.

*Proof.* As in Lemma 5.2, every launch has exactly one neutral level in each block. Its peak works $W_A(p)$ and $W_B(p)$ are continuous on all of $[a, b]$, with slopes in the hulls of their blocks, and $\mathrm{CAPE} = \max(W_A, W_B)$ because no other candidate can win. The hulls being disjoint, $W_B - W_A$ is strictly monotone, so it vanishes at one point $p_\ast$ at most, and the outflow level is the neutral level of $A$ on one side of it and that of $B$ on the other. On either side the argument of Lemma 5.2 applies to that block. $\blacksquare$

The outflow pressures of the two blocks lie on either side of $p_{\mathrm{split}}$, midway between the top of $A$ and the base of $B$, so one evaluation of $F$ tells which block holds the outflow of a given launch. No threshold on the size of the jump is involved. How often the conditions hold depends on the soundings. On perturbed soundings with competing plumes (1,070 switches) they hold around 98% of the switches in a cell of $0.1\,\mathrm{Pa}$ or less, 96% at $1\,\mathrm{Pa}$, 83% at $10\,\mathrm{Pa}$, 43% at $100\,\mathrm{Pa}$ and 7% at $1\,\mathrm{kPa}$; wider cells fail on the disjoint hulls. A switch whose other candidate is a parcel still buoyant at the sounding top is not covered at any width. Within about $3 \times 10^{-10}\,\mathrm{Pa}$ of a switch the computed winner can alternate between adjacent floats, which is rounding in the two peak works and lies inside the root tolerance.

**Slope of the map.** Where $\mathrm{CAT} > 0$,
$$G'(p) = \frac{G(p)}{R_d\,\overline{T_v}(p)}\left(-\mathrm{CAT}'(p) + \frac{\mathrm{CAT}(p)}{\overline{T_v}(p)}\,\overline{T_v}'(p)\right), \qquad \mathrm{CAT}' = \alpha\,\mathrm{CAPE}^{*\prime} + (1 - \alpha)\,\mathrm{CAPE}_m' + \alpha'\,(\mathrm{CAPE}^* - \mathrm{CAPE}_m),$$
with $\alpha' = -\frac{1}{2}\frac{C_k}{C_D}\frac{T_s}{T_{\mathrm{out}}^2}\,T_{\mathrm{out}}'$ and $\overline{T_v}'(p) = -\frac{1}{2} T_s \frac{(1 - \varepsilon)e_s(T_s)}{(p - (1 - \varepsilon)e_s(T_s))^2}$. Where $\mathrm{CAT} \le 0$ the map is constant. If the enclosure of $\mathrm{CAT}$ contains $0$, the bound is formed for $\mathrm{CAT} \in [0, \mathrm{CAT}_{\max}]$ and the slope $0$ is added to the hull: $G$ is continuous across the kink and has one of the two slopes on either side. The result is an enclosure $[G_{\min}', G_{\max}']$ with
$$G_{\min}'\,(y - x) \le G(y) - G(x) \le G_{\max}'\,(y - x) \qquad \text{for all } a \le x \le y \le b,$$
without splitting at sounding levels, LCL crossings, LNB layer transitions or the $\mathrm{CAT} = 0$ kink.

**A cheaper test for uniqueness.** Write $D$ for the interval enclosing the expression in parentheses in $G'$ above. Clamping $\mathrm{CAT}$ at zero makes the exponent nonpositive, so $0\le G\le p_{\mathrm{msl}}$. Since the denominator is positive, an outer enclosure for the slope is
$$
I = \frac{[0,p_{\mathrm{msl}}]}{R_d\,[\overline{T_v}(b),\overline{T_v}(a)]}\,D.
$$
This interval includes the zero slope at a clamp. If its padded upper endpoint is strictly below $1$, Theorem 2.1 applies immediately. Otherwise the solver evaluates both exponential bounds on $G$ before deciding whether to narrow the pressure interval. The sweeps use the tighter slopes directly because their step lengths depend on the endpoints.

**Theorem 2 (What a Slope Bound Decides).**
Let $m \le G' \le M$ on $[c, d]$ in the sense above.
1. If $M < 1$, $F$ is strictly decreasing on $[c, d]$: it has at most one root there, a `[+, -]` crossing, and it has one exactly when $F(c) \ge 0 > F(d)$.
2. If $F(d) < 0$, then $F < 0$ on $(d - \rho, d]$ with $\rho = -F(d) / (1 - m)$, and on all of $[c, d]$ if $m \ge 1$.
3. If $F(c) > 0$, then $F > 0$ on $[c, c + \rho)$ with $\rho = F(c) / (1 - m)$, and on all of $[c, d]$ if $m \ge 1$.
4. If $F(c) \le 0$, then $F \le 0$ on $[c, c + \rho]$ with $\rho = -F(c) / (M - 1)$, and on all of $[c, d]$ if $M \le 1$.

*Proof.* (1) $F(y) - F(x) \le (M - 1)(y - x) < 0$. (2) $F(p) \le F(d) + (1 - m)(d - p)$; (3) and (4) are the same inequality from the lower end. $\blacksquare$

Items 2 to 4 matter where $G' \approx 1$ (near-critical columns): a bound on the values of $G$ advances by $|F|$ per step there, the slope cone by $|F| / |1 - m|$.

---

## 5. Deciding the Equilibria of a Column

Let $p_{\mathrm{top}}^\ast = \min(p_{\mathrm{msl}}, p_{\mathrm{cap}})$. Above $p_{\mathrm{cap}}$ the launch is capped, $G$ is constant and $F$ falls with slope $-1$: that zone holds the root $G(p_{\mathrm{cap}})$ if it lies inside and at or above $p_{\mathrm{floor}}$, and no root otherwise. `predict_root` (a Picard/secant march from $p_{\mathrm{msl}}$ followed by Chandrupatla refinement) supplies a candidate $r_0$, a sign change of $F$ bracketed to $10^{-8}\,\mathrm{Pa}$. It carries no obligation: it may fail, or find an equilibrium that is not the highest.

### 5.1 The Uniqueness Proof (`is_only_equilibrium`)

1. **Exclude deep pressures without an ascent.** Starting at $a=p_{\mathrm{floor}}$, try windows $[a,\rho a]$ with $\rho \in \{2.5, 1.5, 1.2, 1.08\}$, clipped at the candidate or the cap. Clear a window only when the lower bound of Lemma 4 and Theorem 1 exceeds its upper end.
2. **Advance from below.** Use the exclusion chain of Section 3.3 toward $r_0$ or the cap. One ascent per parcel suffices when $\alpha_{\max}\le 1$. For the preliminary test, use the coldest possible outflow temperature in the sounding if dissipative heating is on. Otherwise $\alpha=C_k/(2C_D)$. If $\alpha$ could exceed $1$, the coefficient of $\mathrm{CAPE}_m$ could be negative, so use both endpoints of each parcel interval.
3. **Prove strict decrease.** On the remaining interval $[a,b]$, initially with $b=p_{\mathrm{top}}^\ast$, try the slope test of Section 4. A continuous map with $G'_{\max}<1$ settles uniqueness. For a candidate in the constant zone, steps 1 and 2 suffice if they exclude the entire region below the cap.
4. **Refine only when necessary.** If the first slope bound is inconclusive, tighten the lower side using step 2 and the upper side using $b\leftarrow\min(b,\max(r_0,G_{\max}(r_0,b)))$. Retry the slope test when the larger gap beside the candidate has shrunk to $40\%$ of its previous size. A stalled exclusion can prompt a final slope check. Window sizes, retry thresholds and iteration budgets control when to try a stronger test. Only a bound can exclude a pressure interval.

**Theorem 3.** If the procedure reports success, $r_0$ is the only equilibrium on $[p_{\mathrm{floor}}, p_{\mathrm{msl}}]$.

*Proof.* $F > 0$ on $[p_{\mathrm{floor}}, a)$ and $F < 0$ on $(b, p_{\mathrm{top}}^\ast]$ by Theorem 1, and $F$ is strictly decreasing on $[a, b]$ by Theorem 2.1. $F$ therefore changes sign exactly once on $[p_{\mathrm{floor}}, p_{\mathrm{top}}^\ast]$, from $+$ to $-$, at a point of $[a, b]$, and $r_0 \in [a, b]$ is that point to within the root tolerance. Above $p_{\mathrm{cap}}$, $F$ continues to fall. If instead $r_0 \ge p_{\mathrm{cap}}$ lies in the constant zone, success requires $F > 0$ on all of $[p_{\mathrm{floor}}, p_{\mathrm{cap}})$ from steps 1 and 2 alone. $\blacksquare$

A failure of the procedure means undecided, never that a second equilibrium exists. It occurs when $G' \ge 1$ near the root, when two plumes compete so that no slope bound exists, or when a bound cannot be formed. It is also more frequent where $\alpha$ can exceed $1$ (large $C_k / C_D$): $(1 - \alpha)\,\mathrm{CAPE}_m$ then enters $\mathrm{CAT}$ negatively, so the bound of step 1 has to take $\mathrm{CAPE}_m \ge 0$ and step 2 needs the two-sided bound, and both clear less per step.

### 5.2 The Sweeps

**Downward (`highest_equilibrium`).** The sweep keeps $F < 0$ on $(d, p_{\mathrm{msl}}]$, starting from what Section 5.1 established, and treats one cell $[c, d]$ at a time:
- $G_{\max}(c, d) < c$: the cell is cleared (Theorem 1).
- $G_{\max}' < 1$ on the cell: $F(c) < 0$ clears it; otherwise it holds exactly one equilibrium (Theorem 2.1), which is $r_0$ if that lies inside and is refined by Chandrupatla's method otherwise.
- $G' \ge m$ on the cell: the stretch of Theorem 2.2 below $d$ is cleared.
- Otherwise $F < 0$ on $(G_{\max}, d]$ (Theorem 1), and the next cell is as wide as that gain.
- A cell at most $1\,\mathrm{Pa}$ wide (`_SWEEP_SWITCH_CELL_PA`) can request separate slopes for two outflow blocks. Narrowing a wider cell often removes the switch from it. When Lemma 6 applies, evaluate $F$ at both ends. If both outflows lie in the same block, its slope bound applies to the whole cell.
- For different blocks, bisect on the block to bracket the switch $p_\ast$. Stop when each endpoint's $|F|$ exceeds the bracket width times its block's $\max |G'-1|$. Lemma 6.2 then guarantees that $F$ keeps the sign of each endpoint throughout that piece. For a downward jump through zero, continue to the root tolerance. Apply the block's slope bound above $p_\ast$ first. Once that piece is clear, return the switch itself if $F(p_\ast^-) \ge 0 > F(p_\ast^+)$. Otherwise continue below it.
- A cell no wider than the root tolerance $\delta_{\mathrm{root}} = 10^{-8}\,\mathrm{Pa}$ that none of these steps decides is decided by the signs of $F$ at its ends. The bisection onto a switch stops at that width at the latest.

Reaching $p_{\mathrm{floor}}$ returns `HYPERCANE_NO_EQUILIBRIUM` (`30`). The last cell ends at $p_{\mathrm{floor}}$ itself and is treated like every other cell, so an equilibrium just above the floor is found. The floor belongs to the domain: when the last step ends on it without an evaluation there, $F(p_{\mathrm{floor}})$ is evaluated, and $F(p_{\mathrm{floor}}) \ge 0$ with $F < 0$ above makes the floor the equilibrium (Definition 1.2 with no points below $r_\ast$). An empty range, $p_{\mathrm{floor}} > p_{\mathrm{msl}}$, returns the same status.

**Upward (`lowest_equilibrium`).** The mirror image, from the point $a$ of Section 5.1 up to $r_{\mathrm{upper}} - \delta_{\mathrm{sep}}$ with $\delta_{\mathrm{sep}} = 1\,\mathrm{Pa}$ (`_DISTINCT_ROOT_SEP_PA`). $F$ may be negative at the floor, so the sweep tracks the sign of $F$: on a stretch with $F \le 0$ it advances by Theorem 1 ($G_{\max} < a$) and Theorem 2.4 and looks for the point where $F$ turns positive, which is not an equilibrium; on a stretch with $F > 0$ it advances by Theorem 1 ($G_{\min} > e$) and Theorem 2.3 and stops at the first `[+, -]` crossing. A cell that can hold an outflow switch is cut at the switch as in the downward sweep, and a cell at the root tolerance is decided by its end signs. If $F(a) = 0$ at the start, $F$ is evaluated $\delta_{\mathrm{root}}$ above $a$: a negative value makes $a$ the equilibrium, since $F \ge 0$ up to $a$ (below $a$ lies either nothing, when $a = p_{\mathrm{floor}}$, or a stretch with $F > 0$).

**Theorem 4.** `highest_equilibrium` returns $\max \mathcal{E}_{+-}$, and `lowest_equilibrium` returns $\min\{r \in \mathcal{E}_{+-} : r \le r_{\mathrm{upper}} - \delta_{\mathrm{sep}}\}$ if that set is not empty, up to the root tolerance: a sign of $F$ that holds only on a stretch narrower than $\delta_{\mathrm{root}}$ can go unseen.

*Proof.* Every step but one is a proof. A cell is cleared by Theorem 1 or 2; or $F$ is evaluated at the far end of a cell on which it is monotone, so that the two end signs decide it; or the cell is cut at its only outflow switch, on either side of which Theorem 2 applies with the slope bound of one block (Lemma 6). The exception is a cell no wider than $\delta_{\mathrm{root}}$, among them the bracket of a switch that was closed to that width, which is decided from the signs of $F$ at its ends: a stretch with the other sign that lies strictly inside is narrower than $\delta_{\mathrm{root}}$. That is the precision to which a root is defined at all, since the refinement stops when its bracket is $\delta_{\mathrm{root}}$ wide, about $10^{-13}$ of the pressure.

The cut at a switch is what makes this hold beside a jump. Just above a switch $p_\ast$ at which $F$ jumps up, $F$ can be positive on a wedge of width $F(p_\ast^+) / (1 - G')$, which is arbitrarily small, and the `[+, -]` crossing at its upper end can be the only shallow equilibrium of the column, with the next one hundreds of hPa below. No cell width resolves such a wedge. The sign of $F$ just above the switch does: while the upper end of the bracket lies beyond the wedge, $F$ there is negative but smaller in size than the slope bound times the bracket width, so the bisection goes on until that end is inside the wedge or the bracket is $\delta_{\mathrm{root}}$ wide. The wedge is therefore found whenever $F(p_\ast^+) > (1 - G')\,\delta_{\mathrm{root}}$, and a narrower one is found from some starting points and not from others.

A cell shrinks by a fixed factor whenever no step applies, and the bounds of Section 3 tighten onto $G$ wherever it is continuous, so the sweep reaches every switch or root after finitely many cells. Where Lemma 6 is not available (three competing blocks, a candidate at the sounding top or in the launch band, slopes too close to separate), the cells shrink to $\delta_{\mathrm{root}}$ around the switch instead. $\blacksquare$

**The pressure returned.** The refinement ends with a bracket $[x_-, x_+]$ no wider than $\delta_{\mathrm{root}}$ with $F(x_-) \ge 0 > F(x_+)$, and `p_rmw` is $x_-$. The equilibrium therefore still lies in $[\texttt{p\_rmw}, p_{\mathrm{msl}}]$, and a second solve with `p_rmw_min` set to the `p_rmw` of the first returns the same equilibrium to within $\delta_{\mathrm{root}}$; an equilibrium that lies below `p_rmw_min` by any amount is outside the domain and is not returned. The state reported with it (wind, outflow, residual) is that of the end with the smaller $|F|$. The two ends differ by more than rounding only at a jump, where that choice decides which of the two outflow levels is reported.

**Rounding and resolution.** A residual uncertainty $\varepsilon_F$ near a smooth root can cause sign changes over a pressure range of order $\varepsilon_F/|1-G'|$. In particular, stress tests on a synthetic $342\,\mathrm{K}$ sea surface found differences of several $10^{-8}\,\mathrm{Pa}$ between sampled values and bounds on intervals only $10^{-8}\,\mathrm{Pa}$ wide. Near a jump, a positive interval narrower than the root tolerance can separate two very different wind solutions. The tolerance limits the resolution of the pressure search. It does not bound the wind difference between distinct equilibria.

### 5.3 Failure Reporting

A bound that cannot be formed is traced to the evaluation that fails at one of its ends, whose status is returned. If neither end fails, or if a sweep exceeds its step budget, the column returns `SOLVER_NONCONVERGENCE` (`32`). No path drops a stretch of the domain silently.

### 5.4 The Driver (`solve_pi_column`)

`diagnostics.solver_tier` records the highest stage reached, including on failure. Screening before the first pressure evaluation gives `NOT_RUN` ($-1$).

| Stage | When the solver uses it |
| --- | --- |
| `ORDINARY` (0) | Evaluate the surface residual, predict one root and attempt the first uniqueness proof. |
| `REFINED` (1) | Use the full CAPE enclosure for a possible negative weight, tighten the bracket after a failed slope test, or test the slope after exclusion stalls. |
| `GLOBAL` (2) | Search the unresolved range when the predictor cannot supply a classical candidate or uniqueness remains undecided. |
| `EXCEPTIONAL` (3) | Treat a possible single switch with separate slope bounds, or use endpoint signs in a cell at the pressure tolerance where monotonicity remains undecided. |

A nonempty global search starts with `highest_equilibrium`. If a distinct deeper equilibrium is still possible, `lowest_equilibrium` searches for it. The driver reports the highest tier from either sweep, regardless of which equilibrium was requested. The derived flag `adversarial` means that the search reached `GLOBAL` or `EXCEPTIONAL`. A flagged column can have a single well-resolved equilibrium. `multiple_equilibria` records the actual finding and `status` reports the physical or numerical outcome.
