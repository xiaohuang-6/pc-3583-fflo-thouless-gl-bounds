# Certified Partial Result for PC-003583: Analytical Phase Boundaries, Weak-Coupling Quartic Crystallography, Exact Depolarization Bounds, and Normal-Phase Audit for the 3D Continuum FFLO Superfluid

## 0. Conventions, Scope, and Honest Status

**Problem (PC-003583).** Consider a homogeneous three-dimensional gas of two equal-mass fermion species ($\uparrow, \downarrow$) with zero-range $s$-wave scattering length $a_s$ at zero temperature $T = 0$, fixed total density $n = n_\uparrow + n_\downarrow$, $k_F = (3\pi^2 n)^{1/3}$, and Zeeman field $h = (\mu_\uparrow - \mu_\downarrow)/2$ (with $\mu_\uparrow = \mu + h$, $\mu_\downarrow = \mu - h$). We work in natural Fermi units $\hbar = 2m = 1$ (so $\varepsilon_k = k^2$, $E_F = k_F^2$, $v_F = 2k_F$, and at fixed total density $k_F = 1$, $E_F = 1$, $n = 1/(3\pi^2)$, $N(0) = m k_F/(2\pi^2) = 1/(4\pi^2)$ per spin). The bare coupling $g$ is renormalized by the 3D Lippmann–Schwinger relation
$$\frac{1}{8\pi a_s} = \frac{m}{4\pi a_s} = \frac{1}{g} + \int \frac{d^3 k}{(2\pi)^3} \frac{1}{2k^2}. \tag{1}$$

**Status: `partial_result`.** The full open problem asks for the exact interacting ground-state crystalline reciprocal-lattice structure (fundamental wavevectors, harmonics, and all first-order boundaries minimizing $E - h(N_\uparrow - N_\downarrow)$) across the entire $(h, 1/(k_F a_s))$ plane. We do **not** solve that full interacting many-body problem. Instead, we establish four certified analytical results plus a complete forensic audit of the 6-shard normal-phase Thouless dataset:

- **Section 1 (Audit):** Complete forensic audit of all 6 normal-phase Thouless sweeps (3,072 $h$-rows, 592,896 $(h, Q)$ evaluations) against the exact closed-form functional.
- **Section 2 (Theorem 1):** Exact closed-form 3D $T=0$ bare Thouless functional $I(h, Q)$, weak-coupling Fulde–Ferrell asymptotics, exact $Q = 0$ curvature sign-change $h_{\text{curv}}$, exact subcritical double-well jump $(h_{\text{split}}, Q^*_{\text{split}}, I_{\text{split}})$, benchmark points, and large-$Q$ lower bound.
- **Section 3 (Theorem 2):** Exact scale-invariant grand-canonical mean-field phase boundary ($\mu > 0$), unitarity constants, and exact unapproximated Sheehy–Radzihovsky crossing $h_{\text{FF}}(\eta) = h_c(\eta)$.
- **Section 4 (Theorem 3):** Exact closed-form weak-coupling 3D $T=0$ Ginzburg–Landau pairwise quartic vertex $J(\theta)$, exact rational value $J(\pi) = -1/4$, exact Möbius + Carlson $R_F$ reductions for all four non-pairwise rhombus classes, certified $\bar{\beta}$ and normalized $\beta$ for 9 canonical single-shell structures, and optimal equal-phase theorem.
- **Section 5 (Theorem 4):** Exact many-body (non-mean-field) variational lower bounds on the depolarization threshold $h_{\text{pol}}^{\text{exact}}$ across the crossover via Chevy's single-polaron ansatz.
- **Section 6:** Explicit open gaps and verified references.

Every numerical interval reported below is strictly **outward-rounded** from `flint.arb`/`flint.acb` ball arithmetic (220-bit precision, strict `analytic=True` branch-cut validation inside `acb.integral`, and `Decimal` `ROUND_FLOOR`/`ROUND_CEILING` assertions in `verify.py`).

---

## 1. Forensic Audit of the 6 Normal-Phase Thouless Sweeps

The archived dataset (`audited_data.json.gz`, 86,776 bytes, verified offline by `verify.py`) summarizes 6 complete sweeps of the bare $T=0$ Thouless pair bubble at fixed density $n = 1/(3\pi^2)$ over $h_j = 0.005 + 1.45 j / 511$ ($j = 0, \dots, 511$) and $Q_m = 3m/192$ ($m = 0, \dots, 192$, spacing $\Delta Q = 1/64 = 0.015625$), using midpoint quadrature on $k_i = (i + 1/2) K / n$ ($i = 0, \dots, n - 1$) with leading tail term $(Q^2/4 - \mu)/K$:
$$(K, n) \in \{12, 24, 48\} \times \{4096, 8192\}.$$

All 6 raw shards were complete (512/512 rows each, all values finite, internal consistency of `zero == curve[0]`, `inva == min(curve)`, `Q == Q_grid[argmin(curve)]` verified), and the chemical-potential root solver reproduces $\mu(h)$ to $\le 10^{-12}$ (certified upper bound `1E-12` across all 3,072 rows). However, comparing the quadrature output against the exact closed-form Theorem 1 functional exposes **five concrete defects**:

| Shard | $K$ | $n$ | $\Delta k = K/n$ | $\max_j |\Delta I_{q=0}|$ (at $j$) | $\max_{j, q>0} |\Delta I|$ | Discrete $Q^*$ mismatches | Spurious $Q^* = 1/64$ ($h \ge h_{\text{pol}}$) |
|---:|---:|---:|---:|---|---|---:|---:|
| 0 | 12 | 4096 | 0.002930 | $[0.115943, 0.115944]$ ($j=2$) | $[0.004575, 0.004576]$ | 12 / 512 | 0 / 234 |
| 1 | 12 | 8192 | 0.001465 | $[0.074754, 0.074755]$ ($j=0$) | $[0.003099, 0.003100]$ | 9 / 512 | 0 / 234 |
| 2 | 24 | 4096 | 0.005859 | $[0.152222, 0.152223]$ ($j=0$) | $[0.026267, 0.026268]$ | 19 / 512 | 0 / 234 |
| 3 | 24 | 8192 | 0.002930 | $[0.116050, 0.116051]$ ($j=2$) | $[0.004683, 0.004684]$ | 12 / 512 | 0 / 234 |
| 4 | 48 | 4096 | 0.011719 | $[0.596063, 0.596064]$ ($j=0$) | $[0.052020, 0.052021]$ | **269 / 512** | **234 / 234** |
| 5 | 48 | 8192 | 0.005859 | $[0.152208, 0.152209]$ ($j=0$) | $[0.026281, 0.026282]$ | 19 / 512 | 0 / 234 |

1. **Discontinuity-blind midpoint rule at $q = 0$:** For $q = 0$, the integrand $1 - k^2(1 - \mathbf{1}_{a<h} - \mathbf{1}_{a<-h})/a$ has jump discontinuities of height $\pm k_{F\sigma}^2/h$ at $k = k_{F\sigma}$ (for $h = 0.005$, the Pauli-blocked window has width $\approx h = 0.005$, smaller than $\Delta k = 0.011719$ in shard 4!). Raising $K$ from 12 to 48 at fixed $n = 4096$ quadruples $\Delta k$ and degrades accuracy non-monotonically from $0.116$ to $0.596$.
2. **Spurious finite-momentum optima across the entire fully polarized regime (shard 4):** For $h \ge h_{\text{pol}} = 2^{-1/3}$ (234 of the 512 grid points), the $q = 0$ jump creates an artificial upward bias in `inva(0)`, while $q = 1/64 = 0.015625 > \Delta k$ smears the jump over a ramp of width $q$. Consequently, **all 234/234** fully polarized points in shard 4 falsely report $Q^* = 0.015625$ instead of $0$ (plus 35/278 partially polarized mismatches, totaling 269/512).
3. **Coarse $Q$-grid resolution misses weak-coupling FFLO:** At $h = 0.005$, the true continuous minimum sits near $Q^* \approx \eta_* h \approx 0.006 < \Delta Q = 1/64$. Certified evaluation confirms
   $$I(0.005, 0.006) - I(0.005, 0) \in [-0.261862, -0.261861] < 0 < I(0.005, 1/64) - I(0.005, 0) \in [0.122058, 0.122059],$$
   so shards 0, 1, 3 report $Q^* = 0$ purely because the grid skips over the well.
4. **Unguarded division by $a = k^2 + Q^2/4 - \mu$:** Although generically avoided, exact coincidence $k_i = \sqrt{\mu - Q^2/4}$ produces `0/0` (`NaN`) despite the continuous limit `value/a -> 1/(Qk)` for $Q > 0$ (and `value == 0` identically for $Q = 0$ when $|a| < h$).
5. **Subleading $O(K^{-3})$ tail residual and modeling gap:** Expanding the omitted tail gives
   $$I_{\text{trunc}}(K) - I_{\text{exact}} = -\frac{2}{\pi} \int_K^\infty \left(\frac{\alpha}{k^2 + \alpha} - \frac{\alpha}{k^2}\right) dk = +\frac{2\alpha^2}{3\pi K^3} + O(K^{-5}), \qquad \alpha = \frac{Q^2}{4} - \mu.$$
   Comparing pairs with **identical $\Delta k$** isolates this pure tail residual cleanly at $Q = 3.0$:
   - Shards $(0, 3)$ ($K = 12 \to 24$, $\Delta k = 0.002930$): maximum relative error vs $\frac{2\alpha^2}{3\pi}(12^{-3} - 24^{-3})$ is $9.663807 \times 10^{-3}$.
   - Shards $(2, 5)$ ($K = 24 \to 48$, $\Delta k = 0.005859$): maximum relative error vs $\frac{2\alpha^2}{3\pi}(24^{-3} - 48^{-3})$ is $2.431602 \times 10^{-3}$ (a factor of $4$ reduction matching $O(K^{-2})$ relative to $K^{-3}$).

   Finally, the bare normal-state pair bubble ($\Gamma_0(\mathbf{Q}, 0)^{-1} = 0$; cf. Pini, Pieri, and Calvanese Strinati, 2021, Eqs. (4)–(5)) cannot distinguish competing ordered states (FF, LO, multidirectional crystals), cannot detect first-order transitions (Clogston–Chandrasekhar, phase separation, or negative-$\beta$ crystals), omits Hartree/self-energy shifts, and lacks a proof ruling out minima at $Q > 3$.

---

## 2. Theorem 1 — Exact 3D $T=0$ Bare Thouless Functional and Global Instability Structure

**Theorem 1.** *Fix $h > 0$, let $\mu = \mu(h)$ be the unique real root of $\max(0, \mu+h)^{3/2} + \max(0, \mu-h)^{3/2} = 2$ (so $\mu(h) = 2^{2/3} - h$ for $h \ge h_{\mathrm{pol}} := 2^{-1/3}$), and set $k_{F\sigma} = \sqrt{\max(0, \mu + \sigma h)}$ ($\sigma = \pm 1$) and $\alpha = Q^2/4 - \mu$. Then the regularized $T = 0$ bare Thouless condition $\Gamma_0(\mathbf{Q}, 0)^{-1} = 0$ reads $1/(k_F a_s) = I(h, Q)$, where $I(h, Q)$ has the exact elementary closed form:*
$$I(h, Q) = I_0(Q, \mu) + J(k_{F\uparrow}, Q, \mu) + J(k_{F\downarrow}, Q, \mu), \qquad I_0(Q, \mu) = \sqrt{\max(0, \alpha)}. \tag{2}$$
*For $Q = 0$ and $k_F > 0$,*
$$J(k_F, 0, \mu) = \frac{2k_F}{\pi} - \begin{cases} \dfrac{\sqrt{\mu}}{\pi}\ln\left|\dfrac{k_F + \sqrt{\mu}}{k_F - \sqrt{\mu}}\right|, & \mu > 0, \\[6pt] 0, & \mu = 0, \\[6pt] \dfrac{2\sqrt{-\mu}}{\pi}\arctan\dfrac{k_F}{\sqrt{-\mu}}, & \mu < 0. \end{cases} \tag{3}$$
*For $Q > 0$ and $k_F > 0$, $J(k_F, Q, \mu) = \bigl[F(Q/2 + k_F) - F(Q/2 - k_F)\bigr]/(\pi Q)$ with*
$$F(u) = \frac{1}{2}(u^2 + \alpha)\ln|u^2 + \alpha| - \frac{u^2}{2} - \frac{Q}{2}\bigl(T_2(u; \alpha) - 2u\bigr),$$
$$T_2(u; \alpha) = \begin{cases} u\ln(u^2 + \alpha) + 2\sqrt{\alpha}\arctan(u/\sqrt{\alpha}), & \alpha > 0, \\ 2u\ln|u|, & \alpha = 0, \\ (u+r)\ln|u+r| + (u-r)\ln|u-r|, & \alpha = -r^2 < 0, \end{cases} \tag{4}$$
*with $t\ln|t| := 0$ at $t = 0$. (All formulas extend identically to general fixed $\mu \in \mathbb{R}$ by replacing $\mu(h)$ with $\mu$.)*

**Proof.** Starting from the static bare pair bubble $\Gamma_0(\mathbf{Q}, 0)^{-1} = 0$ with Eq. (1),
$$\frac{1}{k_F a_s} = \frac{1}{2\pi^2} \int d^3 k \left[\frac{1}{k^2} - \frac{1 - f(\xi_{\mathbf{k}+\mathbf{Q}/2, \uparrow}) - f(\xi_{-\mathbf{k}+\mathbf{Q}/2, \downarrow})}{k^2 + \alpha}\right].$$
On the pole sphere $k^2 + \alpha = 0$ ($\alpha < 0$), the angular average satisfies $\langle f_\uparrow + f_\downarrow \rangle_x = 1$ identically: for $Q = 0$ this follows from $\mu - h < \mu < \mu + h$, while for $Q > 0$, setting $a = 0$ gives $\operatorname{clip}(\frac{1}{2} + \frac{h}{2Qk}, 0, 1) + \operatorname{clip}(\frac{1}{2} - \frac{h}{2Qk}, 0, 1) = 1$. Hence the integrand is continuous across $a = 0$ and splits rigorously into Cauchy principal values:
$$I(h, Q) = \frac{2}{\pi}\mathrm{P.V.}\int_0^\infty \frac{\alpha\,dk}{k^2 + \alpha} + \sum_{\sigma=\uparrow,\downarrow} \frac{1}{2\pi^2}\mathrm{P.V.}\int_{|\mathbf{p}| < k_{F\sigma}} \frac{d^3 p}{p^2 - \mathbf{p}\cdot\mathbf{Q} + Q^2/2 - \mu},$$
after shifting $\mathbf{p} = \mathbf{k} + \mathbf{Q}/2$ ($\sigma = \uparrow$) and $\mathbf{p} = -\mathbf{k} + \mathbf{Q}/2$ ($\sigma = \downarrow$). The first term evaluates to $\sqrt{\alpha}$ for $\alpha > 0$ and $0$ for $\alpha \le 0$. For $Q = 0$, the angular integral is trivial and yields Eq. (3). For $Q > 0$, integrating $x = \cos\theta \in [-1, 1]$ gives
$$J(k_F, Q, \mu) = \frac{1}{\pi Q} \int_0^{k_F} p \ln\left|\frac{(p + Q/2)^2 + \alpha}{(p - Q/2)^2 + \alpha}\right| dp = \frac{1}{\pi Q} \int_{-k_F}^{k_F} p \ln\bigl|(p + Q/2)^2 + \alpha\bigr|\,dp,$$
using evenness of the integrand under $p \mapsto -p$. Substituting $u = p + Q/2$ gives $\frac{1}{\pi Q}\int_{Q/2-k_F}^{Q/2+k_F} (u - Q/2)\ln|u^2 + \alpha|\,du$. Direct differentiation verifies $F'(u) = (u - Q/2)\ln|u^2 + \alpha|$ in all three cases ($\alpha > 0, = 0, < 0$), and for $\alpha = -r^2 < 0$, the identity $(u+r)\ln|u+r| + (u-r)\ln|u-r| = u\ln|u^2 - r^2| + r\ln|(u+r)/(u-r)|$ removes the cancelling logarithmic singularities at $u = \pm r$ so $F$ is globally $C^0$. $\square$

### Certified Consequences (verified in `verify.py` Check 2)

1. **Direct quadrature cross-check:** Eq. (2) agrees with `flint.acb.integral` of the defining radial integral (split at all kinks/jumps with exact analytical tail) to $< 10^{-12}$ at all four test points $(h, Q) \in \{(0.5, 0), (0.5, 0.6), (0.8, 1.2), (1.2, 2.5)\}$.
2. **Exact weak-coupling Fulde–Ferrell limit ($h \to 0^+$, $\mu \to 1$, $Q = \eta h$):**
   Expanding Eq. (2) at fixed $\eta = Q/h$ gives
   $$I(h, \eta h) = \frac{2}{\pi}\left[\ln\frac{2h}{8 e^{-2}} + \frac{1}{2}\int_{-1}^1 \ln|1 - \eta x|\,dx\right] + O(h^2 \ln(1/h)),$$
   where $\frac{1}{2}\int_{-1}^1 \ln|1 - \eta x|\,dx = -1 + \frac{1+\eta}{2\eta}\ln(1+\eta) + \frac{\eta-1}{2\eta}\ln|\eta - 1|$. Differentiating yields the unique positive minimizer $\eta_* > 1$ solving $\frac{1}{2\eta_*}\ln\frac{\eta_*+1}{\eta_*-1} = 1$, equivalently $\eta_* \tanh\eta_* = 1$ (since $f(\eta) = \eta\tanh\eta - 1$ satisfies $f'(\eta) = \tanh\eta + \eta\operatorname{sech}^2\eta > 0$ on $(0, \infty)$). At $\eta = \eta_*$, the minimum value simplifies identically to $\frac{1}{2}\ln(\eta_*^2 - 1)$. Using $\Delta_0 = 8 e^{-2} E_F \exp[\pi/(2k_F a_s)]$ and $h_{cc} = \Delta_0/\sqrt{2}$ (Fulde & Ferrell, 1964; Clogston, 1962; Chandrasekhar, 1962):
   - $\eta_* \in [1.1996786402577338, 1.1996786402577339]$,
   - $h_{\text{FF}}/\Delta_0 = \frac{1}{2\sqrt{\eta_*^2 - 1}} \in [0.754439780769, 0.754439780770]$,
   - $h_{\text{FF}}/h_{cc} = \frac{1}{\sqrt{2(\eta_*^2 - 1)}} \in [1.066938969957, 1.066938969958]$,
   - $b_{\text{FF}}/\Delta_0 = \eta_* h_{\text{FF}}/\Delta_0 \in [0.905085290349, 0.905085290350]$,
   - $\Delta I_{\text{wc}} := \lim_{h \to 0^+}[I(h, Q^*(h)) - I(h, 0)] = \frac{1}{\pi}\ln(\eta_*^2 - 1) \in [-0.2618845972, -0.2618845971]$.
3. **Exact $Q = 0$ curvature sign change (subcritical double-well onset):** Expanding $\frac{k}{\pi Q}\ln\left|\frac{k^2+kQ+Q^2/2-\mu}{k^2-kQ+Q^2/2-\mu}\right|$ to $O(Q^2)$ and integrating term-by-term gives, for $0 < h < 2^{-1/3}$,
   $$\left.\frac{1}{2}\frac{\partial^2 I}{\partial Q^2}\right|_{Q=0} = \frac{1}{\pi}\sum_{\sigma=\uparrow,\downarrow}\left[\frac{k_{F\sigma}(k_{F\sigma}^2 - 3\mu)}{12(k_{F\sigma}^2 - \mu)^2} + \frac{1}{8\sqrt{\mu}}\ln\left|\frac{k_{F\sigma} + \sqrt{\mu}}{k_{F\sigma} - \sqrt{\mu}}\right|\right]. \tag{5}$$
   This switches sign from negative to positive at $h_{\text{curv}} \in [0.696566118972, 0.696566118973]$ ($I_{\text{curv}} \in [0.211925610137, 0.211925610138]$). Thus, for $h \in (h_{\text{curv}}, h_{\text{split}})$, $Q = 0$ is already a *local* minimum separated by a barrier from the *global* minimum near $Q \approx 1$.
4. **First-order termination point (not a continuous Lifshitz point):** The finite-$Q$ global minimum jumps discontinuously to $Q^* = 0$ at
   - $h_{\text{split}} \in [0.74840529769, 0.74840529770]$,
   - $Q^*_{\text{split}} \in [0.999984624, 0.999984625]$ (strictly above the Kohn cusp $k_{F\uparrow} - k_{F\downarrow} \in [0.974447343, 0.974447344]$),
   - $I_{\text{split}} \in [0.26198836005, 0.26198836014]$.
5. **Polarization and $\mu = 0$ cusps:**
   - $h_{\text{pol}} = 2^{-1/3} \in [0.793700525984, 0.793700525985]$, $I_{\text{pol}} \in [0.302207512787, 0.302207512788]$.
   - $h_{\mu=0} = 2^{2/3} \in [1.587401051968, 1.587401051969]$, $I_{\mu=0} = \frac{2}{\pi}2^{1/3} \in [0.802090651985, 0.802090651986]$.
6. **Large-$Q$ analytical exclusion:** Whenever $\alpha = Q^2/4 - \mu > 0$, $(p + Q/2)^2 + \alpha > (p - Q/2)^2 + \alpha > 0$ for all $p > 0$, so $J(k_{F\sigma}, Q, \mu) \ge 0$ and hence $I(h, Q) \ge \sqrt{Q^2/4 - \mu}$. For $h \in [2^{-1/3}, 2^{2/3}]$, $I(h, 0) \le \frac{2}{\pi}2^{1/3} < 0.802091$; for $h \in [0.7, 2^{-1/3})$, $k_{F\uparrow} + k_{F\downarrow}$ is strictly decreasing in $h$ (since $d(u^{1/2} + d^{1/2})/dh = d' d^{-1/2}(1 - d/u) < 0$ for $u = \mu+h > d = \mu-h > 0$) and the logarithmic term in Eq. (3) is strictly positive, so $I(h, 0) \le \frac{2}{\pi}(k_{F\uparrow}(0.7) + k_{F\downarrow}(0.7)) < 1.05$. Meanwhile, at $Q \ge 3$ and $h \ge 0.7$, $\sqrt{Q^2/4 - \mu} \ge \sqrt{9/4 - \mu(0.7)} \ge 1.181118 > 1.05$. Hence $Q \ge 3$ is rigorously ruled out for all $h \in [0.7, 2^{2/3}]$. For $h > 2^{2/3}$ ($\mu < 0$), $I(h, 0) \le \sqrt{|\mu|} + \frac{2}{\pi}2^{1/3}$, so $I(h, Q) > I(h, 0)$ whenever $Q^2/4 > \frac{4}{\pi}2^{1/3}\sqrt{|\mu|} + \frac{4}{\pi^2}2^{2/3}$. (On the compact box $h \ge 0.750$, $Q \in [0.02, 3.0]$, `verify.py` verifies $I(h, Q) - I(h, 0) \ge 0.00000917 > 0$ across 12 representative $h$-slices $\times$ 150 $Q$-points including both cusps $h_{\text{pol}}$ and $h_{\mu=0}$; a continuous interval branch-and-bound proof over the entire 2D box is left outside this script.)
7. **Thouless benchmarks (bare ladder, fixed $n$):**

| $1/(k_F a_s)$ | $h_{\text{Th}}$ | $Q^*_{\text{Th}}$ | $P_N = (n_\uparrow - n_\downarrow)/n$ | $h_{\text{Th}}(Q=0)$ |
|---:|---|---|---|---|
| $-1.0$ | $[0.1646614, 0.1646615]$ | $[0.1968203, 0.1968204]$ | $[0.245864, 0.245865]$ | $[0.1119908, 0.1119909]$ |
| $-0.5$ | $[0.3351011, 0.3351012]$ | $[0.4002240, 0.4002241]$ | $[0.492815, 0.492816]$ | $[0.2426191, 0.2426192]$ |
| $0.0$ | $[0.6020411, 0.6020412]$ | $[0.7417929, 0.7417930]$ | $[0.838438, 0.838439]$ | $[0.5131102, 0.5131103]$ |

---

## 3. Theorem 2 — Exact Scale-Invariant Grand-Canonical Mean-Field Crossing

In grand-canonical mean-field (BCS/BdG) theory at fixed $(\mu, h, a_s)$ with $\mu > 0$, exact rescaling by $\sqrt{\mu}$ collapses all parameters to the single dimensionless coupling $\eta := (\sqrt{\mu}\,a_s)^{-1}$ and ratios $\bar{h} = h/\mu$, $\bar{\Delta} = \Delta/\mu$, $\bar{Q} = Q/\sqrt{\mu}$. For the unpolarized uniform BCS state ($\mu = 1$, $E_k = \sqrt{(k^2 - 1)^2 + \bar{\Delta}^2}$),
$$\eta(\bar{\Delta}) = \frac{2}{\pi}\int_0^\infty \left(1 - \frac{k^2}{E_k}\right) dk, \quad n_S(\bar{\Delta}) = \frac{1}{2\pi^2}\int_0^\infty k^2\left(1 - \frac{k^2-1}{E_k}\right) dk,$$
$$\Omega_S(\bar{\Delta}) = -\frac{\bar{\Delta}^2 \eta(\bar{\Delta})}{8\pi} + \frac{1}{2\pi^2}\int_0^\infty \left[k^2(k^2 - 1 - E_k) + \frac{\bar{\Delta}^2}{2}\right] dk. \tag{6}$$
All three functions are strictly monotone in $\bar{\Delta} > 0$: $\eta'(\bar{\Delta}) = \frac{2}{\pi}\int_0^\infty \frac{k^2\bar{\Delta}}{E_k^3}\,dk > 0$; $n_S'(\bar{\Delta}) > 0$ (folding $k^2 = 1 \pm t$ for $t \in (0, 1)$ gives $\frac{t\bar{\Delta}[(1+t)^{3/2}-(1-t)^{3/2}]}{2(t^2+\bar{\Delta}^2)^{3/2}} > 0$ plus positive $t > 1$ tail); and by stationarity $\partial\Omega_S/\partial\bar{\Delta}|_\eta = 0$, $\Omega_S'(\bar{\Delta}) = -\frac{\bar{\Delta}^2}{8\pi}\eta'(\bar{\Delta}) < 0$. Hence endpoint unions on any IVT bracket $[\bar{\Delta}_-, \bar{\Delta}_+]$ yield rigorous enclosures. The competing normal gas has $\Omega_N(\bar{h}) = -\frac{1}{15\pi^2}[\max(0,1+\bar{h})^{5/2} + \max(0,1-\bar{h})^{5/2}]$ and $n_N(\bar{h}) = \frac{1}{6\pi^2}[\max(0,1+\bar{h})^{3/2} + \max(0,1-\bar{h})^{3/2}]$, defining the first-order Clogston–Chandrasekhar boundary $\bar{h}_c(\eta)$ by $\Omega_N(\bar{h}_c) = \Omega_S(\bar{\Delta}(\eta))$ and the second-order single-plane-wave FF boundary $\bar{h}_{\text{FF}}(\eta)$ by $\min_{\bar{Q}} I(1, \bar{h}_{\text{FF}}, \bar{Q}) = \eta$.

**Tail bounds certified in `bcs_mu1_arb` ($K \ge 2$):**
- Gap integral: $\bigl|1 - k^2/E_k + k^{-2}\bigr| = \bigl|\frac{(\bar{\Delta}^2 - 2)k^4 + 2\bar{\Delta}^2 k^2 + 1 + \bar{\Delta}^2}{k^2 E_k((1+k^2)E_k + k^4)}\bigr| \le \frac{2(|\bar{\Delta}^2 - 2| + 3\bar{\Delta}^2 + 1)}{k^4}$, so $\bigl|\int_K^\infty (1 - k^2/E_k)\,dk + K^{-1}\bigr| \le \frac{2}{3}(|\bar{\Delta}^2 - 2| + 3\bar{\Delta}^2 + 1)K^{-3}$.
- Energy integral: $\bigl|k^2(k^2 - 1 - E_k) + \frac{\bar{\Delta}^2}{2} + \frac{\bar{\Delta}^2}{2k^2}\bigr| = \bar{\Delta}^2\bigl|\frac{(k^2+1)\bar{\Delta}^2/(E_k+\xi_k) - 2}{2k^2(E_k+\xi_k)}\bigr| \le \frac{\bar{\Delta}^2(\bar{\Delta}^2 + 1)}{k^4}$, so $\bigl|\int_K^\infty[\cdots]\,dk + \frac{\bar{\Delta}^2}{2K}\bigr| \le \frac{\bar{\Delta}^2(\bar{\Delta}^2 + 1)}{3K^3}$.
- Density integral: $\frac{\bar{\Delta}^2}{2}(K^{-1} - \frac{\bar{\Delta}^2}{6}K^{-3}) \le \int_K^\infty k^2(1 - \xi_k/E_k)\,dk \le \frac{\bar{\Delta}^2}{2}(K^{-1} + K^{-3})$.

**Theorem 2 (verified in `verify.py` Check 3, cross-checked against 35-digit `mpmath`).**
1. **Unitarity ($\eta = 0$):** $\bar{\Delta}_0 \in [1.162200, 1.162201]$, $\xi_{\text{MF}} = \mu/E_F \in [0.590605, 0.590606]$, $\Delta_0/E_F \in [0.686402, 0.686403]$, $h_c/\mu \in [0.807123, 0.807127]$, $h_c/\Delta_0 \in [0.694479, 0.694481]$, while the second-order FF instability sits strictly lower at $h_{\text{FF}}/\mu \in [0.66990, 0.66994] < h_c/\mu$. Thus, within mean-field theory at unitarity, the continuous single-plane-wave FF transition is completely preempted by the first-order Clogston–Chandrasekhar / phase-separation transition.
2. **Exact unapproximated Sheehy–Radzihovsky crossing $\bar{h}_{\text{FF}}(\eta) = \bar{h}_c(\eta)$:**
   - $\bar{\Delta}_0 = \Delta_0/\mu \in [0.430551, 0.430559]$,
   - $\bar{h}_c = \bar{h}_{\text{FF}} \in [0.301894, 0.301899]$,
   - $\bar{Q}_{\text{FF}} = Q_{\text{FF}}/\sqrt{\mu} \in [0.356310, 0.356316]$,
   - $\eta_{\text{FF}} = (\sqrt{\mu}\,a_s)^{-1} \in [-0.600817, -0.600807]$,
   - Superfluid phase-separation edge ($n = n_S$): $1/(k_{F,S} a_s) \in [-0.559822, -0.559812]$,
   - Normal phase-separation edge ($n = n_N$): $1/(k_{F,N} a_s) \in [-0.594086, -0.594075]$ ($n_N/n_S \in [0.836757, 0.836766]$, $P_N \in [0.436097, 0.436107]$).
3. **Comparison with Sheehy & Radzihovsky (2007, Sec. VIII.E, `gapffsingle3`):** Using an $O(h^2/\mu^2)$ small-field truncation (with $h_c \approx \Delta_{\text{BCS}}/\sqrt{2}$ and weak-coupling $\ln(8\mu/\Delta_{\text{BCS}})$), Sheehy & Radzihovsky reported the critical coupling $1/(k_F |a_{s*}|) \approx 0.46$ (i.e. $1/(k_F a_{s*}) \approx -0.46$). At the exact $\bar{\Delta}_0 = 0.50$ point, where $1/(k_{F,S} a_s) \in [-0.4658, -0.4657]$, our certified evaluation gives $\min_{\bar{Q}} I(1, \bar{h}_c, \bar{Q}) - \eta \in [0.01144, 0.01145] > 0$, proving the continuous FF instability is strictly preempted there. At fixed total density $n$ in single-channel mean-field theory, the continuous single-plane-wave FF window closes at $1/(k_F a_s) \in [-0.594086, -0.594075]$ (shifted by $\approx 0.13$ deeper into the BCS side relative to $-0.46$; note Sheehy & Radzihovsky also explicitly cautioned that mean-field theory itself lacks a small parameter near unitarity).
4. **Weak-coupling FF quartic positivity:** Direct certified `acb.integral` evaluation of the weak-coupling 3D $T = 0$ single-plane-wave FF grand potential $\Omega_{\text{FF}}(\Delta)/(N(0)\Delta_0^2)$ at $h = h_{\text{FF}}$, $b = b_{\text{FF}}$, $\Delta = 0.01\Delta_0$ gives $\Omega_{\text{FF}}/\bigl(N(0)\Delta_0^2(\Delta/\Delta_0)^4\bigr) \in [0.500168, 0.500169]$, confirming the exact asymptotic $\frac{1}{2}\Delta^4$ (second-order transition; cf. Theorem 3).

---

## 4. Theorem 3 — Exact Weak-Coupling 3D $T=0$ Ginzburg–Landau Quartic Kernel and Certified Reciprocal-Lattice Table

Near the weak-coupling instability $h = h_{\text{FF}}$ ($h \ll \mu$, $v_F Q/2 = \eta_* h$; rescale to $h = 1$, $|\mathbf{b}_j| = \eta_*$), expand a general single-shell order parameter $\Delta(\mathbf{r}) = \sum_{j=1}^M \Delta_j e^{i\mathbf{Q}_j \cdot \mathbf{r}}$ ($|\Delta_j| = \Delta$, $|\mathbf{Q}_j| = Q^*$):
$$\frac{\Omega[\Delta] - \Omega_N}{N(0)} = \alpha_2 \sum_{j=1}^M |\Delta_j|^2 + \frac{1}{2} \sum_{\mathbf{b}_1 - \mathbf{b}_2 + \mathbf{b}_3 - \mathbf{b}_4 = 0} J_4(\mathbf{b}_1, \mathbf{b}_2, \mathbf{b}_3, \mathbf{b}_4)\,\Delta_1^* \Delta_2 \Delta_3^* \Delta_4 + O(\Delta^6). \tag{7}$$
Here $J_4$ is the $T \to 0^+$ limit of the one-loop four-fermion box diagram (normalized so $J_4 = 7\zeta(3)/(8(\pi T)^2)$ at $h = Q = 0$, matching Bowers & Rajagopal, 2002, Sec. II.B–III.D):
$$J_4(\mathbf{b}_1, \mathbf{b}_2, \mathbf{b}_3, \mathbf{b}_4) = \int_{S^2} \frac{d\Omega_{\hat{\mathbf{n}}}}{4\pi} \int_0^\infty du\,\operatorname{Re}\!\left[-i\frac{t_1 - t_2}{d_4 - d_1}\right], \qquad t_1 = \frac{1}{(z - d_1)(z - d_2)},\ t_2 = \frac{1}{(z - d_4)(z - d_3)},$$
where $z = -iu - i0^+$, $d_j = 2(1 - \hat{\mathbf{n}}\cdot\mathbf{b}_j)$, and $\mathbf{b}_1 - \mathbf{b}_2 + \mathbf{b}_3 - \mathbf{b}_4 = 0$. Every equal-length 4-tuple satisfying $\mathbf{b}_1 + \mathbf{b}_3 = \mathbf{b}_2 + \mathbf{b}_4$ is either pairwise ($\mathbf{b}_1 = \mathbf{b}_2, \mathbf{b}_3 = \mathbf{b}_4$ or $\mathbf{b}_1 = \mathbf{b}_4, \mathbf{b}_2 = \mathbf{b}_3$) or a planar rectangle $\mathbf{b}_{1,3} = \mathbf{m} \pm \mathbf{a}$, $\mathbf{b}_{2,4} = \mathbf{m} \pm \mathbf{b}$ with $|\mathbf{a}| = |\mathbf{b}|$ and $\mathbf{m} \perp \mathbf{a}, \mathbf{b}$.

**Theorem 3.**
*(a) Pairwise closed form.* For any two wavevectors $\mathbf{b}_1, \mathbf{b}_2$ of length $\eta_*$ separated by angle $\theta \in [0, \pi]$, with critical pairing-ring intersection angle $\theta_c := 2\arccos(1/\eta_*)$, $B := \eta_*\sin(\theta/2)$, $A := \sqrt{1 - \eta_*^2\cos^2(\theta/2)}$, and $\tilde{A} := \sqrt{\eta_*^2\cos^2(\theta/2) - 1}$,
$$J(\theta) = \begin{cases} +\dfrac{1}{4(\eta_*^2 - 1)}, & \theta = 0, \\[8pt] +\dfrac{\arctan(B/\tilde{A})}{4\tilde{A}B}, & 0 < \theta < \theta_c, \\[8pt] -\dfrac{\operatorname{artanh}(A/B)}{4AB}, & \theta_c < \theta \le \pi. \end{cases} \tag{8}$$
In particular, at $\theta = \pi$ ($A = 1, B = \eta_*, \operatorname{artanh}(1/\eta_*) = \eta_*$), **$J(\pi) = -1/4$ exactly**, and the equal-amplitude normalized LO-stripe coefficient ($\beta := \bar{\beta}/M^2$) is
$$\beta_{\text{LO}} = \frac{2J(0) + 4J(\pi)}{4} = \frac{3 - 2\eta_*^2}{8(\eta_*^2 - 1)} > 0, \qquad \frac{\beta_{\text{FF}}}{\beta_{\text{LO}}} = \frac{2}{3 - 2\eta_*^2}. \tag{9}$$

*Proof of (a).* Take the symmetric shift $d_4 = d_1 + \varepsilon$, $d_3 = d_2 + \varepsilon$ ($\varepsilon \to 0$; noting $d_1 - d_2 + d_3 - d_4 = 0$ holds identically), so that $\lim_{\varepsilon\to 0}\frac{t_1 - t_2}{d_4 - d_1} = \lim_{\varepsilon\to 0}\frac{1}{\varepsilon}\bigl[\frac{1}{(z-d_1)(z-d_2)} - \frac{1}{(z-d_1-\varepsilon)(z-d_2-\varepsilon)}\bigr] = \frac{d}{dz}\frac{1}{(z-d_1)(z-d_2)}$. Integrating $z = -iu - i0^+$ ($dz = -i\,du$) from $u = 0$ to $\infty$ yields $J(\theta) = -\frac{1}{4}\operatorname{Re}\int_{S^2}\frac{d\Omega}{4\pi}\frac{1}{(1 - \hat{\mathbf{n}}\cdot\mathbf{b}_1 + i0^+)(1 - \hat{\mathbf{n}}\cdot\mathbf{b}_2 + i0^+)}$. Introducing the Feynman parameter $t = (1+s)/2 \in [0, 1]$ gives $\mathbf{c}(s) = t\mathbf{b}_1 + (1-t)\mathbf{b}_2$ with $|\mathbf{c}(s)|^2 = \eta_*^2(\cos^2(\theta/2) + s^2\sin^2(\theta/2))$. Using $\frac{1}{2}\operatorname{Re}\int_{-1}^1 \frac{dx}{(1 - cx + i0^+)^2} = \frac{1}{1 - c^2}$ (valid for all $c \neq 1$), we obtain
$$J(\theta) = -\frac{1}{8}\operatorname{Re}\int_{-1}^1 \frac{ds}{(1 - \eta_*^2\cos^2(\theta/2)) - \eta_*^2\sin^2(\theta/2)\,s^2 + i0^+},$$
which integrates directly to Eq. (8) (with $B^2 - A^2 = \eta_*^2 - 1 > 0$ guaranteeing $0 < A/B < 1$ for $\theta > \theta_c$). $\square$

*(b) Non-pairwise rectangle integral, Carlson $R_F$ reduction, and Möbius theorem.* For $\mathbf{b}_{1,3} = \mathbf{m} \pm \mathbf{a}$, $\mathbf{b}_{2,4} = \mathbf{m} \pm \mathbf{b}$ with $d_{1,3} = 2(1 - \hat{\mathbf{n}}\cdot\mathbf{m} \mp \hat{\mathbf{n}}\cdot\mathbf{a})$, $d_{2,4} = 2(1 - \hat{\mathbf{n}}\cdot\mathbf{m} \mp \hat{\mathbf{n}}\cdot\mathbf{b})$, shifting $w = z - 2(1 - \hat{\mathbf{n}}\cdot\mathbf{m})$ cancels $d_4 - d_1 = 2\hat{\mathbf{n}}\cdot(\mathbf{a} + \mathbf{b})$ identically, yielding
$$\frac{t_1 - t_2}{d_4 - d_1} = \frac{-2w}{(w^2 - 4u_1^2)(w^2 - 4u_2^2)} \implies J_{\text{rect}}(\mathbf{m}; \mathbf{a}, \mathbf{b}) = -\frac{1}{4}\int_0^1 dt \int_{S^2}\frac{d\Omega}{4\pi}\operatorname{Re}\frac{1}{(1 - \hat{\mathbf{n}}\cdot\mathbf{m})^2 - t u_1^2 - (1-t) u_2^2 + i0^+},$$
where $u_1 = \hat{\mathbf{n}}\cdot\mathbf{a}$, $u_2 = \hat{\mathbf{n}}\cdot\mathbf{b}$. Taking the polar axis $\parallel \mathbf{m}$ (or $\perp \mathbf{a}, \mathbf{b}$ when $\mathbf{m} = 0$) and integrating over the azimuthal angle $\phi$ via $\frac{1}{2\pi}\int_0^{2\pi}\frac{d\phi}{p\cos^2\phi + q\sin^2\phi} = \operatorname{Re}\frac{1}{\sqrt{pq}}$ (vanishing when $pq < 0$) leaves
$$J_{\text{rect}} = -\frac{1}{2}\int_0^{1/2} dt \int_{-1}^1 \frac{du}{2}\,\operatorname{Re}\frac{1}{\sqrt{[(1-mu)^2 - \lambda_+(t)(1-u^2) + i0^+][(1-mu)^2 - \lambda_-(t)(1-u^2) + i0^+]}},$$
where $m = |\mathbf{m}| < 1$ and $\lambda_\pm(t) = \frac{a^2}{2}\bigl(1 \pm \sqrt{1 - 4t(1-t)\sin^2\psi}\bigr)$ ($\cos\psi = \hat{\mathbf{a}}\cdot\hat{\mathbf{b}}$). Applying the Möbius automorphism $z = (u - m)/(1 - mu)$ of $[-1, 1]$ (satisfying $dz = \frac{1-m^2}{(1-mu)^2}du$ and $1 - z^2 = \frac{(1-m^2)(1-u^2)}{(1-mu)^2}$) **reduces the shifted integral identically to the $\mathbf{m} = 0$ case** with effective coupling $\tilde{\lambda}_\pm(t) = \lambda_\pm(t)/(1 - m^2)$ and prefactor $(1 - m^2)^{-1}$:
- For $\tilde{\lambda}_+ < 1$: $\int_0^1 \frac{dz}{\sqrt{(1-\tilde{\lambda}_++\tilde{\lambda}_+z^2)(1-\tilde{\lambda}_-+\tilde{\lambda}_-z^2)}} = R_F(1 - \tilde{\lambda}_-, 1 - \tilde{\lambda}_+, (1 - \tilde{\lambda}_+)(1 - \tilde{\lambda}_-))$.
- For $\tilde{\lambda}_- < 1 < \tilde{\lambda}_+$: $\int_{z_+}^1 \frac{dz}{\sqrt{(\tilde{\lambda}_+ z^2 + 1 - \tilde{\lambda}_+)(\tilde{\lambda}_- z^2 + 1 - \tilde{\lambda}_-)}} = R_F\!\left(\frac{\tilde{\lambda}_+}{\tilde{\lambda}_+ - 1}, \frac{\tilde{\lambda}_+}{\tilde{\lambda}_+ - \tilde{\lambda}_-}, 1\right)\!/\sqrt{(\tilde{\lambda}_+ - 1)(\tilde{\lambda}_+ - \tilde{\lambda}_-)}$.

(Across the single integrable logarithmic transition $\tilde{\lambda}_+(t_c) = 1$, where $\delta = |\tilde{\lambda}_+(t) - 1| \in (0, \delta_0]$ and $\tilde{\lambda}_- \le \lambda_0 < 1$, monotonicity of Carlson's $R_F$ bounds both branches by $\frac{1}{\sqrt{1-\lambda_0}} R_F(1, \delta, \delta) \le \frac{1}{2\sqrt{(1-\lambda_0)(1-\delta_0)}}\ln(4/\delta)$, giving the certified tail bound $\frac{h}{\sqrt{(1-\lambda_0)(1-\delta_0)}}(1 + \ln\frac{4}{m_1 h})$ on $[t_c - h, t_c + h]$ when $|\tilde{\lambda}_+'| \ge m_1$.)

### Certified Values (verified in `verify.py` Check 4; `cube_face` Möbius reduction independently cross-checked at $t=0.25$ against 35-digit `mpmath`)

- $\theta_c \in [67.0683297450, 67.0683297451]^\circ$ (note that the cube's nearest-neighbor angle $\arccos(1/3) \approx 70.53^\circ > \theta_c$ avoids all pairing-ring intersections, whereas the hexagon $60^\circ$, cuboctahedron/BCC $60^\circ$, and icosahedron $63.43^\circ$ all suffer intersecting-ring repulsion).
- $J(0) \in [0.569179382807, 0.569179382808]$, $J(\pi) = -1/4$ (exact), $J(\pi/2) \in [-0.407327882791, -0.407327882790]$.
- $\beta_{\text{LO}} \in [0.034589691403, 0.034589691404]$, $\beta_{\text{FF}}/\beta_{\text{LO}} \in [16.4551737732, 16.4551737733]$.
- Non-pairwise rhombus vertices:
  - $J_{\text{sq}}$ ($m=0, \psi=\pi/2$): $[-0.51374569, -0.51374567]$,
  - $J_{60}$ ($m=0, \psi=\pi/3$): $[-0.3976291681, -0.3976291680]$,
  - $J_{\text{cube,face}}$ ($m=\eta_*/\sqrt{3}, \psi=\pi/2$): $[-0.91178692, -0.91178689]$,
  - $J_{\text{cube,diag}}$ ($m=0, \psi=\arccos(1/3)$): $[-0.53713, -0.53710]$.

| Structure (real-space lattice) | $M$ | Certified $\bar{\beta} = M^2 \beta$ | Certified $\beta = \bar{\beta}/M^2$ | Bowers & Rajagopal (2002) Table 1 |
|---|---:|---|---|---:|
| FF (1 plane wave) | 1 | $[0.56917, 0.56918]$ | $[0.569179, 0.569180]$ | $+0.569$ |
| LO stripe (2 antiparallel) | 2 | $[0.13835, 0.13836]$ | $[0.034589, 0.034590]$ | $+0.138$ |
| 2-wave orthogonal ($90^\circ$) | 2 | $[-0.49096, -0.49095]$ | $[-0.122739, -0.122738]$ | — |
| Triangle | 3 | $[-1.97578, -1.97577]$ | $[-0.219531, -0.219530]$ | $-1.976$ |
| Tetrahedron | 4 | $[-5.72706, -5.72705]$ | $[-0.357941, -0.357940]$ | $-5.727$ |
| Square | 4 | $[-10.35050, -10.35049]$ | $[-0.646906, -0.646905]$ | $-10.350$ |
| Hexagon | 6 | $[23.66892, 23.66893]$ | $[0.657470, 0.657471]$ | $+23.669$ |
| Octahedron (SC) | 6 | $[-31.46656, -31.46655]$ | $[-0.874072, -0.874071]$ | $-31.466$ |
| **Cube (FCC)** | 8 | **$[-110.75715, -110.75627]$** | **$[-1.730581, -1.730566]$** | **$-110.757$** |

**Optimal-phase corollary.** For any single-shell configuration with equal amplitudes $|\Delta_{\mathbf{Q}}| = \Delta$ and phases $\phi_{\mathbf{Q}}$, pairwise terms depend only on $|\Delta_{\mathbf{Q}}|^2|\Delta_{\mathbf{Q}'}|^2$, while each non-pairwise rectangle contributes $J_{\text{rect}} \Delta^4 \cos(\phi_1 - \phi_2 + \phi_3 - \phi_4)$. Because $J_{\text{sq}}, J_{60}, J_{\text{cube,face}}, J_{\text{cube,diag}} < 0$ strictly, choosing equal real phases $\phi_{\mathbf{Q}} = 0$ (up to global $U(1)$ and spatial translation $\phi_{\mathbf{Q}} \mapsto \phi_{\mathbf{Q}} + \theta_0 + \mathbf{Q}\cdot\mathbf{r}_0$) simultaneously sets $\cos(\phi_1 - \phi_2 + \phi_3 - \phi_4) = +1$ for every rectangle and strictly minimizes the quartic energy over all phase choices — favoring $\cos(Qx)+\cos(Qy)$ over chiral $\cos(Qx)+i\cos(Qy)$, and real $\cos\frac{Qx}{\sqrt{3}}\cos\frac{Qy}{\sqrt{3}}\cos\frac{Qz}{\sqrt{3}}$ (FCC) for the cube. Note that $\bar{\beta} < 0$ signals a **first-order transition** requiring higher-order / full non-perturbative BdG stabilization (in Bowers & Rajagopal, 2002, Table 1, $\bar{\gamma}_{\text{cube}} \approx -459.242 < 0$ as well).

---

## 5. Theorem 4 — Exact Many-Body Variational Depolarization Bound (Chevy Polaron)

The results of Sections 2–4 operate within mean-field / weak-coupling theory. By contrast, the following theorem holds for the **exact interacting 3D zero-range Hamiltonian** with no mean-field approximation.

**Theorem 4.** *Consider a fully polarized normal gas $(N, 0)$ at total density $n$ ($k_{F\uparrow} = 2^{1/3} k_F$, $\varepsilon_{F\uparrow} = 2^{2/3} E_F$). Let $y := (k_{F\uparrow} a_s)^{-1} = 2^{-1/3}(k_F a_s)^{-1}$, and let $E_{\mathrm{Chevy}}(y) < 0$ (in units of $\varepsilon_{F\uparrow}$) be the unique root below the particle-hole continuum threshold of Chevy's variational equation (Chevy, 2006; Combescot et al., 2007):*
$$E = \frac{4}{\pi}\int_0^1 \frac{q^2\,dq}{y + D(q, E)}, \qquad D(q, E) = \frac{2}{\pi}\int_1^\infty \left[\frac{k}{2q}\ln\frac{k^2 + kq + c}{k^2 - kq + c} - 1\right] dk - \frac{2}{\pi}, \quad c = -\frac{E}{2} > 0. \tag{10}$$
*Then $D(q, E)$ is strictly increasing in $q \in [0, 1]$ and admits the exact elementary closed form (with $d := c - q^2/4$)*
$$D(q, E) = -\sqrt{\max(0, d)} - \frac{G_+(1 + q/2) - G_-(1 - q/2)}{\pi q}, \qquad G_\pm(u) = F_1(u; d) \mp \frac{q}{2} F_2(u; d), \tag{11}$$
*where $F_1(u; d) = \frac{1}{2}(u^2+d)\ln|u^2+d| - \frac{1}{2}u^2$ and $F_2(u; d) = u\ln|u^2+d| - 2u + g_d(u)$ with $g_d(u) = 2\sqrt{d}\arctan(u/\sqrt{d})$ ($d > 0$), $0$ ($d = 0$), or $\sqrt{-d}\ln|(u+\sqrt{-d})/(u-\sqrt{-d})|$ ($d < 0$); at $q = 0$, $D(0, E) = -\frac{2}{\pi}(1 + \sqrt{c}\arctan\sqrt{c})$. For every $h$ satisfying*
$$h < \frac{1 - E_{\mathrm{Chevy}}(y)}{2}\,\varepsilon_{F\uparrow} = 2^{-1/3}\bigl(1 - E_{\mathrm{Chevy}}(y)\bigr) E_F, \tag{12}$$
*replacing one $\uparrow$ fermion at $\varepsilon_{F\uparrow}$ with one $\downarrow$ impurity strictly lowers $E - h(N_\uparrow - N_\downarrow)$, so the fully polarized normal state ($P = 1$) is rigorously **not** the ground state.*

**Proof.** Applying the Rayleigh–Ritz principle to Chevy's one-particle-hole trial state $|\Psi\rangle = \phi_0 c_{0\downarrow}^\dagger|\mathrm{FS}_\uparrow\rangle + \sum_{|\mathbf{k}|>k_{F\uparrow}, |\mathbf{q}|<k_{F\uparrow}} \phi_{\mathbf{k},\mathbf{q}}\, c_{\mathbf{q}-\mathbf{k},\downarrow}^\dagger c_{\mathbf{k}\uparrow}^\dagger c_{\mathbf{q}\uparrow}|\mathrm{FS}_\uparrow\rangle$ with UV cutoff $\Lambda$ yields an exact upper bound $E_p^{(\Lambda)} \le E_{\mathrm{Chevy}}^{(\Lambda)}$; eliminating $\phi_{\mathbf{k},\mathbf{q}}$ and taking $\Lambda \to \infty$ via Eq. (1) yields Eq. (10). Since $\frac{k}{2q}\ln\frac{k^2+kq+c}{k^2-kq+c} = \frac{k^2}{k^2+c}\sum_{m\ge 0} \frac{1}{2m+1}\bigl(\frac{kq}{k^2+c}\bigr)^{2m}$ for all $k \ge 1, q \in [0, 1], c > 0$, $D(q, E)$ is strictly increasing in $q$. Direct differentiation verifies $\frac{d}{dk}[G_+(k+q/2) - G_-(k-q/2)] = k\ln\frac{k^2+kq+c}{k^2-kq+c}$, and for $k \ge 1$ and $d < 0$ we have $k - q/2 \ge 1 - q/2 \ge q/2 = \sqrt{q^2/4} > \sqrt{-d}$, so no poles occur on $[1, \infty)$. Taking $K \to \infty$ in $[G_+(K+q/2) - G_-(K-q/2)]/(2q) - K$ cancels $2Kq\ln K$ and leaves $-\frac{\pi}{2}\sqrt{\max(0, d)}$, giving Eq. (11). At fixed $N = N_\uparrow + N_\downarrow$, transferring one atom from $\uparrow$ (at $\varepsilon_{F\uparrow}$) to $\downarrow$ changes $E - h(N_\uparrow - N_\downarrow)$ by $(E_p - \varepsilon_{F\uparrow}) + 2h \le (E_{\mathrm{Chevy}}\varepsilon_{F\uparrow} - \varepsilon_{F\uparrow}) + 2h < 0$ whenever Eq. (12) holds. $\square$

### Certified Many-Body Bounds (verified in `verify.py` Check 5)

| $1/(k_F a_s)$ | Certified $E_{\mathrm{Chevy}}/\varepsilon_{F\uparrow}$ | Certified upper bound | Exact lower bound $h_{\mathrm{pol}}^{\mathrm{exact}}/E_F \ge$ | Bare Thouless $h_{\mathrm{pol}}/E_F$ |
|---:|---|---:|---:|---:|
| $-2.0$ | $[-0.197743, -0.197701]$ | $-0.197701$ | $0.950616$ | $0.793701$ |
| $-1.0$ | $[-0.304830, -0.304788]$ | $-0.304788$ | $1.035611$ | $0.793701$ |
| $-0.5$ | $[-0.411028, -0.410986]$ | $-0.410986$ | $1.119901$ | $0.793701$ |
| **$0.0$ (unitarity)** | **$[-0.606649, -0.606648]$** | **$-0.606648$** | **$1.275197$** | $0.793701$ |
| $+0.5$ | $[-1.009088, -1.009046]$ | $-1.009046$ | $1.594581$ | $0.793701$ |
| $+1.0$ | $[-1.841723, -1.841681]$ | $-1.841681$ | $2.255444$ | $0.793701$ |

At unitarity, Chevy's variational bound gives $h_{\mathrm{pol}}^{\mathrm{exact}} \ge 1.275197\,E_F$ (consistent with Chevy 2006's $\approx -0.6\varepsilon_{F\uparrow}$, Combescot et al. 2007's $-0.6066\varepsilon_{F\uparrow}$, and Prokof'ev & Svistunov 2008's diagrammatic MC value $\approx -0.615\varepsilon_{F\uparrow}$), which is more than **twice** the bare mean-field Thouless instability field $h_{\mathrm{Th}}(0) \in [0.6020411, 0.6020412]\,E_F$. **Scope note:** Theorem 4 proves $P < 1$ (instability of the fully polarized state toward a minority atom); it does **not** by itself prove whether the resulting partially polarized state is a normal Fermi liquid, a uniform superfluid, a phase-separated mixture, or an FFLO crystal.

---

## 6. What Remains Open and References

**Open parts not resolved here:**
1. Determination of the exact interacting (beyond-mean-field) ground-state phase diagram across the $(h, 1/(k_F a_s))$ plane, including fluctuation-dressed normal-state self-energies (Pini et al., 2021) and equation-of-state competition at unitarity (Bulgac & Forbes, 2008).
2. Non-perturbative 3D continuum energy minimization over all competing multi-$\mathbf{Q}$ reciprocal lattices and higher harmonics (beyond single-shell quartic GL and single-plane-wave FF; cf. Combescot & Mora, 2004; Mora & Combescot, 2005), including exact first-order boundaries at fixed total density $n$.
3. Continuous 2D interval branch-and-bound proof of $I(h, Q) > I(h, 0)$ over the full compact box $(h, Q) \in [0.750, 2.0] \times [0.02, 3.0]$ (currently verified on 12 $h$-slices $\times$ 150 $Q$-points plus exact analytic bounds for $Q \ge 3$).

**References (Crossref-verified; linked URLs HTTP 200):**
1. D. F. Agterberg *et al.*, "The Physics of Pair-Density Waves: Cuprate Superconductors and Beyond," *Annu. Rev. Condens. Matter Phys.* **11**, 231–270 (2020), DOI: `10.1146/annurev-conmatphys-031119-050711`, [arXiv:1904.09687](https://arxiv.org/abs/1904.09687).
2. M. Pini, P. Pieri, and G. Calvanese Strinati, "Strong Fulde–Ferrell Larkin–Ovchinnikov pairing fluctuations in polarized Fermi systems," *Phys. Rev. Research* **3**, 043068 (2021), [DOI: 10.1103/PhysRevResearch.3.043068](https://doi.org/10.1103/PhysRevResearch.3.043068), [arXiv:2105.00863](https://arxiv.org/abs/2105.00863).
3. P. Fulde and R. A. Ferrell, "Superconductivity in a Strong Spin-Exchange Field," *Phys. Rev.* **135**, A550–A563 (1964), [DOI: 10.1103/PhysRev.135.A550](https://doi.org/10.1103/PhysRev.135.A550).
4. A. I. Larkin and Yu. N. Ovchinnikov, "Nonuniform state of superconductors," *Zh. Eksp. Teor. Fiz.* **47**, 1136 (1964) [*Sov. Phys. JETP* **20**, 762 (1965)].
5. J. A. Bowers and K. Rajagopal, "Crystallography of color superconductivity," *Phys. Rev. D* **66**, 065002 (2002), [DOI: 10.1103/PhysRevD.66.065002](https://doi.org/10.1103/PhysRevD.66.065002), [arXiv:hep-ph/0204079](https://arxiv.org/abs/hep-ph/0204079).
6. D. E. Sheehy and L. Radzihovsky, "BEC–BCS Crossover in 'Magnetized' Feshbach-Resonantly Paired Superfluids," *Phys. Rev. Lett.* **96**, 060401 (2006), [DOI: 10.1103/PhysRevLett.96.060401](https://doi.org/10.1103/PhysRevLett.96.060401), [arXiv:cond-mat/0508430](https://arxiv.org/abs/cond-mat/0508430).
7. D. E. Sheehy and L. Radzihovsky, "BEC–BCS crossover, phase transitions and phase separation in polarized resonantly-paired superfluids," *Ann. Phys.* **322**, 1790–1924 (2007), [DOI: 10.1016/j.aop.2006.09.009](https://doi.org/10.1016/j.aop.2006.09.009), [arXiv:cond-mat/0607803](https://arxiv.org/abs/cond-mat/0607803).
8. L. Radzihovsky and D. E. Sheehy, "Imbalanced Feshbach-resonant Fermi gases," *Rep. Prog. Phys.* **73**, 076501 (2010), [DOI: 10.1088/0034-4885/73/7/076501](https://doi.org/10.1088/0034-4885/73/7/076501).
9. F. Chevy, "Universal phase diagram of a strongly interacting Fermi gas with unbalanced spin populations," *Phys. Rev. A* **74**, 063628 (2006), [DOI: 10.1103/PhysRevA.74.063628](https://doi.org/10.1103/PhysRevA.74.063628), [arXiv:cond-mat/0605751](https://arxiv.org/abs/cond-mat/0605751).
10. R. Combescot, A. Recati, C. Lobo, and F. Chevy, "Normal State of Highly Polarized Fermi Gases: Simple Many-Body Approaches," *Phys. Rev. Lett.* **98**, 180402 (2007), [DOI: 10.1103/PhysRevLett.98.180402](https://doi.org/10.1103/PhysRevLett.98.180402).
11. N. Prokof'ev and B. Svistunov, "Fermi-polaron problem: Diagrammatic Monte Carlo method for divergent sign-alternating series," *Phys. Rev. B* **77**, 020408(R) (2008), [DOI: 10.1103/PhysRevB.77.020408](https://doi.org/10.1103/PhysRevB.77.020408).
12. A. Bulgac and M. M. Forbes, "Unitary Fermi Supersolid: The Larkin–Ovchinnikov Phase," *Phys. Rev. Lett.* **101**, 215301 (2008), [DOI: 10.1103/PhysRevLett.101.215301](https://doi.org/10.1103/PhysRevLett.101.215301), [arXiv:0804.3364](https://arxiv.org/abs/0804.3364).
13. R. Combescot and C. Mora, "The low-temperature Fulde–Ferrell–Larkin–Ovchinnikov phases in 3 dimensions," *Europhys. Lett.* **68**, 79–85 (2004), DOI: `10.1209/epl/i2004-10164-y`.
14. C. Mora and R. Combescot, "Transition to Fulde–Ferrell–Larkin–Ovchinnikov phases in three dimensions: A quasiclassical investigation at low temperature with Fourier expansion," *Phys. Rev. B* **71**, 214504 (2005), [DOI: 10.1103/PhysRevB.71.214504](https://doi.org/10.1103/PhysRevB.71.214504).
15. A. M. Clogston, "Upper Limit for the Critical Field in Hard Superconductors," *Phys. Rev. Lett.* **9**, 266–267 (1962), [DOI: 10.1103/PhysRevLett.9.266](https://doi.org/10.1103/PhysRevLett.9.266).
16. B. S. Chandrasekhar, "A note on the maximum critical field of high-field superconductors," *Appl. Phys. Lett.* **1**, 7–8 (1962), DOI: `10.1063/1.1777362`.
17. S. Takada and T. Izuyama, "Superconductivity in a Molecular Field. I," *Prog. Theor. Phys.* **41**, 635–663 (1969), DOI: `10.1143/PTP.41.635`.
