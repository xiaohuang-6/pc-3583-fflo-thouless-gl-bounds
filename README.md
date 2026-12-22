# PC-003583: Ground-state crystalline reciprocal-lattice structure of the 3D continuum FFLO superfluid (partial result)

This package presents a certified **partial result** for **PC-003583** (*Ground-state crystalline reciprocal-lattice structure of the 3D continuum FFLO superfluid across the Zeeman–interaction phase diagram*). It does **not** resolve the full open many-body problem of determining the exact interacting ground-state crystalline order, higher harmonics, and first-order boundaries across the entire $(h, 1/(k_F a_s))$ plane.

## Summary of Certified Results

All numerical enclosures below are certified using `flint.arb` / `flint.acb` ball arithmetic (220-bit working precision, strict `analytic=True` branch-cut checking for `acb.integral`, and `Decimal` `ROUND_FLOOR`/`ROUND_CEILING` outward rounding) and verified offline by `sh verify.sh`.

1. **Forensic audit of 6 normal-phase Thouless sweeps (`audited_data.json.gz`, 3,072 $h$-rows, 592,896 $(h, Q)$ evaluations):**
   - Compares all 6 finite-cutoff/finite-grid midpoint-quadrature runs $(K, n) \in \{12, 24, 48\} \times \{4096, 8192\}$ against the exact closed-form 3D $T=0$ Thouless functional $I(h, Q)$.
   - Identifies discontinuity-blind midpoint quadrature across the Pauli-blocking jumps at $q = 0$ as the dominant error: $\max|\Delta I_{q=0}| \in [0.596063, 0.596064]$ at $(K, n) = (48, 4096)$ ($h = 0.005$), with non-monotonic degradation when raising $K$ at fixed $n$ and spurious finite-momentum optima $Q^* = 1/64 = 0.015625$ on **234/234** fully polarized points (**269/512** total discrete $Q^*$ mismatches).
   - Isolates the $O(K^{-3})$ subleading radial-tail residual $+\frac{2}{3\pi}(Q^2/4 - \mu)^2 K^{-3}$ via the two equal-$\Delta k$ pairs $(K=12 \to 24, \text{rel. err } 9.663807\times 10^{-3})$ and $(K=24 \to 48, \text{rel. err } 2.431602\times 10^{-3})$.
   - Documents the coarse $Q$-grid miss at $h = 0.005$ ($I(0.006) - I(0) \in [-0.261862, -0.261861] < 0 < I(1/64) - I(0) \in [0.122058, 0.122059]$), the unguarded $a = 0$ division hazard, and the fundamental modeling gap (normal-state bare ladder only).

2. **Theorem 1 — Exact 3D $T=0$ bare Thouless functional & optimizing-momentum switch:**
   - States the real-valued $t\ln|t|$ closed-form expression for $I(h, Q)$ (extending the partially polarized analytic static susceptibility of Basu, 2009, Eqs. (3.11)–(3.13), and Baur, 2011, Eqs. (2.32), (3.36), to all $h > 0, \mu \in \mathbb{R}, Q \ge 0$, including $\mu \le h$, $\mu = 0$, $\alpha = 0$, and $Q = 0$). While $I$ is continuous everywhere, it has a nonzero $+\frac{k_{F\uparrow}k_{F\downarrow}}{\pi h}(Q - Q_c)\ln|Q - Q_c|$ term at the Kohn cusp $Q_c = k_{F\uparrow} - k_{F\downarrow} > 0$ ($\mu > h > 0$), so $\partial_Q I$ is logarithmically singular there (the leading $(Q - Q_+)\ln|Q - Q_+|$ terms cancel at $Q_+ = k_{F\uparrow} + k_{F\downarrow}$).
   - Exact derivative domains used by the certificates in `verify.py`: $\partial_Q I|_\mu$ (`dI_dq_arb`) and $\partial_Q^2 I|_\mu$ (`d2I_dq2_arb`) cover $Q > 0$ away from $\alpha = Q^2/4 - \mu = 0$ and the Kohn cusps $Q = k_{F\uparrow} \pm k_{F\downarrow}$ (both $\mu > h$ and $\mu \le h$); $\frac{1}{2}\partial_Q^2 I|_{Q=0}$ (`d2I_q0_arb`) provides the $Q = 0$ limit strictly for $0 < h < 2^{-1/3}$ ($\mu > h > 0$); $\partial_h I|_\mu$ (`dI_dh_mu_arb`) is restricted to partially polarized $\mu > h > 0$, $Q > 0$, off the Kohn cusps (no $Q = 0$ branch, $\alpha = 0$ allowed); and $dI/dh|_n$ (`dI_dh_fixed_n_arb`) is restricted to partially polarized $\mu > h > 0$, providing the $Q = 0$ limit and the $Q > 0$ branch away from $\alpha = 0$ and the Kohn cusps. Continuous global $Q$-exclusion handles excluded points via `I_thouless_mu_safe_arb` (`xlogx_arb` + smooth $\alpha = 0$ series cancellation) and bisection.
   - Certifies the Fulde–Ferrell weak-coupling constants ($\eta_* \tanh\eta_* = 1$): $\eta_* \in [1.1996786402577338, 1.1996786402577339]$, $h_{\text{FF}}/\Delta_0 \in [0.754439780769, 0.754439780770]$, $h_{\text{FF}}/h_{cc} \in [1.066938969957, 1.066938969958]$, and $\Delta I_{\text{wc}} \in [-0.2618845972, -0.2618845971]$.
   - Certifies the exact $Q = 0$ curvature sign-change $h_{\text{curv}} \in [0.696566118972, 0.696566118973]$ and the **switch in the bare normal-state optimizing momentum** (with continuous global $Q$-exclusion on $(0, \infty)$ via holomorphic Cauchy bounds near $Q = 0$, smooth $\alpha = 0$ cancellation, centered-form derivative branch-and-bound across Kohn cusps, and exact $Q \ge 3$ tails): $h_{\text{split}} \in [0.74840529769, 0.74840529770]$, $Q^*_{\text{split}} \in [0.999984623, 0.999984625]$ ($> k_{F\uparrow} - k_{F\downarrow} \in [0.974447343, 0.974447344]$), $I_{\text{split}} \in [0.26198836009, 0.26198836010]$, $P_N(h_{\text{split}}) \in [0.97785768, 0.97785769]$, refining the bare mean-field coordinate $(0.26, 0.98)$ quoted by Pini et al. (*Phys. Rev. B* **107**, 054505 (2023), `arXiv:2211.15529`, Sec. IV), plus certified benchmarks across full $h$-brackets at $1/(k_F a_s) = -1, -0.5, 0$.
   - Gives an exact analytic tail lower bound ruling out $Q \ge 3$ for all $h \in [0.7, 2^{2/3}]$ (at $h \ge 0.7$, $\sqrt{9/4 - \mu(0.7)} \ge 1.181118 > 0.802091 \ge 2 \cdot 2^{1/3}/\pi$).

3. **Theorem 2 — Grand-canonical mean-field crossing (common $\mu$):**
   - Extends Baur's (2011, Fig. 3.6(b), pp. 38–39) numerical finding that the minimum of $K^{(2)}(q)$ along the Clogston line crosses zero near $1/(k_{F,S} a_s) = -0.56$ by supplying outward-rounded `flint.arb`/`acb` enclosures with certified $O(K^{-3})$ tail bounds, continuous global $Q \in [0, \infty)$ minimization, analytic $\partial_h \Omega_N$, 16-subinterval propagation, and envelope-theorem local uniqueness ($\text{mono\_fac} \ge 0.1098 > 0$).
   - At unitarity ($\eta = (\sqrt{\mu} a_s)^{-1} = 0$): $\xi_{\text{MF}} \in [0.590605, 0.590606]$, $\Delta_0/E_F \in [0.686402, 0.686403]$, $h_c/\mu \in [0.807123, 0.807127]$, and $h_{\text{FF}}/\mu \in [0.66990, 0.66994] < h_c/\mu$.
   - Certifies the unique local crossing inside $\Delta_0/\mu \in [0.430552, 0.430558]$ between the bare single-plane-wave FF instability branch and uniform BCS/normal grand-potential coexistence at common $\mu$: $\eta \in [-0.600817, -0.600807]$, $Q_{\text{FF}}/\sqrt{\mu} \in [0.356309, 0.356317]$, with uniform-state densities $1/(k_{F,S} a_s) \in [-0.559822, -0.559812]$ (enclosing Baur's $-0.56$, contrasted with $-0.46$ of Sheehy & Radzihovsky 2007, Sec. VIII.E) and $1/(k_{F,N} a_s) \in [-0.594086, -0.594075]$; equilibrium FF boundaries and phase-separation edges require finite-amplitude competing states and fixed-density coexistence conditions.

4. **Theorem 3 — Exact weak-coupling 3D $T=0$ Ginzburg–Landau quartic kernel & certified crystal table:**
   - Proves the exact closed-form pairwise quartic vertex $J(\theta)$ with critical ring-intersection angle $\theta_c = 2\arccos(1/\eta_*) \in [67.0683297450, 67.0683297451]^\circ$, exact rational identity $J(\pi) = -1/4$, and exact LO stripe coefficient $\beta_{\text{LO}} = (3 - 2\eta_*^2)/(8(\eta_*^2 - 1)) \in [0.034589691403, 0.034589691404]$ ($\beta_{\text{FF}}/\beta_{\text{LO}} \in [16.4551737732, 16.4551737733]$).
   - Corrects the azimuthal branch for $p < 0, q < 0$ (Case C, $1 < \tilde{\lambda}_- \le \tilde{\lambda}_+$) and retains $m < 1$ for the exact Möbius automorphism $z = (u - m)/(1 - mu)$, reducing all four tabulated rhombus vertices ($J_{\text{sq}}, J_{60}, J_{\text{cube,diag}}, J_{\text{cube,face}}$, all in Cases A/B) to 1D Carlson $R_F$ integrals with certified logarithmic tail bounds.
   - Certifies $\bar{\beta} = M^2\beta$ and $\beta = \bar{\beta}/M^2$ for 9 single-shell structures — from FF ($\bar{\beta} \in [0.56917, 0.56918]$) and LO stripe ($\bar{\beta} \in [0.13835, 0.13836]$) down to cube/FCC ($\bar{\beta} \in [-110.75715, -110.75627]$, $\beta \in [-1.730581, -1.730566]$) — confirming Bowers & Rajagopal (2002, Table 1), retains the sufficient nonpositive-coefficient condition for equal-phase minimality (with exact SNF phase-degeneracy classification: unique mod $U(1) \times \mathbb{R}^d$ for square/SC/cube; 1 extra continuous phase mode for hexagon; phase-independent for the 5 rectangle-free structures) and the shifted-square counterexample ($m^2 = (16 - \eta_*^2)/15$, $J_{\text{rect}} \in [1.836764, 1.836766] > 0$, $\pi$-flip lowers $\bar{\beta}$ by $-29.38825 \dots -29.38823$), and removes any general converse via the certified 3-pair shifted-circle example directed along $(1,0), (3/5,4/5), (0,1)$ with $a^2+m^2=\eta_*^2$ and $a^2/(1-m^2)=7/2$ ($0 < J_\perp \in [0.086903, 0.086905] < \frac{1}{2}\min(|J_{12}|, |J_{23}|)$, where equal phases still globally minimize the coupled quartic phase energy).

5. **Theorem 4 — Exact many-body variational instability bound for the fully polarized state (Chevy polaron):**
   - Uses an exact closed-form inner bubble integral and certified `acb.integral` over $q$ to certify upper bounds on Chevy's variational polaron energy $E_p/\varepsilon_{F\uparrow}$ for $1/(k_F a_s) \in \{-2, -1, -0.5, 0, +0.5, +1\}$, yielding exact many-body lower bounds on the depolarization threshold $h_{\text{pol}}^{\text{exact}} \ge (\varepsilon_{F\uparrow} - E_{\text{Chevy}})/2$ (at unitarity: $E_p/\varepsilon_{F\uparrow} \le -0.606648 \implies h_{\text{pol}}^{\text{exact}} \ge 1.275197 E_F$, more than $2\times$ the bare Thouless value $h_{\text{Th}}(0) \in [0.6020411, 0.6020412] E_F$).

## Files

- `proof.md` — Complete analytical proofs, numerical audit tables, literature comparison, and explicit open-problem scoping.
- `verify.py` / `verify.sh` — Self-contained `flint.arb`/`flint.acb`/`flint.fmpz_mat` verification script (runs offline in ~46 s).
- `check_output.txt` — Exact stdout of `sh verify.sh` ending in `SUMMARY_JSON: {..., "status": "PASS"}`.
- `audited_data.json.gz` — Scrubbed compact summary of all 6 audited normal-phase Thouless sweeps.
- `candidate.json` — Machine-readable summary metadata and certified bounds.
- `log.md` — Concise execution, debugging, and verification log.

## Reproduce

```sh
sh verify.sh
```

Requires Python 3 with `python-flint` (`flint` 0.9.0 used here).

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
