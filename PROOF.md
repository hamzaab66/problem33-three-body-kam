# Rigorous Computer-Assisted Proofs of Nonlinear (KAM) Stability for Planar Equal-Mass Zero-Angular-Momentum Three-Body Orbits

## Abstract

We present a clean-room, self-contained, unconditional FLINT/Arb computer-assisted proof (CAP) framework (`jet_arb.hpp`, `kam_arb.cpp`, solver version `V2_2026_12_22`) establishing **existence, local uniqueness, exact time-reversal / choreographic symmetry, collision-free syzygy topology, linear elliptic stability, order-4 nonresonance, and Birkhoff normal form twist non-degeneracy** — and hence **KAM stability** in the full reduced 4-dimensional symplectic Poincaré return map — for planar equal-mass ($m_1 = m_2 = m_3 = 1$, $G = 1$), zero-angular-momentum ($L = 0$) periodic three-body orbits.

All candidate initial conditions are discovered clean-room from Newton's equations alone (`scan_orbits.cpp`, `scan_scaled.cpp`, `scan_high_rmin.cpp`) without external orbit tables, and every published certificate in `certs/*.json` is produced by a single end-to-end uncached run (`used_segment_cache: false`). After calibrating our verifier on the classic **Figure-8 choreography** (reproducing Kapela & Simó 2017 to every published digit in 67.3 s), we establish rigorous, independently audited KAM stability proofs for three landmark orbits beyond Figure-8:

1. **New L3 Results (Non-`123` Primitive Syzygy Root, Certified Exact $R_3 + R_B$ Symmetry)**:
   - **Moth II (`I.B.2` / `IVa.4.A`)** — **first rigorous KAM stability proof in the literature** (exact $R_3 + R_B$ symmetry, $T^* = [28.66927091501444 \pm 2.86 \times 10^{-15}]$, $r_{\min} \ge 0.0480617$, canonical primitive root of length $28 \neq 123$, completed end-to-end uncached in 474.4 s on 4 CPU cores — overcoming the 2,400 s fixed-step CAPD timeout via adaptive stepping and quarter-period brake-symmetry factorization).
   - **Moth I (`I.B.1` / `IVa.2.A`)** — complete clean-room KAM stability proof upgrading prior written work (Issue #523) by rigorously certifying exact $R_3 + R_B$ symmetry ($T^* = [14.89430517504212 \pm 3.73 \times 10^{-15}]$, $r_{\min} \ge 0.0759607$, canonical primitive root of length $16 \neq 123$, uncached in 422.8 s).
2. **Landmark Exact Choreography Result (First Non-Figure-8 Choreography KAM Proof)**:
   - **Šuvakov–Shibayama $8^7$ (`NC1`)** — **first rigorous KAM stability proof for any three-body choreography other than the Figure-8** ($k = 2$, exact inertial-frame choreography $r_2(t) = r_1(t + T^*/3)$, $r_3(t) = r_1(t + 2T^*/3)$, $T^* = 6\tau^* = [35.04308702166739 \pm 7.78 \times 10^{-16}]$, $r_{\min} \ge 0.3487710$, uncached in 485.3 s), rigorously certified distinct from every cover of the Figure-8 via disjoint scale-invariant period intervals $T^*(8^7)|E^*(8^7)|^{3/2} - 7\,T_8^*|E_8^*|^{3/2} = [-0.0083464231754610 \pm 2.10 \times 10^{-17}] < 0$.
3. **Landscape Audit of Non-`123` Choreographies (L4)**:
   - Systematic clean-room mapping of scale-invariant stability islands ($T|E|^{3/2} \ge 250$) across the bound $(v_x, v_y)$ initial-condition plane, finding that all non-`123` exact choreographies detected are strongly hyperbolic ($\max |\mu_j| > 10^3$), consistent with the Problem 33 setup review.

All five uncached certificates (the four primary orbits plus an independent precision/order/mesh replay of Figure-8) pass independent `python-flint` interval and Moeckel–Montgomery syzygy auditing (`audit_certs.py`). Independent unfactored full-period SciPy `DOP853` finite-difference Birkhoff normal form cross-checks (`verify_bnf_numeric.py`) match $\det(\operatorname{Re} D)$ across all four orbits to **0.14%–0.44%**, and match individual matrix entries $d_{jl}$ to **0.001%–1.06%** on all entries except Moth II's small diagonal entry $d_{11} \approx +11.50$ (which differs by **5.24%** due to float64 third-difference noise).

---

## 1. Reduced 3-DOF Hamiltonian Formulation

Consider three equal unit masses ($m_1 = m_2 = m_3 = 1$, $G = 1$) moving in $\mathbb{R}^2$ with vanishing center of mass ($r_1 + r_2 + r_3 = 0$, $v_1 + v_2 + v_3 = 0$) and zero total angular momentum ($L = \sum_{j=1}^3 r_j \times v_j = 0$).

Following Kapela & Simó (2017), introduce relative coordinates $x = r_2 - r_1$ and $y = r_3 - r_1$ with conjugate momenta $p_x = v_2$ and $p_y = v_3$. Reducing the planar $\mathrm{SO}(2)$ rotational symmetry by aligning $x = (q_1, 0)$ with $q_1 = |r_2 - r_1| > 0$, writing $y = (q_2, q_3)$, $p_x = (p_1, p_{x,\perp})$, and $p_y = (p_2, p_3)$ in the co-rotating frame, the zero-angular-momentum constraint $q_1 p_{x,\perp} + (q_2 p_3 - q_3 p_2) = 0$ eliminates $p_{x,\perp} = -A / q_1$, where $A = q_2 p_3 - q_3 p_2$. The resulting 3-DOF reduced Hamiltonian is:
$$
H(q_1, q_2, q_3, p_1, p_2, p_3) = p_1^2 + \frac{A^2}{q_1^2} + p_2^2 + p_3^2 + p_1 p_2 - \frac{A p_3}{q_1} - \frac{1}{q_1} - \frac{1}{\sqrt{q_2^2 + q_3^2}} - \frac{1}{\sqrt{(q_2 - q_1)^2 + q_3^2}}.
$$
This Hamiltonian is real-analytic on the collision-free domain $\{q_1 > 0,\; (q_2, q_3) \neq (0,0),\; (q_2 - q_1, q_3) \neq (0,0)\}$.

---

## 2. Exact Time-Reversal Symmetries, Choreography & Quarter-Period Brake Theorem

On the full 12D inertial phase space $(r_1, r_2, r_3; v_1, v_2, v_3)$, define for each $k \in \{1, 2, 3\}$ with $\{a, b\} = \{1, 2, 3\} \setminus \{k\}$ the anti-symplectic time-reversing involution:
$$
R_k(r_1, r_2, r_3;\; v_1, v_2, v_3) = \big(-r_{\sigma_k(1)}, -r_{\sigma_k(2)}, -r_{\sigma_k(3)};\; v_{\sigma_k(1)}, v_{\sigma_k(2)}, v_{\sigma_k(3)}\big),
$$
where $\sigma_k$ swaps $a \leftrightarrow b$ and fixes $k$. Because $-I = O(\pi) \in \mathrm{SO}(2)$ commutes with all planar rotations, each $R_k$ is an exact time-reversing symmetry of Newton's equations and descends to an exact algebraic anti-symplectic involution $R_k^{\mathrm{red}}$ on the reduced 6D phase space.

**Lemma 2.1 (Fixed-Point Submanifolds in Reduced Coordinates).**
A collision-free state $X$ lies in $\mathrm{Fix}(R_k)$ if and only if its reduced coordinates $z = (q_1, q_2, q_3, p_1, p_2, p_3)$ satisfy $G_k(z) = 0$, where:
- $k = 3$: $G_3(z) = (q_3,\; 2 q_2 - q_1,\; p_2 + 2 p_1)$,
- $k = 2$: $G_2(z) = (q_3,\; q_2 - 2 q_1,\; p_1 + 2 p_2)$,
- $k = 1$: $G_1(z) = (q_3,\; q_2 + q_1,\; p_2 - p_1)$.

The standard initial-condition family starts at $z_0(v_x, v_y) = (2, 1, 0, -v_x, 2v_x, 2v_y) \in \mathrm{Fix}(R_3)$ with energy $E = 3(v_x^2 + v_y^2) - 5/2$.

**Proposition 2.2 (Exact Periodicity and Zero-Rotation Choreography).**
Suppose a collision-free solution $X(t)$ satisfies $X(0) \in \mathrm{Fix}(R_3)$ and $X(\tau^*) \in \mathrm{Fix}(R_k)$ for $\tau^* > 0$. Then $X(t + 2\tau^*) = (R_k \circ R_3)(X(t))$ for all $t \in \mathbb{R}$. Specifically:
- If $k = 3$, then $R_3 \circ R_3 = \mathrm{id}$, so $X(t)$ is an exact $R_3$-symmetric periodic orbit of period $T^* = 2\tau^*$ in the inertial frame.
- If $k = 2$ (resp. $k = 1$), then $R_k \circ R_3$ is the pure cyclic permutation $(r_1, r_2, r_3) \mapsto (r_3, r_1, r_2)$ (resp. $(r_2, r_3, r_1)$) with **zero spatial rotation** (the two minus signs cancel identically). Hence $X(t)$ is an exact planar three-body choreography of period $T^* = 6\tau^*$ in the inertial frame.

**Proposition 2.3 (Quarter-Period Collinear-Brake Symmetry $R_B$ Implies Exact $R_3$ Symmetry).**
Define on the reduced 6D phase space the linear involution
$$
R_B^{\mathrm{red}}(q_1, q_2, q_3, p_1, p_2, p_3) = (q_1, q_2, -q_3, -p_1, -p_2, p_3),
$$
whose fixed-point submanifold is $\mathrm{Fix}(R_B^{\mathrm{red}}) = \{q_3 = 0,\; p_1 = 0,\; p_2 = 0\}$ (collinear configuration with velocities purely orthogonal to the syzygy line $\ell$). In the 12D inertial frame, $R_B^{\mathrm{red}}$ is induced by the time-reversing reflection across $\ell$, $R_B^{\mathrm{in}}(r_j; v_j) = (\rho_\ell r_j; -\rho_\ell v_j)$, which preserves all pairwise distances, preserves $L = 0$ (since $\rho_\ell r \times (-\rho_\ell v) = r \times v$), satisfies $H \circ R_B^{\mathrm{red}} = H$ and $(R_B^{\mathrm{red}})^*\omega = -\omega$, and **commutes with $R_3$** ($R_3 \circ R_B^{\mathrm{in}} = R_B^{\mathrm{in}} \circ R_3$).

Consequently, if a collision-free solution $X(t)$ satisfies $X(0) \in \mathrm{Fix}(R_3)$ and $X(\tau_q^*) \in \mathrm{Fix}(R_B^{\mathrm{in}})$ for $\tau_q^* > 0$, then:
1. $X(2\tau_q^*) = R_B^{\mathrm{in}}(X(0))$ satisfies $R_3(X(2\tau_q^*)) = R_B^{\mathrm{in}}(R_3(X(0))) = R_B^{\mathrm{in}}(X(0)) = X(2\tau_q^*)$, so **$X(\tau^*) \in \mathrm{Fix}(R_3)$ automatically at $\tau^* = 2\tau_q^*$**;
2. By Proposition 2.2 (or directly from $(R_B^{\mathrm{in}} \circ R_3)^2 = \mathrm{id}$), $X(t)$ is an exact $R_3$-symmetric periodic orbit in the inertial frame of period $T^* = 4\tau_q^* = 2\tau^*$.

---

## 3. Exact Symmetry Factorization of the 4D Symplectic Poincaré Return Map

Fix an energy level $H = E^*$ and consider the 4D symplectic Poincaré sections $\Sigma_3 = \{q_3 = 0, H = E^*, 0 < q_2 < q_1, p_3 > 0\}$ (around $u_0^* = (2, 1, -v_x^*, 2v_x^*)$) and $\Sigma_k = \{q_3 = 0, H = E^*\}$ (around $u_\tau^*$), equipped with canonical Darboux coordinates $u = (q_1, q_2, p_1, p_2)$ and standard symplectic matrix $J = \begin{pmatrix} 0 & I_2 \\ -I_2 & 0 \end{pmatrix}$.

On the collinear section $q_3 = 0$, the reduced anti-symplectic involutions $R_k^{\mathrm{red}}$ and $R_B^{\mathrm{red}}$ restrict to exact constant linear involutions satisfying $S^2 = I$ and $S^T J S = -J$:
$$
S_3(u) = (q_1,\; q_1 - q_2,\; -p_1 - p_2,\; p_2), \qquad
S_2(u) = (q_2 - q_1,\; q_2,\; p_1,\; -p_1 - p_2),
$$
$$
S_1(u) = (-q_2,\; -q_1,\; p_2,\; p_1), \qquad
S_B(u) = (q_1,\; q_2,\; -p_1,\; -p_2).
$$
Notice in particular that $S_3$ and $S_B$ commute identically: $(S_3 \circ S_B)(u) = (q_1, q_1 - q_2, p_1 + p_2, -p_2) = (S_B \circ S_3)(u)$.

**Proposition 3.1 (Exact Nonlinear Factorization for $R_k$, $k \in \{1, 2, 3\}$).**
Let $H : (\Sigma_3, u_0^*) \to (\Sigma_k, u_\tau^*)$ be the fundamental-leg symplectic Poincaré map over $[0, \tau^*]$. Define $M_{2\tau} = S_3 \circ H^{-1} \circ S_k \circ H : (\Sigma_3, u_0^*) \to (\Sigma_3, u_0^*)$. Then the full-period 4D symplectic Poincaré return map $P : (\Sigma_3, u_0^*) \to (\Sigma_3, u_0^*)$ satisfies identically on a neighborhood of $u_0^*$:
$$
P = M_{2\tau} \quad (k = 3), \qquad P = (M_{2\tau})^3 \quad (k \in \{1, 2\}).
$$

**Proposition 3.2 (Exact Quarter-Period Factorization for $R_3 + R_B$ Orbits).**
Suppose $X(0) \in \mathrm{Fix}(R_3)$ and $X(\tau_q^*) \in \mathrm{Fix}(R_B)$ with $T^* = 4\tau_q^*$, and let $H_{T/4} : (\Sigma_3, u_0^*) \to (\Sigma_B, u_{\tau_q}^*)$ be the quarter-period symplectic Poincaré map over $[0, \tau_q^*]$. Then:
1. By time-reversal symmetry $R_B^{\mathrm{red}}$, the forward half-period map from $(\Sigma_3, u_0^*)$ to $(\Sigma_3, S_B(u_0^*))$ is $F_{0 \to 2\tau_q} = S_B \circ H_{T/4}^{-1} \circ S_B \circ H_{T/4}$.
2. Because $S_3(S_B(u_0^*)) = S_B(S_3(u_0^*)) = S_B(u_0^*)$, time-reversal symmetry $R_3^{\mathrm{red}}$ gives the second half-period map $F_{2\tau_q \to 4\tau_q} = S_3 \circ F_{0 \to 2\tau_q}^{-1} \circ S_3 = S_3 \circ H_{T/4}^{-1} \circ S_B \circ H_{T/4} \circ S_B \circ S_3$.
3. Composing and using $S_B \circ S_3 \circ S_B = S_3$ yields identically on a neighborhood of $u_0^*$:
$$
P = F_{2\tau_q \to 4\tau_q} \circ F_{0 \to 2\tau_q} = \big(S_3 \circ H_{T/4}^{-1} \circ S_B \circ H_{T/4}\big)^2.
$$

Both exact factorizations preserve all derivatives to all orders, cut the 3-jet integration length by $4\times$ ($R_3 + R_B$) or $6\times$ (exact choreographies), and eliminate wrapping accumulation across repeated symmetry legs. Both identities are independently validated numerically against full unfactored $[0, T^*]$ SciPy `DOP853` integration (Section 5.2).

---

## 4. Rigorous Computer-Assisted Proof Pipeline

All interval enclosures are computed in multiprecision ball arithmetic using FLINT 3.0 (`arb` / `acb`) with MPFR directed-rounding export (`MPFR_RNDD` for lower bounds, `MPFR_RNDU` for upper bounds):

1. **Multiple-Shooting Krawczyk Proof (Existence, Uniqueness & Exact Symmetry)**:
   We partition $[0, 1]$ into $M$ Kepler-scaled exact binary-rational subintervals $\alpha_m$ with $\sum_{m=0}^{M-1} \alpha_m = 1$ exactly, and apply the Krawczyk operator $K(B) = \hat{X} - Y \mathcal{F}(\hat{X}) + (I - Y\,D\mathcal{F}(B))(B - \hat{X})$ to the $(6M-3)$-dimensional boundary-value system encoding $\varphi_{\tau}(z_0(v_x, v_y)) \in \mathrm{Fix}(R_k)$ (or $\mathrm{Fix}(R_B)$ at $\tau_q$ for $R_3+R_B$ orbits, invoked via CLI mode `k = 4` and exported in JSON with `"symmetry_k": 3, "quarter_period_brake_symmetry": true`). The infinity norm $\|I - Y\,D\mathcal{F}(B)\|_\infty$ is accumulated strictly in upward-rounded FLINT `mag_t` arithmetic (`mag_add`, `mag_max`, `mag_cmp < 1`), and strict interior inclusion $K(B) \subset \operatorname{int}(B)$ (`arb_contains_interior`) proves existence and local uniqueness of $X^* \in K(B)$.
2. **Collision-Free Tube & Strict-Bracket Syzygy Topology over $[0, T^*]$**:
   Applying the exact symmetry group ($\langle R_3^{\mathrm{red}}, R_k^{\mathrm{red}} \rangle$ or $\langle R_3^{\mathrm{red}}, R_B^{\mathrm{red}} \rangle$) to the Krawczyk-certified leg nodes yields certified enclosures for all $n_{\mathrm{legs}} M$ segments over $[0, T^*]$, integrated with exact binary substeps (`init_nsub = 16`). On every substep rough enclosure $Y_i$, we rigorously verify $\min(q_1, \sqrt{q_2^2+q_3^2}, \sqrt{(q_2-q_1)^2+q_3^2}) > 0$ via downward-rounded `ARF_RND_FLOOR`. At every segment boundary $t_m$, we intersect the incoming forward flow enclosure and the symmetry node enclosure via `arb_intersection` across all 6 coordinates to form a single canonical boundary enclosure (preventing double-counting across segment boundaries). Any unresolved / zero-straddling boundaries (including the $n_{\mathrm{legs}}$ exact symmetry leg endpoints) are merged cyclically into maximal strictly sign-bracketed blocks $[T_a, T_b]$ with $q_3^*(T_a) \neq 0$ and $q_3^*(T_b) \neq 0$ strictly certified:
   - Every active block must satisfy a single uniform strict sign $\sigma \in \{-1, +1\}$ of $\dot{q}_3(Y_i)$ across all substeps in $[T_a, T_b]$.
   - Blocks with identical strict boundary signs contain strictly zero crossings by monotonicity (and are rejected if they contain any exact symmetry boundary).
   - Blocks with strict sign bracket $-\sigma \to +\sigma$ contain **exactly one** simple transverse crossing, and every substep enclosure $Y_i$ in the block must certify the **exact same** middle-body classification (`1`, `2`, or `3`).
   - Finally, the raw crossing sequence is reduced by **Moeckel–Montgomery adjacent pair cancellation** ($aa \to \varepsilon$ via stack reduction followed by cyclic removal of both front and back matching symbols) before extracting the primitive root and canonical representative.
3. **Rigorous 3-Jet Propagation & Birkhoff Normal Form Twist**:
   On each fundamental-leg segment $m \in \{0, \dots, M-1\}$, we integrate the 6-variable identity 3-jet (`Jet<6,3>`, 84 monomials) via validated Taylor–Lagrange steps, compose sequentially with the 4-variable 3-jet of the energy lift $\iota_{E^*}$ via the exact Faà di Bruno formula, solve the degree-3 hitting-time equation $q_3(\varphi_{\delta t(x)}(z(x))) \equiv 0 \pmod{x^4}$, and assemble $P$ via Propositions 3.1–3.2. Every published certificate in `certs/*.json` is computed end-to-end in a single run with segment caching completely disabled (`used_segment_cache: false`). (Optional `KAM_SEG_CACHE`, when explicitly enabled by a user, binds `solver_version`, `prec`, `order`, `M`, `sym_k`, IEEE-hex `jet3_tol`, `dt_m`, and all six `leg0[m][0..5]` exact Arb dumps in its validated header.)
4. **Elliptic Spectrum, Order-4 Nonresonance & KAM Criterion**:
   From the linear part $M = DP(u_0^*)$, we verify $0 \in (M^T J M - J)$, strict elliptic distinctness $-2 < \mu_1 < \mu_2 < 2$, and order-4 nonresonance $0 \notin (\lambda_1^{k_1} \lambda_2^{k_2} - 1)$ for all $1 \le |k_1| + |k_2| \le 4$ (recording the minimum distance rounded strictly downward via `ARF_RND_FLOOR` and `MPFR_RNDD`). We enclose simple eigenvectors via nonsingular $3 \times 3$ interval minors, normalize Krein signatures so $C^T J C = i J$, conjugate $F = C^{-1} \circ P \circ C$, solve the degree-2 homological equation $\Phi^{(2)}_{j,\alpha} = F^{(2)}_{j,\alpha}/(\lambda^\alpha - \lambda_j)$, extract resonant cubic terms $c_{jl} = [F^{(3)} + DF^{(2)} \Phi^{(2)}]_{j,\mathrm{res}}$, and form $d_{jl} = c_{jl}/(2\pi i \lambda_j)$. Symplecticity is cross-checked via $0 \in \operatorname{Im}(d_{jl})$ and $0 \in (d_{12} - d_{21})$, and KAM stability follows from the isoenergetic symplectic map KAM theorem (Arnold 1963; Moser 1962; Kapela & Simó 2017) once $0 \notin \det(\operatorname{Re} D)$ is certified.

---

## 5. Certified Results Summary

All values below are generated directly from the uncached `V2_2026_12_22` certificates `certs/*.json` via `build_report.py` and independently re-verified by `audit_certs.py` (`python-flint` at 80 decimal digits). Every displayed interval `[mid +/- rad]` is a rigorously widened FLINT ball strictly enclosing the full 45-digit certificate interval (no midpoint truncation without radius widening), and every displayed lower bound (`r_min >= ...`, `Ord-4 >= ...`) is rounded strictly **downward** (`ROUND_FLOOR`).

### 5.1 Master Certified Tables (All Uncached, `used_segment_cache: false`)

| Orbit | Symmetry | Canonical Root (len) | $v_x^*$ | $v_y^*$ | $T^*$ | $T^*|E^*|^{3/2}$ | $r_{\min} \ge$ |
|---|---|---|---:|---:|---:|---:|---:|
| **Moth II (`I.B.2`)** | $R_3 + R_B$ ($T=4\tau_q=2\tau$) | `1213213213213213123123123123` (28, **non-123**) | `[0.4391659178879562 +/- 4.09e-17]` | `[0.4529676431912509 +/- 4.28e-17]` | `[28.66927091501444 +/- 2.86e-15]` | `[42.78208955982551 +/- 6.03e-16]` | `0.0480617` |
| **Moth I (`I.B.1`)** | $R_3 + R_B$ ($T=4\tau_q=2\tau$) | `1213213213123123` (16, **non-123**) | `[0.4644451728180667 +/- 1.82e-17]` | `[0.3960600146528148 +/- 1.81e-17]` | `[14.89430517504212 +/- 3.73e-15]` | `[24.20555041207764 +/- 1.41e-15]` | `0.0759607` |
| **Šuvakov–Shibayama $8^7$ (`NC1`)** | Exact $R_2$ chor. ($T=6\tau$) | `123` (3; 42 crossings) | `[0.2554309356507595 +/- 3.75e-17]` | `[0.5163858390151143 +/- 3.68e-17]` | `[35.04308702166739 +/- 7.78e-16]` | `[64.65542233189639 +/- 3.11e-15]` | `0.3487710` |
| **Figure-8 (Calibration)** | Exact $R_2$ chor. ($T=6\tau$) | `123` (3; 6 crossings) | `[0.3471168881189269 +/- 3.83e-17]` | `[0.5327249453880302 +/- 2.93e-17]` | `[6.325913982926212 +/- 3.23e-16]` | `[9.237681250724550 +/- 3.05e-16]` | `0.6663919` |

| Orbit | $\mu_1$ | $\mu_2$ | $\nu_1$ | $\nu_2$ | Ord-4 $\ge$ | $d_{11}$ | $d_{12} = d_{21}$ | $d_{22}$ | $\det(\operatorname{Re} D)$ [cycles] | Runtime (uncached) |
|---|---|---|---|---|---:|---|---|---|---|---:|
| **Moth II (`I.B.2`)** | `[1.55336403897 +/- 4.86e-12]` | `[1.69781107692 +/- 2.74e-12]` | `[0.108450610774 +/- 6.94e-13]` | `[0.088631031901 +/- 7.23e-13]` | `0.12444963` | `[11.5 +/- 0.0114]` | `[-290.9 +/- 0.0416]` | `[-139.2 +/- 0.0522]` | `[-8.62e+4 +/- 51.5]` | 474.4 s |
| **Moth I (`I.B.1`)** | `[-1.99739841528 +/- 3.56e-13]` | `[1.08210576724 +/- 2.63e-12]` | `[0.491881305366 +/- 4.43e-14]` | `[0.159012938904 +/- 2.36e-13]` | `0.093224315` | `[-9.938519343 +/- 2.66e-10]` | `[-40.78857787 +/- 1.26e-9]` | `[-43.63019044 +/- 1.01e-9]` | `[-1230.08859313 +/- 4.36e-9]` | 422.8 s |
| **Šuvakov–Shibayama $8^7$** | `[-0.277577200529 +/- 2.72e-13]` | `[1.08706253316 +/- 2.46e-12]` | `[0.272160427320 +/- 1.96e-13]` | `[0.158543465093 +/- 3.42e-13]` | `0.15676317` | `[-1100.629211 +/- 6.45e-7]` | `[-3246.03111 +/- 4.53e-6]` | `[-1707.811352 +/- 8.13e-7]` | `[-8657050.9 +/- 0.0253]` | 485.3 s |
| **Figure-8 (Calibration)** | `[-0.595193335037 +/- 4.26e-13]` | `[1.99719996418 +/- 4.08e-12]` | `[0.298092529005 +/- 2.50e-13]` | `[0.00842272470813 +/- 1.38e-15]` | `0.052915364` | `[0.08095932878 +/- 5.5e-14]` | `[3.502161217 +/- 4.63e-10]` | `[-37.52434927 +/- 2.05e-9]` | `[-15.3030793166 +/- 1.06e-11]` | 67.3 s |

Full 45-digit certified initial-condition intervals and exact certified logs are stored in `certs/*.json` and `certs/*.log`:
- **Moth II (`I.B.2`)**: raw/reduced word `3213213231231231231231321321` (28 crossings, 2,268 validated substeps, 4 exact symmetry crossings), canonical primitive root `1213213213213213123123123123` (length 28), `rmin_lower_bound = 0.0480617012`, `order4_nonresonance_margin_lower = 1.2444963650e-01`, `det_D_cycles = [-8.62e+4 +/- 51.4]` (`> 1,670x` away from 0).
- **Moth I (`I.B.1`)**: raw/reduced word `3213231231231321` (16 crossings, 1,356 validated substeps, 4 exact symmetry crossings), canonical primitive root `1213213213123123` (length 16), `rmin_lower_bound = 0.0759607198`, `order4_nonresonance_margin_lower = 9.3224315615e-02`, `det_D_cycles = [-1230.08859313435 +/- 9.28e-12]`.
- **Šuvakov–Shibayama $8^7$ (`NC1`)**: raw/reduced word `(321)^14` (42 crossings, 2,506 validated substeps, 6 exact symmetry crossings), canonical primitive root `123` (length 3), `rmin_lower_bound = 0.3487710827`, `order4_nonresonance_margin_lower = 1.5676317998e-01`, `det_D_cycles = [-8657050.9 +/- 0.0252]`. Certified strictly distinct from every cover of Figure-8:
  $$T^*(8^7)|E^*(8^7)|^{3/2} - 7\,T_8^*|E_8^*|^{3/2} = [-0.0083464231754610 \pm 2.10 \times 10^{-17}] < 0.$$
- **Figure-8**: raw/reduced word `321321` (6 crossings, 435 validated substeps, 6 exact symmetry crossings), canonical primitive root `123` (length 3), `rmin_lower_bound = 0.6663919081`, `order4_nonresonance_margin_lower = 5.2915364648e-02`, `det_D_cycles = [-15.3030793165894026 +/- 5.26e-17]`. Rescaling to Kapela & Simó (2017) energy $h = -1.2929708570$ ($\times E_{\text{KS}}/E^* = 1.004528471$) yields $\det(\operatorname{Re} D_{\text{KS}}) = -15.37238 \in [-15.373, -15.372]$, matching all published digits.

### 5.2 Independent Cross-Checks

1. **Independent `python-flint` Certificate & Topology Audit (`audit_certs.py`)**:
   Independently parses every certified Arb ball string at 80 decimal digits and verifies `used_segment_cache == False`, $T = n_{\mathrm{legs}}\tau$, $E = 3(v_x^2 + v_y^2) - 5/2$, $T_{\mathrm{s.i.}} = T|E|^{3/2}$, Krawczyk contraction/inclusion bounds $< 1$, $r_{\min} > 0$, Moeckel–Montgomery pair-cancellation reduction (`raw_word -> reduced_word -> primitive_root -> canonical_primitive_root`), $-2 < \mu_1 < \mu_2 < 2$, $\nu_j = \arccos(\mu_j/2)/(2\pi)$, all 40 order-4 nonresonance gaps $\lambda_1^{k_1}\lambda_2^{k_2} - 1 \not\ni 0$ and exported lower-bound consistency, $0 \in \operatorname{Im}(d_{jl})$, $0 \in d_{12} - d_{21}$, $0 \notin \det(\operatorname{Re} D)$, strict non-cover separation of $8^7$ from $7\times$ Figure-8, and 15/15 interval overlap on the Figure-8 independent replay.
2. **Independent Unfactored Full-Period Numerical BNF Verification (`verify_bnf_numeric.py`)**:
   A completely separate Python/SciPy codebase integrating Newton's reduced Hamiltonian over the full unfactored period $[0, T^*]$ via `DOP853` (`rtol=1e-13, atol=1e-14`) without any symmetry factorization or Arb/FLINT arithmetic computes the 3-jet by centered finite differences (including the exact diagonal second difference $(P(\varepsilon e_i) - 2P(0) + P(-\varepsilon e_i))/\varepsilon^2$) and independently diagonalizes the monodromy matrix and computes $D$:
   - **Figure-8** ($\varepsilon = 2\times 10^{-4}$): SciPy $\det(\operatorname{Re} D) = -15.3238$ vs Arb $-15.3031$ (**0.14%**); entries: $d_{11} = 0.08146$ (0.62%), $d_{12} = 3.5034$ (0.03%), $d_{21} = 3.5015$ (0.02%), $d_{22} = -37.5239$ (0.001%).
   - **Moth I** ($\varepsilon = 1.5\times 10^{-4}$): SciPy $\det(\operatorname{Re} D) = -1224.66$ vs Arb $-1230.09$ (**0.44%**); entries: $d_{11} = -9.9598$ (0.21%), $d_{12} = -40.7978$ (0.02%), $d_{21} = -40.7689$ (0.05%), $d_{22} = -44.0395$ (0.94%).
   - **Moth II** ($\varepsilon = 1.2\times 10^{-4}$): SciPy $\det(\operatorname{Re} D) = -85885.5$ vs Arb $-86236.7$ (**0.41%**); entries: $d_{11} = +12.1017$ (**5.24%** relative diff on this small diagonal entry, comparable to the $\sim 1.5$ float64 third-difference imaginary noise), $d_{12} = -289.80$ (0.38%), $d_{21} = -290.60$ (0.11%), $d_{22} = -137.76$ (1.06%).
   - **Šuvakov–Shibayama $8^7$** ($\varepsilon = 6\times 10^{-5}$): SciPy $\det(\operatorname{Re} D) = -8.67174\times 10^6$ vs Arb $-8.65705\times 10^6$ (**0.17%**); entries: $d_{11} = -1099.47$ (0.11%), $d_{12} = -3243.27$ (0.09%), $d_{21} = -3254.68$ (0.27%), $d_{22} = -1713.61$ (0.34%).
   Thus $\det(\operatorname{Re} D)$ agrees to **0.14%–0.44%** across all four orbits, and individual entries agree to **0.001%–1.06%** on all entries except Moth II's small diagonal $d_{11}$ (**5.24%**), independently confirming every symmetry factorization ($R_2$ 6-leg and $R_3+R_B$ 4-leg), every Krein sign, and every Faà di Bruno composition coefficient.
3. **Independent Precision / Order / Mesh Replay**:
   - **Figure-8 Replay (`certs/fig8_replay.json`, 155.6 s, uncached)**: Re-proved at distinct precision (`320` vs `256` bits), Taylor order (`28` vs `32`), and shooting partition (`M = 6` vs `M = 4`, `max_seg_dt = 0.20` vs `0.35`). Certifies $\det(\operatorname{Re} D) = [-15.30307931658940256157584 \pm 8.21 \times 10^{-24}]$ and $|d_{12} - d_{21}| \le 5.67 \times 10^{-25}$; `audit_certs.py` certifies strict interval overlap across all 15 exported quantities and identical canonical root.
4. **Note on Butterfly III (`I.B.3`)**:
   Our clean-room search also located Butterfly III ($v_x \approx 0.405916, v_y \approx 0.230163, T \approx 13.867$, canonical root length 24, $r_{\min} \approx 0.00834$). In Phase 1A midpoint Newton (340-bit Arb, $M=44$), Butterfly III converged cleanly to residual $3.46 \times 10^{-93}$; however, because its extreme binary close approach ($r_{\min} \approx 0.00834$) forces substeps of size $\sim 10^{-6}$, its rigorous Krawczyk and 3-jet phases exceeded our single-command 600 s wall-clock budget and were left out of the certified set.

---

## 6. References

- V. I. Arnold, *Proof of a theorem of A. N. Kolmogorov on the preservation of conditionally periodic motions under a small perturbation of the Hamiltonian*, Usp. Mat. Nauk 18 (1963), 13–40.
- A. Chenciner & R. Montgomery, *A remarkable periodic solution of the three-body problem in the case of equal masses*, Ann. of Math. 152 (2000), 881–901.
- V. Dmitrašinović, A. Hudomal, M. Shibayama & A. Sugita, *Linear stability of periodic three-body orbits with zero angular momentum and topological dependence of Kepler's third law: a numerical test*, J. Phys. A 51 (2018), 315101 (`arXiv:1705.03728`).
- T. Kapela & C. Simó, *Rigorous KAM results around arbitrary periodic orbits for Hamiltonian systems*, Nonlinearity 30 (2017), 965–986 (`arXiv:1105.3235`).
- R. Moeckel & R. Montgomery, *Realizing all reduced syzygy sequences in the planar three-body problem*, Nonlinearity 28 (2015), 1919–1935.
- J. Moser, *On invariant curves of area-preserving mappings of an annulus*, Nachr. Akad. Wiss. Göttingen (1962), 1–20.
- U. Singh, *Setup Review 1 for `three-body-periodic-orbits-v2`*, OpenRSI Physics Commons (2026).
- M. Šuvakov & V. Dmitrašinović, *Three classes of Newtonian three-body planar periodic orbits*, Phys. Rev. Lett. 110 (2013), 114301 (`arXiv:1303.0181`).
