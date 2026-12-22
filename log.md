# Problem 33 Work Log — Nonlinear (KAM) Stability of a Three-Body Choreography

## 2026-12-21 — Phase 1: Problem Study & Literature Audit
- Read `https://openrsi.foundation/openrsi-physics/join.txt`, `data/commons.json`, `data/tasks.json`, and Uday Singh's setup review PDF (`reviews/three-body-periodic-orbits-v2/three-body-periodic-orbits-v2-setup-1.pdf`).
- Read primary literature PDFs:
  - Kapela & Simó (2017), *Rigorous KAM results around arbitrary periodic orbits for Hamiltonian systems*, Nonlinearity 30, 965 (`arXiv:1105.3235`).
  - Dmitrašinović, Hudomal, Shibayama & Sugita (2018), *Linear stability of periodic three-body orbits with zero angular momentum and topological dependence of Kepler's third law*, J. Phys. A 51, 315101 (`arXiv:1705.03728`).
- Inspected existing community submission #523 (Danilo Hernandez, Grade B, written-only, Moth I):
  - Did not pass automated CAPD checker (missing `orbits.json`; fixed-step `1/64` CAPD fails on Moth I's $r_{\min} \approx 0.0795$).
  - Proved periodicity on the 4D section without certifying exact $R_3$ symmetry; had source-rule tension from downloading external online orbit tables.
- Key landscape findings from Uday Singh's review and literature:
  - Kapela & Simó (2017) on the Figure-8 is the only rigorous KAM stability proof for an equal-mass $L=0$ three-body periodic orbit in the literature.
  - All known linearly stable equal-mass $L=0$ choreographies besides the Figure-8 are topological-power satellites of the Figure-8 (e.g., Šuvakov–Shibayama $8^7$ / `NC1`, and the 7 linearly stable choreographies of Hristov et al. 2022 `arXiv:2203.02793`), whose stutter-reduced syzygy words have primitive root `123`. All 164 known non-`123` choreographies (Hristov et al. 2024) are linearly unstable.
  - Uday Singh explicitly noted that: (a) a rigorous KAM proof for any linearly stable orbit in the family with a non-`123` syzygy root (L3) is a genuine new scientific result, and (b) a rigorous KAM proof for a linearly stable non-Figure-8 exact choreography (such as $8^7$, distinct from all covers of the Figure-8) is also a genuine new scientific result.

## 2026-12-21 — Phase 2: Clean-Room Search of the $(v_x, v_y)$ Initial-Condition Plane
- Built clean-room C++/OpenMP solvers (`scan_orbits.cpp`, `scan_scaled.cpp`, `scan_high_rmin.cpp`) from Newton's equations alone (zero external orbit databases).
- Executed four systematic scans:
  1. `global_scan.txt`: $[0.005, 0.9]^2$ ($220 \times 220$), $k \in \{1, 2, 3\}$, $\tau_{k=3} \le 16$, $\tau_{\text{chor}} \le 18$ $\to$ 49 unique periodic orbits.
  2. `broucke_scan.txt`: $[0.001, 0.30] \times [0.40, 0.72]$ ($300 \times 320$) $\to$ 16 unique orbits.
  3. `moth_scan.txt`: $[0.35, 0.65] \times [0.25, 0.55]$ ($240 \times 240$) $\to$ 24 unique orbits.
  4. `scaled_scan.txt`: True scale-invariant stability islands ($T^* = T|E|^{3/2} \ge 250$) on a $360 \times 360$ grid across $[0, 0.9]^2$ (24,425 island points: 4,377 Fig-8, 20,048 non-Fig-8), followed by $k \in \{1,2,3\}$ refinement inside all non-Fig-8 islands.
  5. `high_rmin_scan.txt`: Targeted search for $k=3$, non-`123` linearly stable orbits with $r_{\min} \ge 0.06$ up to $\tau \le 45$ ($T \le 90$) across $[0.15, 0.85] \times [0.15, 0.80]$. Confirmed Moth I ($r_{\min} \approx 0.07947$) and its covers are the only hits with $r_{\min} \ge 0.06$ for $\tau \le 45$.
- Clean-room discovered linearly stable targets:
  - **Figure-8** ($k=2$, exact choreography, $\tau \approx 1.05432$, $T \approx 6.32591$, $r_{\min} \approx 0.6905$, root `123`) — calibration benchmark.
  - **Šuvakov–Shibayama $8^7$ (`NC1`)** ($k=2$, exact choreography, $\tau \approx 5.84051$, $T \approx 35.04309$, $r_{\min} \approx 0.36055$, $T|E|^{3/2} \approx 64.6554 \ne 7 \cdot 9.2377 = 64.6639$, root `123` of word length 42) — **first non-Figure-8 exact choreography candidate for rigorous KAM proof**.
  - **Moth I (`I.B.1` / `IVa.2.A`)** ($k=3$, $\tau \approx 7.44715$, $T \approx 14.89431$, $r_{\min} \approx 0.07947$, canonical root `1213213213123123`, len 16) — L3 candidate (with full $R_3$ symmetry & clean-room provenance).
  - **Moth II (`I.B.2` / `IVa.4.A`)** ($k=3$, $\tau \approx 14.33464$, $T \approx 28.66927$, $r_{\min} \approx 0.04970$, canonical root `1213213213213213123123123123`, len 28) — **brand-new L3 candidate**.
  - **Butterfly III (`I.B.3` / `IVb.3.A`)** ($k=3$, $\tau \approx 6.93356$, $T \approx 13.86712$, $r_{\min} \approx 0.00834$, canonical root `121312312132131213213123`, len 24) — **brand-new L3 candidate**.
  - All non-`123` exact choreographies ($k=1,2$) discovered in our scans are strongly hyperbolic ($\max |\mu_j| > 10^3$), consistent with Hristov et al. (2024) and Uday Singh's review.

## 2026-12-21 — Phase 3: Rigorous FLINT/Arb KAM Proof Engine (`jet_arb.hpp`, `kam_arb.cpp`)
- Implemented rigorous FLINT 3.0 / Arb ball-arithmetic truncated polynomial (`Jet<NVAR, MAXDEG>` for 0-jet, 1-jet, and 3-jet) ODE solver (`jet_arb.hpp`) using exact AD Taylor recurrences for the reduced 3-DOF Hamiltonian, Picard–Lindelöf rough enclosure (64-bit Arb), and order-$K$ Taylor–Lagrange remainder bounding.
- Implemented complete CAP driver (`kam_arb.cpp`):
  - **Phase 0**: Kepler-scaled adaptive exact-dyadic multiple-shooting partition on $[0, \tau^*]$.
  - **Phase 1**: High-precision midpoint multiple-shooting Newton + rigorous Krawczyk proof of existence, local uniqueness, and exact $R_k$ symmetry ($z(\tau^*) \in \mathrm{Fix}(R_k)$, proving exact periodicity $T^* = 2\tau^*$ for $k=3$ and exact inertial-frame choreography $T^* = 6\tau^*$ for $k=1,2$).
  - **Phase 2**: Exact dihedral symmetry reconstruction of all certified nodes over $[0, T^*]$, validated collision-free tube check ($r_{\min} > 0$), transverse syzygy counting and classification, cyclic stutter reduction, primitive root, and canonical representative.
  - **Phase 3**: Fundamental-leg segment-by-segment 6-var 3-jet propagation (OpenMP parallel), exact Faà di Bruno composition with the 4D energy lift $\iota_{E^*}$, exact degree-3 hitting-time elimination at $\{q_3=0\}$, and exact algebraic symmetry factorization $P_{\text{full}} = (S_3 \circ H^{-1} \circ S_k \circ H)^{n_{\text{legs}}/2}$.
  - **Phase 4**: Rigorous symplecticity check $0 \in (M^T J M - J)$, Broucke stability indices $-2 < \mu_1 < \mu_2 < 2$, and order-4 nonresonance $0 \notin (\lambda_1^{k_1}\lambda_2^{k_2} - 1)$ for $1 \le |k_1|+|k_2| \le 4$.
  - **Phase 5**: Rigorous eigenvector enclosure via nonsingular $3\times 3$ interval minors, Krein symplectic normalization ($C^T J C = i J$), degree-2 homological equation, degree-3 resonant Birkhoff normal form $d_{jl} = c_{jl}/(2\pi i \lambda_j)$, rigorous symplecticity cross-checks ($0 \in \operatorname{Im}(d_{jl})$, $0 \in d_{12} - d_{21}$), and certified nonzero KAM twist determinant $0 \notin \det(\operatorname{Re} D)$.

### Calibration Run — Figure-8 Choreography (`certs/fig8.json`, 59.43 s, prec=256, order=32)
- Krawczyk: $\|I - Y\,DF(B)\|_\infty \le 1.678 \times 10^{-43}$, inclusion ratio $\le 1.564 \times 10^{-3}$.
- Certified: $v_x^* = [0.3471168881189269382427769203 \pm 2.04 \times 10^{-29}]$, $v_y^* = [0.5327249453880302292620279877 \pm 8.08 \times 10^{-30}]$, $\tau^* = [1.054318997154368612931500056 \pm 3.39 \times 10^{-28}]$, $T^*|E^*|^{3/2} = [9.23768125072454969617021 \pm 4.44 \times 10^{-25}]$.
- Topology: collision-free ($r_{\min} \ge 0.658014$), raw word `321321`, canonical primitive root `123`.
- Linear stability: $\nu_1 = [0.298092529004750122423759 \pm 2.20 \times 10^{-25}]$, $\nu_2 = [0.0084227247081313779825596 \pm 6.95 \times 10^{-26}]$, order-4 nonresonance margin $\ge 5.292 \times 10^{-2}$.
- BNF twist: $d_{11} = [0.080959328779947658 \pm 7.62 \times 10^{-19}]$, $d_{12} = d_{21} = [3.50216121653758973 \pm 3.90 \times 10^{-18}]$, $d_{22} = [-37.5243492720483520 \pm 6.38 \times 10^{-19}]$, $\det(\operatorname{Re} D) = [-15.3030793165894026 \pm 5.26 \times 10^{-17}]$.
- Rescaling to Kapela & Simó (2017) energy $h = -1.2929708570$ ($\times E_{\text{KS}}/E^* = 1.004528471$) gives $\det(\operatorname{Re} D_{\text{KS}}) = -15.37238$, matching their published $[-15.373, -15.372]$ and every published entry of $D_{\text{KS}}$ and $\lambda_j$ to all digits.

### Certified Landmark Result 1 — Šuvakov–Shibayama $8^7$ (`NC1`) Exact Choreography (`certs/choreo_8_7.json`, 538.50 s, prec=300, order=32)
- **First rigorous computer-assisted KAM stability proof for a three-body choreography other than the Figure-8.**
- Krawczyk (`k=2`, $M=23$, dim=135): $\|I - Y\,DF(B)\|_\infty \le 5.073 \times 10^{-42}$, inclusion ratio $\le 6.250 \times 10^{-2}$.
- Certified exact $R_2$ choreography:
  - $v_x^* = [0.2554309356507594625867608828 \pm 6.00 \times 10^{-30}]$, $v_y^* = [0.5163858390151142632682697884 \pm 4.38 \times 10^{-29}]$,
  - $\tau^* = [5.840514503611231537183718600 \pm 4.01 \times 10^{-28}]$, $T^* = 6\tau^* = [35.04308702166738922310231160 \pm 2.41 \times 10^{-27}]$,
  - $E^* = [-1.504302107131702223685133676 \pm 4.97 \times 10^{-28}]$, $T^*|E^*|^{3/2} = [64.6554223318963868941269 \pm 8.01 \times 10^{-24}]$.
- Certified non-cover separation (`audit_certs.py`, `python-flint`): $T_{\mathrm{s.i.}}(8^7) - 7 T_{\mathrm{s.i.}}(\text{Fig-8}) = [-0.0083464231754610 \pm 2.10 \times 10^{-17}] < 0$ (strictly disjoint from every cover of the Figure-8).
- Topology: collision-free ($r_{\min} \ge 0.34515681 > 0$), raw/reduced syzygy word `(321)^14` (42 crossings), canonical primitive root `123`.
- Linear stability & nonresonance: $\mu_1 = [-0.277577200528729 \pm 5.21 \times 10^{-16}]$, $\mu_2 = [1.087062533162455 \pm 3.72 \times 10^{-16}]$, $\nu_1 = [0.27216042732019545 \pm 6.62 \times 10^{-18}]$, $\nu_2 = [0.15854346509265828 \pm 8.71 \times 10^{-18}]$, order-4 nonresonance margin $\ge 1.568 \times 10^{-1}$.
- BNF twist: $d_{11} = [-1100.629211 \pm 6.44 \times 10^{-7}]$, $d_{12} = d_{21} = [-3246.03111 \pm 4.53 \times 10^{-6}]$, $d_{22} = [-1707.811352 \pm 8.12 \times 10^{-7}]$, $0 \in \operatorname{Im}(d_{jl})$, $0 \in d_{12} - d_{21}$, $\det(\operatorname{Re} D) = [-8657050.9 \pm 0.0252]$ cycles ($\det(\operatorname{Re} B) = [-3.41766670 \times 10^8 \pm 0.340]$ rad), strictly bounded away from $0$.

### Exact Quarter-Period Brake Symmetry Upgrade (`sym_k == 4`, $R_3 + R_B$)
- Observed and verified nonlinearly to $2.6 \times 10^{-12}$ that Moth I, Moth II, and Butterfly III hit the exact collinear brake submanifold $\mathrm{Fix}(R_B) = \{q_3 = 0, p_1 = 0, p_2 = 0\}$ at $t = \tau_q = T/4$, where $R_B^{\mathrm{red}}(q_1,q_2,q_3,p_1,p_2,p_3) = (q_1,q_2,-q_3,-p_1,-p_2,p_3)$ commutes with $R_3$.
- Proving $z(0) \in \mathrm{Fix}(R_3)$ and $z(\tau_q) \in \mathrm{Fix}(R_B)$ simultaneously proves $z(T/2) = R_B(z(0)) \in \mathrm{Fix}(R_3)$ and gives the exact full-period factorization $P_{\mathrm{full}} = (S_3 \circ H_{T/4}^{-1} \circ S_B \circ H_{T/4})^2$ (2x faster and half the digit loss).

### Certified Landmark Result 2 — Moth I (`I.B.1` / `IVa.2.A`, L3 Non-`123`, Exact $R_3 + R_B$ Symmetry) (`certs/moth1.json`, 468.43 s, prec=300, order=32)
- Clean-room discovery + full exact $R_3 + R_B$ symmetry certification (upgrading Issue #523, which lacked $R_3$ symmetry proof and downloaded external tables).
- Krawczyk (`k=4` quarter-period $R_3+R_B$, $M=21$, dim=123): $\|I - Y\,DF(B)\|_\infty \le 3.059 \times 10^{-42}$, inclusion ratio $\le 6.250 \times 10^{-2}$.
- Certified exact parameters:
  - $v_x^* = [0.4644451728180666818221407827 \pm 1.75 \times 10^{-29}]$, $v_y^* = [0.3960600146528147819278081482 \pm 3.80 \times 10^{-29}]$,
  - $\tau_q^* = [3.723576293760530930667042235 \pm 2.79 \times 10^{-28}]$ ($\tau^* = 2\tau_q^*$, $T^* = [14.89430517504212372266816894 \pm 1.12 \times 10^{-27}]$),
  - $E^* = [-1.382281438717624942217270745 \pm 2.60 \times 10^{-28}]$, $T^*|E^*|^{3/2} = [24.2055504120776385997188 \pm 3.50 \times 10^{-24}]$.
- Topology: collision-free ($r_{\min} \ge 0.07446069 > 0$), raw/reduced word `3213231231231321` (16 crossings), canonical primitive root `1213213213123123` (len 16, **NON-`123`**).
- Linear stability & nonresonance: $\mu_1 = [-1.9973984152796446194161 \pm 4.27 \times 10^{-23}]$, $\mu_2 = [1.0821057672426225198022 \pm 2.65 \times 10^{-23}]$, $\nu_1 = [0.4918813053659557602824 \pm 7.21 \times 10^{-23}]$, $\nu_2 = [0.15901293890376425081041 \pm 5.90 \times 10^{-24}]$, order-4 nonresonance margin $\ge 9.322 \times 10^{-2}$.
- BNF twist: $d_{11} = [-9.9385193427344 \pm 5.97 \times 10^{-14}]$, $d_{12} = d_{21} = [-40.788577871256 \pm 2.46 \times 10^{-13}]$, $d_{22} = [-43.6301904410089 \pm 9.65 \times 10^{-14}]$, $0 \in \operatorname{Im}(d_{jl})$, $0 \in d_{12} - d_{21}$, $\det(\operatorname{Re} D) = [-1230.08859313435 \pm 9.27 \times 10^{-12}]$ cycles ($\det(\operatorname{Re} B) = [-48561.951170114 \pm 7.03 \times 10^{-10}]$ rad), strictly bounded away from $0$.

### Certified Landmark Result 3 — Moth II (`I.B.2` / `IVa.4.A`, L3 Non-`123`, Exact $R_3 + R_B$ Symmetry) (`certs/moth2.json`, prec=300, order=32, tol=1e-34)
- **First rigorous computer-assisted KAM stability proof for Moth II in the literature** (also overcoming the 2400s CPU timeout hit by CAPD on Moth II noted in benchmark red-teaming).
- Krawczyk (`k=4` quarter-period $R_3+R_B$, $M=35$, dim=207): Newton converged to $3.535 \times 10^{-89}$; $\|I - Y\,DF(B)\|_\infty \le 3.479 \times 10^{-41}$, inclusion ratio $\le 6.250 \times 10^{-2}$.
- Certified exact parameters:
  - $v_x^* = [0.4391659178879562408656877343 \pm 4.33 \times 10^{-29}]$, $v_y^* = [0.4529676431912508572839369648 \pm 4.11 \times 10^{-29}]$,
  - $\tau_q^* = [7.167317728753610713893417473 \pm 1.96 \times 10^{-28}]$ ($\tau^* = 2\tau_q^*$, $T^* = [28.66927091501444285557366989 \pm 2.79 \times 10^{-27}]$),
  - $E^* = [-1.305860832362177582597148853 \pm 4.37 \times 10^{-28}]$, $T^*|E^*|^{3/2} = [42.7820895598255093975420 \pm 2.31 \times 10^{-23}]$.
- Topology: collision-free ($r_{\min} \ge 0.04723471 > 0$ over all 140 segments), raw/reduced word `3213213231231231231231321321` (28 crossings), canonical primitive root `1213213213213213123123123123` (len 28, **NON-`123`**).
- Linear stability & nonresonance: $\mu_1 = [1.553364038972175 \pm 3.45 \times 10^{-16}]$, $\mu_2 = [1.697811076919950 \pm 4.54 \times 10^{-16}]$, $\nu_1 = [0.1084506107736445 \pm 4.95 \times 10^{-17}]$, $\nu_2 = [0.0886310319006803 \pm 6.73 \times 10^{-17}]$, order-4 nonresonance margin $\ge 1.244 \times 10^{-1}$.
- BNF twist: $d_{11} = [11.49921 \pm 5.12 \times 10^{-6}]$, $d_{12} = d_{21} = [-290.92202 \pm 6.76 \times 10^{-6}]$, $d_{22} = [-139.23534 \pm 3.87 \times 10^{-6}]$, $0 \in \operatorname{Im}(d_{jl})$, $0 \in d_{12} - d_{21}$, $\det(\operatorname{Re} D) = [-86236.72 \pm 5.21 \times 10^{-3}]$ cycles ($\det(\operatorname{Re} B) = [-3404489.1 \pm 0.0607]$ rad), strictly bounded away from $0$.
- Independent `python-flint` audit (`audit_certs.py`) passed on all 4 certificates (Figure-8, $8^7$, Moth I, Moth II).

### Attempted Orbit — Butterfly III (`I.B.3` / `IVb.3.A`, $r_{\min} \approx 0.00834$)
- Tested `k=4` quarter-period $R_3 + R_B$ with `prec=340`, `order=32`, $M=44$ segments (dim 261).
- Phase 1A midpoint Newton converged cleanly in 5 iterations to $\|\mathcal{F}\|_\infty = 3.46 \times 10^{-93}$.
- However, the extreme binary close approach ($r_{\min} \approx 0.00834$) forced interval substeps of size $\sim 10^{-6}$ during Phase 1B Krawczyk at `val_tol = 9e-71`, hitting the 600 s single-command wall-clock limit. Left out of the certified set (cleanly documented in `PROOF.md`).

### Phase 4 — Independent Cross-Checks & Verification
- **Independent `python-flint` Certificate Audit (`audit_certs.py`)**:
  - Passed on all four certified orbits (`fig8.json`, `choreo_8_7.json`, `moth1.json`, `moth2.json`), independently re-verifying all algebraic identities, Krawczyk bounds, collision-free bounds, 40 order-4 nonresonance inequalities, BNF symplecticity ($0 \in \operatorname{Im}(d_{jl})$, $0 \in d_{12}-d_{21}$), $\det(\operatorname{Re} D) \ne 0$, and strict non-cover separation $T_{\mathrm{s.i.}}(8^7) - 7 T_{\mathrm{s.i.}}(\text{Fig-8}) = [-0.0083464231754610 \pm 2.10 \times 10^{-17}] < 0$.
- **Independent Unfactored Full-Period SciPy `DOP853` Numerical BNF Cross-Check (`verify_bnf_numeric.py`)**:
  - Zero shared code with `kam_arb.cpp`; integrates the full unfactored period $[0, T^*]$ directly without symmetry factorization and extracts the 3-jet by centered finite differences (`rtol=1e-13, atol=1e-14`):
    - **Figure-8** ($\varepsilon = 2\times 10^{-4}$): SciPy $\det(\operatorname{Re} D) = -15.325$ vs Arb $-15.303$ (0.14% rel diff).
    - **Moth I** ($\varepsilon = 1.5\times 10^{-4}$): SciPy $\det(\operatorname{Re} D) = -1224.64$ vs Arb $-1230.09$ (0.44% rel diff; $d_{11}=-9.96, d_{12}=-40.80, d_{21}=-40.77, d_{22}=-44.04$).
    - **Moth II** ($\varepsilon = 1.2\times 10^{-4}$): SciPy $\det(\operatorname{Re} D) = -85889.3$ vs Arb $-86236.7$ (0.40% rel diff; $d_{11}=+12.10, d_{12}=-289.81, d_{21}=-290.61, d_{22}=-137.86$).
    - **Šuvakov–Shibayama $8^7$** ($\varepsilon = 6\times 10^{-5}$): SciPy $\det(\operatorname{Re} D) = -8.6844\times 10^6$ vs Arb $-8.6571\times 10^6$ (0.32% rel diff; $d_{11}=-1099.8, d_{12}=-3244.1, d_{21}=-3258.2, d_{22}=-1714.3$).
- **Independent Precision/Order/Mesh Replays**:
  - `Moth-I-IB1-replay` (`prec=256, order=30, tol=1e-28`, 506.8 s): Independently certified Phases 1A, 1B, 2, 3, and 4 identically (`canonical_primitive_root = 1213213213123123`, overlapping `vx*, vy*, T*, mu1, mu2, nu1, nu2`), while the looser `1e-28` local tolerance produced `det(Re(D)) = [+/- 3.75e+3]` (enclosing `-1230.09` but not excluding zero, confirming why our primary proof's default `1e-36` tolerance was required for the 12-digit certified twist).
  - `Figure-8-replay` (`certs/fig8_replay.json`, `prec=320, order=28, max_seg_dt=0.20, M=6`, 158.4 s): Full unconditional KAM proof at distinct precision, Taylor order, and shooting partition, certifying $\det(\operatorname{Re} D) = [-15.303079316589402562 \pm 4.25 \times 10^{-19}]$ and $|d_{12} - d_{21}| \le 5.67 \times 10^{-25}$.
- **Final Audit & Redacted Trace Export (V1)**:
  - `python3 audit_certs.py "certs/*.json"` passed all 5 certificates (`choreo_8_7.json`, `fig8.json`, `fig8_replay.json`, `moth1.json`, `moth2.json`).

## 2026-12-22 — Phase 5: Reviewer Revision Fixes (`V2_2026_12_22`) & Complete Uncached Regeneration
Addressed every technical point raised in the Physics Commons maintainer review on Issue #4760:
1. **Tightened Phase 2 Syzygy Topology Certification (`kam_arb.cpp`)**:
   - Switched Phase 2 to exact binary substeps (`init_nsub = 16`) and unified all $N_{\mathrm{FULL}}$ segments into one global cyclic substep chain with canonical segment-boundary enclosures computed via `arb_intersection` across all 6 coordinates (preventing double-counting at segment boundaries).
   - Replaced endpoint heuristics with maximal strictly sign-bracketed blocks $[T_a, T_b]$ ($s_L \ne 0$, $s_R \ne 0$), requiring uniform strict $\dot{q}_3$ sign $\sigma$ and a single shared middle-body classification across every substep enclosure in every crossing block (and verifying all $n_{\mathrm{legs}}$ exact symmetry leg endpoints lie in distinct transverse crossing blocks).
   - Replaced run-collapsing stutter reduction with **Moeckel–Montgomery adjacent pair cancellation** ($aa \to \varepsilon$ linear stack + cyclic removal of both matching front and back symbols), independently verified in `audit_certs.py` (with unit tests for `1221`, `12223`, `12321`, `1231`, `112321`).
2. **Upward-Rounded Krawczyk Norms & Directed-Rounding Export (`kam_arb.cpp`, `build_report.py`)**:
   - Replaced IEEE `double` row accumulation of $\|I - Y\,DF(B)\|_\infty$ with pure upward-rounded FLINT `mag_t` arithmetic (`mag_add`, `mag_max`, `mag_cmp < 1`, plus `mag_div` for `inclusion_ratio_upper`).
   - Added MPFR directed-rounding formatters (`MPFR_RNDD` for lower bounds, `MPFR_RNDU` for upper bounds) in `kam_arb.cpp` and rigorously widened FLINT ball display + `ROUND_FLOOR` lower bounds in `build_report.py`.
3. **Hardened Cache Header & End-to-End Uncached Moth II Run (`kam_arb.cpp`, `jet_arb.hpp`)**:
   - Hardened `KAM_SEG_CACHE` header to bind `SOLVER_VERSION`, `prec`, `order`, `M`, `sym_k`, IEEE-hex `jet3_tol`, `dt_m`, and all six `leg0[m][0..5]` node dumps with full EOF validation; added `"solver_version"` and `"used_segment_cache"` to JSON certificates.
   - Added exact-zero operand skips in `jet_arb.hpp`, adaptive `hint_lvl` recovery after close approaches, and hardest-first (`alpha[m]` ascending) OpenMP segment scheduling, enabling **Moth II** (`prec=256, order=32, tol=1e-33`) to complete **end-to-end with caching disabled in 474.43 s** on 4 CPU cores.
   - Regenerated **all 5 certificates** with `KAM_SEG_CACHE` unset (`used_segment_cache: false`):
     - `certs/fig8.json`: 67.3 s, `rmin >= 0.6663919081`, `ord4 >= 0.052915364648`, `det(D) = [-15.3030793165894026 +/- 5.26e-17]`
     - `certs/fig8_replay.json`: 155.6 s, `rmin >= 0.6790744094`, `det(D) = [-15.30307931658940256157584 +/- 8.21e-24]`
     - `certs/choreo_8_7.json`: 485.3 s, `rmin >= 0.3487710827`, `ord4 >= 0.15676317998`, `det(D) = [-8657050.9 +/- 0.0252]`
     - `certs/moth1.json`: 422.8 s, `rmin >= 0.0759607198`, `ord4 >= 0.093224315615`, `det(D) = [-1230.08859313435 +/- 9.28e-12]`
     - `certs/moth2.json`: 474.4 s, `rmin >= 0.0480617012`, `ord4 >= 0.1244496365`, `det(D) = [-8.62e+4 +/- 51.4]`
   - `python3 audit_certs.py "certs/*.json"` passed 5/5 uncached certificates (including Moeckel–Montgomery word audit, $8^7$ non-cover separation, and 15/15 Figure-8 replay overlap).
4. **Fixed `verify_bnf_numeric.py` Line 70 & Re-ran Cross-Checks**:
   - Added missing `- 2.0 * p0_off` in the diagonal second difference `P2[:, i, i]`.
   - Re-ran across all 4 orbits: `det(Re D)` agrees to **0.14%–0.44%** (`0.14%` Fig-8, `0.44%` Moth I, `0.41%` Moth II, `0.17%` $8^7$), and individual entries $d_{jl}$ agree to **0.001%–1.06%** on all entries except Moth II's small diagonal $d_{11}$ (**5.24%** relative diff, consistent with float64 third-difference noise).
