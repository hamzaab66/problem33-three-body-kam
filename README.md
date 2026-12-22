# Problem 33 — Rigorous Computer-Assisted Proofs of Nonlinear (KAM) Stability for Planar Equal-Mass Three-Body Orbits

This repository contains clean-room discovery software, a self-contained FLINT/Arb multiprecision computer-assisted proof (CAP) engine (`jet_arb.hpp`, `kam_arb.cpp`, solver version `V2_2026_12_22`), independent `python-flint` certificate and topology auditing (`audit_certs.py`), independent unfactored SciPy `DOP853` numerical Birkhoff normal form cross-checks (`verify_bnf_numeric.py`), complete uncached certified JSON outputs and logs (`certs/`), mathematical proof manuscript (`PROOF.md`), chronological work log (`log.md`), and redacted AI execution trajectory (`trace/`) addressing **Physics Commons Problem 33** (*Nonlinear (KAM) stability of a three-body choreography*, `three-body-periodic-orbits-v2`).

## Certified Results Summary (All Uncached End-to-End Runs)

All four orbits below were discovered clean-room from Newton's equations alone (zero external orbit databases) and rigorously proved **KAM-stable** in the full reduced 4D symplectic Poincaré return map via unconditional FLINT/Arb interval arithmetic with segment caching disabled (`used_segment_cache: false`). Every displayed interval is a rigorously widened FLINT ball enclosure (`build_report.py`), and every displayed lower bound (`r_min >= ...`, `Ord-4 >= ...`) is rounded strictly **downward**:

| Orbit | Milestone | Symmetry | Canonical Root (len) | $T^*$ | $r_{\min} \ge$ | Ord-4 Gap $\ge$ | $\det(\operatorname{Re} D)$ [cycles] | Runtime |
|---|---|---|---|---|---:|---:|---|---:|
| **Moth II (`I.B.2`)** | **L3 · First Rigorous Proof** | $R_3 + R_B$ ($T=4\tau_q=2\tau$) | `1213213213213213123123123123` (28, **non-`123`**) | `[28.66927091501444 +/- 2.86e-15]` | `0.0480617` | `0.12444963` | `[-8.62e+4 +/- 51.5]` | 474.4 s |
| **Moth I (`I.B.1`)** | **L3 · Clean-Room Exact $R_3+R_B$** | $R_3 + R_B$ ($T=4\tau_q=2\tau$) | `1213213213123123` (16, **non-`123`**) | `[14.89430517504212 +/- 3.73e-15]` | `0.0759607` | `0.093224315` | `[-1230.08859313 +/- 4.36e-9]` | 422.8 s |
| **Šuvakov–Shibayama $8^7$ (`NC1`)** | **First Non-Figure-8 Choreography** | Exact $R_2$ chor. ($T=6\tau$) | `123` (3; 42 crossings) | `[35.04308702166739 +/- 7.78e-16]` | `0.3487710` | `0.15676317` | `[-8657050.9 +/- 0.0253]` | 485.3 s |
| **Figure-8** | **L2 · Kapela–Simó Calibration** | Exact $R_2$ chor. ($T=6\tau$) | `123` (3; 6 crossings) | `[6.325913982926212 +/- 3.23e-16]` | `0.6663919` | `0.052915364` | `[-15.3030793166 +/- 1.06e-11]` | 67.3 s |

Key certifications:
- **Exact non-cover separation of $8^7$ from Figure-8**: $T^*(8^7)|E^*(8^7)|^{3/2} - 7\,T_8^*|E_8^*|^{3/2} = [-0.0083464231754610 \pm 2.10 \times 10^{-17}] < 0$.
- **Calibration match**: Rescaling our Figure-8 twist determinant to Kapela & Simó (2017) energy $h = -1.2929708570$ gives $\det(\operatorname{Re} D_{\text{KS}}) = -15.37238 \in [-15.373, -15.372]$, matching every published digit.
- **Independent cross-checks**:
  - All five uncached certificates (the four primary orbits plus `certs/fig8_replay.json` at distinct `320-bit` precision, order `28`, and `M = 6` mesh) pass `audit_certs.py` (`python-flint`), verifying `used_segment_cache == False`, Moeckel–Montgomery pair-cancellation syzygy reduction, all 40 order-4 nonresonance gaps, BNF symplecticity, twist non-degeneracy, $8^7$ non-cover separation, and 15/15 interval overlap on the Figure-8 replay.
  - Independent unfactored full-period SciPy `DOP853` finite-difference BNF computations (`verify_bnf_numeric.py`) match $\det(\operatorname{Re} D)$ across all four orbits to **0.14%–0.44%**, and match individual entries $d_{jl}$ to **0.001%–1.06%** on all entries except Moth II's small diagonal $d_{11} \approx +11.50$ (**5.24%** relative diff, comparable to float64 third-difference noise).

## Quick Reproduction

Requirements: `g++` (C++17 with OpenMP), `libflint-dev` (FLINT 3.0+ with Arb/Acb), `libmpfr-dev`, `libgmp-dev`, and Python 3 with `python-flint` (and `scipy`/`numpy` for the optional numerical BNF cross-check).

```bash
make kam_arb
bash verify_all.sh
```

`bash verify_all.sh` explicitly disables segment caching (`unset KAM_SEG_CACHE`), compiles `kam_arb`, runs all five certificates end-to-end (~27 minutes total on 4 CPU cores; Moth II takes 474 s uncached), and audits all five certificates with `audit_certs.py`.

Or verify any single orbit directly:

```bash
# Usage: ./kam_arb <name> <k:1|2|3|4> <vx> <vy> <tau> [prec_bits] [taylor_order] [max_seg_dt] [json_out]
# k=1,2: exact choreography (T=6*tau); k=3: R_3 symmetric (T=2*tau); k=4: R_3+R_B quarter-period (T=4*tau_q)
./kam_arb "Figure-8" 2 0.347116888119 0.532724945388 1.054318997154 256 32 0.35 certs/fig8.json
./kam_arb "Moth-I-IB1" 4 0.464445172818 0.396060014653 3.723576293757 300 32 0.35 certs/moth1.json
KAM_JET3_TOL=1e-33 ./kam_arb "Moth-II-IB2" 4 0.439165917888 0.452967643191 7.167317728753 256 32 0.35 certs/moth2.json
```

Optional environment variables:
- `KAM_JET3_TOL=<tol>`: override 3-jet local Taylor remainder tolerance (e.g., `1e-33` for Moth II at 256-bit precision).
- `KAM_SEG_CACHE=<dir>` (disabled for all published certificates; create `<dir>` first with `mkdir -p <dir>`): optional lossless per-segment checkpointing whose validated header binds `solver_version`, `prec`, `order`, `M`, `sym_k`, IEEE-hex `jet3_tol`, `dt_m`, and all six `leg0[m][0..5]` node interval dumps.

## Repository Contents

- `jet_arb.hpp` — Rigorous FLINT/Arb truncated polynomial (0-jet, 1-jet, 3-jet) algebra, exact AD Taylor recurrences for the reduced 3-DOF $L=0$ Hamiltonian, 64-bit Picard–Lindelöf rough enclosure, and order-$K$ Taylor–Lagrange validated integration.
- `kam_arb.cpp` — Complete CAP verifier (`V2_2026_12_22`): Kepler-scaled adaptive multiple-shooting Krawczyk existence & exact symmetry proof ($R_1, R_2, R_3$, and $R_3 + R_B$) with upward-rounded `mag_add` contraction norm, strict-bracket Phase 2 collision-free & Moeckel–Montgomery syzygy topology proof over $[0, T^*]$, exact symmetry-factored 4D Poincaré 3-jet construction, elliptic stability & order-4 nonresonance certification, and Birkhoff normal form KAM twist certification with MPFR directed-rounding output.
- `scan_orbits.cpp`, `scan_scaled.cpp`, `scan_high_rmin.cpp` — Clean-room C++/OpenMP searchers of the $(v_x, v_y)$ initial-condition plane from Newton's equations alone (with scan outputs `global_scan.txt`, `broucke_scan.txt`, `moth_scan.txt`, `scaled_scan.txt`, `high_rmin_scan.txt`).
- `audit_certs.py` — Independent `python-flint` auditor re-verifying uncached provenance, every algebraic identity, interval inequality, Moeckel–Montgomery syzygy reduction, non-cover separation, replay overlap, order-4 nonresonance bound, BNF symplecticity check, and twist determinant from `certs/*.json`.
- `verify_bnf_numeric.py` — Independent unfactored full-period SciPy `DOP853` + centered finite-difference Birkhoff normal form cross-check.
- `build_report.py` — Regenerates rigorously widened interval tables and strictly downward-rounded lower bounds directly from `certs/*.json`.
- `PROOF.md` — Complete mathematical proof manuscript and certified results summary.
- `certs/` — Machine-readable uncached certified interval JSON files and verbatim verifier logs.
- `log.md` — Chronological research and computation log.
- `trace/` — Redacted AI execution trajectory (`trajectory_redacted.jsonl` and `README.md`).
