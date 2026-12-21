# Problem 33 — Rigorous Computer-Assisted Proofs of Nonlinear (KAM) Stability for Planar Equal-Mass Three-Body Orbits

This repository contains clean-room discovery software, a self-contained FLINT/Arb multiprecision computer-assisted proof (CAP) engine (`jet_arb.hpp`, `kam_arb.cpp`), independent `python-flint` certificate auditing (`audit_certs.py`), independent unfactored SciPy DOP853 numerical Birkhoff normal form cross-checks (`verify_bnf_numeric.py`), complete certified JSON outputs and logs (`certs/`), mathematical proof manuscript (`PROOF.md`), chronological work log (`log.md`), and redacted AI trajectory (`trace/`) addressing **Physics Commons Problem 33** (*Nonlinear (KAM) stability of a three-body choreography*, `three-body-periodic-orbits-v2`).

## Certified Results Summary

All four orbits below were discovered clean-room from Newton's equations alone (zero external orbit databases) and rigorously proved **KAM-stable** in the full reduced 4D symplectic Poincaré return map via unconditional FLINT/Arb interval arithmetic:

| Orbit | Milestone | Symmetry | Canonical Root (len) | $T^*$ | $r_{\min} \ge$ | Ord-4 Gap $\ge$ | $\det(\operatorname{Re} D)$ [cycles] |
|---|---|---|---|---:|---:|---:|---|
| **Moth II (`I.B.2`)** | **L3 · First Rigorous Proof** | $R_3 + R_B$ ($T=4\tau_q=2\tau$) | `121321321321…` (28, **non-`123`**) | `28.6692709150…` | `0.047235` | `1.244e-01` | `[-86236.72 ± 5.21e-3]` |
| **Moth I (`I.B.1`)** | **L3 · Clean-Room Exact $R_3+R_B$** | $R_3 + R_B$ ($T=4\tau_q=2\tau$) | `1213213213123123` (16, **non-`123`**) | `14.8943051750…` | `0.074461` | `9.322e-02` | `[-1230.088593… ± 9.27e-12]` |
| **Šuvakov–Shibayama $8^7$ (`NC1`)** | **First Non-Figure-8 Choreography** | Exact $R_2$ chor. ($T=6\tau$) | `123` (3; 42 crossings) | `35.0430870216…` | `0.345157` | `1.568e-01` | `[-8657050.9 ± 0.0252]` |
| **Figure-8** | **L2 · Kapela–Simó Calibration** | Exact $R_2$ chor. ($T=6\tau$) | `123` (3; 6 crossings) | `6.3259139829…` | `0.658014` | `5.292e-02` | `[-15.3030793… ± 5.26e-17]` |

Key certifications:
- **Exact non-cover separation of $8^7$ from Figure-8**: $T^*(8^7)|E^*(8^7)|^{3/2} - 7\,T_8^*|E_8^*|^{3/2} = [-0.0083464231754610 \pm 2.10 \times 10^{-17}] < 0$.
- **Calibration match**: Rescaling our Figure-8 twist determinant to Kapela & Simó (2017) energy $h = -1.2929708570$ gives $\det(\operatorname{Re} D_{\text{KS}}) = -15.37238 \in [-15.373, -15.372]$, matching every published digit.
- **Independent cross-checks**: All five certificates (the four primary orbits plus `certs/fig8_replay.json` at distinct `320-bit` precision, order `28`, and `M = 6` mesh) pass `audit_certs.py` (`python-flint`), and all four primary orbits match unfactored full-period SciPy `DOP853` finite-difference Birkhoff normal form computations (`verify_bnf_numeric.py`) across every entry of $D$ to 0.14%–0.44%.

## Quick Reproduction

Requirements: `g++` (C++17 with OpenMP), `libflint-dev` (FLINT 3.0+ with Arb/Acb), `libmpfr-dev`, `libgmp-dev`, and Python 3 with `python-flint` (and `scipy`/`numpy` for the optional numerical BNF cross-check).

```bash
make kam_arb
bash verify_all.sh
```

Or verify any single orbit directly:

```bash
# Usage: ./kam_arb <name> <k:1|2|3|4> <vx> <vy> <tau> [prec_bits] [taylor_order] [max_seg_dt] [json_out]
# k=1,2: exact choreography (T=6*tau); k=3: R_3 symmetric (T=2*tau); k=4: R_3+R_B quarter-period (T=4*tau_q)
./kam_arb "Figure-8" 2 0.347116888119 0.532724945388 1.054318997154 256 32 0.35 certs/fig8.json
./kam_arb "Moth-I-IB1" 4 0.464445172818 0.396060014653 3.723576293757 300 32 0.35 certs/moth1.json
```

Optional environment variables:
- `KAM_SEG_CACHE=<dir>` (create `<dir>` first with `mkdir -p <dir>`): lossless bit-exact per-segment checkpointing (`arb_dump_str` / `arb_load_str`, verified against exact parameter/node headers) for resumable multi-part runs on long close-approach orbits such as Moth II (~18.5 min total on 4 CPU cores).
- `KAM_JET3_TOL=<tol>`: override 3-jet local Taylor remainder tolerance (e.g., `1e-34` for Moth II).

## Repository Contents

- `jet_arb.hpp` — Rigorous FLINT/Arb truncated polynomial (0-jet, 1-jet, 3-jet) algebra, exact AD Taylor recurrences for the reduced 3-DOF $L=0$ Hamiltonian, 64-bit Picard–Lindelöf rough enclosure, and order-$K$ Taylor–Lagrange validated integration.
- `kam_arb.cpp` — Complete CAP verifier: Kepler-scaled adaptive multiple-shooting Krawczyk existence & exact symmetry proof ($R_1, R_2, R_3$, and $R_3 + R_B$), collision-free syzygy topology over $[0, T^*]$, exact symmetry-factored 4D Poincaré 3-jet construction, elliptic stability & order-4 nonresonance certification, and Birkhoff normal form KAM twist certification.
- `scan_orbits.cpp`, `scan_scaled.cpp`, `scan_high_rmin.cpp` — Clean-room C++/OpenMP searchers of the $(v_x, v_y)$ initial-condition plane from Newton's equations alone (with scan outputs `global_scan.txt`, `broucke_scan.txt`, `moth_scan.txt`, `scaled_scan.txt`, `high_rmin_scan.txt`).
- `audit_certs.py` — Independent `python-flint` auditor re-verifying every algebraic identity, interval inequality, non-cover separation, order-4 nonresonance bound, BNF symplecticity check, and twist determinant from `certs/*.json`.
- `verify_bnf_numeric.py` — Independent unfactored full-period SciPy `DOP853` + finite-difference Birkhoff normal form cross-check.
- `build_report.py` — Regenerates the certified Markdown tables directly from `certs/*.json`.
- `PROOF.md` — Complete mathematical proof manuscript and certified results summary.
- `certs/` — Machine-readable certified interval JSON files and verbatim verifier logs.
- `log.md` — Chronological research and computation log.
- `trace/` — Redacted AI session trajectory (`trajectory_redacted.jsonl` and `README.md`).
