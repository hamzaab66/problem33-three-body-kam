#!/usr/bin/env bash
# End-to-end reproducible uncached verification script for Problem 33 KAM stability proofs.
# Compiles kam_arb.cpp against FLINT/Arb, runs all rigorous proofs end-to-end with
# segment caching disabled, and audits every generated JSON certificate with an
# independent python-flint checker.
set -euo pipefail

unset KAM_SEG_CACHE || true
mkdir -p certs

echo "=== Building kam_arb (FLINT/Arb + MPFR + OpenMP) ==="
make kam_arb

echo ""
echo "=== 1. Calibration Benchmark: Figure-8 Choreography (k=2, root=123, uncached) ==="
./kam_arb "Figure-8" 2 0.347116888119 0.532724945388 1.054318997154 256 32 0.35 certs/fig8.json | tee certs/fig8.log

echo ""
echo "=== 2. Independent Precision/Order/Mesh Replay: Figure-8 (320-bit, K=28, dt=0.20, uncached) ==="
./kam_arb "Figure-8-replay" 2 0.347116888119 0.532724945388 1.054318997154 320 28 0.20 certs/fig8_replay.json | tee certs/fig8_replay.log

echo ""
echo "=== 3. First Non-Figure-8 Exact Choreography: Suvakov-Shibayama 8^7 / NC1 (k=2, uncached) ==="
./kam_arb "Suvakov-Shibayama-8^7-NC1" 2 0.255430936 0.516385839 5.840514 300 32 0.35 certs/choreo_8_7.json | tee certs/choreo_8_7.log

echo ""
echo "=== 4. L3 Non-123 Orbit: Moth I / I.B.1 (k=4 quarter-period R_3+R_B, implies exact R_3, root len 16, uncached) ==="
./kam_arb "Moth-I-IB1" 4 0.464445172818 0.396060014653 3.723576293757 300 32 0.35 certs/moth1.json | tee certs/moth1.log

echo ""
echo "=== 5. L3 Non-123 Orbit: Moth II / I.B.2 (k=4 quarter-period R_3+R_B, implies exact R_3, root len 28, uncached) ==="
KAM_JET3_TOL=1e-33 ./kam_arb "Moth-II-IB2" 4 0.439165917888 0.452967643191 7.167317728753 256 32 0.35 certs/moth2.json | tee certs/moth2.log

echo ""
echo "=== 6. Independent python-flint Certificate Audit (5/5 uncached + non-cover + replay overlap) ==="
python3 audit_certs.py "certs/*.json"
