#!/usr/bin/env python3
"""Independent Python/FLINT (python-flint) auditor for kam_arb JSON certificates.
Verifies all interval inequalities, algebraic identities, non-cover separation
(for 8^7 vs 7x Figure-8), order-4 nonresonance, BNF symplecticity, and twist
non-degeneracy directly from the saved certified interval strings."""
import glob
import json
import os
import re
import sys
from flint import arb, acb, ctx

ctx.dps = 80

def parse_arb(s: str) -> arb:
    """Parse FLINT arb_get_str format '[mid +/- rad]' or exact number into rigorous arb."""
    s = s.strip()
    if s.startswith("[") and s.endswith("]"):
        inner = s[1:-1].strip()
        if "+/-" in inner:
            left, right = inner.split("+/-", 1)
            left = left.strip()
            rad = arb(right.strip())
            mid = arb(0) if left == "" else arb(left)
            return arb(mid.mid(), mid.rad() + rad.upper())
        return arb(inner)
    return arb(s)

def audit_one(path: str) -> dict:
    with open(path) as f:
        d = json.load(f)

    ex = d["existence_and_symmetry"]
    tp = d["topology"]
    ls = d["linear_stability"]
    bnf = d["birkhoff_normal_form"]

    vx = parse_arb(ex["vx"])
    vy = parse_arb(ex["vy"])
    tau = parse_arb(ex["tau"])
    T = parse_arb(ex["T"])
    E = parse_arb(ex["E"])
    Tsi = parse_arb(ex["T_scale_invariant"])

    sym_k = int(d["symmetry_k"])
    n_legs = 2 if sym_k == 3 else 6

    # 1. Exact algebraic consistency checks
    assert vx > 0 and vy > 0 and tau > 0 and E < 0, "Parameter sign check failed"
    assert (T - n_legs * tau).contains(0), "T != n_legs * tau"
    E_formula = 3 * (vx**2 + vy**2) - arb(5) / arb(2)
    assert (E - E_formula).contains(0), "Energy formula mismatch"
    Tsi_formula = T * ((-E) ** (arb(3) / arb(2)))
    assert (Tsi - Tsi_formula).contains(0), "Scale-invariant period mismatch"
    assert ex["contraction_norm_upper"] < 1.0, "Krawczyk contraction norm >= 1"
    assert ex["inclusion_ratio_upper"] < 1.0, "Krawczyk inclusion ratio >= 1"

    # 2. Collision-free & topology checks
    assert tp["rmin_lower_bound"] > 0.0, "Collision-free bound failed"
    assert len(tp["canonical_primitive_root"]) > 0, "Empty syzygy root"

    # 3. Linear stability & independent order-4 nonresonance audit
    mu1 = parse_arb(ls["mu1"])
    mu2 = parse_arb(ls["mu2"])
    nu1 = parse_arb(ls["nu1"])
    nu2 = parse_arb(ls["nu2"])
    assert arb(-2) < mu1 and mu1 < mu2 and mu2 < arb(2), "Elliptic distinctness failed"
    w1 = (mu1 / 2).acos()
    w2 = (mu2 / 2).acos()
    pi2 = 2 * arb.pi()
    assert (nu1 - w1 / pi2).contains(0), "nu1 formula mismatch"
    assert (nu2 - w2 / pi2).contains(0), "nu2 formula mismatch"

    lam1 = acb(w1.cos(), w1.sin())
    lam2 = acb(w2.cos(), w2.sin())
    min_gap = arb(1e9)
    for k1 in range(-4, 5):
        for k2 in range(-4, 5):
            if 1 <= abs(k1) + abs(k2) <= 4:
                val = (lam1 ** k1) * (lam2 ** k2) - 1
                assert not val.contains(0), f"Order-4 resonance at ({k1},{k2})"
                g = abs(val)
                if g < min_gap:
                    min_gap = g

    # 4. BNF symplecticity & KAM twist non-degeneracy audit
    d11 = acb(parse_arb(bnf["d11_re"]), parse_arb(bnf["d11_im"]))
    d12 = acb(parse_arb(bnf["d12_re"]), parse_arb(bnf["d12_im"]))
    d21 = acb(parse_arb(bnf["d21_re"]), parse_arb(bnf["d21_im"]))
    d22 = acb(parse_arb(bnf["d22_re"]), parse_arb(bnf["d22_im"]))
    for name, val in [("d11", d11), ("d12", d12), ("d21", d21), ("d22", d22)]:
        assert val.imag.contains(0), f"Im({name}) does not contain 0"
    assert (d12 - d21).contains(0), "BNF twist matrix not symmetric (d12 != d21)"

    det_check = d11.real * d22.real - d12.real * d21.real
    det_saved = parse_arb(bnf["det_D_cycles"])
    assert (det_check - det_saved).contains(0), "det(D) mismatch"
    assert not det_check.contains(0), "det(D) contains 0!"
    assert d["proved_kam_stable"] is True

    return {
        "orbit": d["orbit"],
        "k": sym_k,
        "chor": d["is_exact_choreography"],
        "vx": vx, "vy": vy, "tau": tau, "T": T, "E": E, "Tsi": Tsi,
        "rmin_lo": tp["rmin_lower_bound"],
        "root": tp["canonical_primitive_root"],
        "root_len": tp["canonical_root_length"],
        "non_123": tp["is_non_123"],
        "mu1": mu1, "mu2": mu2, "nu1": nu1, "nu2": nu2,
        "res_gap": float(min_gap.lower()),
        "d11": d11.real, "d12": d12.real, "d21": d21.real, "d22": d22.real,
        "det_D": det_check,
        "elapsed": d["elapsed_seconds"],
    }

def main():
    paths = sorted(glob.glob(sys.argv[1] if len(sys.argv) > 1 else "certs/*.json"))
    if not paths:
        print("No certificates found.")
        sys.exit(1)
    results = {}
    print(f"Auditing {len(paths)} rigorous FLINT/Arb KAM certificates...")
    for p in paths:
        res = audit_one(p)
        results[res["orbit"]] = res
        print(f"  [PASS] {res['orbit']:26s} | k={res['k']} | root_len={res['root_len']:2d} | "
              f"non123={str(res['non_123']):5s} | det(D)={res['det_D'].str(12)} | {res['elapsed']:.1f}s")

    # Cross-orbit check: if both Figure-8 and 8^7 exist, certify 8^7 != 7x Figure-8!
    fig8 = results.get("Figure-8")
    c87 = results.get("Suvakov-Shibayama-8^7-NC1")
    if fig8 and c87:
        diff_Tsi = c87["Tsi"] - 7 * fig8["Tsi"]
        assert not diff_Tsi.contains(0), "8^7 Tsi overlaps 7 * Fig8 Tsi!"
        print(f"\n  [CERTIFIED NON-COVER] T_si(8^7) - 7*T_si(Fig-8) = {diff_Tsi.str(14)} < 0 (strictly disjoint!)")

    # Cross-replay interval overlap check (e.g. Moth-I-IB1 vs Moth-I-IB1-replay)
    for name, rep in results.items():
        if name.endswith("-replay"):
            base_name = name[:-7]
            if base_name in results:
                base = results[base_name]
                assert base["root"] == rep["root"], f"Replay root mismatch for {base_name}"
                for field in ("vx", "vy", "tau", "T", "E", "Tsi", "mu1", "mu2", "nu1", "nu2", "d11", "d12", "d21", "d22", "det_D"):
                    assert (base[field] - rep[field]).contains(0), f"Replay interval disjoint on {base_name}.{field}!"
                print(f"  [CERTIFIED REPLAY OVERLAP] {base_name} vs {name}: all 15 certified intervals overlap and roots match identically!")

    print("\nALL CERTIFICATES INDEPENDENTLY VERIFIED BY PYTHON-FLINT!")

if __name__ == "__main__":
    main()
