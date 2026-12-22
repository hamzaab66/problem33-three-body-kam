#!/usr/bin/env python3
"""Generate rigorously rounded Markdown summary tables from certs/*.json
for PROOF.md and README.md.
- Every displayed interval [mid +/- rad] is produced by FLINT arb.str(n),
  which widens radii outward so the displayed ball strictly encloses the certified interval.
- Every displayed lower bound (r_min, ord-4 gap) is rounded strictly DOWNWARD (ROUND_FLOOR)."""
import glob
import json
import sys
from decimal import Decimal, ROUND_FLOOR
from flint import arb, ctx

ctx.dps = 80

def parse_arb(s: str) -> arb:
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

def rig_arb(s: str, digits: int = 12) -> str:
    """Return a rigorously widened FLINT ball string (guaranteed superset of s)."""
    x = parse_arb(s)
    return f"`{x.str(digits)}`"

def floor_dec_f(val, places: int = 7) -> str:
    d = Decimal(str(val))
    q = Decimal(10) ** (-places)
    return f"`{d.quantize(q, rounding=ROUND_FLOOR)}`"

def floor_dec_e(val, sig: int = 8) -> str:
    d = Decimal(str(val))
    if d <= 0:
        return "`0`"
    exp = d.adjusted()
    q = Decimal(10) ** (exp - sig + 1)
    floored = d.quantize(q, rounding=ROUND_FLOOR)
    return f"`{floored}`"

def main():
    args = sys.argv[1:] if len(sys.argv) > 1 else ["certs/*.json"]
    paths = []
    for a in args:
        matched = sorted(glob.glob(a))
        paths.extend(matched if matched else [a])
    rows = []
    for p in paths:
        with open(p) as f:
            d = json.load(f)
        if d["orbit"].endswith("-replay"):
            continue
        rows.append(d)

    order_pref = {
        "Moth-II-IB2": 0,
        "Moth-I-IB1": 1,
        "Suvakov-Shibayama-8^7-NC1": 2,
        "Figure-8": 3,
    }
    rows.sort(key=lambda d: (order_pref.get(d["orbit"], 99), d["orbit"]))

    print("### Table 1: Existence, Exact Symmetry, Energy & Certified Syzygy Topology\n")
    print("| Orbit | Symmetry | Canonical Root (len) | $v_x^*$ | $v_y^*$ | $T^*$ | $T^*|E^*|^{3/2}$ | $r_{\\min} \\ge$ |")
    print("|---|---|---|---:|---:|---:|---:|---:|")
    for d in rows:
        ex = d["existence_and_symmetry"]
        tp = d["topology"]
        root_disp = f"`{tp['canonical_primitive_root']}` ({tp['canonical_root_length']})"
        if d["is_exact_choreography"]:
            sym = f"Exact $R_{d['symmetry_k']}$ chor. ($T=6\\tau$)"
        elif d.get("quarter_period_brake_symmetry"):
            sym = "$R_3 + R_B$ ($T=4\\tau_q=2\\tau$)"
        else:
            sym = "$R_3$ ($T=2\\tau$)"
        print(f"| **{d['orbit']}** | {sym} | {root_disp} | "
              f"{rig_arb(ex['vx'], 16)} | {rig_arb(ex['vy'], 16)} | "
              f"{rig_arb(ex['T'], 16)} | {rig_arb(ex['T_scale_invariant'], 16)} | "
              f"{floor_dec_f(tp['rmin_lower_bound'], 7)} |")

    print("\n### Table 2: Linear Elliptic Stability, Order-4 Nonresonance & Birkhoff Normal Form Twist\n")
    print("| Orbit | $\\mu_1$ | $\\mu_2$ | $\\nu_1$ | $\\nu_2$ | Ord-4 $\\ge$ | $d_{11}$ | $d_{12} = d_{21}$ | $d_{22}$ | $\\det(\\operatorname{Re} D)$ [cycles] |")
    print("|---|---|---|---|---|---:|---|---|---|---|")
    for d in rows:
        ls = d["linear_stability"]
        bnf = d["birkhoff_normal_form"]
        print(f"| **{d['orbit']}** | {rig_arb(ls['mu1'], 12)} | {rig_arb(ls['mu2'], 12)} | "
              f"{rig_arb(ls['nu1'], 12)} | {rig_arb(ls['nu2'], 12)} | "
              f"{floor_dec_e(ls['order4_nonresonance_margin_lower'], 8)} | "
              f"{rig_arb(bnf['d11_re'], 10)} | {rig_arb(bnf['d12_re'], 10)} | "
              f"{rig_arb(bnf['d22_re'], 10)} | {rig_arb(bnf['det_D_cycles'], 12)} |")

if __name__ == "__main__":
    main()
