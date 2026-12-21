#!/usr/bin/env python3
"""Generate publication-ready Markdown summary tables from certs/*.json
for PROOF.md and README.md."""
import glob
import json
import sys

def short_arb(s: str, keep: int = 16) -> str:
    s = s.strip()
    if s.startswith("[") and "+/-" in s:
        inner = s[1:-1]
        mid, rad = inner.split("+/-", 1)
        mid = mid.strip()
        rad = rad.strip()
        if len(mid) > keep + 2:
            mid = mid[:keep] + "…"
        return f"`[{mid} ± {rad}]`"
    return f"`{s}`"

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
        if len(tp["canonical_primitive_root"]) > 18:
            root_disp = f"`{tp['canonical_primitive_root'][:12]}…` ({tp['canonical_root_length']})"
        if d["is_exact_choreography"]:
            sym = f"Exact $R_{d['symmetry_k']}$ chor. ($T=6\\tau$)"
        elif d.get("quarter_period_brake_symmetry"):
            sym = "$R_3 + R_B$ ($T=4\\tau_q=2\\tau$)"
        else:
            sym = "$R_3$ ($T=2\\tau$)"
        print(f"| **{d['orbit']}** | {sym} | {root_disp} | "
              f"{short_arb(ex['vx'], 14)} | {short_arb(ex['vy'], 14)} | "
              f"{short_arb(ex['T'], 13)} | {short_arb(ex['T_scale_invariant'], 13)} | `{tp['rmin_lower_bound']:.6f}` |")

    print("\n### Table 2: Linear Elliptic Stability, Order-4 Nonresonance & Birkhoff Normal Form Twist\n")
    print("| Orbit | $\\mu_1$ | $\\mu_2$ | $\\nu_1$ | $\\nu_2$ | Ord-4 $\\ge$ | $d_{11}$ | $d_{12} = d_{21}$ | $d_{22}$ | $\\det(\\operatorname{Re} D)$ [cycles] |")
    print("|---|---|---|---|---|---:|---|---|---|---|")
    for d in rows:
        ls = d["linear_stability"]
        bnf = d["birkhoff_normal_form"]
        print(f"| **{d['orbit']}** | {short_arb(ls['mu1'], 10)} | {short_arb(ls['mu2'], 10)} | "
              f"{short_arb(ls['nu1'], 10)} | {short_arb(ls['nu2'], 10)} | "
              f"`{ls['order4_nonresonance_margin_lower']:.3e}` | "
              f"{short_arb(bnf['d11_re'], 10)} | {short_arb(bnf['d12_re'], 10)} | "
              f"{short_arb(bnf['d22_re'], 10)} | {short_arb(bnf['det_D_cycles'], 12)} |")

if __name__ == "__main__":
    main()
