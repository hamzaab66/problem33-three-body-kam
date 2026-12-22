#!/usr/bin/env python3
"""Independent numerical Birkhoff normal form (BNF) verifier using high-order
central finite differences on the 4D Poincare return map (completely independent
from kam_arb.cpp's Taylor-jet & symmetry-factorization code)."""
import sys
import numpy as np
from scipy.integrate import solve_ivp

def reduced_rhs(t, z):
    q1, q2, q3, p1, p2, p3 = z
    A = q2*p3 - q3*p2
    iq1 = 1.0/q1; iq1_2 = iq1*iq1; iq1_3 = iq1_2*iq1
    r13_2 = q2*q2 + q3*q3; dq = q2 - q1; r23_2 = dq*dq + q3*q3
    ir13_3 = 1.0/(r13_2*np.sqrt(r13_2)); ir23_3 = 1.0/(r23_2*np.sqrt(r23_2))
    g = 2.0*A*iq1_2 - p3*iq1
    return np.array([
        2*p1 + p2,
        2*p2 + p1 - g*q3,
        2*p3 - A*iq1 + g*q2,
        2*A*A*iq1_3 - A*p3*iq1_2 - iq1_2 + dq*ir23_3,
        -g*p3 - q2*ir13_3 - dq*ir23_3,
        g*p2 - q3*ir13_3 - q3*ir23_3,
    ])

def lift(E, u):
    q1, q2, p1, p2 = u
    c = 1.0 - q2/q1 + (q2/q1)**2
    rhs = E - (p1*p1 + p2*p2 + p1*p2 - 1.0/q1 - 1.0/abs(q2) - 1.0/abs(q2-q1))
    return np.array([q1, q2, 0.0, p1, p2, np.sqrt(rhs/c)])

def poincare(E, u, T_approx):
    z = solve_ivp(reduced_rhs, [0, T_approx], lift(E, u), method="DOP853", rtol=1e-13, atol=1e-14).y[:, -1]
    for _ in range(12):
        dz = reduced_rhs(0, z)
        if abs(z[2]) < 1e-15:
            break
        z = solve_ivp(reduced_rhs, [0, -z[2]/dz[2]], z, method="DOP853", rtol=1e-13, atol=1e-14).y[:, -1]
    return np.array([z[0], z[1], z[3], z[4]])

if __name__ == "__main__":
    if len(sys.argv) < 5:
        print("Usage: verify_bnf_numeric.py <vx> <vy> <T> [eps]")
        sys.exit(1)
    vx, vy, T = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    eps = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-4
    E = 3.0*(vx*vx + vy*vy) - 2.5
    u0 = np.array([2.0, 1.0, -vx, 2.0*vx])
    p0 = poincare(E, u0, T)
    print(f"Return err = {np.linalg.norm(p0 - u0):.3e}")
    # Extract 1st, 2nd, 3rd partial derivatives by symmetric finite differences
    I4 = np.eye(4)
    # Cache evaluations on tiny grid around u0
    cache = {}
    def ev(idx_tuple):
        if idx_tuple not in cache:
            du = sum(c * eps * I4[i] for i, c in enumerate(idx_tuple))
            cache[idx_tuple] = poincare(E, u0 + du, T) - u0
        return cache[idx_tuple]

    # Build Taylor coefficients P_{a, alpha} for |alpha| <= 3
    M = np.zeros((4, 4))
    P2 = np.zeros((4, 4, 4)) # symmetric tensor: P(x) = M x + 1/2 P2 x^2 + 1/6 P3 x^3
    P3 = np.zeros((4, 4, 4, 4))
    p0_off = ev((0, 0, 0, 0))
    for i in range(4):
        ep = [0]*4; ep[i] = 1
        em = [0]*4; em[i] = -1
        ep2 = [0]*4; ep2[i] = 2
        em2 = [0]*4; em2[i] = -2
        M[:, i] = (ev(tuple(ep)) - ev(tuple(em))) / (2*eps)
        P2[:, i, i] = (ev(tuple(ep)) - 2.0 * p0_off + ev(tuple(em))) / (eps**2)
        P3[:, i, i, i] = (ev(tuple(ep2)) - 2*ev(tuple(ep)) + 2*ev(tuple(em)) - ev(tuple(em2))) / (2*eps**3)
    for i in range(4):
        for j in range(i+1, 4):
            pp = [0]*4; pp[i]=1; pp[j]=1
            pm = [0]*4; pm[i]=1; pm[j]=-1
            mp = [0]*4; mp[i]=-1; mp[j]=1
            mm = [0]*4; mm[i]=-1; mm[j]=-1
            val = (ev(tuple(pp)) - ev(tuple(pm)) - ev(tuple(mp)) + ev(tuple(mm))) / (4*eps**2)
            P2[:, i, j] = P2[:, j, i] = val
            # d^3 / dx_i^2 dx_j
            jp = [0]*4; jp[j]=1; jm = [0]*4; jm[j]=-1
            v_iij = ((ev(tuple(pp)) - 2*ev(tuple(jp)) + ev(tuple(mp))) - (ev(tuple(pm)) - 2*ev(tuple(jm)) + ev(tuple(mm)))) / (2*eps**3)
            P3[:, i, i, j] = P3[:, i, j, i] = P3[:, j, i, i] = v_iij
            # d^3 / dx_i dx_j^2
            ip = [0]*4; ip[i]=1; im = [0]*4; im[i]=-1
            v_ijj = ((ev(tuple(pp)) - 2*ev(tuple(ip)) + ev(tuple(pm))) - (ev(tuple(mp)) - 2*ev(tuple(im)) + ev(tuple(mm)))) / (2*eps**3)
            P3[:, i, j, j] = P3[:, j, i, j] = P3[:, j, j, i] = v_ijj
    for i in range(4):
        for j in range(i+1, 4):
            for k in range(j+1, 4):
                acc = np.zeros(4)
                for si in (-1, 1):
                    for sj in (-1, 1):
                        for sk in (-1, 1):
                            t = [0]*4; t[i]=si; t[j]=sj; t[k]=sk
                            acc += (si*sj*sk) * ev(tuple(t))
                v = acc / (8*eps**3)
                for a,b,c in [(i,j,k),(i,k,j),(j,i,k),(j,k,i),(k,i,j),(k,j,i)]:
                    P3[:, a, b, c] = v

    J = np.array([[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]], dtype=float)
    print(f"Symp err = {np.max(np.abs(M.T @ J @ M - J)):.3e}")
    evals, evecs = np.linalg.eig(M)
    # Pick one from each conjugate pair with positive Krein signature
    chosen = []
    used = set()
    for idx in range(4):
        if idx in used: continue
        # find conjugate
        cj = min([k for k in range(4) if k != idx], key=lambda k: abs(evals[k] - np.conj(evals[idx])))
        used.add(idx); used.add(cj)
        v = evecs[:, idx]
        lam = evals[idx]
        sig = np.imag(v @ J @ np.conj(v))
        if sig < 0:
            v = np.conj(v); lam = np.conj(lam); sig = -sig
        v = v / np.sqrt(sig)
        chosen.append((lam, v))
    # Sort by Re(lam) ascending (mu1 < mu2)
    chosen.sort(key=lambda pair: np.real(pair[0]))
    lam = np.array([chosen[0][0], chosen[1][0], np.conj(chosen[0][0]), np.conj(chosen[1][0])])
    C = np.column_stack([chosen[0][1], chosen[1][1], np.conj(chosen[0][1]), np.conj(chosen[1][1])])
    Cinv = np.linalg.inv(C)
    # F2[j, r, s] = 1/2 * sum_{a,p,q} Cinv[j,a] P2[a,p,q] C[p,r] C[q,s]
    F2 = 0.5 * np.einsum('ja,apq,pr,qs->jrs', Cinv, P2, C, C)
    F3 = (1.0/6.0) * np.einsum('ja,apqb,pr,qs,bt->jrst', Cinv, P3, C, C, C)
    # Symmetrized tensor form: Phi2[j, r, s] = F2[j, r, s] / (lam[r]*lam[s] - lam[j])
    Phi2 = np.zeros_like(F2)
    for j in range(4):
        for r in range(4):
            for s in range(4):
                Phi2[j, r, s] = F2[j, r, s] / (lam[r]*lam[s] - lam[j])
    # (DF2(z) Phi2(z))_j = 2 * sum_u F2[j, u, r] Phi2[u, s, t] z_r z_s z_t
    # Collect symmetric polynomial coefficient of monomial z_a z_b z_c:
    # c11 = coeff of z0^2 z2 in G3_0 -> sum over distinct perms of (0,0,2)
    def coeff_G3(j, triple):
        from itertools import permutations
        perms = set(permutations(triple))
        val = 0j
        for r, s, t in perms:
            val += F3[j, r, s, t]
            # DF2 * Phi2 contribution: sum_u 2 * F2[j, u, r] * Phi2[u, s, t]
            val += 2.0 * np.sum(F2[j, :, r] * Phi2[:, s, t])
        return val
    c11 = coeff_G3(0, (0,0,2))
    c12 = coeff_G3(0, (0,1,3))
    c21 = coeff_G3(1, (0,1,2))
    c22 = coeff_G3(1, (1,1,3))
    D = np.array([
        [c11/(2j*np.pi*lam[0]), c12/(2j*np.pi*lam[0])],
        [c21/(2j*np.pi*lam[1]), c22/(2j*np.pi*lam[1])]
    ])
    print("lam1 =", lam[0], "lam2 =", lam[1])
    print("D (cycles/action) =\n", D)
    print("det(Re(D)) =", np.linalg.det(np.real(D)))
