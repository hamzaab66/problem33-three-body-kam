// ============================================================================
// kam_arb.cpp — Unconditional Computer-Assisted Proof (FLINT/Arb) of
// Existence, Exact R_k Symmetry / Choreography, Reduced Syzygy Topology,
// Linear Elliptic Stability, Order-4 Nonresonance, and Birkhoff Normal Form
// KAM Twist Non-Degeneracy for Planar Equal-Mass L=0 Three-Body Orbits.
//
// Compile:
//   g++ -O3 -fopenmp kam_arb.cpp -o kam_arb -lflint -lmpfr -lgmp -lm
// ============================================================================

#include "jet_arb.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>
#include <chrono>
#include <mpfr.h>
#include <omp.h>

using std::string;
using std::vector;
using std::array;

static constexpr const char* SOLVER_VERSION = "V2_2026_12_22";

// ----------------------------------------------------------------------------
// Printing helpers for rigorous Arb/Acb enclosures and directed rounding
// ----------------------------------------------------------------------------
static void print_arb_line(const char* label, const arb_t x, slong digits = 22) {
    printf("  %-24s = ", label);
    arb_printn(x, digits, 0);
    printf("\n");
}

static void print_acb_line(const char* label, const acb_t z, slong digits = 18) {
    printf("  %-24s = ", label);
    acb_printn(z, digits, 0);
    printf("\n");
}

static string arb_to_str(const arb_t x, slong digits = 30) {
    char* s = arb_get_str(x, digits, 0);
    string out(s);
    flint_free(s);
    return out;
}

// Directed-rounding decimal formatters so certified lower bounds NEVER round up
// and certified upper bounds NEVER round down when printed or exported to JSON.
static string fmt_lower_f(double x, int decimals) {
    mpfr_t m; mpfr_init2(m, 64); mpfr_set_d(m, x, MPFR_RNDD);
    char buf[128];
    mpfr_snprintf(buf, sizeof(buf), "%.*RDf", decimals, m);
    mpfr_clear(m);
    return string(buf);
}

static string fmt_lower_e(double x, int decimals) {
    mpfr_t m; mpfr_init2(m, 64); mpfr_set_d(m, x, MPFR_RNDD);
    char buf[128];
    mpfr_snprintf(buf, sizeof(buf), "%.*RDe", decimals, m);
    mpfr_clear(m);
    return string(buf);
}

static string fmt_upper_e(double x, int decimals) {
    mpfr_t m; mpfr_init2(m, 64); mpfr_set_d(m, x, MPFR_RNDU);
    char buf[128];
    mpfr_snprintf(buf, sizeof(buf), "%.*RUe", decimals, m);
    mpfr_clear(m);
    return string(buf);
}

// ----------------------------------------------------------------------------
// Exact reduced-coordinate symmetry action R_k (k in {1, 2, 3})
//
// In full 12D phase space (m1=m2=m3=1, COM=0, L=0):
//   R_3: (r1,r2,r3; v1,v2,v3) -> (-r2,-r1,-r3; v2,v1,v3)
//   R_2: (r1,r2,r3; v1,v2,v3) -> (-r3,-r2,-r1; v3,v2,v1)
//   R_1: (r1,r2,r3; v1,v2,v3) -> (-r1,-r3,-r2; v1,v3,v2)
// Since R_k commutes with SO(2) rotations, it descends to an exact algebraic
// anti-symplectic involution on the reduced 6D coordinates (q1,q2,q3,p1,p2,p3).
// ----------------------------------------------------------------------------
static bool apply_reduced_Rk(const Arb z[6], int k, Arb out[6], slong prec) {
    if (k == 4) {
        // Exact reduced collinear brake involution R_B: (q1, q2, -q3, -p1, -p2, p3)
        arb_set(out[0].v, z[0].v);
        arb_set(out[1].v, z[1].v);
        arb_neg(out[2].v, z[2].v);
        arb_neg(out[3].v, z[3].v);
        arb_neg(out[4].v, z[4].v);
        arb_set(out[5].v, z[5].v);
        return true;
    }
    // Reconstruct (r1,r2,r3; v1,v2,v3) in the frame where r2 - r1 = (q1, 0)
    const arb_t &q1 = z[0].v, &q2 = z[1].v, &q3 = z[2].v;
    const arb_t &p1 = z[3].v, &p2 = z[4].v, &p3 = z[5].v;
    if (!arb_is_positive(q1)) return false;

    Arb A, inv_q1, inv3, t1, t2;
    arb_inv(inv_q1.v, q1, prec);
    arb_set_si(t1.v, 3); arb_inv(inv3.v, t1.v, prec);

    // A = q2*p3 - q3*p2
    arb_mul(t1.v, q2, p3, prec);
    arb_mul(t2.v, q3, p2, prec);
    arb_sub(A.v, t1.v, t2.v, prec);

    // r[body][xy]
    Arb r[3][2], v[3][2];
    // r1 = (-(q1+q2)/3, -q3/3)
    arb_add(t1.v, q1, q2, prec); arb_neg(t1.v, t1.v); arb_mul(r[0][0].v, t1.v, inv3.v, prec);
    arb_neg(t1.v, q3); arb_mul(r[0][1].v, t1.v, inv3.v, prec);
    // r2 = ((2*q1-q2)/3, -q3/3)
    arb_mul_2exp_si(t1.v, q1, 1); arb_sub(t1.v, t1.v, q2, prec); arb_mul(r[1][0].v, t1.v, inv3.v, prec);
    arb_set(r[1][1].v, r[0][1].v);
    // r3 = ((2*q2-q1)/3, 2*q3/3)
    arb_mul_2exp_si(t1.v, q2, 1); arb_sub(t1.v, t1.v, q1, prec); arb_mul(r[2][0].v, t1.v, inv3.v, prec);
    arb_mul_2exp_si(t1.v, q3, 1); arb_mul(r[2][1].v, t1.v, inv3.v, prec);

    // v2 = (p1, -A/q1), v3 = (p2, p3), v1 = (-p1-p2, A/q1 - p3)
    arb_mul(t1.v, A.v, inv_q1.v, prec); // A/q1
    arb_set(v[1][0].v, p1);
    arb_neg(v[1][1].v, t1.v);
    arb_set(v[2][0].v, p2);
    arb_set(v[2][1].v, p3);
    arb_add(t2.v, p1, p2, prec); arb_neg(v[0][0].v, t2.v);
    arb_sub(v[0][1].v, t1.v, p3, prec);

    // Permutation perm[new_body] = old_body for R_k
    int perm[3];
    if (k == 3)      { perm[0] = 1; perm[1] = 0; perm[2] = 2; }
    else if (k == 2) { perm[0] = 2; perm[1] = 1; perm[2] = 0; }
    else             { perm[0] = 0; perm[1] = 2; perm[2] = 1; }

    Arb rp[3][2], vp[3][2];
    for (int b = 0; b < 3; ++b) {
        arb_neg(rp[b][0].v, r[perm[b]][0].v);
        arb_neg(rp[b][1].v, r[perm[b]][1].v);
        arb_set(vp[b][0].v, v[perm[b]][0].v);
        arb_set(vp[b][1].v, v[perm[b]][1].v);
    }

    // x' = r2' - r1', y' = r3' - r1'
    Arb xp0, xp1, yp0, yp1, q1p_2, q1p, iq1p, c, s;
    arb_sub(xp0.v, rp[1][0].v, rp[0][0].v, prec);
    arb_sub(xp1.v, rp[1][1].v, rp[0][1].v, prec);
    arb_sub(yp0.v, rp[2][0].v, rp[0][0].v, prec);
    arb_sub(yp1.v, rp[2][1].v, rp[0][1].v, prec);

    arb_sqr(t1.v, xp0.v, prec);
    arb_sqr(t2.v, xp1.v, prec);
    arb_add(q1p_2.v, t1.v, t2.v, prec);
    if (!arb_is_positive(q1p_2.v)) return false;
    arb_sqrt(q1p.v, q1p_2.v, prec);
    arb_inv(iq1p.v, q1p.v, prec);
    arb_mul(c.v, xp0.v, iq1p.v, prec);
    arb_mul(s.v, xp1.v, iq1p.v, prec);

    // out = (q1', c*yp0+s*yp1, -s*yp0+c*yp1, c*vp2_0+s*vp2_1, c*vp3_0+s*vp3_1, -s*vp3_0+c*vp3_1)
    arb_set(out[0].v, q1p.v);
    arb_mul(t1.v, c.v, yp0.v, prec); arb_mul(t2.v, s.v, yp1.v, prec); arb_add(out[1].v, t1.v, t2.v, prec);
    arb_mul(t1.v, c.v, yp1.v, prec); arb_mul(t2.v, s.v, yp0.v, prec); arb_sub(out[2].v, t1.v, t2.v, prec);
    arb_mul(t1.v, c.v, vp[1][0].v, prec); arb_mul(t2.v, s.v, vp[1][1].v, prec); arb_add(out[3].v, t1.v, t2.v, prec);
    arb_mul(t1.v, c.v, vp[2][0].v, prec); arb_mul(t2.v, s.v, vp[2][1].v, prec); arb_add(out[4].v, t1.v, t2.v, prec);
    arb_mul(t1.v, c.v, vp[2][1].v, prec); arb_mul(t2.v, s.v, vp[2][0].v, prec); arb_sub(out[5].v, t1.v, t2.v, prec);
    return true;
}

// Compute exact reduced Hamiltonian H(z)
static void reduced_energy_arb(const Arb z[6], arb_t E_out, slong prec) {
    const arb_t &q1 = z[0].v, &q2 = z[1].v, &q3 = z[2].v;
    const arb_t &p1 = z[3].v, &p2 = z[4].v, &p3 = z[5].v;
    Arb A, t1, t2, dq, r13, r23, acc;
    arb_mul(t1.v, q2, p3, prec); arb_mul(t2.v, q3, p2, prec); arb_sub(A.v, t1.v, t2.v, prec);
    // p1^2 + p2^2 + p3^2 + p1*p2
    arb_sqr(acc.v, p1, prec);
    arb_sqr(t1.v, p2, prec); arb_add(acc.v, acc.v, t1.v, prec);
    arb_sqr(t1.v, p3, prec); arb_add(acc.v, acc.v, t1.v, prec);
    arb_mul(t1.v, p1, p2, prec); arb_add(acc.v, acc.v, t1.v, prec);
    // + A^2/q1^2 - A*p3/q1 - 1/q1
    arb_div(t1.v, A.v, q1, prec);
    arb_sqr(t2.v, t1.v, prec); arb_add(acc.v, acc.v, t2.v, prec);
    arb_mul(t2.v, t1.v, p3, prec); arb_sub(acc.v, acc.v, t2.v, prec);
    arb_inv(t1.v, q1, prec); arb_sub(acc.v, acc.v, t1.v, prec);
    // - 1/r13 - 1/r23
    arb_sqr(t1.v, q2, prec); arb_sqr(t2.v, q3, prec); arb_add(r13.v, t1.v, t2.v, prec);
    arb_rsqrt(t1.v, r13.v, prec); arb_sub(acc.v, acc.v, t1.v, prec);
    arb_sub(dq.v, q2, q1, prec);
    arb_sqr(t1.v, dq.v, prec); arb_add(r23.v, t1.v, t2.v, prec);
    arb_rsqrt(t1.v, r23.v, prec); arb_sub(acc.v, acc.v, t1.v, prec);
    arb_set(E_out, acc.v);
}

// Compute minimum pairwise distance along a 6D box (lower bound)
static double box_rmin_lower(const Jet<0,0> Y[6], slong prec) {
    Arb d1, d2, dq, t1, t2;
    arb_sqr(t1.v, Y[1].c[0], prec); arb_sqr(t2.v, Y[2].c[0], prec); arb_add(d1.v, t1.v, t2.v, prec);
    arb_sub(dq.v, Y[1].c[0], Y[0].c[0], prec);
    arb_sqr(t1.v, dq.v, prec); arb_add(d2.v, t1.v, t2.v, prec);
    if (!arb_is_positive(Y[0].c[0]) || !arb_is_positive(d1.v) || !arb_is_positive(d2.v)) return -1.0;
    arb_sqrt(d1.v, d1.v, prec);
    arb_sqrt(d2.v, d2.v, prec);
    arf_t lo0, lo1, lo2; arf_init(lo0); arf_init(lo1); arf_init(lo2);
    arb_get_lbound_arf(lo0, Y[0].c[0], 53);
    arb_get_lbound_arf(lo1, d1.v, 53);
    arb_get_lbound_arf(lo2, d2.v, 53);
    double r = std::min({arf_get_d(lo0, ARF_RND_FLOOR), arf_get_d(lo1, ARF_RND_FLOOR), arf_get_d(lo2, ARF_RND_FLOOR)});
    arf_clear(lo0); arf_clear(lo1); arf_clear(lo2);
    return r;
}

// ----------------------------------------------------------------------------
// Adaptive multi-substep validated Taylor integrator for any Jet<NVAR, MAXDEG>
// Integrates z_in over exact time interval [0, dt_arb] using exact rational
// substeps so the sum of substeps equals dt_arb rigorously!
// ----------------------------------------------------------------------------
template<int NVAR, int MAXDEG>
bool integrate_segment_validated(
    const Jet<NVAR,MAXDEG> z_in[6],
    const arb_t dt_arb,
    int order,
    int init_nsub,
    Jet<NVAR,MAXDEG> z_out[6],
    slong prec,
    double step_tol,
    vector<array<Jet<NVAR,MAXDEG>, 6>>* enclosures_out = nullptr,
    vector<array<Jet<NVAR,MAXDEG>, 6>>* states_out = nullptr)
{
    using J = Jet<NVAR,MAXDEG>;
    vector<int> stack;
    for (int i = 0; i < init_nsub; ++i) stack.push_back(0);

    Arb base_h, inv_n, cur_h;
    arb_set_si(inv_n.v, init_nsub);
    arb_div(base_h.v, dt_arb, inv_n.v, prec);

    J cur[6], nxt[6], Y[6];
    for (int k = 0; k < 6; ++k) cur[k] = z_in[k];
    if (states_out) {
        states_out->clear();
        array<J,6> st; for (int k=0;k<6;++k) st[k] = cur[k];
        states_out->push_back(st);
    }
    if (enclosures_out) enclosures_out->clear();

    int total_steps = 0;
    int hint_lvl = 0;
    bool have_T = false;
    vector<array<J,6>> T_cur;
    double r_in = 0.0, max_Tord = 0.0, max_v_cur = 1.0;

    while (!stack.empty()) {
        int lvl = stack.back();
        stack.pop_back();
        if (lvl > 18 || total_steps > 20000) return false;

        // Pre-split coarsened chunks down to hint_lvl in O(1) without wasting evaluations
        if (lvl < hint_lvl) {
            stack.push_back(lvl + 1);
            stack.push_back(lvl + 1);
            continue;
        }

        // Compute Taylor series T at cur ONCE (reused across all bisections at this point!)
        if (!have_T) {
            if (!taylor_coeffs_jet<NVAR,MAXDEG>(cur, order, T_cur, prec)) return false;
            have_T = true;
            r_in = 0.0; max_Tord = 0.0; max_v_cur = 1.0;
            for (int k = 0; k < 6; ++k) {
                r_in = std::max(r_in, cur[k].max_rad());
                for (int c = 0; c < J::N; ++c) {
                    double mv = fabs(arf_get_d(arb_midref(cur[k].c[c]), ARF_RND_NEAR));
                    if (std::isfinite(mv) && mv > max_v_cur) max_v_cur = mv;
                    double mt = fabs(arf_get_d(arb_midref(T_cur[order][k].c[c]), ARF_RND_NEAR));
                    if (std::isfinite(mt) && mt > max_Tord) max_Tord = mt;
                }
            }
        }

        arb_mul_2exp_si(cur_h.v, base_h.v, -lvl);
        double h_d = fabs(arf_get_d(arb_midref(cur_h.v), ARF_RND_NEAR));
        double est_rem = max_Tord * std::pow(h_d, (double)order);
        double cap_est = std::max(r_in * 50.0, step_tol * max_v_cur);
        // Fast precheck before running rough enclosure & remainder series!
        if ((!std::isfinite(est_rem) || est_rem > cap_est * 1e2) && lvl < 14) {
            stack.push_back(lvl + 1);
            stack.push_back(lvl + 1);
            continue;
        }

        bool ok = validated_taylor_step_from_T<NVAR,MAXDEG>(cur, T_cur, cur_h.v, order, nxt, prec, Y);
        double r_out = 0.0, max_v = max_v_cur;
        if (ok) {
            for (int k = 0; k < 6; ++k) {
                r_out = std::max(r_out, nxt[k].max_rad());
                for (int c = 0; c < J::N; ++c) {
                    double mv = fabs(arf_get_d(arb_midref(nxt[k].c[c]), ARF_RND_NEAR));
                    if (std::isfinite(mv) && mv > max_v) max_v = mv;
                }
            }
            double cap = std::max(r_in * 50.0, step_tol * max_v);
            if ((!std::isfinite(r_out) || r_out > cap) && lvl < 14) ok = false;
        }
        if (ok) {
            for (int k = 0; k < 6; ++k) cur[k] = nxt[k];
            have_T = false;
            double cap = std::max(r_in * 50.0, step_tol * max_v);
            hint_lvl = (lvl > 0 && r_out <= cap * 1e-4) ? (lvl - 1) : lvl;
            if (enclosures_out) {
                array<J,6> enc; for (int k=0;k<6;++k) enc[k] = Y[k];
                enclosures_out->push_back(enc);
            }
            if (states_out) {
                array<J,6> st; for (int k=0;k<6;++k) st[k] = cur[k];
                states_out->push_back(st);
            }
            total_steps++;
        } else {
            hint_lvl = std::max(hint_lvl, lvl + 1);
            stack.push_back(lvl + 1);
            stack.push_back(lvl + 1);
        }
    }
    for (int k = 0; k < 6; ++k) z_out[k] = cur[k];
    return true;
}

// Non-rigorous fast midpoint Taylor step (for initial Newton refinement only)
template<int NVAR, int MAXDEG>
bool integrate_segment_midpoint(
    const Jet<NVAR,MAXDEG> z_in[6],
    const arb_t dt_arb,
    int order,
    int nsub,
    Jet<NVAR,MAXDEG> z_out[6],
    slong prec,
    double step_tol)
{
    using J = Jet<NVAR,MAXDEG>;
    Arb base_h, cur_h, inv_n;
    arb_set_si(inv_n.v, nsub);
    arb_div(base_h.v, dt_arb, inv_n.v, prec);
    arb_get_mid_arb(base_h.v, base_h.v);

    vector<int> stack(nsub, 0);
    J cur[6], nxt[6];
    for (int k = 0; k < 6; ++k) z_in[k].get_mid(cur[k]);

    int steps = 0;
    while (!stack.empty()) {
        int lvl = stack.back(); stack.pop_back();
        if (lvl > 18 || steps > 20000) return false;
        arb_mul_2exp_si(cur_h.v, base_h.v, -lvl);
        vector<array<J,6>> T;
        if (!taylor_coeffs_jet<NVAR,MAXDEG>(cur, order, T, prec)) {
            stack.push_back(lvl + 1); stack.push_back(lvl + 1);
            continue;
        }
        Arb hp, term;
        arb_pow_ui(hp.v, cur_h.v, order, prec);
        double max_last = 0.0;
        for (int k = 0; k < 6; ++k) {
            arb_mul(term.v, T[order][k].c[0], hp.v, prec);
            max_last = std::max(max_last, fabs(arf_get_d(arb_midref(term.v), ARF_RND_NEAR)));
        }
        if (!std::isfinite(max_last) || max_last > step_tol) {
            stack.push_back(lvl + 1); stack.push_back(lvl + 1);
            continue;
        }
        for (int k = 0; k < 6; ++k) {
            nxt[k] = T[order][k];
            for (int m = order - 1; m >= 0; --m) {
                jet_mul_arb(nxt[k], nxt[k], cur_h.v, prec);
                jet_add(nxt[k], nxt[k], T[m][k], prec);
            }
            nxt[k].get_mid(cur[k]);
        }
        steps++;
    }
    for (int k = 0; k < 6; ++k) z_out[k] = cur[k];
    return true;
}

// ----------------------------------------------------------------------------
// Boundary condition G_k(z) = 0 (3 linear equations for Fix(R_k))
//   k=3: (q3, 2*q2 - q1, p2 + 2*p1)
//   k=1: (q3, q2 + q1,   p2 - p1)
//   k=2: (q3, q2 - 2*q1, p1 + 2*p2)
// ----------------------------------------------------------------------------
template<int NVAR, int MAXDEG>
void eval_Gk(const Jet<NVAR,MAXDEG> z[6], int k, Jet<NVAR,MAXDEG> G[3], slong prec) {
    using J = Jet<NVAR,MAXDEG>;
    G[0] = z[2]; // q3
    if (k == 4) {
        G[1] = z[3]; // p1
        G[2] = z[4]; // p2
    } else if (k == 3) {
        for (int c = 0; c < J::N; ++c) {
            arb_mul_2exp_si(G[1].c[c], z[1].c[c], 1);
            arb_sub(G[1].c[c], G[1].c[c], z[0].c[c], prec); // 2*q2 - q1
            arb_mul_2exp_si(G[2].c[c], z[3].c[c], 1);
            arb_add(G[2].c[c], G[2].c[c], z[4].c[c], prec); // 2*p1 + p2
        }
    } else if (k == 1) {
        jet_add(G[1], z[1], z[0], prec); // q2 + q1
        jet_sub(G[2], z[4], z[3], prec); // p2 - p1
    } else {
        for (int c = 0; c < J::N; ++c) {
            arb_mul_2exp_si(G[1].c[c], z[0].c[c], 1);
            arb_sub(G[1].c[c], z[1].c[c], G[1].c[c], prec); // q2 - 2*q1
            arb_mul_2exp_si(G[2].c[c], z[4].c[c], 1);
            arb_add(G[2].c[c], z[3].c[c], G[2].c[c], prec); // p1 + 2*p2
        }
    }
}

// ----------------------------------------------------------------------------
// Build adaptive exact-rational segment partition of [0, 1] for leg [0, tau]
// using double-precision reconnaissance so close approaches get dense segments.
// ----------------------------------------------------------------------------
static void build_adaptive_partition(
    double vx, double vy, double tau, double max_seg_dt,
    vector<double>& s_fracs, vector<array<double,6>>& init_nodes)
{
    auto rhs6 = [](const double z[6], double dz[6]) {
        double q1=z[0], q2=z[1], q3=z[2], p1=z[3], p2=z[4], p3=z[5];
        double A = q2*p3 - q3*p2;
        double iq1 = 1.0/q1, iq1_2 = iq1*iq1, iq1_3 = iq1_2*iq1;
        double r13_2 = q2*q2 + q3*q3;
        double dq = q2 - q1;
        double r23_2 = dq*dq + q3*q3;
        double ir13_3 = 1.0/(r13_2*sqrt(r13_2));
        double ir23_3 = 1.0/(r23_2*sqrt(r23_2));
        double g = 2.0*A*iq1_2 - p3*iq1;
        dz[0] = 2.0*p1 + p2;
        dz[1] = 2.0*p2 + p1 - g*q3;
        dz[2] = 2.0*p3 - A*iq1 + g*q2;
        dz[3] = 2.0*A*A*iq1_3 - A*p3*iq1_2 - iq1_2 + dq*ir23_3;
        dz[4] = -g*p3 - q2*ir13_3 - dq*ir23_3;
        dz[5] = g*p2 - q3*ir13_3 - q3*ir23_3;
    };
    auto rk4 = [&](double z[6], double h) {
        double k1[6], k2[6], k3[6], k4[6], zt[6];
        rhs6(z, k1);
        for (int i=0;i<6;++i) zt[i] = z[i] + 0.5*h*k1[i];
        rhs6(zt, k2);
        for (int i=0;i<6;++i) zt[i] = z[i] + 0.5*h*k2[i];
        rhs6(zt, k3);
        for (int i=0;i<6;++i) zt[i] = z[i] + h*k3[i];
        rhs6(zt, k4);
        for (int i=0;i<6;++i) z[i] += (h/6.0)*(k1[i]+2*k2[i]+2*k3[i]+k4[i]);
    };

    // Integrate on [0, tau] recording local rmin and state
    const int DEN = 16384; // exact power-of-2 grid in [0, 1]
    double z[6] = {2.0, 1.0, 0.0, -vx, 2.0*vx, 2.0*vy};
    vector<array<double,6>> traj(DEN + 1);
    vector<double> rloc(DEN + 1);
    for (int i = 0; i <= DEN; ++i) {
        for (int k = 0; k < 6; ++k) traj[i][k] = z[k];
        double r13 = hypot(z[1], z[2]);
        double r23 = hypot(z[1] - z[0], z[2]);
        rloc[i] = std::min({z[0], r13, r23});
        if (i < DEN) {
            double h_tot = tau / DEN;
            int sub = std::max(1, (int)ceil(h_tot / (0.002 * std::max(0.001, rloc[i]*sqrt(rloc[i])))));
            sub = std::min(sub, 200);
            for (int s = 0; s < sub; ++s) rk4(z, h_tot / sub);
        }
    }

    // Greedily pick integer ticks in [0, DEN] so dt_m <= min(max_seg_dt, 0.5 * rmin_seg^{3/2})
    vector<int> ticks = {0};
    int cur = 0;
    while (cur < DEN) {
        int best = cur + 1;
        double rmin_seg = rloc[cur];
        for (int nxt = cur + 1; nxt <= DEN; ++nxt) {
            rmin_seg = std::min(rmin_seg, rloc[nxt]);
            double dt = tau * (double)(nxt - cur) / DEN;
            double allow = std::min(max_seg_dt, 0.60 * rmin_seg * sqrt(rmin_seg));
            allow = std::max(allow, 0.0005);
            if (dt <= allow) best = nxt;
            else break;
        }
        ticks.push_back(best);
        cur = best;
    }

    s_fracs.clear();
    init_nodes.clear();
    for (int t : ticks) {
        s_fracs.push_back((double)t / (double)DEN); // exact dyadic double!
        init_nodes.push_back(traj[t]);
    }
}

// ----------------------------------------------------------------------------
// Compose a 6-var 3-jet F(dz) (pure non-constant part: F(0)=0) with a
// 4-var 3-jet U(x) (pure non-constant part: U(0)=0):
//   out_a(x) = sum_{1 <= |beta| <= 3} F_{a, beta} * prod_{i=0}^5 U_i(x)^{beta_i}
// ----------------------------------------------------------------------------
static void compose_jet_6_4(
    const Jet<6,3> F[6],
    const Jet<4,3> U[6],
    Jet<4,3> out[6],
    slong prec)
{
    const auto& tbl6 = JetTable<6,3>::instance();
    // Precompute monomials U^beta for all 1 <= |beta| <= 3 (83 terms!)
    // Degree 1: indices 1..6 -> U[0..5]
    // Degree 2: index k with i<=j -> U[i]*U[j]
    // Degree 3: index k with i<=j<=l -> (U[i]*U[j])*U[l]
    vector<Jet<4,3>> mono(Jet<6,3>::N);
    // idx 0 unused (constant)
    for (int i = 0; i < 6; ++i) {
        mono[1 + i] = U[i];
        arb_zero(mono[1 + i].c[0]); // guarantee strictly zero constant term
    }
    int idx2_map[6][6];
    int idx = 7;
    for (int i = 0; i < 6; ++i) {
        for (int j = i; j < 6; ++j) {
            idx2_map[i][j] = idx;
            if (i == j) jet_sqr(mono[idx], mono[1 + i], prec);
            else        jet_mul(mono[idx], mono[1 + i], mono[1 + j], prec);
            idx++;
        }
    }
    for (int i = 0; i < 6; ++i) {
        for (int j = i; j < 6; ++j) {
            for (int l = j; l < 6; ++l) {
                jet_mul(mono[idx], mono[idx2_map[i][j]], mono[1 + l], prec);
                idx++;
            }
        }
    }
    assert((idx == Jet<6,3>::N));
    (void)tbl6;

    for (int a = 0; a < 6; ++a) {
        out[a].zero();
        for (int k = 1; k < Jet<6,3>::N; ++k) {
            jet_addmul_arb(out[a], mono[k], F[a].c[k], prec);
        }
    }
}

// Compose two 4-var 3-jets with zero constant term: out(x) = F(G(x)) mod x^4
static void compose_jet_4_4(
    const Jet<4,3> F[4],
    const Jet<4,3> G[4],
    Jet<4,3> out[4],
    slong prec)
{
    vector<Jet<4,3>> mono(35);
    for (int i = 0; i < 4; ++i) {
        mono[1 + i] = G[i];
        arb_zero(mono[1 + i].c[0]);
    }
    int idx2[4][4];
    int idx = 5;
    for (int i = 0; i < 4; ++i)
        for (int j = i; j < 4; ++j) {
            idx2[i][j] = idx;
            if (i == j) jet_sqr(mono[idx], mono[1 + i], prec);
            else        jet_mul(mono[idx], mono[1 + i], mono[1 + j], prec);
            idx++;
        }
    for (int i = 0; i < 4; ++i)
        for (int j = i; j < 4; ++j)
            for (int l = j; l < 4; ++l) {
                jet_mul(mono[idx], mono[idx2[i][j]], mono[1 + l], prec);
                idx++;
            }
    assert(idx == 35);

    for (int a = 0; a < 4; ++a) {
        out[a].zero();
        for (int k = 1; k < 35; ++k) {
            jet_addmul_arb(out[a], mono[k], F[a].c[k], prec);
        }
    }
}

// Exact 4-var 3-jet inversion: find G(y) with G(0)=0 such that F(G(y)) = y mod y^4
static bool invert_jet_4_4(const Jet<4,3> F[4], Jet<4,3> G[4], slong prec) {
    const auto& tbl = JetTable<4,3>::instance();
    arb_mat_t A, Ainv;
    arb_mat_init(A, 4, 4); arb_mat_init(Ainv, 4, 4);
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
            arb_set(arb_mat_entry(A, r, c), F[r].c[1 + c]);
    if (!arb_mat_inv(Ainv, A, prec)) {
        arb_mat_clear(A); arb_mat_clear(Ainv);
        return false;
    }

    // Degree 1: G1(y) = A^{-1} y
    for (int r = 0; r < 4; ++r) {
        G[r].zero();
        for (int c = 0; c < 4; ++c) arb_set(G[r].c[1 + c], arb_mat_entry(Ainv, r, c));
    }
    // Degree 2, then degree 3: G_d = -A^{-1} * [F(G_{<d})]_{deg d}
    for (int d = 2; d <= 3; ++d) {
        Jet<4,3> comp[4];
        compose_jet_4_4(F, G, comp, prec);
        for (int r = 0; r < 4; ++r) {
            for (int k = 0; k < 35; ++k) {
                if (tbl.deg[k] != d) continue;
                Arb acc; arb_zero(acc.v);
                for (int c = 0; c < 4; ++c) arb_submul(acc.v, arb_mat_entry(Ainv, r, c), comp[c].c[k], prec);
                arb_set(G[r].c[k], acc.v);
            }
        }
    }
    arb_mat_clear(A); arb_mat_clear(Ainv);
    return true;
}

// Apply exact linear anti-symplectic involution S_k on 4D section (q1, q2, p1, p2)
//   S_3: (q1, q1-q2, -p1-p2, p2)
//   S_2: (q2-q1, q2, p1, -p1-p2)
//   S_1: (-q2, -q1, p2, p1)
static void apply_Sk_jet4(const Jet<4,3> in[4], int k, Jet<4,3> out[4], slong prec) {
    if (k == 4) {
        out[0] = in[0];
        out[1] = in[1];
        jet_neg(out[2], in[2]);
        jet_neg(out[3], in[3]);
    } else if (k == 3) {
        out[0] = in[0];
        jet_sub(out[1], in[0], in[1], prec);
        jet_add(out[2], in[2], in[3], prec); jet_neg(out[2], out[2]);
        out[3] = in[3];
    } else if (k == 2) {
        jet_sub(out[0], in[1], in[0], prec);
        out[1] = in[1];
        out[2] = in[2];
        jet_add(out[3], in[2], in[3], prec); jet_neg(out[3], out[3]);
    } else {
        jet_neg(out[0], in[1]);
        jet_neg(out[1], in[0]);
        out[2] = in[3];
        out[3] = in[2];
    }
}

// ----------------------------------------------------------------------------
// Complex 4-variable 3-jet (35 acb_t terms) for Birkhoff Normal Form
// ----------------------------------------------------------------------------
struct AcbJet43 {
    static constexpr int N = 35;
    acb_t c[N];
    AcbJet43() { for (int i = 0; i < N; ++i) acb_init(c[i]); }
    ~AcbJet43() { for (int i = 0; i < N; ++i) acb_clear(c[i]); }
    AcbJet43(const AcbJet43& o) { for (int i = 0; i < N; ++i) { acb_init(c[i]); acb_set(c[i], o.c[i]); } }
    AcbJet43& operator=(const AcbJet43& o) {
        if (this != &o) for (int i = 0; i < N; ++i) acb_set(c[i], o.c[i]);
        return *this;
    }
    void zero() { for (int i = 0; i < N; ++i) acb_zero(c[i]); }
};

static void acb_jet_mul(AcbJet43& out, const AcbJet43& a, const AcbJet43& b, slong prec) {
    const auto& tbl = JetTable<4,3>::instance();
    AcbJet43 tmp;
    for (int k = 0; k < 35; ++k) {
        acb_zero(tmp.c[k]);
        for (const auto& p : tbl.mul_pairs[k]) {
            acb_addmul(tmp.c[k], a.c[p.first], b.c[p.second], prec);
        }
    }
    out = tmp;
}

// ----------------------------------------------------------------------------
// Syzygy word helpers
// ----------------------------------------------------------------------------
static string primitive_root(const string& w) {
    size_t n = w.size();
    for (size_t d = 1; d <= n; ++d) {
        if (n % d != 0) continue;
        bool ok = true;
        for (size_t i = d; i < n; ++i) if (w[i] != w[i % d]) { ok = false; break; }
        if (ok) return w.substr(0, d);
    }
    return w;
}

static string canonical_root(const string& r) {
    static const char perms[6][4] = {"123","132","213","231","312","321"};
    string best;
    for (int rev = 0; rev < 2; ++rev) {
        string s = r;
        if (rev) std::reverse(s.begin(), s.end());
        for (int p = 0; p < 6; ++p) {
            string m = s;
            for (char& ch : m) ch = perms[p][ch - '1'];
            for (size_t sh = 0; sh < m.size(); ++sh) {
                string rot = m.substr(sh) + m.substr(0, sh);
                if (best.empty() || rot < best) best = rot;
            }
        }
    }
    return best;
}

// ----------------------------------------------------------------------------
// Main rigorous KAM proof driver
// ----------------------------------------------------------------------------
int main(int argc, char** argv) {
    if (argc < 6) {
        fprintf(stderr, "Usage: %s <name> <k:1|2|3> <vx> <vy> <tau> [prec=320] [order=36] [max_seg_dt=0.35] [json_out]\n", argv[0]);
        return 1;
    }
    string orb_name = argv[1];
    int sym_k = atoi(argv[2]);
    double vx0_d = atof(argv[3]);
    double vy0_d = atof(argv[4]);
    double tau0_d = atof(argv[5]);
    slong prec = (argc >= 7) ? atol(argv[6]) : 320;
    int order = (argc >= 8) ? atoi(argv[7]) : 36;
    double max_seg_dt = (argc >= 9) ? atof(argv[8]) : 0.35;
    string json_path = (argc >= 10) ? argv[9] : "";
    double val_tol = std::ldexp(1.0, -(int)(prec * 2 / 3));

    auto t_start = std::chrono::steady_clock::now();
    printf("============================================================================\n");
    printf("RIGOROUS FLINT/Arb KAM STABILITY PROOF: %s\n", orb_name.c_str());
    printf("  Symmetry k = %d (%s), prec = %ld bits, Taylor order = %d, threads = %d\n",
           sym_k, (sym_k == 3) ? "R3-symmetric periodic, T = 2*tau" :
                  (sym_k == 4) ? "R3+R_B quarter-period symmetric (implies R3 at T/2), T = 4*tau_q" :
                                 "EXACT CHOREOGRAPHY, T = 6*tau",
           prec, order, omp_get_max_threads());
    printf("  Initial guess: vx = %.12f, vy = %.12f, tau = %.12f\n", vx0_d, vy0_d, tau0_d);
    printf("============================================================================\n");
    fflush(stdout);

    // ------------------------------------------------------------------------
    // PHASE 0: Adaptive exact-dyadic segment partition on [0, tau]
    // ------------------------------------------------------------------------
    vector<double> s_fracs;
    vector<array<double,6>> init_nodes_d;
    build_adaptive_partition(vx0_d, vy0_d, tau0_d, max_seg_dt, s_fracs, init_nodes_d);
    int M = (int)s_fracs.size() - 1;
    int DIM = 6 * M - 3; // unknowns: (vx, vy, tau, z_1, ..., z_{M-1})
    printf("[Phase 0] Adaptive dyadic partition on [0, tau]: M = %d segments (multiple-shooting dim = %d)\n", M, DIM);
    fflush(stdout);

    // Exact Arb segment fractions alpha[m] = s_fracs[m+1] - s_fracs[m] (exact powers of 2!)
    vector<Arb> alpha(M);
    Arb sum_alpha; arb_zero(sum_alpha.v);
    for (int m = 0; m < M; ++m) {
        arb_set_d(alpha[m].v, s_fracs[m + 1] - s_fracs[m]);
        arb_add(sum_alpha.v, sum_alpha.v, alpha[m].v, prec);
    }
    // Verify exact sum == 1
    assert(arb_is_one(sum_alpha.v));

    // Pack unknown vector X of size DIM
    vector<Arb> X(DIM);
    arb_set_d(X[0].v, vx0_d);
    arb_set_d(X[1].v, vy0_d);
    arb_set_d(X[2].v, tau0_d);
    for (int m = 1; m < M; ++m) {
        for (int c = 0; c < 6; ++c) arb_set_d(X[3 + 6*(m-1) + c].v, init_nodes_d[m][c]);
    }

    auto unpack_node = [&](const vector<Arb>& Xvec, int m, Arb z[6]) {
        if (m == 0) {
            arb_set_si(z[0].v, 2);
            arb_set_si(z[1].v, 1);
            arb_zero(z[2].v);
            arb_neg(z[3].v, Xvec[0].v);
            arb_mul_2exp_si(z[4].v, Xvec[0].v, 1);
            arb_mul_2exp_si(z[5].v, Xvec[1].v, 1);
        } else {
            for (int c = 0; c < 6; ++c) arb_set(z[c].v, Xvec[3 + 6*(m-1) + c].v);
        }
    };

    // ------------------------------------------------------------------------
    // PHASE 1A: High-precision midpoint multiple-shooting Newton refinement
    // ------------------------------------------------------------------------
    printf("[Phase 1A] High-precision midpoint multiple-shooting Newton refinement...\n");
    fflush(stdout);
    arb_mat_t Jmat, Fvec, Dvec, Ymat;
    arb_mat_init(Jmat, DIM, DIM);
    arb_mat_init(Fvec, DIM, 1);
    arb_mat_init(Dvec, DIM, 1);
    arb_mat_init(Ymat, DIM, DIM);

    double last_res = 1e9;
    for (int iter = 0; iter < 15; ++iter) {
        arb_mat_zero(Jmat);
        arb_mat_zero(Fvec);
        bool all_ok = true;
        double newton_tol = std::max(val_tol * 1e-4, std::min(1e-18, last_res * last_res * 1e-6));

        #pragma omp parallel for schedule(dynamic, 1)
        for (int m = 0; m < M; ++m) {
            Arb zm[6], znext[6], dt;
            unpack_node(X, m, zm);
            if (m < M - 1) unpack_node(X, m + 1, znext);
            arb_mul(dt.v, alpha[m].v, X[2].v, prec);

            Jet<6,1> zin[6], zend[6], rhs_end[6];
            for (int c = 0; c < 6; ++c) zin[c].set_var(zm[c].v, c);
            if (!integrate_segment_midpoint<6,1>(zin, dt.v, order, 4, zend, prec, newton_tol)) {
                #pragma omp atomic write
                all_ok = false;
                continue;
            }
            reduced_rhs_jet<6,1>(zend, rhs_end, prec);

            if (m < M - 1) {
                int r0 = 6 * m;
                for (int r = 0; r < 6; ++r) {
                    Arb val;
                    arb_sub(val.v, zend[r].c[0], znext[r].v, prec);
                    arb_set(arb_mat_entry(Fvec, r0 + r, 0), val.v);
                    // d/d(tau) = alpha[m] * rhs_end[r].c[0]
                    arb_mul(val.v, alpha[m].v, rhs_end[r].c[0], prec);
                    arb_set(arb_mat_entry(Jmat, r0 + r, 2), val.v);
                    // d/dz_{m+1} = -I
                    arb_set_si(arb_mat_entry(Jmat, r0 + r, 3 + 6*m + r), -1);
                    if (m == 0) {
                        // dz0/dvx = (0,0,0,-1,2,0), dz0/dvy = (0,0,0,0,0,2)
                        Arb d1, d2;
                        arb_mul_2exp_si(d1.v, zend[r].c[1 + 4], 1);
                        arb_sub(d1.v, d1.v, zend[r].c[1 + 3], prec);
                        arb_set(arb_mat_entry(Jmat, r0 + r, 0), d1.v);
                        arb_mul_2exp_si(d2.v, zend[r].c[1 + 5], 1);
                        arb_set(arb_mat_entry(Jmat, r0 + r, 1), d2.v);
                    } else {
                        for (int c = 0; c < 6; ++c) {
                            arb_set(arb_mat_entry(Jmat, r0 + r, 3 + 6*(m-1) + c), zend[r].c[1 + c]);
                        }
                    }
                }
            } else {
                // Final segment: G_k(zend) = 0 (3 equations at rows DIM-3..DIM-1)
                Jet<6,1> G[3], dG_dt[3];
                eval_Gk<6,1>(zend, sym_k, G, prec);
                // dG/dtau = alpha[m] * DG(rhs_end)
                eval_Gk<6,1>(rhs_end, sym_k, dG_dt, prec);
                int r0 = DIM - 3;
                for (int r = 0; r < 3; ++r) {
                    arb_set(arb_mat_entry(Fvec, r0 + r, 0), G[r].c[0]);
                    Arb val;
                    arb_mul(val.v, alpha[m].v, dG_dt[r].c[0], prec);
                    arb_set(arb_mat_entry(Jmat, r0 + r, 2), val.v);
                    if (m == 0) {
                        Arb d1, d2;
                        arb_mul_2exp_si(d1.v, G[r].c[1 + 4], 1);
                        arb_sub(d1.v, d1.v, G[r].c[1 + 3], prec);
                        arb_set(arb_mat_entry(Jmat, r0 + r, 0), d1.v);
                        arb_mul_2exp_si(d2.v, G[r].c[1 + 5], 1);
                        arb_set(arb_mat_entry(Jmat, r0 + r, 1), d2.v);
                    } else {
                        for (int c = 0; c < 6; ++c) {
                            arb_set(arb_mat_entry(Jmat, r0 + r, 3 + 6*(m-1) + c), G[r].c[1 + c]);
                        }
                    }
                }
            }
        }
        if (!all_ok) { fprintf(stderr, "ERROR: midpoint integration failed at iter %d\n", iter); return 2; }

        double max_f = 0.0;
        for (int i = 0; i < DIM; ++i) {
            max_f = std::max(max_f, fabs(arf_get_d(arb_midref(arb_mat_entry(Fvec, i, 0)), ARF_RND_NEAR)));
        }
        last_res = max_f;
        printf("  Newton iter %2d: ||F||_inf = %.3e\n", iter, max_f);
        fflush(stdout);
        if (max_f < std::ldexp(1.0, -(int)(prec - 50))) break;

        // Solve Jmat * Dvec = Fvec
        if (!arb_mat_solve(Dvec, Jmat, Fvec, prec)) {
            fprintf(stderr, "ERROR: Newton linear solve failed at iter %d\n", iter);
            return 2;
        }
        for (int i = 0; i < DIM; ++i) {
            arb_sub(X[i].v, X[i].v, arb_mat_entry(Dvec, i, 0), prec);
            arb_get_mid_arb(X[i].v, X[i].v);
        }
    }
    if (last_res > 1e-40) {
        fprintf(stderr, "ERROR: Newton did not converge to high precision (res=%.3e)\n", last_res);
        return 2;
    }

    // Compute approximate inverse Y = mid(Jmat^{-1})
    if (!arb_mat_inv(Ymat, Jmat, prec)) {
        fprintf(stderr, "ERROR: Failed to invert multiple-shooting Jacobian!\n");
        return 2;
    }
    for (int r = 0; r < DIM; ++r)
        for (int c = 0; c < DIM; ++c)
            arb_get_mid_arb(arb_mat_entry(Ymat, r, c), arb_mat_entry(Ymat, r, c));

    // ------------------------------------------------------------------------
    // PHASE 1B: RIGOROUS MULTIPLE-SHOOTING KRAWCZYK EXISTENCE & R_k SYMMETRY PROOF
    // ------------------------------------------------------------------------
    printf("\n[Phase 1B] Rigorous Multiple-Shooting Krawczyk Proof (Existence + Exact R_%d Symmetry)...\n", sym_k);
    fflush(stdout);

    // Evaluate rigorous residual f0 in F(X_hat) using validated 0-jet
    arb_mat_t f0, Yf0;
    arb_mat_init(f0, DIM, 1);
    arb_mat_init(Yf0, DIM, 1);
    bool f0_ok = true;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int m = 0; m < M; ++m) {
        Arb zm[6], znext[6], dt;
        unpack_node(X, m, zm);
        if (m < M - 1) unpack_node(X, m + 1, znext);
        arb_mul(dt.v, alpha[m].v, X[2].v, prec);
        Jet<0,0> zin[6], zend[6];
        for (int c = 0; c < 6; ++c) zin[c].set_const(zm[c].v);
        if (!integrate_segment_validated<0,0>(zin, dt.v, order, 4, zend, prec, val_tol * 1e-2)) {
            #pragma omp atomic write
            f0_ok = false;
            continue;
        }
        if (m < M - 1) {
            for (int r = 0; r < 6; ++r) arb_sub(arb_mat_entry(f0, 6*m + r, 0), zend[r].c[0], znext[r].v, prec);
        } else {
            Jet<0,0> G[3];
            eval_Gk<0,0>(zend, sym_k, G, prec);
            for (int r = 0; r < 3; ++r) arb_set(arb_mat_entry(f0, DIM - 3 + r, 0), G[r].c[0]);
        }
    }
    if (!f0_ok) { fprintf(stderr, "ERROR: Rigorous f0 evaluation failed!\n"); return 3; }

    arb_mat_mul(Yf0, Ymat, f0, prec);
    double max_Yf0 = 0.0;
    for (int i = 0; i < DIM; ++i) {
        mag_t mg; mag_init(mg);
        arb_get_mag(mg, arb_mat_entry(Yf0, i, 0));
        max_Yf0 = std::max(max_Yf0, mag_get_d(mg));
        mag_clear(mg);
    }
    printf("  Rigorous ||Y * F(X_hat)||_inf <= %.3e\n", max_Yf0);

    // Choose candidate Krawczyk box B = X_hat + [-rad, rad]
    double kraw_rad = std::max(16.0 * max_Yf0, val_tol * 1e4);
    vector<Arb> B(DIM);
    arb_mat_t dB;
    arb_mat_init(dB, DIM, 1);
    for (int i = 0; i < DIM; ++i) {
        arb_set(B[i].v, X[i].v);
        mag_t mr; mag_init(mr); mag_set_d(mr, kraw_rad);
        arb_add_error_mag(B[i].v, mr);
        arb_zero(arb_mat_entry(dB, i, 0));
        arb_add_error_mag(arb_mat_entry(dB, i, 0), mr);
        mag_clear(mr);
    }

    // Rigorous interval Jacobian DF(B) on box B using validated 1-jet
    arb_mat_t DFB, IminusYDF, K_delta;
    arb_mat_init(DFB, DIM, DIM);
    arb_mat_init(IminusYDF, DIM, DIM);
    arb_mat_init(K_delta, DIM, 1);
    arb_mat_zero(DFB);
    bool dfb_ok = true;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int m = 0; m < M; ++m) {
        Arb zm[6], dt;
        unpack_node(B, m, zm);
        arb_mul(dt.v, alpha[m].v, B[2].v, prec);

        Jet<6,1> zin[6], zend[6], rhs_end[6];
        for (int c = 0; c < 6; ++c) zin[c].set_var(zm[c].v, c);
        if (!integrate_segment_validated<6,1>(zin, dt.v, order, 4, zend, prec, val_tol)) {
            #pragma omp atomic write
            dfb_ok = false;
            continue;
        }
        if (!reduced_rhs_jet<6,1>(zend, rhs_end, prec)) {
            #pragma omp atomic write
            dfb_ok = false;
            continue;
        }

        if (m < M - 1) {
            int r0 = 6 * m;
            for (int r = 0; r < 6; ++r) {
                Arb val;
                arb_mul(val.v, alpha[m].v, rhs_end[r].c[0], prec);
                arb_set(arb_mat_entry(DFB, r0 + r, 2), val.v);
                arb_set_si(arb_mat_entry(DFB, r0 + r, 3 + 6*m + r), -1);
                if (m == 0) {
                    Arb d1, d2;
                    arb_mul_2exp_si(d1.v, zend[r].c[1 + 4], 1);
                    arb_sub(d1.v, d1.v, zend[r].c[1 + 3], prec);
                    arb_set(arb_mat_entry(DFB, r0 + r, 0), d1.v);
                    arb_mul_2exp_si(d2.v, zend[r].c[1 + 5], 1);
                    arb_set(arb_mat_entry(DFB, r0 + r, 1), d2.v);
                } else {
                    for (int c = 0; c < 6; ++c) {
                        arb_set(arb_mat_entry(DFB, r0 + r, 3 + 6*(m-1) + c), zend[r].c[1 + c]);
                    }
                }
            }
        } else {
            Jet<6,1> G[3], dG_dt[3];
            eval_Gk<6,1>(zend, sym_k, G, prec);
            eval_Gk<6,1>(rhs_end, sym_k, dG_dt, prec);
            int r0 = DIM - 3;
            for (int r = 0; r < 3; ++r) {
                Arb val;
                arb_mul(val.v, alpha[m].v, dG_dt[r].c[0], prec);
                arb_set(arb_mat_entry(DFB, r0 + r, 2), val.v);
                if (m == 0) {
                    Arb d1, d2;
                    arb_mul_2exp_si(d1.v, G[r].c[1 + 4], 1);
                    arb_sub(d1.v, d1.v, G[r].c[1 + 3], prec);
                    arb_set(arb_mat_entry(DFB, r0 + r, 0), d1.v);
                    arb_mul_2exp_si(d2.v, G[r].c[1 + 5], 1);
                    arb_set(arb_mat_entry(DFB, r0 + r, 1), d2.v);
                } else {
                    for (int c = 0; c < 6; ++c) {
                        arb_set(arb_mat_entry(DFB, r0 + r, 3 + 6*(m-1) + c), G[r].c[1 + c]);
                    }
                }
            }
        }
    }
    if (!dfb_ok) { fprintf(stderr, "ERROR: Rigorous DF(B) evaluation failed!\n"); return 3; }

    // IminusYDF = I - Ymat * DFB
    arb_mat_mul(IminusYDF, Ymat, DFB, prec);
    arb_mat_neg(IminusYDF, IminusYDF);
    for (int i = 0; i < DIM; ++i) arb_add_ui(arb_mat_entry(IminusYDF, i, i), arb_mat_entry(IminusYDF, i, i), 1, prec);

    // Contraction norm ||I - Y*DF(B)||_inf computed with rigorous upward-rounded mag_t arithmetic
    mag_t contract_mag, row_mag, entry_mag, one_mag;
    mag_init(contract_mag); mag_init(row_mag); mag_init(entry_mag); mag_init(one_mag);
    mag_zero(contract_mag);
    mag_one(one_mag);
    for (int r = 0; r < DIM; ++r) {
        mag_zero(row_mag);
        for (int c = 0; c < DIM; ++c) {
            arb_get_mag(entry_mag, arb_mat_entry(IminusYDF, r, c));
            mag_add(row_mag, row_mag, entry_mag);
        }
        mag_max(contract_mag, contract_mag, row_mag);
    }
    bool contract_ok = (mag_cmp(contract_mag, one_mag) < 0);
    double contract_norm = mag_get_d(contract_mag); // mag_get_d rounds upward in FLINT

    // K_delta = -Y*f0 + (I - Y*DF(B)) * dB
    arb_mat_mul(K_delta, IminusYDF, dB, prec);
    for (int i = 0; i < DIM; ++i) arb_sub(arb_mat_entry(K_delta, i, 0), arb_mat_entry(K_delta, i, 0), arb_mat_entry(Yf0, i, 0), prec);

    // Check strict interior inclusion K(B) subset int(B) <=> K_delta[i] subset int([-kraw_rad, +kraw_rad])
    bool kraw_ok = true;
    mag_t max_ratio_mag, kraw_rad_mag, ratio_mag;
    mag_init(max_ratio_mag); mag_init(kraw_rad_mag); mag_init(ratio_mag);
    mag_zero(max_ratio_mag);
    // Lower bound on kraw_rad for upward-rounded ratio = mag(K_delta) / kraw_rad
    mag_set_d_lower(kraw_rad_mag, kraw_rad);
    vector<Arb> Xstar(DIM);
    for (int i = 0; i < DIM; ++i) {
        if (!arb_contains_interior(arb_mat_entry(dB, i, 0), arb_mat_entry(K_delta, i, 0))) {
            kraw_ok = false;
        }
        arb_get_mag(entry_mag, arb_mat_entry(K_delta, i, 0));
        mag_div(ratio_mag, entry_mag, kraw_rad_mag);
        mag_max(max_ratio_mag, max_ratio_mag, ratio_mag);
        // Tightened enclosure X* in X_hat + K_delta!
        arb_add(Xstar[i].v, X[i].v, arb_mat_entry(K_delta, i, 0), prec);
    }
    double max_kraw_ratio = mag_get_d(max_ratio_mag);
    mag_clear(contract_mag); mag_clear(row_mag); mag_clear(entry_mag); mag_clear(one_mag);
    mag_clear(max_ratio_mag); mag_clear(kraw_rad_mag); mag_clear(ratio_mag);

    printf("  Krawczyk box radius      = %.3e\n", kraw_rad);
    printf("  ||I - Y*DF(B)||_inf     <= %s\n", fmt_upper_e(contract_norm, 3).c_str());
    printf("  max |K(B)-X_hat| / rad  <= %s\n", fmt_upper_e(max_kraw_ratio, 3).c_str());
    if (!kraw_ok || !contract_ok) {
        fprintf(stderr, "ERROR: Krawczyk inclusion FAILED!\n");
        return 3;
    }

    // Certified orbit parameters
    Arb vx_star = Xstar[0], vy_star = Xstar[1], tau_star = Xstar[2], T_star, E_star;
    int n_legs = (sym_k == 3) ? 2 : ((sym_k == 4) ? 4 : 6);
    arb_mul_ui(T_star.v, tau_star.v, n_legs, prec);
    Arb z0_star[6];
    unpack_node(Xstar, 0, z0_star);
    reduced_energy_arb(z0_star, E_star.v, prec);

    // Check strict positivity of vx*, vy*, tau* and E* < 0
    if (!arb_is_positive(vx_star.v) || !arb_is_positive(vy_star.v) || !arb_is_positive(tau_star.v) || !arb_is_negative(E_star.v)) {
        fprintf(stderr, "ERROR: Orbit parameter sign check failed!\n");
        return 3;
    }
    printf("  [CERTIFIED] Unique exact R_%d-symmetric periodic orbit EXISTS!\n", sym_k);
    print_arb_line("vx*", vx_star.v, 28);
    print_arb_line("vy*", vy_star.v, 28);
    print_arb_line("tau*", tau_star.v, 28);
    print_arb_line("T*", T_star.v, 28);
    print_arb_line("E*", E_star.v, 28);
    fflush(stdout);

    // ------------------------------------------------------------------------
    // Construct certified nodes around the ENTIRE closed period [0, T*]
    // using the exact dihedral symmetry group generated by R_3 and R_k!
    // ------------------------------------------------------------------------
    // First extract leg-0 nodes z_leg[0..M] (with z_leg[M] = Phi_{alpha[M-1]*tau*}(z_leg[M-1]))
    vector<array<Arb,6>> leg0(M + 1);
    for (int m = 0; m < M; ++m) {
        Arb zm[6]; unpack_node(Xstar, m, zm);
        for (int c = 0; c < 6; ++c) leg0[m][c] = zm[c];
    }
    {
        // Enclose leg0[M] directly from leg0[M-1] via validated 0-jet
        Jet<0,0> zin[6], zend[6];
        for (int c = 0; c < 6; ++c) zin[c].set_const(leg0[M - 1][c].v);
        Arb dt; arb_mul(dt.v, alpha[M - 1].v, tau_star.v, prec);
        if (!integrate_segment_validated<0,0>(zin, dt.v, order, 4, zend, prec, val_tol)) {
            fprintf(stderr, "ERROR: leg0[M] enclosure failed!\n");
            return 3;
        }
        for (int c = 0; c < 6; ++c) arb_set(leg0[M][c].v, zend[c].c[0]);
    }

    int N_FULL = n_legs * M;
    vector<array<Arb,6>> full_nodes(N_FULL + 1);
    vector<Arb> full_dt(N_FULL);

    auto apply_seq = [&](const array<Arb,6>& in, const vector<int>& ops, array<Arb,6>& out) -> bool {
        Arb cur[6], nxt[6];
        for (int c = 0; c < 6; ++c) cur[c] = in[c];
        for (int op : ops) {
            if (!apply_reduced_Rk(cur, op, nxt, prec)) return false;
            for (int c = 0; c < 6; ++c) cur[c] = nxt[c];
        }
        for (int c = 0; c < 6; ++c) out[c] = cur[c];
        return true;
    };

    // Build all n_legs legs in forward time [0, T*]:
    //   Even leg L = 2*j: forward along leg0, transformed by (R_k o R_3)^j
    //   Odd  leg L = 2*j+1: backward along leg0, transformed by (R_k o R_3)^j o R_k
    for (int leg = 0; leg < n_legs; ++leg) {
        int j = leg / 2;
        bool rev = (leg % 2 == 1);
        vector<int> ops; // applied in order (innermost first!)
        if (rev) ops.push_back(sym_k);
        for (int t = 0; t < j; ++t) { ops.push_back(3); ops.push_back(sym_k); }

        for (int m = 0; m < M; ++m) {
            int gidx = leg * M + m;
            if (!rev) {
                if (!apply_seq(leg0[m], ops, full_nodes[gidx])) { fprintf(stderr, "ERROR: symmetry map failed\n"); return 3; }
                arb_mul(full_dt[gidx].v, alpha[m].v, tau_star.v, prec);
            } else {
                int src = M - m;
                if (!apply_seq(leg0[src], ops, full_nodes[gidx])) { fprintf(stderr, "ERROR: symmetry map failed\n"); return 3; }
                arb_mul(full_dt[gidx].v, alpha[M - 1 - m].v, tau_star.v, prec);
            }
        }
    }
    full_nodes[N_FULL] = full_nodes[0];

    // ------------------------------------------------------------------------
    // PHASE 2: RIGOROUS COLLISION-FREE TUBE & SYZYGY TOPOLOGY OVER [0, T*]
    //   - Uses exact binary substeps (init_nsub = 16) over all N_FULL segments.
    //   - Intersects adjacent segment endpoints via arb_intersection so every
    //     segment boundary has a single canonical enclosure (zero double-counting).
    //   - Groups any unresolved / zero-straddling boundaries (including exact
    //     symmetry endpoints) into strictly sign-bracketed maximal blocks [a, b),
    //     certifying uniform strict dq3 sign and a single shared middle-body
    //     classification across every substep enclosure in the block.
    //   - Applies Moeckel-Montgomery adjacent pair cancellation (aa -> empty)
    //     including cyclic removal of both front and back matching symbols.
    // ------------------------------------------------------------------------
    printf("\n[Phase 2] Rigorous Collision-Free Tube & Syzygy Word Certification over [0, T*] (%d segments)...\n", N_FULL);
    fflush(stdout);

    struct SegTube {
        bool ok = true;
        double rmin_lo = 1e9;
        vector<array<Jet<0,0>,6>> encs;
        vector<array<Jet<0,0>,6>> states;
    };
    vector<SegTube> seg_tubes(N_FULL);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int m = 0; m < N_FULL; ++m) {
        Jet<0,0> zin[6], zend[6];
        for (int c = 0; c < 6; ++c) zin[c].set_const(full_nodes[m][c].v);
        if (!integrate_segment_validated<0,0>(zin, full_dt[m].v, order, 16, zend, prec, 1e-24,
                                              &seg_tubes[m].encs, &seg_tubes[m].states)) {
            seg_tubes[m].ok = false;
            continue;
        }
        if (seg_tubes[m].encs.empty() || seg_tubes[m].states.size() != seg_tubes[m].encs.size() + 1) {
            seg_tubes[m].ok = false;
            continue;
        }
        for (const auto& Y : seg_tubes[m].encs) {
            double rlo = box_rmin_lower(Y.data(), prec);
            if (rlo <= 0.0) { seg_tubes[m].ok = false; break; }
            seg_tubes[m].rmin_lo = std::min(seg_tubes[m].rmin_lo, rlo);
        }
    }

    double global_rmin_lo = 1e9;
    size_t N_sub = 0;
    vector<size_t> seg_start(N_FULL, 0);
    for (int m = 0; m < N_FULL; ++m) {
        if (!seg_tubes[m].ok) {
            fprintf(stderr, "ERROR: Rigorous collision/integration check failed on segment %d!\n", m);
            return 4;
        }
        global_rmin_lo = std::min(global_rmin_lo, seg_tubes[m].rmin_lo);
        seg_start[m] = N_sub;
        N_sub += seg_tubes[m].encs.size();
    }

    // Assemble unified cyclic substep chain with canonical intersected segment boundaries
    vector<array<Jet<0,0>,6>> Y_all;
    Y_all.reserve(N_sub);
    vector<Arb> b_q3(N_sub);
    vector<bool> is_sym_boundary(N_sub, false);

    for (int m = 0; m < N_FULL; ++m) {
        const auto& encs = seg_tubes[m].encs;
        const auto& states = seg_tubes[m].states;
        size_t base = seg_start[m];
        for (size_t s = 0; s < encs.size(); ++s) {
            Y_all.push_back(encs[s]);
            if (s > 0) {
                arb_set(b_q3[base + s].v, states[s][2].c[0]);
            }
        }
        // Segment boundary at t_m: rigorous intersection of incoming Phi(full_nodes[prev]) and full_nodes[m]
        int prev = (m + N_FULL - 1) % N_FULL;
        const auto& prev_end = seg_tubes[prev].states.back();
        Arb cap_c;
        for (int c = 0; c < 6; ++c) {
            if (!arb_intersection(cap_c.v, prev_end[c].c[0], full_nodes[m][c].v, prec)) {
                fprintf(stderr, "ERROR: Segment boundary %d coordinate %d enclosures disjoint!\n", m, c);
                return 4;
            }
            if (c == 2) arb_set(b_q3[base].v, cap_c.v);
        }
        if (m % M == 0) {
            is_sym_boundary[base] = true;
            if (!arb_contains_zero(b_q3[base].v)) {
                fprintf(stderr, "ERROR: Exact symmetry node %d does not contain q3 = 0!\n", m);
                return 4;
            }
        }
    }

    vector<int> b_sign(N_sub, 0);
    for (size_t i = 0; i < N_sub; ++i) {
        if (arb_is_positive(b_q3[i].v))      b_sign[i] = +1;
        else if (arb_is_negative(b_q3[i].v)) b_sign[i] = -1;
        else                                 b_sign[i] = 0;
    }

    auto classify_syzygy = [&](const Jet<0,0> Y[6], char& ch) -> bool {
        Arb dq; arb_sub(dq.v, Y[1].c[0], Y[0].c[0], prec);
        if (arb_is_negative(Y[1].c[0])) { ch = '1'; return true; }
        if (arb_is_positive(dq.v))      { ch = '2'; return true; }
        if (arb_is_positive(Y[1].c[0]) && arb_is_negative(dq.v)) { ch = '3'; return true; }
        return false;
    };

    // Require boundary 0 (t = 0) to be exact symmetry endpoint and locate first strict-sign boundary b0
    if (!is_sym_boundary[0] || b_sign[0] != 0) {
        fprintf(stderr, "ERROR: t=0 boundary failed exact symmetry q3=0 verification!\n");
        return 4;
    }
    size_t b0 = 1;
    while (b0 < N_sub && b_sign[b0] == 0) b0++;
    if (b0 >= N_sub) {
        fprintf(stderr, "ERROR: No strictly signed q3 boundary found along orbit!\n");
        return 4;
    }

    struct CrossingEvent {
        char letter;
        bool contains_t0;
    };
    vector<CrossingEvent> events;
    bool topo_ok = true;
    int total_sym_crossed = 0;

    size_t pos = 0;
    while (pos < N_sub && topo_ok) {
        size_t a = (b0 + pos) % N_sub; // guaranteed b_sign[a] != 0
        size_t len = 1;
        while (len < N_sub && b_sign[(a + len) % N_sub] == 0) {
            len++;
        }
        if (len >= N_sub) { topo_ok = false; break; }
        size_t b = (a + len) % N_sub; // guaranteed b_sign[b] != 0
        int s_start = b_sign[a];
        int s_end   = b_sign[b];

        bool contains_t0 = false;
        int sym_hits = 0;
        bool any_zero_in_Y = (len > 1);
        for (size_t d = 0; d < len; ++d) {
            size_t idx = (a + d) % N_sub;
            if (d > 0) {
                if (idx == 0) contains_t0 = true;
                if (is_sym_boundary[idx]) sym_hits++;
            }
            if (arb_contains_zero(Y_all[idx][2].c[0])) any_zero_in_Y = true;
        }

        if (!any_zero_in_Y) {
            // Single substep strictly away from q3 = 0: must preserve sign, zero crossings
            if (s_start != s_end || sym_hits != 0) { topo_ok = false; break; }
        } else {
            // Active block [a, b): require uniform strict sign of dq3 across ALL substeps in the block
            int sigma = 0;
            for (size_t d = 0; d < len; ++d) {
                size_t idx = (a + d) % N_sub;
                Jet<0,0> dY[6];
                if (!reduced_rhs_jet<0,0>(Y_all[idx].data(), dY, prec) || arb_contains_zero(dY[2].c[0])) {
                    topo_ok = false; break;
                }
                int sgn = arb_is_positive(dY[2].c[0]) ? 1 : (arb_is_negative(dY[2].c[0]) ? -1 : 0);
                if (sgn == 0 || (sigma != 0 && sgn != sigma)) { topo_ok = false; break; }
                sigma = sgn;
            }
            if (!topo_ok) break;

            if (s_start == s_end) {
                // Strictly monotone on [T_a, T_b] with identical strict signs at both ends => ZERO crossings
                if (sym_hits != 0) { topo_ok = false; break; }
            } else if (s_start == -sigma && s_end == sigma) {
                // Strictly monotone with strict sign bracket -sigma -> +sigma => EXACTLY ONE simple zero!
                // Require ALL substeps in the block to certify the EXACT SAME middle-body letter!
                if (sym_hits > 1) { topo_ok = false; break; }
                char block_ch = 0;
                for (size_t d = 0; d < len; ++d) {
                    size_t idx = (a + d) % N_sub;
                    char ch_d = '?';
                    if (!classify_syzygy(Y_all[idx].data(), ch_d)) { topo_ok = false; break; }
                    if (block_ch != 0 && ch_d != block_ch) { topo_ok = false; break; }
                    block_ch = ch_d;
                }
                if (!topo_ok) break;
                if (contains_t0 && (sigma != +1 || block_ch != '3')) { topo_ok = false; break; }
                total_sym_crossed += sym_hits;
                events.push_back({block_ch, contains_t0});
            } else {
                // Sign transition contradicts strict derivative sign
                topo_ok = false; break;
            }
        }
        pos += len;
    }

    int t0_pos = -1;
    for (size_t i = 0; i < events.size(); ++i) {
        if (events[i].contains_t0) {
            if (t0_pos >= 0) { topo_ok = false; break; }
            t0_pos = (int)i;
        }
    }
    if (!topo_ok || t0_pos < 0 || total_sym_crossed != n_legs) {
        fprintf(stderr, "ERROR: Rigorous strict-bracket syzygy topology check FAILED! (topo_ok=%d, t0_pos=%d, sym_crossed=%d/%d)\n",
                (int)topo_ok, t0_pos, total_sym_crossed, n_legs);
        return 4;
    }

    // Rotate events so t=0 crossing ('3') is first, preserving forward chronological order over [0, T*)
    string raw_word;
    raw_word.reserve(events.size());
    for (size_t i = 0; i < events.size(); ++i) {
        raw_word.push_back(events[(t0_pos + i) % events.size()].letter);
    }

    // Moeckel-Montgomery cyclic stutter reduction: adjacent pair cancellation (aa -> empty),
    // including cyclic removal of BOTH matching front and back symbols!
    string st_red;
    st_red.reserve(raw_word.size());
    for (char ch : raw_word) {
        if (!st_red.empty() && st_red.back() == ch) st_red.pop_back();
        else st_red.push_back(ch);
    }
    size_t r_lo = 0, r_hi = st_red.size();
    while (r_hi - r_lo >= 2 && st_red[r_lo] == st_red[r_hi - 1]) {
        r_lo++;
        r_hi--;
    }
    string reduced_word = st_red.substr(r_lo, r_hi - r_lo);
    if (reduced_word.empty()) {
        fprintf(stderr, "ERROR: Cyclic-reduced syzygy word is empty!\n");
        return 4;
    }
    string prim = primitive_root(reduced_word);
    string canon = canonical_root(prim);

    printf("  [CERTIFIED] Collision-free over [0, T*]: min r_ij >= %s > 0 (%zu substeps, %d exact sym crossings)\n",
           fmt_lower_f(global_rmin_lo, 8).c_str(), N_sub, total_sym_crossed);
    printf("  [CERTIFIED] Raw syzygy crossings (%zu):     %s\n", raw_word.size(), raw_word.c_str());
    printf("  [CERTIFIED] Cyclic-reduced word (%zu):      %s\n", reduced_word.size(), reduced_word.c_str());
    printf("  [CERTIFIED] Primitive root (%zu):           %s\n", prim.size(), prim.c_str());
    printf("  [CERTIFIED] Canonical primitive root (%zu): %s  (%s)\n",
           canon.size(), canon.c_str(), (canon == "123") ? "root == 123 (Fig-8 topological class)" : "NON-123 ROOT!");
    fflush(stdout);

    // ------------------------------------------------------------------------
    // PHASE 3: RIGOROUS FUNDAMENTAL-LEG 3-JET PROPAGATION & SYMMETRY ASSEMBLY
    //   Exact theorem:
    //     k=3:   P_full = S_3 o H^{-1} o S_3 o H        (2x speedup!)
    //     k=4:   P_full = (S_3 o H^{-1} o S_B o H)^2    (4x speedup!)
    //     k=1,2: P_full = (S_3 o H^{-1} o S_k o H)^3    (6x speedup!)
    //   where H: (Sigma_3, u0*) -> (Sigma_k, u_tau*) is the fundamental-leg map.
    // ------------------------------------------------------------------------
    double jet3_tol = std::ldexp(1.0, -(int)(prec * 2 / 5));
    if (const char* env_t = getenv("KAM_JET3_TOL")) jet3_tol = atof(env_t);
    const char* cache_dir = getenv("KAM_SEG_CACHE");
    printf("\n[Phase 3] Rigorous Fundamental-Leg 6-var 3-Jet Propagation across M = %d segments (tol=%.1e, cache=%s, OpenMP)...\n",
           M, jet3_tol, (cache_dir && cache_dir[0]) ? cache_dir : "DISABLED");
    fflush(stdout);

    // Schedule hardest (smallest alpha[m] / closest-approach) segments first for OpenMP load balance
    vector<int> seg_order(M);
    for (int m = 0; m < M; ++m) seg_order[m] = m;
    std::sort(seg_order.begin(), seg_order.end(), [&](int a, int b) {
        return arf_get_d(arb_midref(alpha[a].v), ARF_RND_NEAR) < arf_get_d(arb_midref(alpha[b].v), ARF_RND_NEAR);
    });

    vector<array<Jet<6,3>, 6>> seg_jets(M);
    bool jets_ok = true;
    bool used_cache = false;
    int seg_done = 0;

    #pragma omp parallel for schedule(dynamic, 1)
    for (int idx_ord = 0; idx_ord < M; ++idx_ord) {
        int m = seg_order[idx_ord];
        Jet<6,3> zin[6], zend[6];
        for (int c = 0; c < 6; ++c) zin[c].set_var(leg0[m][c].v, c);
        Arb dt_m; arb_mul(dt_m.v, alpha[m].v, tau_star.v, prec);

        // Optional lossless bit-exact segment cache: binds solver version, prec, order, M, sym_k,
        // exact IEEE hex jet3_tol, dt_m, AND all 6 node interval coordinates leg0[m][0..5].
        bool loaded = false;
        string cpath, header_sig;
        if (cache_dir && cache_dir[0]) {
            char buf[512], tol_hex[64];
            snprintf(buf, sizeof(buf), "%s/seg_%04d.arb", cache_dir, m);
            snprintf(tol_hex, sizeof(tol_hex), "%a", jet3_tol);
            cpath = buf;
            char* dt_s = arb_dump_str(dt_m.v);
            header_sig = string(SOLVER_VERSION) + " " + std::to_string(prec) + " " + std::to_string(order) + " " +
                         std::to_string(M) + " " + std::to_string(sym_k) + " " + tol_hex + " " + dt_s;
            flint_free(dt_s);
            for (int c = 0; c < 6; ++c) {
                char* zc_s = arb_dump_str(leg0[m][c].v);
                header_sig += " ";
                header_sig += zc_s;
                flint_free(zc_s);
            }
            std::ifstream fin(cpath);
            string line;
            if (fin.is_open() && std::getline(fin, line)) {
                if (!line.empty() && line.back() == '\r') line.pop_back();
                if (header_sig == line) {
                    bool ok_load = true;
                    for (int c = 0; c < 6 && ok_load; ++c) {
                        for (int k = 0; k < Jet<6,3>::N && ok_load; ++k) {
                            if (!std::getline(fin, line)) { ok_load = false; break; }
                            if (!line.empty() && line.back() == '\r') line.pop_back();
                            if (arb_load_str(zend[c].c[k], line.c_str()) != 0) ok_load = false;
                        }
                    }
                    // Verify no unexpected trailing lines
                    if (ok_load && std::getline(fin, line)) ok_load = false;
                    if (ok_load) {
                        loaded = true;
                        #pragma omp atomic write
                        used_cache = true;
                    }
                }
            }
        }

        if (!loaded) {
            if (!integrate_segment_validated<6,3>(zin, dt_m.v, order, 4, zend, prec, jet3_tol)) {
                #pragma omp atomic write
                jets_ok = false;
                continue;
            }
            if (!cpath.empty()) {
                string tpath = cpath + ".tmp";
                if (FILE* f = fopen(tpath.c_str(), "w")) {
                    fprintf(f, "%s\n", header_sig.c_str());
                    for (int c = 0; c < 6; ++c) {
                        for (int k = 0; k < Jet<6,3>::N; ++k) {
                            char* s = arb_dump_str(zend[c].c[k]);
                            fprintf(f, "%s\n", s);
                            flint_free(s);
                        }
                    }
                    fclose(f);
                    rename(tpath.c_str(), cpath.c_str());
                }
            }
        }
        for (int c = 0; c < 6; ++c) seg_jets[m][c] = zend[c];
        int d;
        #pragma omp atomic capture
        d = ++seg_done;
        if (d % 5 == 0 || d == M) {
            #pragma omp critical
            { printf("    Phase 3 progress: %d / %d segments done\n", d, M); fflush(stdout); }
        }
    }
    if (!jets_ok) { fprintf(stderr, "ERROR: 3-jet integration failed!\n"); return 5; }

    double max_seg_j3_rad = 0.0;
    for (int m = 0; m < M; ++m)
        for (int c = 0; c < 6; ++c)
            max_seg_j3_rad = std::max(max_seg_j3_rad, seg_jets[m][c].max_rad());
    printf("  Fundamental-leg segment 3-jets certified! max coeff radius = %.3e\n", max_seg_j3_rad);
    fflush(stdout);

    // Construct exact 4-var 3-jet of energy lift L_0(x) = iota_{E*}(u* + x) - z0*
    Jet<4,3> U[6];
    {
        Jet<4,3> q1, q2, p1, p2, iq1, iq2, q1mq2, iq1mq2, ratio, denom, idenom;
        Jet<4,3> t1, num, p3sq, p3;
        q1.set_var(z0_star[0].v, 0);
        q2.set_var(z0_star[1].v, 1);
        p1.set_var(z0_star[3].v, 2);
        p2.set_var(z0_star[4].v, 3);

        if (!jet_inv(iq1, q1, prec) || !jet_inv(iq2, q2, prec)) { fprintf(stderr, "ERROR: lift inv failed\n"); return 5; }
        jet_sub(q1mq2, q1, q2, prec);
        if (!arb_is_positive(q2.c[0]) || !arb_is_positive(q1mq2.c[0]) || !jet_inv(iq1mq2, q1mq2, prec)) {
            fprintf(stderr, "ERROR: lift q2 / q1-q2 positivity failed\n"); return 5;
        }
        num.set_const(E_star.v);
        jet_sqr(t1, p1, prec); jet_sub(num, num, t1, prec);
        jet_sqr(t1, p2, prec); jet_sub(num, num, t1, prec);
        jet_mul(t1, p1, p2, prec); jet_sub(num, num, t1, prec);
        jet_add(num, num, iq1, prec);
        jet_add(num, num, iq2, prec);
        jet_add(num, num, iq1mq2, prec);

        jet_mul(ratio, q2, iq1, prec);
        jet_sqr(t1, ratio, prec);
        Arb one; arb_one(one.v);
        denom.set_const(one.v);
        jet_sub(denom, denom, ratio, prec);
        jet_add(denom, denom, t1, prec);
        if (!jet_inv(idenom, denom, prec)) { fprintf(stderr, "ERROR: lift denom inv failed\n"); return 5; }
        jet_mul(p3sq, num, idenom, prec);
        if (!jet_sqrt(p3, p3sq, prec)) { fprintf(stderr, "ERROR: lift sqrt failed\n"); return 5; }

        assert(arb_overlaps(p3.c[0], z0_star[5].v));

        U[0] = q1; arb_zero(U[0].c[0]);
        U[1] = q2; arb_zero(U[1].c[0]);
        U[2].zero();
        U[3] = p1; arb_zero(U[3].c[0]);
        U[4] = p2; arb_zero(U[4].c[0]);
        U[5] = p3; arb_zero(U[5].c[0]);
    }

    // Compose U through the M fundamental-leg segment 3-jets on [0, tau*]
    for (int m = 0; m < M; ++m) {
        Jet<4,3> U_next[6];
        compose_jet_6_4(seg_jets[m].data(), U, U_next, prec);
        for (int c = 0; c < 6; ++c) U[c] = U_next[c];
    }

    // Exact 3-jet hitting-time elimination on Poincare section q3 = 0 at t = tau* (endpoint leg0[M])
    Jet<4,3> z_end_leg[6];
    for (int c = 0; c < 6; ++c) {
        z_end_leg[c] = U[c];
        arb_set(z_end_leg[c].c[0], leg0[M][c].v);
    }
    vector<array<Jet<4,3>, 6>> Ft;
    if (!taylor_coeffs_jet<4,3>(z_end_leg, 3, Ft, prec)) {
        fprintf(stderr, "ERROR: Endpoint time-Taylor 3-jet failed!\n");
        return 5;
    }

    const auto& tbl4 = JetTable<4,3>::instance();
    if (arb_contains_zero(Ft[1][2].c[0])) {
        fprintf(stderr, "ERROR: Transversality dq3(z_tau*) != 0 failed!\n");
        return 5;
    }
    Arb inv_dq3;
    arb_inv(inv_dq3.v, Ft[1][2].c[0], prec);
    arb_neg(inv_dq3.v, inv_dq3.v); // -1 / dq3(z_tau*)

    Jet<4,3> dt_jet;
    dt_jet.zero();
    for (int target_deg = 1; target_deg <= 3; ++target_deg) {
        Jet<4,3> dt2, dt3, res, tmp;
        jet_sqr(dt2, dt_jet, prec);
        jet_mul(dt3, dt2, dt_jet, prec);
        res = Ft[0][2];
        arb_zero(res.c[0]); // q3(z_tau*) = 0 identically by Krawczyk Fix(R_k)!
        jet_mul(tmp, Ft[1][2], dt_jet, prec); jet_add(res, res, tmp, prec);
        jet_mul(tmp, Ft[2][2], dt2, prec);    jet_add(res, res, tmp, prec);
        jet_mul(tmp, Ft[3][2], dt3, prec);    jet_add(res, res, tmp, prec);
        for (int k = 0; k < 35; ++k) {
            if (tbl4.deg[k] == target_deg) {
                arb_mul(dt_jet.c[k], res.c[k], inv_dq3.v, prec);
            }
        }
    }

    // Fundamental-leg 4D Poincare map 3-jet Hjet(x) = H(u0* + x) - u_tau*
    Jet<4,3> Hjet[4];
    {
        Jet<4,3> dt2, dt3, tmp;
        jet_sqr(dt2, dt_jet, prec);
        jet_mul(dt3, dt2, dt_jet, prec);
        const int map_idx[4] = {0, 1, 3, 4};
        for (int a = 0; a < 4; ++a) {
            int c = map_idx[a];
            Hjet[a] = Ft[0][c];
            arb_zero(Hjet[a].c[0]);
            jet_mul(tmp, Ft[1][c], dt_jet, prec); jet_add(Hjet[a], Hjet[a], tmp, prec);
            jet_mul(tmp, Ft[2][c], dt2, prec);    jet_add(Hjet[a], Hjet[a], tmp, prec);
            jet_mul(tmp, Ft[3][c], dt3, prec);    jet_add(Hjet[a], Hjet[a], tmp, prec);
        }
    }

    // Exact algebraic symmetry assembly:
    //   M_2tau = S_3 o H^{-1} o S_k o H
    //   k=3:   P = M_2tau
    //   k=1,2: P = (M_2tau)^3
    Jet<4,3> Hinv[4], SkH[4], HinvSkH[4], M2tau[4], Pjet[4];
    if (!invert_jet_4_4(Hjet, Hinv, prec)) {
        fprintf(stderr, "ERROR: Failed to invert fundamental-leg 3-jet H!\n");
        return 5;
    }
    apply_Sk_jet4(Hjet, sym_k, SkH, prec);
    compose_jet_4_4(Hinv, SkH, HinvSkH, prec);
    apply_Sk_jet4(HinvSkH, 3, M2tau, prec);

    if (sym_k == 3) {
        for (int a = 0; a < 4; ++a) Pjet[a] = M2tau[a];
    } else if (sym_k == 4) {
        compose_jet_4_4(M2tau, M2tau, Pjet, prec);
    } else {
        Jet<4,3> M4tau[4];
        compose_jet_4_4(M2tau, M2tau, M4tau, prec);
        compose_jet_4_4(M2tau, M4tau, Pjet, prec);
    }

    double max_P_rad = 0.0;
    for (int a = 0; a < 4; ++a) max_P_rad = std::max(max_P_rad, Pjet[a].max_rad());
    printf("  [CERTIFIED] Full-period 4D Poincare Return Map 3-Jet assembled! max coeff radius = %.3e\n", max_P_rad);
    fflush(stdout);

    // ------------------------------------------------------------------------
    // PHASE 4: LINEAR STABILITY (ELLIPTIC SPECTRUM) & ORDER-4 NONRESONANCE
    // ------------------------------------------------------------------------
    printf("\n[Phase 4] Rigorous Symplecticity, Elliptic Spectrum & Order-4 Nonresonance...\n");
    arb_mat_t Mmat, Jsym, Mt, MtJ, MtJM, symp_diff;
    arb_mat_init(Mmat, 4, 4); arb_mat_init(Jsym, 4, 4); arb_mat_init(Mt, 4, 4);
    arb_mat_init(MtJ, 4, 4);  arb_mat_init(MtJM, 4, 4); arb_mat_init(symp_diff, 4, 4);
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
            arb_set(arb_mat_entry(Mmat, r, c), Pjet[r].c[1 + c]);
    arb_mat_zero(Jsym);
    arb_set_si(arb_mat_entry(Jsym, 0, 2), 1);  arb_set_si(arb_mat_entry(Jsym, 1, 3), 1);
    arb_set_si(arb_mat_entry(Jsym, 2, 0), -1); arb_set_si(arb_mat_entry(Jsym, 3, 1), -1);

    arb_mat_transpose(Mt, Mmat);
    arb_mat_mul(MtJ, Mt, Jsym, prec);
    arb_mat_mul(MtJM, MtJ, Mmat, prec);
    arb_mat_sub(symp_diff, MtJM, Jsym, prec);

    bool symp_ok = true;
    double max_symp_mag = 0.0;
    for (int r = 0; r < 4; ++r) {
        for (int c = 0; c < 4; ++c) {
            if (!arb_contains_zero(arb_mat_entry(symp_diff, r, c))) symp_ok = false;
            mag_t mg; mag_init(mg);
            arb_get_mag(mg, arb_mat_entry(symp_diff, r, c));
            max_symp_mag = std::max(max_symp_mag, mag_get_d(mg));
            mag_clear(mg);
        }
    }
    printf("  Symplecticity check: 0 in (M^T J M - J) ? %s (max |entry| <= %s)\n",
           symp_ok ? "YES" : "NO", fmt_upper_e(max_symp_mag, 3).c_str());
    if (!symp_ok) { fprintf(stderr, "ERROR: Symplecticity check FAILED!\n"); return 6; }

    // Broucke stability indices mu1, mu2
    arb_mat_t M2; arb_mat_init(M2, 4, 4);
    arb_mat_mul(M2, Mmat, Mmat, prec);
    Arb tr1, tr2, s_inv, disc, sq_disc, mu1, mu2, two, neg_two, half, pi_arb;
    arb_mat_trace(tr1.v, Mmat, prec);
    arb_mat_trace(tr2.v, M2, prec);
    arb_sqr(s_inv.v, tr1.v, prec); arb_sub(s_inv.v, s_inv.v, tr2.v, prec); arb_mul_2exp_si(s_inv.v, s_inv.v, -1);
    arb_sub_ui(disc.v, s_inv.v, 2, prec); arb_mul_2exp_si(disc.v, disc.v, 2);
    Arb tr1sq; arb_sqr(tr1sq.v, tr1.v, prec);
    arb_sub(disc.v, tr1sq.v, disc.v, prec);
    if (!arb_is_positive(disc.v)) { fprintf(stderr, "ERROR: Discriminant not strictly positive!\n"); return 6; }
    arb_sqrt(sq_disc.v, disc.v, prec);
    arb_sub(mu1.v, tr1.v, sq_disc.v, prec); arb_mul_2exp_si(mu1.v, mu1.v, -1);
    arb_add(mu2.v, tr1.v, sq_disc.v, prec); arb_mul_2exp_si(mu2.v, mu2.v, -1);

    arb_set_si(two.v, 2); arb_set_si(neg_two.v, -2);
    arb_set_si(half.v, 1); arb_mul_2exp_si(half.v, half.v, -1);
    arb_const_pi(pi_arb.v, prec);

    if (!(arb_gt(mu1.v, neg_two.v) && arb_lt(mu1.v, two.v) &&
          arb_gt(mu2.v, neg_two.v) && arb_lt(mu2.v, two.v) &&
          arb_lt(mu1.v, mu2.v))) {
        fprintf(stderr, "ERROR: Elliptic stability / distinctness FAILED!\n");
        return 6;
    }

    Arb w1, w2, nu1, nu2, c1, c2, s1, s2, twopi;
    arb_mul_2exp_si(twopi.v, pi_arb.v, 1);
    arb_mul(c1.v, mu1.v, half.v, prec); arb_acos(w1.v, c1.v, prec); arb_div(nu1.v, w1.v, twopi.v, prec);
    arb_mul(c2.v, mu2.v, half.v, prec); arb_acos(w2.v, c2.v, prec); arb_div(nu2.v, w2.v, twopi.v, prec);
    arb_sin(s1.v, w1.v, prec); arb_sin(s2.v, w2.v, prec);

    printf("  [CERTIFIED] Strictly elliptic & distinct: -2 < mu1 < mu2 < 2\n");
    print_arb_line("mu1", mu1.v, 24);
    print_arb_line("mu2", mu2.v, 24);
    print_arb_line("nu1 = omega1/(2pi)", nu1.v, 24);
    print_arb_line("nu2 = omega2/(2pi)", nu2.v, 24);

    // Order-4 nonresonance: check lambda1^k1 * lambda2^k2 != 1 for 1 <= |k1|+|k2| <= 4
    Acb lam[4];
    arb_set(acb_realref(lam[0].v), c1.v); arb_set(acb_imagref(lam[0].v), s1.v);
    arb_set(acb_realref(lam[1].v), c2.v); arb_set(acb_imagref(lam[1].v), s2.v);
    acb_conj(lam[2].v, lam[0].v);
    acb_conj(lam[3].v, lam[1].v);

    double min_res_dist = 1e9;
    int worst_k1 = 0, worst_k2 = 0;
    for (int k1 = -4; k1 <= 4; ++k1) {
        for (int k2 = -4; k2 <= 4; ++k2) {
            int ord = abs(k1) + abs(k2);
            if (ord < 1 || ord > 4) continue;
            // Compute lam1^k1 * lam2^k2 - 1
            Acb p1, p2, prod, diff;
            if (k1 >= 0) acb_pow_ui(p1.v, lam[0].v, k1, prec);
            else         acb_pow_ui(p1.v, lam[2].v, -k1, prec);
            if (k2 >= 0) acb_pow_ui(p2.v, lam[1].v, k2, prec);
            else         acb_pow_ui(p2.v, lam[3].v, -k2, prec);
            acb_mul(prod.v, p1.v, p2.v, prec);
            acb_sub_ui(diff.v, prod.v, 1, prec);
            if (acb_contains_zero(diff.v)) {
                fprintf(stderr, "ERROR: Order-4 resonance hit at (k1,k2)=(%d,%d)!\n", k1, k2);
                return 6;
            }
            Arb absd; acb_abs(absd.v, diff.v, prec);
            arf_t lo; arf_init(lo); arb_get_lbound_arf(lo, absd.v, 53);
            double dlo = arf_get_d(lo, ARF_RND_FLOOR);
            arf_clear(lo);
            if (dlo < min_res_dist) { min_res_dist = dlo; worst_k1 = k1; worst_k2 = k2; }
        }
    }
    printf("  [CERTIFIED] Order-4 nonresonance holds! min |lam1^k1*lam2^k2 - 1| >= %s at (%d,%d)\n",
           fmt_lower_e(min_res_dist, 6).c_str(), worst_k1, worst_k2);
    fflush(stdout);

    // ------------------------------------------------------------------------
    // PHASE 5: CERTIFIED SYMPLECTIC DIAGONALIZATION & BIRKHOFF NORMAL FORM TWIST
    // ------------------------------------------------------------------------
    printf("\n[Phase 5] Rigorous Symplectic Diagonalization & Degree-3 Birkhoff Normal Form...\n");

    // Helper: rigorously enclose eigenvector v of M for simple eigenvalue lam_val
    // by trying (dropped_row p, fixed_col r) pairs for the 3x3 linear system A*w = -b.
    auto certify_eigenvector = [&](const acb_t lam_val, Acb v_out[4]) -> bool {
        acb_mat_t A3, b3, w3;
        acb_mat_init(A3, 3, 3); acb_mat_init(b3, 3, 1); acb_mat_init(w3, 3, 1);
        double best_rad = 1e300;
        bool found = false;
        Acb best_v[4];

        for (int p = 0; p < 4; ++p) {
            for (int r = 0; r < 4; ++r) {
                int rr = 0;
                for (int i = 0; i < 4; ++i) {
                    if (i == p) continue;
                    int cc = 0;
                    for (int j = 0; j < 4; ++j) {
                        Acb entry;
                        acb_set_arb(entry.v, arb_mat_entry(Mmat, i, j));
                        if (i == j) acb_sub(entry.v, entry.v, lam_val, prec);
                        if (j == r) {
                            acb_neg(acb_mat_entry(b3, rr, 0), entry.v);
                        } else {
                            acb_set(acb_mat_entry(A3, rr, cc), entry.v);
                            cc++;
                        }
                    }
                    rr++;
                }
                if (acb_mat_solve(w3, A3, b3, prec)) {
                    Acb cand[4];
                    int cc = 0;
                    double maxr = 0.0;
                    for (int j = 0; j < 4; ++j) {
                        if (j == r) acb_one(cand[j].v);
                        else { acb_set(cand[j].v, acb_mat_entry(w3, cc, 0)); cc++; }
                        maxr = std::max(maxr, mag_get_d(arb_radref(acb_realref(cand[j].v))));
                        maxr = std::max(maxr, mag_get_d(arb_radref(acb_imagref(cand[j].v))));
                    }
                    // Verify residual on dropped row p contains 0!
                    Acb res; acb_zero(res.v);
                    for (int j = 0; j < 4; ++j) {
                        Acb entry;
                        acb_set_arb(entry.v, arb_mat_entry(Mmat, p, j));
                        if (p == j) acb_sub(entry.v, entry.v, lam_val, prec);
                        acb_addmul(res.v, entry.v, cand[j].v, prec);
                    }
                    if (acb_contains_zero(res.v) && maxr < best_rad) {
                        best_rad = maxr;
                        found = true;
                        for (int j = 0; j < 4; ++j) acb_set(best_v[j].v, cand[j].v);
                    }
                }
            }
        }
        acb_mat_clear(A3); acb_mat_clear(b3); acb_mat_clear(w3);
        if (!found) return false;
        for (int j = 0; j < 4; ++j) acb_set(v_out[j].v, best_v[j].v);
        return true;
    };

    Acb v_eig[2][4];
    for (int j = 0; j < 2; ++j) {
        if (!certify_eigenvector(lam[j].v, v_eig[j])) {
            fprintf(stderr, "ERROR: Failed to certify eigenvector %d!\n", j);
            return 7;
        }
        // Compute Krein pairing: val = v^T J conj(v) = v0*conj(v2) + v1*conj(v3) - v2*conj(v0) - v3*conj(v1)
        // Since val is purely imaginary, sigma = -i * val = Im(val) is strictly real!
        Acb val, tmp, cj;
        acb_zero(val.v);
        acb_conj(cj.v, v_eig[j][2].v); acb_addmul(val.v, v_eig[j][0].v, cj.v, prec);
        acb_conj(cj.v, v_eig[j][3].v); acb_addmul(val.v, v_eig[j][1].v, cj.v, prec);
        acb_conj(cj.v, v_eig[j][0].v); acb_submul(val.v, v_eig[j][2].v, cj.v, prec);
        acb_conj(cj.v, v_eig[j][1].v); acb_submul(val.v, v_eig[j][3].v, cj.v, prec);

        if (!arb_contains_zero(acb_realref(val.v)) || arb_contains_zero(acb_imagref(val.v))) {
            fprintf(stderr, "ERROR: Symplectic pairing v_j^T J conj(v_j) invalid!\n");
            return 7;
        }
        Arb sigma, inv_sq;
        arb_set(sigma.v, acb_imagref(val.v));
        if (arb_is_negative(sigma.v)) {
            // Flip to conjugate eigenvector & conjugate eigenvalue so v_j^T J conj(v_j) = +i!
            arb_neg(sigma.v, sigma.v);
            for (int r = 0; r < 4; ++r) acb_conj(v_eig[j][r].v, v_eig[j][r].v);
            acb_conj(lam[j].v, lam[j].v);
            acb_conj(lam[j + 2].v, lam[j].v);
        }
        // Normalize so v_j^T J conj(v_j) = +i (matches Kapela-Simo convention up to exact factor 2:
        // let's check both! With v_j^T J conj(v_j) = +i: z = (q + i*p)/sqrt(2), |z|^2 = (q^2+p^2)/2 = I (action!).
        // In Kapela-Simo eq (8)-(9): check whether z = (q+ip)/sqrt(2) or q+ip on Figure-8!)
        arb_rsqrt(inv_sq.v, sigma.v, prec);
        for (int r = 0; r < 4; ++r) acb_mul_arb(v_eig[j][r].v, v_eig[j][r].v, inv_sq.v, prec);
    }

    // Build C = [v1, v2, conj(v1), conj(v2)] and Cinv = C^{-1}
    acb_mat_t Cmat, Cinv, Jc, Ct, CtJ, CtJC;
    acb_mat_init(Cmat, 4, 4); acb_mat_init(Cinv, 4, 4); acb_mat_init(Jc, 4, 4);
    acb_mat_init(Ct, 4, 4);   acb_mat_init(CtJ, 4, 4);  acb_mat_init(CtJC, 4, 4);
    for (int r = 0; r < 4; ++r) {
        acb_set(acb_mat_entry(Cmat, r, 0), v_eig[0][r].v);
        acb_set(acb_mat_entry(Cmat, r, 1), v_eig[1][r].v);
        acb_conj(acb_mat_entry(Cmat, r, 2), v_eig[0][r].v);
        acb_conj(acb_mat_entry(Cmat, r, 3), v_eig[1][r].v);
    }
    acb_mat_zero(Jc);
    acb_set_si(acb_mat_entry(Jc, 0, 2), 1);  acb_set_si(acb_mat_entry(Jc, 1, 3), 1);
    acb_set_si(acb_mat_entry(Jc, 2, 0), -1); acb_set_si(acb_mat_entry(Jc, 3, 1), -1);

    // Verify C^T J C == i * J
    acb_mat_transpose(Ct, Cmat);
    acb_mat_mul(CtJ, Ct, Jc, prec);
    acb_mat_mul(CtJC, CtJ, Cmat, prec);
    bool c_symp_ok = true;
    for (int r = 0; r < 4; ++r) {
        for (int c = 0; c < 4; ++c) {
            Acb expected;
            acb_mul_onei(expected.v, acb_mat_entry(Jc, r, c));
            acb_sub(expected.v, acb_mat_entry(CtJC, r, c), expected.v, prec);
            if (!acb_contains_zero(expected.v)) c_symp_ok = false;
        }
    }
    printf("  Symplectic diagonalization check: C^T J C == i*J ? %s\n", c_symp_ok ? "YES" : "NO");
    if (!c_symp_ok) { fprintf(stderr, "ERROR: C^T J C == i*J check FAILED!\n"); return 7; }

    if (!acb_mat_inv(Cinv, Cmat, prec)) {
        fprintf(stderr, "ERROR: Failed to invert C!\n");
        return 7;
    }

    // Conjugate 3-jet: F(zeta) = C^{-1} * P(C * zeta)
    // First compute x_a(zeta) = sum_b C_{ab} zeta_b as linear AcbJet43
    AcbJet43 x_of_z[4];
    for (int a = 0; a < 4; ++a) {
        x_of_z[a].zero();
        for (int b = 0; b < 4; ++b) acb_set(x_of_z[a].c[1 + b], acb_mat_entry(Cmat, a, b));
    }
    // Precompute all 34 non-constant monomials x(zeta)^alpha
    vector<AcbJet43> xmono(35);
    for (int i = 0; i < 4; ++i) xmono[1 + i] = x_of_z[i];
    int xm2[4][4];
    int midx = 5;
    for (int i = 0; i < 4; ++i)
        for (int j = i; j < 4; ++j) {
            xm2[i][j] = midx;
            acb_jet_mul(xmono[midx], x_of_z[i], x_of_z[j], prec);
            midx++;
        }
    for (int i = 0; i < 4; ++i)
        for (int j = i; j < 4; ++j)
            for (int l = j; l < 4; ++l) {
                acb_jet_mul(xmono[midx], xmono[xm2[i][j]], x_of_z[l], prec);
                midx++;
            }
    assert(midx == 35);

    AcbJet43 P_of_Cz[4], Fjet[4];
    for (int a = 0; a < 4; ++a) {
        P_of_Cz[a].zero();
        for (int k = 1; k < 35; ++k) {
            for (int m = 1; m < 35; ++m) {
                Acb prod;
                acb_mul_arb(prod.v, xmono[k].c[m], Pjet[a].c[k], prec);
                acb_add(P_of_Cz[a].c[m], P_of_Cz[a].c[m], prod.v, prec);
            }
        }
    }
    for (int j = 0; j < 4; ++j) {
        Fjet[j].zero();
        for (int a = 0; a < 4; ++a) {
            for (int m = 1; m < 35; ++m) {
                acb_addmul(Fjet[j].c[m], acb_mat_entry(Cinv, j, a), P_of_Cz[a].c[m], prec);
            }
        }
    }

    // Sanity check linear part of Fjet is diag(lam[0], lam[1], lam[2], lam[3])
    bool diag_ok = true;
    for (int r = 0; r < 4; ++r) {
        for (int c = 0; c < 4; ++c) {
            Acb diff;
            acb_set(diff.v, Fjet[r].c[1 + c]);
            if (r == c) acb_sub(diff.v, diff.v, lam[r].v, prec);
            if (!acb_contains_zero(diff.v)) diag_ok = false;
        }
    }
    printf("  Diagonalization check: D F(0) == diag(lam) ? %s\n", diag_ok ? "YES" : "NO");
    if (!diag_ok) { fprintf(stderr, "ERROR: Diagonalization check FAILED!\n"); return 7; }

    // Solve homological equation at degree 2: Phi2_{j, alpha} = F2_{j, alpha} / (lam^alpha - lam_j)
    AcbJet43 Phi2[4];
    for (int j = 0; j < 4; ++j) {
        Phi2[j].zero();
        for (int k = 0; k < 35; ++k) {
            if (tbl4.deg[k] != 2) continue;
            Acb lam_a; acb_one(lam_a.v);
            for (int v = 0; v < 4; ++v)
                for (int e = 0; e < tbl4.exp[k][v]; ++e)
                    acb_mul(lam_a.v, lam_a.v, lam[v].v, prec);
            Acb denom; acb_sub(denom.v, lam_a.v, lam[j].v, prec);
            if (acb_contains_zero(denom.v)) {
                fprintf(stderr, "ERROR: Degree-2 homological denominator contains zero!\n");
                return 7;
            }
            acb_div(Phi2[j].c[k], Fjet[j].c[k], denom.v, prec);
        }
    }

    // Compute G3_rhs = F3 + DF2 * Phi2 (only need degree 3 terms, in components j = 0, 1!)
    // For each component j in {0, 1} and variable r in {0..3}:
    //   (dF2_j / dz_r) is a homogeneous degree-1 polynomial; multiply by Phi2[r] (degree 2)!
    AcbJet43 G3[2];
    for (int j = 0; j < 2; ++j) {
        G3[j].zero();
        for (int k = 0; k < 35; ++k) if (tbl4.deg[k] == 3) acb_set(G3[j].c[k], Fjet[j].c[k]);
        for (int r = 0; r < 4; ++r) {
            AcbJet43 dF2_dr; dF2_dr.zero();
            for (int k = 0; k < 35; ++k) {
                if (tbl4.deg[k] != 2 || tbl4.exp[k][r] == 0) continue;
                int e_new[4];
                for (int v = 0; v < 4; ++v) e_new[v] = tbl4.exp[k][v];
                e_new[r]--;
                int target = tbl4.index_of(e_new);
                Acb term; acb_mul_si(term.v, Fjet[j].c[k], tbl4.exp[k][r], prec);
                acb_add(dF2_dr.c[target], dF2_dr.c[target], term.v, prec);
            }
            AcbJet43 prod;
            acb_jet_mul(prod, dF2_dr, Phi2[r], prec);
            for (int k = 0; k < 35; ++k) if (tbl4.deg[k] == 3) acb_add(G3[j].c[k], G3[j].c[k], prod.c[k], prec);
        }
    }

    // Extract resonant cubic coefficients c_{jl}:
    //   c11: j=0, z1^2 * z3  -> exp = (2,0,1,0)
    //   c12: j=0, z1*z2*z4   -> exp = (1,1,0,1)
    //   c21: j=1, z1*z2*z3   -> exp = (1,1,1,0)
    //   c22: j=1, z2^2 * z4  -> exp = (0,2,0,1)
    const int e11[4] = {2,0,1,0}, e12[4] = {1,1,0,1}, e21[4] = {1,1,1,0}, e22[4] = {0,2,0,1};
    Acb c_bnf[2][2], d_bnf[2][2], b_bnf[2][2];
    acb_set(c_bnf[0][0].v, G3[0].c[tbl4.index_of(e11)]);
    acb_set(c_bnf[0][1].v, G3[0].c[tbl4.index_of(e12)]);
    acb_set(c_bnf[1][0].v, G3[1].c[tbl4.index_of(e21)]);
    acb_set(c_bnf[1][1].v, G3[1].c[tbl4.index_of(e22)]);

    // Action-angle phase shift:
    //   z_j -> z_j * exp(i * (omega_j + b_{j1}|z_1|^2 + b_{j2}|z_2|^2))
    //   where b_{jl} = c_{jl} / (i * lambda_j) is REAL, and
    //   d_{jl} = b_{jl} / (2*pi) = c_{jl} / (2*pi*i*lambda_j) (Kapela-Simo cycles/action).
    // Note: in z_j = (q_j + i p_j)/sqrt(2), |z_j|^2 = I_j is the exact symplectic action!
    Acb two_pi_i; arb_zero(acb_realref(two_pi_i.v)); arb_set(acb_imagref(two_pi_i.v), twopi.v);
    bool bnf_symp_ok = true;
    for (int j = 0; j < 2; ++j) {
        for (int l = 0; l < 2; ++l) {
            Acb denom;
            acb_mul_onei(denom.v, lam[j].v);
            acb_div(b_bnf[j][l].v, c_bnf[j][l].v, denom.v, prec); // radians / action
            acb_mul(denom.v, two_pi_i.v, lam[j].v, prec);
            acb_div(d_bnf[j][l].v, c_bnf[j][l].v, denom.v, prec); // cycles / action
            if (!arb_contains_zero(acb_imagref(d_bnf[j][l].v))) bnf_symp_ok = false;
        }
    }
    Acb sym_check;
    acb_sub(sym_check.v, d_bnf[0][1].v, d_bnf[1][0].v, prec);
    if (!acb_contains_zero(sym_check.v)) bnf_symp_ok = false;

    // Twist determinant det(Re(b)) and det(Re(d))
    Arb det_b, det_d, t1, t2;
    arb_mul(t1.v, acb_realref(b_bnf[0][0].v), acb_realref(b_bnf[1][1].v), prec);
    arb_mul(t2.v, acb_realref(b_bnf[0][1].v), acb_realref(b_bnf[1][0].v), prec);
    arb_sub(det_b.v, t1.v, t2.v, prec);

    arb_mul(t1.v, acb_realref(d_bnf[0][0].v), acb_realref(d_bnf[1][1].v), prec);
    arb_mul(t2.v, acb_realref(d_bnf[0][1].v), acb_realref(d_bnf[1][0].v), prec);
    arb_sub(det_d.v, t1.v, t2.v, prec);

    print_acb_line("lam1 (Krein +)", lam[0].v, 22);
    print_acb_line("lam2 (Krein +)", lam[1].v, 22);
    print_acb_line("c11", c_bnf[0][0].v, 18);
    print_acb_line("c12", c_bnf[0][1].v, 18);
    print_acb_line("c21", c_bnf[1][0].v, 18);
    print_acb_line("c22", c_bnf[1][1].v, 18);
    print_acb_line("d11 = c11/(2pi i lam1)", d_bnf[0][0].v, 18);
    print_acb_line("d12 = c12/(2pi i lam1)", d_bnf[0][1].v, 18);
    print_acb_line("d21 = c21/(2pi i lam2)", d_bnf[1][0].v, 18);
    print_acb_line("d22 = c22/(2pi i lam2)", d_bnf[1][1].v, 18);
    print_acb_line("d12 - d21 (must hit 0)", sym_check.v, 14);
    print_arb_line("det(Re(d)) [cycles]", det_d.v, 20);
    print_arb_line("det(Re(b)) [radians]", det_b.v, 20);

    // Scale-invariant period T_si* = T* * |E*|^{3/2}
    Arb absE, sqE, T_si;
    arb_neg(absE.v, E_star.v);
    arb_sqrt(sqE.v, absE.v, prec);
    arb_mul(T_si.v, T_star.v, absE.v, prec);
    arb_mul(T_si.v, T_si.v, sqE.v, prec);
    print_arb_line("T*|E|^(3/2) [scale-inv]", T_si.v, 24);

    bool twist_nonzero = !arb_contains_zero(det_d.v);
    auto t_end = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t_end - t_start).count();

    printf("\n============================================================================\n");
    printf("VERDICT FOR %s (elapsed: %.2f s, cache: %s)\n", orb_name.c_str(), elapsed, used_cache ? "USED" : "DISABLED");
    printf("  1. Existence & R_%d Symmetry:  %s\n", sym_k, (kraw_ok && contract_ok) ? "CERTIFIED" : "FAILED");
    printf("  2. Collision-Free & Topology: %s (canonical root = %s, len %zu)\n", "CERTIFIED", canon.c_str(), canon.size());
    printf("  3. Elliptic & Distinct:       CERTIFIED (-2 < mu1 < mu2 < 2)\n");
    printf("  4. Order-4 Nonresonance:      CERTIFIED (margin >= %s)\n", fmt_lower_e(min_res_dist, 6).c_str());
    printf("  5. BNF Symplecticity Check:   %s (Im(d_jl) ni 0, d12 - d21 ni 0)\n", bnf_symp_ok ? "CERTIFIED" : "FAILED");
    printf("  6. KAM Twist Non-Degeneracy:  %s (0 not in det(D))\n", twist_nonzero ? "CERTIFIED" : "FAILED");
    printf("  >>> OVERALL KAM STABILITY:    %s <<<\n",
           (kraw_ok && contract_ok && bnf_symp_ok && twist_nonzero) ? "PROVED RIGOROUSLY!" : "INCOMPLETE / FAILED");
    printf("============================================================================\n");

    if (!json_path.empty()) {
        FILE* fp = fopen(json_path.c_str(), "w");
        if (fp) {
            int reported_k = (sym_k == 4) ? 3 : sym_k;
            Arb tau_reported;
            if (sym_k == 4) arb_mul_2exp_si(tau_reported.v, tau_star.v, 1);
            else arb_set(tau_reported.v, tau_star.v);
            fprintf(fp, "{\n");
            fprintf(fp, "  \"orbit\": \"%s\",\n", orb_name.c_str());
            fprintf(fp, "  \"solver_version\": \"%s\",\n", SOLVER_VERSION);
            fprintf(fp, "  \"used_segment_cache\": %s,\n", used_cache ? "true" : "false");
            fprintf(fp, "  \"symmetry_k\": %d,\n", reported_k);
            fprintf(fp, "  \"quarter_period_brake_symmetry\": %s,\n", (sym_k == 4) ? "true" : "false");
            fprintf(fp, "  \"is_exact_choreography\": %s,\n", (reported_k == 1 || reported_k == 2) ? "true" : "false");
            fprintf(fp, "  \"precision_bits\": %ld,\n", prec);
            fprintf(fp, "  \"taylor_order\": %d,\n", order);
            fprintf(fp, "  \"segments_fundamental_leg\": %d,\n", M);
            fprintf(fp, "  \"elapsed_seconds\": %.3f,\n", elapsed);
            fprintf(fp, "  \"proved_kam_stable\": %s,\n", (kraw_ok && contract_ok && bnf_symp_ok && twist_nonzero) ? "true" : "false");
            fprintf(fp, "  \"existence_and_symmetry\": {\n");
            fprintf(fp, "    \"krawczyk_box_radius\": %s,\n", fmt_upper_e(kraw_rad, 6).c_str());
            fprintf(fp, "    \"contraction_norm_upper\": %s,\n", fmt_upper_e(contract_norm, 6).c_str());
            fprintf(fp, "    \"inclusion_ratio_upper\": %s,\n", fmt_upper_e(max_kraw_ratio, 6).c_str());
            fprintf(fp, "    \"vx\": \"%s\",\n", arb_to_str(vx_star.v, 45).c_str());
            fprintf(fp, "    \"vy\": \"%s\",\n", arb_to_str(vy_star.v, 45).c_str());
            fprintf(fp, "    \"tau\": \"%s\",\n", arb_to_str(tau_reported.v, 45).c_str());
            fprintf(fp, "    \"T\": \"%s\",\n", arb_to_str(T_star.v, 45).c_str());
            fprintf(fp, "    \"E\": \"%s\",\n", arb_to_str(E_star.v, 45).c_str());
            fprintf(fp, "    \"T_scale_invariant\": \"%s\"\n", arb_to_str(T_si.v, 35).c_str());
            fprintf(fp, "  },\n");
            fprintf(fp, "  \"topology\": {\n");
            fprintf(fp, "    \"rmin_lower_bound\": %s,\n", fmt_lower_f(global_rmin_lo, 10).c_str());
            fprintf(fp, "    \"raw_word\": \"%s\",\n", raw_word.c_str());
            fprintf(fp, "    \"reduced_word\": \"%s\",\n", reduced_word.c_str());
            fprintf(fp, "    \"primitive_root\": \"%s\",\n", prim.c_str());
            fprintf(fp, "    \"canonical_primitive_root\": \"%s\",\n", canon.c_str());
            fprintf(fp, "    \"canonical_root_length\": %zu,\n", canon.size());
            fprintf(fp, "    \"is_non_123\": %s\n", (canon != "123") ? "true" : "false");
            fprintf(fp, "  },\n");
            fprintf(fp, "  \"linear_stability\": {\n");
            fprintf(fp, "    \"symplecticity_max_err\": %s,\n", fmt_upper_e(max_symp_mag, 6).c_str());
            fprintf(fp, "    \"mu1\": \"%s\",\n", arb_to_str(mu1.v, 30).c_str());
            fprintf(fp, "    \"mu2\": \"%s\",\n", arb_to_str(mu2.v, 30).c_str());
            fprintf(fp, "    \"nu1\": \"%s\",\n", arb_to_str(nu1.v, 30).c_str());
            fprintf(fp, "    \"nu2\": \"%s\",\n", arb_to_str(nu2.v, 30).c_str());
            fprintf(fp, "    \"order4_nonresonance_margin_lower\": %s,\n", fmt_lower_e(min_res_dist, 10).c_str());
            fprintf(fp, "    \"worst_resonance_vector\": [%d, %d]\n", worst_k1, worst_k2);
            fprintf(fp, "  },\n");
            fprintf(fp, "  \"birkhoff_normal_form\": {\n");
            fprintf(fp, "    \"bnf_symplecticity_certified\": %s,\n", bnf_symp_ok ? "true" : "false");
            fprintf(fp, "    \"d11_re\": \"%s\",\n", arb_to_str(acb_realref(d_bnf[0][0].v), 25).c_str());
            fprintf(fp, "    \"d11_im\": \"%s\",\n", arb_to_str(acb_imagref(d_bnf[0][0].v), 15).c_str());
            fprintf(fp, "    \"d12_re\": \"%s\",\n", arb_to_str(acb_realref(d_bnf[0][1].v), 25).c_str());
            fprintf(fp, "    \"d12_im\": \"%s\",\n", arb_to_str(acb_imagref(d_bnf[0][1].v), 15).c_str());
            fprintf(fp, "    \"d21_re\": \"%s\",\n", arb_to_str(acb_realref(d_bnf[1][0].v), 25).c_str());
            fprintf(fp, "    \"d21_im\": \"%s\",\n", arb_to_str(acb_imagref(d_bnf[1][0].v), 15).c_str());
            fprintf(fp, "    \"d22_re\": \"%s\",\n", arb_to_str(acb_realref(d_bnf[1][1].v), 25).c_str());
            fprintf(fp, "    \"d22_im\": \"%s\",\n", arb_to_str(acb_imagref(d_bnf[1][1].v), 15).c_str());
            fprintf(fp, "    \"d12_minus_d21_re\": \"%s\",\n", arb_to_str(acb_realref(sym_check.v), 15).c_str());
            fprintf(fp, "    \"det_D_cycles\": \"%s\",\n", arb_to_str(det_d.v, 25).c_str());
            fprintf(fp, "    \"det_B_radians\": \"%s\",\n", arb_to_str(det_b.v, 25).c_str());
            fprintf(fp, "    \"twist_nonzero_certified\": %s\n", twist_nonzero ? "true" : "false");
            fprintf(fp, "  }\n");
            fprintf(fp, "}\n");
            fclose(fp);
            printf("  Certificate saved to: %s\n", json_path.c_str());
        }
    }

    // Cleanup matrices
    arb_mat_clear(Jmat); arb_mat_clear(Fvec); arb_mat_clear(Dvec); arb_mat_clear(Ymat);
    arb_mat_clear(f0); arb_mat_clear(Yf0); arb_mat_clear(dB);
    arb_mat_clear(DFB); arb_mat_clear(IminusYDF); arb_mat_clear(K_delta);
    arb_mat_clear(Mmat); arb_mat_clear(Jsym); arb_mat_clear(Mt);
    arb_mat_clear(MtJ); arb_mat_clear(MtJM); arb_mat_clear(symp_diff); arb_mat_clear(M2);
    acb_mat_clear(Cmat); acb_mat_clear(Cinv); acb_mat_clear(Jc);
    acb_mat_clear(Ct); acb_mat_clear(CtJ); acb_mat_clear(CtJC);

    return (kraw_ok && bnf_symp_ok && twist_nonzero) ? 0 : 8;
}
