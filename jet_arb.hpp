// Rigorous FLINT/Arb truncated polynomial (1-jet and 3-jet) algebra
// and validated Taylor-series ODE integrator for the reduced 3-DOF
// equal-mass zero-angular-momentum planar three-body Hamiltonian.

#pragma once
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/arb_mat.h>
#include <flint/acb_mat.h>
#include <vector>
#include <array>
#include <utility>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cassert>

// Helper RAII wrapper for arb_t
struct Arb {
    arb_t v;
    Arb() { arb_init(v); }
    ~Arb() { arb_clear(v); }
    Arb(const Arb& o) { arb_init(v); arb_set(v, o.v); }
    Arb& operator=(const Arb& o) { if (this != &o) arb_set(v, o.v); return *this; }
    Arb(Arb&& o) noexcept { arb_init(v); arb_swap(v, o.v); }
    Arb& operator=(Arb&& o) noexcept { if (this != &o) arb_swap(v, o.v); return *this; }
};

struct Acb {
    acb_t v;
    Acb() { acb_init(v); }
    ~Acb() { acb_clear(v); }
    Acb(const Acb& o) { acb_init(v); acb_set(v, o.v); }
    Acb& operator=(const Acb& o) { if (this != &o) acb_set(v, o.v); return *this; }
};

// Monomial table for NVAR variables up to degree MAXDEG (MAXDEG in {0, 1, 3})
template<int NVAR, int MAXDEG>
struct JetTable {
    static constexpr int NTERMS =
        (MAXDEG == 0) ? 1 :
        (MAXDEG == 1) ? (1 + NVAR) :
        (NVAR == 4 && MAXDEG == 3) ? 35 :
        (NVAR == 6 && MAXDEG == 3) ? 84 : 1;

    int deg[NTERMS];
    int exp[NTERMS][NVAR];
    std::vector<std::pair<int,int>> mul_pairs[NTERMS];
    // For squaring: diagonal (a==b) and strictly lower (a<b)
    std::vector<int> sqr_diag[NTERMS];
    std::vector<std::pair<int,int>> sqr_off[NTERMS];

    JetTable() {
        int idx = 0;
        // degree 0
        deg[idx] = 0;
        for (int v = 0; v < NVAR; ++v) exp[idx][v] = 0;
        idx++;
        // degree 1
        if constexpr (MAXDEG >= 1) {
            for (int i = 0; i < NVAR; ++i) {
                deg[idx] = 1;
                for (int v = 0; v < NVAR; ++v) exp[idx][v] = 0;
                exp[idx][i] = 1;
                idx++;
            }
        }
        // degree 2
        if constexpr (MAXDEG >= 2) {
            for (int i = 0; i < NVAR; ++i) {
                for (int j = i; j < NVAR; ++j) {
                    deg[idx] = 2;
                    for (int v = 0; v < NVAR; ++v) exp[idx][v] = 0;
                    exp[idx][i]++; exp[idx][j]++;
                    idx++;
                }
            }
        }
        // degree 3
        if constexpr (MAXDEG >= 3) {
            for (int i = 0; i < NVAR; ++i) {
                for (int j = i; j < NVAR; ++j) {
                    for (int k = j; k < NVAR; ++k) {
                        deg[idx] = 3;
                        for (int v = 0; v < NVAR; ++v) exp[idx][v] = 0;
                        exp[idx][i]++; exp[idx][j]++; exp[idx][k]++;
                        idx++;
                    }
                }
            }
        }
        assert(idx == NTERMS);

        // Build multiplication tables
        auto find_idx = [&](const int e[NVAR]) -> int {
            for (int k = 0; k < NTERMS; ++k) {
                bool eq = true;
                for (int v = 0; v < NVAR; ++v) if (exp[k][v] != e[v]) { eq = false; break; }
                if (eq) return k;
            }
            return -1;
        };
        for (int a = 0; a < NTERMS; ++a) {
            for (int b = 0; b < NTERMS; ++b) {
                if (deg[a] + deg[b] > MAXDEG) continue;
                int e[NVAR];
                for (int v = 0; v < NVAR; ++v) e[v] = exp[a][v] + exp[b][v];
                int k = find_idx(e);
                assert(k >= 0);
                mul_pairs[k].push_back({a, b});
                if (a == b) sqr_diag[k].push_back(a);
                else if (a < b) sqr_off[k].push_back({a, b});
            }
        }
    }

    static const JetTable& instance() {
        static JetTable tbl;
        return tbl;
    }

    int index_of(const int e[NVAR]) const {
        for (int k = 0; k < NTERMS; ++k) {
            bool eq = true;
            for (int v = 0; v < NVAR; ++v) if (exp[k][v] != e[v]) { eq = false; break; }
            if (eq) return k;
        }
        return -1;
    }
};

template<int NVAR, int MAXDEG>
struct Jet {
    static constexpr int N = JetTable<NVAR, MAXDEG>::NTERMS;
    arb_t c[N];

    Jet() { for (int i = 0; i < N; ++i) arb_init(c[i]); }
    ~Jet() { for (int i = 0; i < N; ++i) arb_clear(c[i]); }
    Jet(const Jet& o) { for (int i = 0; i < N; ++i) { arb_init(c[i]); arb_set(c[i], o.c[i]); } }
    Jet& operator=(const Jet& o) {
        if (this != &o) for (int i = 0; i < N; ++i) arb_set(c[i], o.c[i]);
        return *this;
    }
    void zero() { for (int i = 0; i < N; ++i) arb_zero(c[i]); }
    void set_const(const arb_t x) { arb_set(c[0], x); for (int i = 1; i < N; ++i) arb_zero(c[i]); }
    void set_var(const arb_t x, int var_idx) {
        arb_set(c[0], x);
        for (int i = 1; i < N; ++i) arb_zero(c[i]);
        if constexpr (MAXDEG >= 1) arb_one(c[1 + var_idx]);
    }
    void get_mid(Jet& out) const { for (int i = 0; i < N; ++i) arb_get_mid_arb(out.c[i], c[i]); }
    bool is_finite() const {
        for (int i = 0; i < N; ++i) if (!arb_is_finite(c[i])) return false;
        return true;
    }
    double max_rad() const {
        double m = 0.0;
        for (int i = 0; i < N; ++i) {
            double r = mag_get_d(arb_radref(c[i]));
            if (r > m) m = r;
        }
        return m;
    }
};

template<int NVAR, int MAXDEG>
inline void jet_add(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, const Jet<NVAR,MAXDEG>& b, slong prec) {
    for (int i = 0; i < Jet<NVAR,MAXDEG>::N; ++i) arb_add(out.c[i], a.c[i], b.c[i], prec);
}

template<int NVAR, int MAXDEG>
inline void jet_sub(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, const Jet<NVAR,MAXDEG>& b, slong prec) {
    for (int i = 0; i < Jet<NVAR,MAXDEG>::N; ++i) arb_sub(out.c[i], a.c[i], b.c[i], prec);
}

template<int NVAR, int MAXDEG>
inline void jet_neg(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a) {
    for (int i = 0; i < Jet<NVAR,MAXDEG>::N; ++i) arb_neg(out.c[i], a.c[i]);
}

template<int NVAR, int MAXDEG>
inline void jet_mul_arb(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, const arb_t s, slong prec) {
    for (int i = 0; i < Jet<NVAR,MAXDEG>::N; ++i) arb_mul(out.c[i], a.c[i], s, prec);
}

template<int NVAR, int MAXDEG>
inline void jet_addmul_si(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, slong s, slong prec) {
    for (int i = 0; i < Jet<NVAR,MAXDEG>::N; ++i) arb_addmul_si(out.c[i], a.c[i], s, prec);
}

template<int NVAR, int MAXDEG>
inline void jet_addmul_arb(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, const arb_t s, slong prec) {
    for (int i = 0; i < Jet<NVAR,MAXDEG>::N; ++i) arb_addmul(out.c[i], a.c[i], s, prec);
}

template<int NVAR, int MAXDEG>
inline void jet_mul(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, const Jet<NVAR,MAXDEG>& b, slong prec) {
    const auto& tbl = JetTable<NVAR,MAXDEG>::instance();
    Jet<NVAR,MAXDEG> tmp;
    for (int k = 0; k < Jet<NVAR,MAXDEG>::N; ++k) {
        arb_zero(tmp.c[k]);
        for (const auto& p : tbl.mul_pairs[k]) {
            arb_addmul(tmp.c[k], a.c[p.first], b.c[p.second], prec);
        }
    }
    out = tmp;
}

template<int NVAR, int MAXDEG>
inline void jet_addmul(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, const Jet<NVAR,MAXDEG>& b, slong prec) {
    const auto& tbl = JetTable<NVAR,MAXDEG>::instance();
    for (int k = 0; k < Jet<NVAR,MAXDEG>::N; ++k) {
        for (const auto& p : tbl.mul_pairs[k]) {
            if (arb_is_zero(a.c[p.first]) || arb_is_zero(b.c[p.second])) continue;
            arb_addmul(out.c[k], a.c[p.first], b.c[p.second], prec);
        }
    }
}

template<int NVAR, int MAXDEG>
inline void jet_submul(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, const Jet<NVAR,MAXDEG>& b, slong prec) {
    const auto& tbl = JetTable<NVAR,MAXDEG>::instance();
    for (int k = 0; k < Jet<NVAR,MAXDEG>::N; ++k) {
        for (const auto& p : tbl.mul_pairs[k]) {
            if (arb_is_zero(a.c[p.first]) || arb_is_zero(b.c[p.second])) continue;
            arb_submul(out.c[k], a.c[p.first], b.c[p.second], prec);
        }
    }
}

template<int NVAR, int MAXDEG>
inline void jet_sqr(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, slong prec) {
    const auto& tbl = JetTable<NVAR,MAXDEG>::instance();
    Jet<NVAR,MAXDEG> tmp;
    arb_t t; arb_init(t);
    for (int k = 0; k < Jet<NVAR,MAXDEG>::N; ++k) {
        arb_zero(tmp.c[k]);
        for (int d : tbl.sqr_diag[k]) {
            if (arb_is_zero(a.c[d])) continue;
            arb_sqr(t, a.c[d], prec);
            arb_add(tmp.c[k], tmp.c[k], t, prec);
        }
        for (const auto& p : tbl.sqr_off[k]) {
            if (arb_is_zero(a.c[p.first]) || arb_is_zero(a.c[p.second])) continue;
            arb_mul(t, a.c[p.first], a.c[p.second], prec);
            arb_mul_2exp_si(t, t, 1);
            arb_add(tmp.c[k], tmp.c[k], t, prec);
        }
    }
    arb_clear(t);
    out = tmp;
}

template<int NVAR, int MAXDEG>
inline void jet_mul_noalias(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, const Jet<NVAR,MAXDEG>& b, slong prec) {
    const auto& tbl = JetTable<NVAR,MAXDEG>::instance();
    for (int k = 0; k < Jet<NVAR,MAXDEG>::N; ++k) {
        arb_zero(out.c[k]);
        for (const auto& p : tbl.mul_pairs[k]) {
            if (arb_is_zero(a.c[p.first]) || arb_is_zero(b.c[p.second])) continue;
            arb_addmul(out.c[k], a.c[p.first], b.c[p.second], prec);
        }
    }
}

template<int NVAR, int MAXDEG>
inline void jet_addsqr(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, arb_t t, slong prec) {
    const auto& tbl = JetTable<NVAR,MAXDEG>::instance();
    for (int k = 0; k < Jet<NVAR,MAXDEG>::N; ++k) {
        for (int d : tbl.sqr_diag[k]) {
            if (arb_is_zero(a.c[d])) continue;
            arb_sqr(t, a.c[d], prec);
            arb_add(out.c[k], out.c[k], t, prec);
        }
        for (const auto& p : tbl.sqr_off[k]) {
            if (arb_is_zero(a.c[p.first]) || arb_is_zero(a.c[p.second])) continue;
            arb_mul(t, a.c[p.first], a.c[p.second], prec);
            arb_mul_2exp_si(t, t, 1);
            arb_add(out.c[k], out.c[k], t, prec);
        }
    }
}

template<int NVAR, int MAXDEG>
inline void jet_addmul_2(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, const Jet<NVAR,MAXDEG>& b, arb_t t, slong prec) {
    const auto& tbl = JetTable<NVAR,MAXDEG>::instance();
    for (int k = 0; k < Jet<NVAR,MAXDEG>::N; ++k) {
        arb_zero(t);
        for (const auto& p : tbl.mul_pairs[k]) {
            if (arb_is_zero(a.c[p.first]) || arb_is_zero(b.c[p.second])) continue;
            arb_addmul(t, a.c[p.first], b.c[p.second], prec);
        }
        if (!arb_is_zero(t)) {
            arb_mul_2exp_si(t, t, 1);
            arb_add(out.c[k], out.c[k], t, prec);
        }
    }
}

template<int NVAR, int MAXDEG>
inline bool jet_inv(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, slong prec) {
    if (arb_contains_zero(a.c[0])) return false;
    arb_t u; arb_init(u);
    arb_inv(u, a.c[0], prec);
    if constexpr (MAXDEG == 0) {
        arb_set(out.c[0], u);
        arb_clear(u);
        return true;
    }
    Jet<NVAR,MAXDEG> q;
    arb_zero(q.c[0]);
    for (int i = 1; i < Jet<NVAR,MAXDEG>::N; ++i) arb_mul(q.c[i], a.c[i], u, prec);
    // out = u * (1 - q + q^2 - q^3)
    Jet<NVAR,MAXDEG> res;
    arb_one(res.c[0]);
    for (int i = 1; i < Jet<NVAR,MAXDEG>::N; ++i) arb_neg(res.c[i], q.c[i]);
    if constexpr (MAXDEG >= 2) {
        Jet<NVAR,MAXDEG> q2;
        jet_sqr(q2, q, prec);
        jet_add(res, res, q2, prec);
        if constexpr (MAXDEG >= 3) {
            Jet<NVAR,MAXDEG> q3;
            jet_mul(q3, q2, q, prec);
            jet_sub(res, res, q3, prec);
        }
    }
    jet_mul_arb(out, res, u, prec);
    arb_clear(u);
    return true;
}

template<int NVAR, int MAXDEG>
inline bool jet_pow_m32(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, slong prec) {
    if (!arb_is_positive(a.c[0])) return false;
    arb_t u, rs, base, c1, c2, c3;
    arb_init(u); arb_init(rs); arb_init(base); arb_init(c1); arb_init(c2); arb_init(c3);
    arb_inv(u, a.c[0], prec);
    arb_rsqrt(rs, a.c[0], prec);
    arb_mul(base, rs, u, prec); // a0^(-3/2)
    if constexpr (MAXDEG == 0) {
        arb_set(out.c[0], base);
        arb_clear(u); arb_clear(rs); arb_clear(base); arb_clear(c1); arb_clear(c2); arb_clear(c3);
        return true;
    }
    Jet<NVAR,MAXDEG> q;
    arb_zero(q.c[0]);
    for (int i = 1; i < Jet<NVAR,MAXDEG>::N; ++i) arb_mul(q.c[i], a.c[i], u, prec);

    // 1 - (3/2)q + (15/8)q^2 - (35/16)q^3
    Jet<NVAR,MAXDEG> res;
    arb_one(res.c[0]);
    arb_set_si(c1, -3); arb_mul_2exp_si(c1, c1, -1); // -3/2
    for (int i = 1; i < Jet<NVAR,MAXDEG>::N; ++i) arb_mul(res.c[i], q.c[i], c1, prec);
    if constexpr (MAXDEG >= 2) {
        Jet<NVAR,MAXDEG> q2;
        jet_sqr(q2, q, prec);
        arb_set_si(c2, 15); arb_mul_2exp_si(c2, c2, -3); // 15/8
        jet_addmul_arb(res, q2, c2, prec);
        if constexpr (MAXDEG >= 3) {
            Jet<NVAR,MAXDEG> q3;
            jet_mul(q3, q2, q, prec);
            arb_set_si(c3, -35); arb_mul_2exp_si(c3, c3, -4); // -35/16
            jet_addmul_arb(res, q3, c3, prec);
        }
    }
    jet_mul_arb(out, res, base, prec);
    arb_clear(u); arb_clear(rs); arb_clear(base); arb_clear(c1); arb_clear(c2); arb_clear(c3);
    return true;
}

template<int NVAR, int MAXDEG>
inline bool jet_sqrt(Jet<NVAR,MAXDEG>& out, const Jet<NVAR,MAXDEG>& a, slong prec) {
    if (!arb_is_positive(a.c[0])) return false;
    arb_t u, sq, c1, c2, c3;
    arb_init(u); arb_init(sq); arb_init(c1); arb_init(c2); arb_init(c3);
    arb_inv(u, a.c[0], prec);
    arb_sqrt(sq, a.c[0], prec);
    if constexpr (MAXDEG == 0) {
        arb_set(out.c[0], sq);
        arb_clear(u); arb_clear(sq); arb_clear(c1); arb_clear(c2); arb_clear(c3);
        return true;
    }
    Jet<NVAR,MAXDEG> q;
    arb_zero(q.c[0]);
    for (int i = 1; i < Jet<NVAR,MAXDEG>::N; ++i) arb_mul(q.c[i], a.c[i], u, prec);
    // 1 + (1/2)q - (1/8)q^2 + (1/16)q^3
    Jet<NVAR,MAXDEG> res;
    arb_one(res.c[0]);
    arb_set_si(c1, 1); arb_mul_2exp_si(c1, c1, -1);
    for (int i = 1; i < Jet<NVAR,MAXDEG>::N; ++i) arb_mul(res.c[i], q.c[i], c1, prec);
    if constexpr (MAXDEG >= 2) {
        Jet<NVAR,MAXDEG> q2;
        jet_sqr(q2, q, prec);
        arb_set_si(c2, -1); arb_mul_2exp_si(c2, c2, -3);
        jet_addmul_arb(res, q2, c2, prec);
        if constexpr (MAXDEG >= 3) {
            Jet<NVAR,MAXDEG> q3;
            jet_mul(q3, q2, q, prec);
            arb_set_si(c3, 1); arb_mul_2exp_si(c3, c3, -4);
            jet_addmul_arb(res, q3, c3, prec);
        }
    }
    jet_mul_arb(out, res, sq, prec);
    arb_clear(u); arb_clear(sq); arb_clear(c1); arb_clear(c2); arb_clear(c3);
    return true;
}

// Compute reduced 3-DOF Hamiltonian RHS in Jet arithmetic
template<int NVAR, int MAXDEG>
bool reduced_rhs_jet(const Jet<NVAR,MAXDEG> z[6], Jet<NVAR,MAXDEG> dz[6], slong prec) {
    using J = Jet<NVAR,MAXDEG>;
    const J &q1=z[0], &q2=z[1], &q3=z[2], &p1=z[3], &p2=z[4], &p3=z[5];
    J A, t1, t2, u1, w1, w3, g, dq, d1, d2, s13, s23, A2, Ap3;
    // A = q2*p3 - q3*p2
    jet_mul(t1, q2, p3, prec);
    jet_mul(t2, q3, p2, prec);
    jet_sub(A, t1, t2, prec);
    if (!jet_inv(u1, q1, prec)) return false;
    jet_sqr(w1, u1, prec);
    jet_mul(w3, w1, u1, prec);
    // g = 2*A*w1 - p3*u1
    jet_mul(t1, A, w1, prec);
    jet_mul(t2, p3, u1, prec);
    for (int i = 0; i < J::N; ++i) {
        arb_mul_2exp_si(t1.c[i], t1.c[i], 1);
        arb_sub(g.c[i], t1.c[i], t2.c[i], prec);
    }
    // d1 = q2^2 + q3^2, d2 = (q2-q1)^2 + q3^2
    jet_sqr(t1, q2, prec);
    jet_sqr(t2, q3, prec);
    jet_add(d1, t1, t2, prec);
    jet_sub(dq, q2, q1, prec);
    jet_sqr(t1, dq, prec);
    jet_add(d2, t1, t2, prec);
    if (!jet_pow_m32(s13, d1, prec)) return false;
    if (!jet_pow_m32(s23, d2, prec)) return false;

    // dq1 = 2*p1 + p2
    for (int i = 0; i < J::N; ++i) {
        arb_mul_2exp_si(dz[0].c[i], p1.c[i], 1);
        arb_add(dz[0].c[i], dz[0].c[i], p2.c[i], prec);
    }
    // dq2 = 2*p2 + p1 - q3*g
    jet_mul(t1, q3, g, prec);
    for (int i = 0; i < J::N; ++i) {
        arb_mul_2exp_si(dz[1].c[i], p2.c[i], 1);
        arb_add(dz[1].c[i], dz[1].c[i], p1.c[i], prec);
        arb_sub(dz[1].c[i], dz[1].c[i], t1.c[i], prec);
    }
    // dq3 = 2*p3 - A*u1 + q2*g
    jet_mul(t1, A, u1, prec);
    jet_mul(t2, q2, g, prec);
    for (int i = 0; i < J::N; ++i) {
        arb_mul_2exp_si(dz[2].c[i], p3.c[i], 1);
        arb_sub(dz[2].c[i], dz[2].c[i], t1.c[i], prec);
        arb_add(dz[2].c[i], dz[2].c[i], t2.c[i], prec);
    }
    // dp1 = 2*A^2*w3 - A*p3*w1 - w1 + dq*s23
    jet_sqr(A2, A, prec);
    jet_mul(t1, A2, w3, prec);
    jet_mul(Ap3, A, p3, prec);
    jet_mul(t2, Ap3, w1, prec);
    for (int i = 0; i < J::N; ++i) {
        arb_mul_2exp_si(dz[3].c[i], t1.c[i], 1);
        arb_sub(dz[3].c[i], dz[3].c[i], t2.c[i], prec);
        arb_sub(dz[3].c[i], dz[3].c[i], w1.c[i], prec);
    }
    jet_addmul(dz[3], dq, s23, prec);
    // dp2 = -p3*g - q2*s13 - dq*s23
    dz[4].zero();
    jet_submul(dz[4], p3, g, prec);
    jet_submul(dz[4], q2, s13, prec);
    jet_submul(dz[4], dq, s23, prec);
    // dp3 = p2*g - q3*s13 - q3*s23
    dz[5].zero();
    jet_addmul(dz[5], p2, g, prec);
    jet_submul(dz[5], q3, s13, prec);
    jet_submul(dz[5], q3, s23, prec);

    for (int k = 0; k < 6; ++k) if (!dz[k].is_finite()) return false;
    return true;
}

// Compute Taylor series coefficients Z[0..order] in time t for Jet ODE
template<int NVAR, int MAXDEG>
bool taylor_coeffs_jet(const Jet<NVAR,MAXDEG> z0[6], int order, std::vector<std::array<Jet<NVAR,MAXDEG>,6>>& Z, slong prec) {
    using J = Jet<NVAR,MAXDEG>;
    Z.resize(order + 1);
    for (int k = 0; k < 6; ++k) Z[0][k] = z0[k];

    std::vector<J> A(order+1), u1(order+1), w1(order+1), w3(order+1), g(order+1);
    std::vector<J> dq(order+1), d1(order+1), d2(order+1), s13(order+1), s23(order+1);
    std::vector<J> A2(order+1), Ap3(order+1);
    J inv_q10, inv_d10, inv_d20;

    if (!jet_inv(inv_q10, Z[0][0], prec)) return false;

    arb_t inv_m, coeff, t_sc;
    arb_init(inv_m); arb_init(coeff); arb_init(t_sc);
    J acc, tmp;

    for (int m = 0; m < order; ++m) {
        // A[m] = sum_{j=0}^m (q2[j]*p3[m-j] - q3[j]*p2[m-j])
        A[m].zero();
        for (int j = 0; j <= m; ++j) {
            jet_addmul(A[m], Z[j][1], Z[m-j][5], prec);
            jet_submul(A[m], Z[j][2], Z[m-j][4], prec);
        }
        // u1[m]
        if (m == 0) {
            u1[0] = inv_q10;
        } else {
            acc.zero();
            for (int j = 1; j <= m; ++j) jet_addmul(acc, Z[j][0], u1[m-j], prec);
            jet_mul_noalias(u1[m], inv_q10, acc, prec);
            jet_neg(u1[m], u1[m]);
        }
        // w1[m] = (u1^2)[m]
        w1[m].zero();
        for (int j = 0; j <= m; ++j) {
            if (j == m - j) jet_addsqr(w1[m], u1[j], t_sc, prec);
            else if (j < m - j) jet_addmul_2(w1[m], u1[j], u1[m-j], t_sc, prec);
        }
        // w3[m] = (w1*u1)[m]
        w3[m].zero();
        for (int j = 0; j <= m; ++j) jet_addmul(w3[m], w1[j], u1[m-j], prec);
        // g[m] = 2*(A*w1)[m] - (p3*u1)[m]
        acc.zero();
        for (int j = 0; j <= m; ++j) jet_addmul(acc, A[j], w1[m-j], prec);
        for (int c = 0; c < J::N; ++c) arb_mul_2exp_si(g[m].c[c], acc.c[c], 1);
        for (int j = 0; j <= m; ++j) jet_submul(g[m], Z[j][5], u1[m-j], prec);

        // dq[m] = q2[m] - q1[m]
        jet_sub(dq[m], Z[m][1], Z[m][0], prec);
        // d1[m] = (q2^2 + q3^2)[m], d2[m] = (dq^2 + q3^2)[m]
        d1[m].zero(); d2[m].zero();
        for (int j = 0; j <= m; ++j) {
            if (j == m - j) {
                jet_addsqr(d1[m], Z[j][1], t_sc, prec);
                tmp.zero(); jet_addsqr(tmp, Z[j][2], t_sc, prec);
                jet_add(d1[m], d1[m], tmp, prec); jet_add(d2[m], d2[m], tmp, prec);
                jet_addsqr(d2[m], dq[j], t_sc, prec);
            } else if (j < m - j) {
                jet_addmul_2(d1[m], Z[j][1], Z[m-j][1], t_sc, prec);
                jet_mul_noalias(tmp, Z[j][2], Z[m-j][2], prec);
                for (int c = 0; c < J::N; ++c) { arb_mul_2exp_si(tmp.c[c], tmp.c[c], 1); arb_add(d1[m].c[c], d1[m].c[c], tmp.c[c], prec); arb_add(d2[m].c[c], d2[m].c[c], tmp.c[c], prec); }
                jet_addmul_2(d2[m], dq[j], dq[m-j], t_sc, prec);
            }
        }
        // s13[m] = (d1^{-3/2})[m], s23[m] = (d2^{-3/2})[m]
        if (m == 0) {
            if (!jet_inv(inv_d10, d1[0], prec)) { arb_clear(inv_m); arb_clear(coeff); arb_clear(t_sc); return false; }
            if (!jet_inv(inv_d20, d2[0], prec)) { arb_clear(inv_m); arb_clear(coeff); arb_clear(t_sc); return false; }
            if (!jet_pow_m32(s13[0], d1[0], prec)) { arb_clear(inv_m); arb_clear(coeff); arb_clear(t_sc); return false; }
            if (!jet_pow_m32(s23[0], d2[0], prec)) { arb_clear(inv_m); arb_clear(coeff); arb_clear(t_sc); return false; }
        } else {
            acc.zero();
            for (int j = 1; j <= m; ++j) {
                arb_set_si(coeff, 2*m + j); arb_mul_2exp_si(coeff, coeff, -1); // m + j/2
                jet_mul_noalias(tmp, d1[j], s13[m-j], prec);
                jet_addmul_arb(acc, tmp, coeff, prec);
            }
            arb_set_si(inv_m, -m); arb_inv(inv_m, inv_m, prec);
            jet_mul_noalias(s13[m], inv_d10, acc, prec);
            jet_mul_arb(s13[m], s13[m], inv_m, prec);

            acc.zero();
            for (int j = 1; j <= m; ++j) {
                arb_set_si(coeff, 2*m + j); arb_mul_2exp_si(coeff, coeff, -1);
                jet_mul_noalias(tmp, d2[j], s23[m-j], prec);
                jet_addmul_arb(acc, tmp, coeff, prec);
            }
            jet_mul_noalias(s23[m], inv_d20, acc, prec);
            jet_mul_arb(s23[m], s23[m], inv_m, prec);
        }

        // A2[m], Ap3[m]
        A2[m].zero(); Ap3[m].zero();
        for (int j = 0; j <= m; ++j) {
            if (j == m - j) jet_addsqr(A2[m], A[j], t_sc, prec);
            else if (j < m - j) jet_addmul_2(A2[m], A[j], A[m-j], t_sc, prec);
            jet_addmul(Ap3[m], A[j], Z[m-j][5], prec);
        }

        // Compute Z[m+1] = rhs[m] / (m+1)
        arb_set_si(inv_m, m + 1); arb_inv(inv_m, inv_m, prec);

        // dq1[m] = 2*p1[m] + p2[m]
        for (int c = 0; c < J::N; ++c) {
            arb_mul_2exp_si(Z[m+1][0].c[c], Z[m][3].c[c], 1);
            arb_add(Z[m+1][0].c[c], Z[m+1][0].c[c], Z[m][4].c[c], prec);
            arb_mul(Z[m+1][0].c[c], Z[m+1][0].c[c], inv_m, prec);
        }
        // dq2[m] = 2*p2[m] + p1[m] - (q3*g)[m]
        for (int c = 0; c < J::N; ++c) {
            arb_mul_2exp_si(Z[m+1][1].c[c], Z[m][4].c[c], 1);
            arb_add(Z[m+1][1].c[c], Z[m+1][1].c[c], Z[m][3].c[c], prec);
        }
        for (int j = 0; j <= m; ++j) jet_submul(Z[m+1][1], Z[j][2], g[m-j], prec);
        jet_mul_arb(Z[m+1][1], Z[m+1][1], inv_m, prec);

        // dq3[m] = 2*p3[m] - (A*u1)[m] + (q2*g)[m]
        for (int c = 0; c < J::N; ++c) arb_mul_2exp_si(Z[m+1][2].c[c], Z[m][5].c[c], 1);
        for (int j = 0; j <= m; ++j) {
            jet_submul(Z[m+1][2], A[j], u1[m-j], prec);
            jet_addmul(Z[m+1][2], Z[j][1], g[m-j], prec);
        }
        jet_mul_arb(Z[m+1][2], Z[m+1][2], inv_m, prec);

        // dp1[m] = 2*(A2*w3)[m] - (Ap3*w1)[m] - w1[m] + (dq*s23)[m]
        acc.zero();
        for (int j = 0; j <= m; ++j) jet_addmul(acc, A2[j], w3[m-j], prec);
        for (int c = 0; c < J::N; ++c) {
            arb_mul_2exp_si(Z[m+1][3].c[c], acc.c[c], 1);
            arb_sub(Z[m+1][3].c[c], Z[m+1][3].c[c], w1[m].c[c], prec);
        }
        for (int j = 0; j <= m; ++j) {
            jet_submul(Z[m+1][3], Ap3[j], w1[m-j], prec);
            jet_addmul(Z[m+1][3], dq[j], s23[m-j], prec);
        }
        jet_mul_arb(Z[m+1][3], Z[m+1][3], inv_m, prec);

        // dp2[m] = -(p3*g)[m] - (q2*s13)[m] - (dq*s23)[m]
        Z[m+1][4].zero();
        for (int j = 0; j <= m; ++j) {
            jet_submul(Z[m+1][4], Z[j][5], g[m-j], prec);
            jet_submul(Z[m+1][4], Z[j][1], s13[m-j], prec);
            jet_submul(Z[m+1][4], dq[j], s23[m-j], prec);
        }
        jet_mul_arb(Z[m+1][4], Z[m+1][4], inv_m, prec);

        // dp3[m] = (p2*g)[m] - (q3*s13)[m] - (q3*s23)[m]
        Z[m+1][5].zero();
        for (int j = 0; j <= m; ++j) {
            jet_addmul(Z[m+1][5], Z[j][4], g[m-j], prec);
            jet_submul(Z[m+1][5], Z[j][2], s13[m-j], prec);
            jet_submul(Z[m+1][5], Z[j][2], s23[m-j], prec);
        }
        jet_mul_arb(Z[m+1][5], Z[m+1][5], inv_m, prec);

        for (int k = 0; k < 6; ++k) if (!Z[m+1][k].is_finite()) {
            arb_clear(inv_m); arb_clear(coeff); arb_clear(t_sc); return false;
        }
    }
    arb_clear(inv_m); arb_clear(coeff); arb_clear(t_sc);
    return true;
}

// Rigorous Picard-Lindelof rough enclosure + order-K Taylor-Lagrange validated step
// using precomputed Taylor series T[0..order] at z_in (avoids recomputing T on bisection!).
template<int NVAR, int MAXDEG>
bool validated_taylor_step_from_T(
    const Jet<NVAR,MAXDEG> z_in[6],
    const std::vector<std::array<Jet<NVAR,MAXDEG>,6>>& T,
    const arb_t h_arb,
    int order,
    Jet<NVAR,MAXDEG> z_out[6],
    slong prec,
    Jet<NVAR,MAXDEG>* Y_out = nullptr)
{
    using J = Jet<NVAR,MAXDEG>;

    // Step 2: Build candidate rough enclosure Y on [0, h] at fast rigorous 64-bit Arb precision.
    // (Arb outward rounding guarantees 100% rigor at any working precision; using 64 bits for
    // the rough enclosure and remainder coefficient TY[order+1] avoids wasted multiprecision
    // work on O(h^{order+1}) terms!)
    const slong rprec = 64;
    arb_t zero_h, zero_h2, zero_arb, t_mul, t_mul2;
    arb_init(zero_h); arb_init(zero_h2); arb_init(zero_arb); arb_init(t_mul); arb_init(t_mul2);
    arb_zero(zero_arb);
    arb_union(zero_h, zero_arb, h_arb, rprec);
    arb_sqr(zero_h2, zero_h, rprec);

    J Y[6], FY[6], W[6];
    for (int k = 0; k < 6; ++k) {
        for (int c = 0; c < J::N; ++c) {
            // Initialize Y with z_in + [0,h]*T[1] + [0,h]^2*T[2] (captures zero-slope curvature!)
            arb_mul(t_mul, zero_h, T[1][k].c[c], rprec);
            arb_add(Y[k].c[c], z_in[k].c[c], t_mul, rprec);
            if (order >= 2) {
                arb_mul(t_mul2, zero_h2, T[2][k].c[c], rprec);
                arb_add(Y[k].c[c], Y[k].c[c], t_mul2, rprec);
            }
            // Modest initial padding (1.25x radius + tiny floor)
            mag_t mr, pad; mag_init(mr); mag_init(pad);
            mag_set(mr, arb_radref(Y[k].c[c]));
            mag_mul_ui(mr, mr, 5); mag_mul_2exp_si(mr, mr, -2); // * 1.25
            mag_set_ui_2exp_si(pad, 1, -30);
            mag_add(mr, mr, pad);
            mag_set(arb_radref(Y[k].c[c]), mr);
            mag_clear(mr); mag_clear(pad);
        }
    }

    bool enclosed = false;
    for (int it = 0; it < 16; ++it) {
        if (!reduced_rhs_jet(Y, FY, rprec)) break;
        bool ok = true;
        for (int k = 0; k < 6; ++k) {
            for (int c = 0; c < J::N; ++c) {
                arb_mul(t_mul, zero_h, FY[k].c[c], rprec);
                arb_add(W[k].c[c], z_in[k].c[c], t_mul, rprec);
                if (!arb_contains_interior(Y[k].c[c], W[k].c[c])) {
                    ok = false;
                    // Selectively inflate ONLY the components that failed inclusion!
                    arb_union(Y[k].c[c], Y[k].c[c], W[k].c[c], rprec);
                    mag_t mr, pad; mag_init(mr); mag_init(pad);
                    mag_set(mr, arb_radref(Y[k].c[c]));
                    mag_mul_ui(mr, mr, 5); mag_mul_2exp_si(mr, mr, -2); // * 1.25
                    mag_set_ui_2exp_si(pad, 1, -30);
                    mag_add(mr, mr, pad);
                    mag_set(arb_radref(Y[k].c[c]), mr);
                    mag_clear(mr); mag_clear(pad);
                }
            }
        }
        if (ok) { enclosed = true; break; }
    }
    arb_clear(zero_h); arb_clear(zero_h2); arb_clear(zero_arb); arb_clear(t_mul); arb_clear(t_mul2);
    if (!enclosed) return false;

    // Step 3: Evaluate (order+1)-th Taylor coefficient on the rough enclosure Y at 64-bit precision!
    std::vector<std::array<J,6>> TY;
    if (!taylor_coeffs_jet(Y, order + 1, TY, rprec)) return false;

    // Step 4: Horner sum sum_{m=0}^order T[m]*h^m + TY[order+1]*h^{order+1}
    arb_t hp; arb_init(hp);
    arb_pow_ui(hp, h_arb, order + 1, prec);
    for (int k = 0; k < 6; ++k) {
        z_out[k] = T[order][k];
        for (int m = order - 1; m >= 0; --m) {
            jet_mul_arb(z_out[k], z_out[k], h_arb, prec);
            jet_add(z_out[k], z_out[k], T[m][k], prec);
        }
        jet_addmul_arb(z_out[k], TY[order + 1][k], hp, prec);
    }
    arb_clear(hp);

    if (Y_out) {
        for (int k = 0; k < 6; ++k) Y_out[k] = Y[k];
    }
    return true;
}

template<int NVAR, int MAXDEG>
bool validated_taylor_step(
    const Jet<NVAR,MAXDEG> z_in[6],
    const arb_t h_arb,
    int order,
    Jet<NVAR,MAXDEG> z_out[6],
    slong prec,
    Jet<NVAR,MAXDEG>* Y_out = nullptr)
{
    std::vector<std::array<Jet<NVAR,MAXDEG>,6>> T;
    if (!taylor_coeffs_jet(z_in, order, T, prec)) return false;
    return validated_taylor_step_from_T(z_in, T, h_arb, order, z_out, prec, Y_out);
}
