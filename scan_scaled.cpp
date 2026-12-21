// Scale-invariant stability-island mapper (T* = T * |E|^{3/2} >= 200)
// + exhaustive clean-room hunt inside ALL true stability islands for:
//   (1) L4: ANY linearly stable exact choreography (k=1 or 2) with canonical root != "123"
//   (2) L3: ALL linearly stable k=3 orbits with tau <= 16 (T <= 32) and root != "123",
//           especially high r_min orbits that pass fixed-step 1/64 CAPD!

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <omp.h>

using namespace std;

static inline void rhs12(const double* y, double* dy, double* rmin2_out = nullptr) {
    double dx12 = y[2] - y[0], dy12 = y[3] - y[1];
    double dx13 = y[4] - y[0], dy13 = y[5] - y[1];
    double dx23 = y[4] - y[2], dy23 = y[5] - y[3];
    double r12_2 = dx12*dx12 + dy12*dy12;
    double r13_2 = dx13*dx13 + dy13*dy13;
    double r23_2 = dx23*dx23 + dy23*dy23;
    if (rmin2_out) {
        double m2 = min(r12_2, min(r13_2, r23_2));
        if (m2 < *rmin2_out) *rmin2_out = m2;
    }
    double ir12 = 1.0 / (r12_2 * sqrt(r12_2));
    double ir13 = 1.0 / (r13_2 * sqrt(r13_2));
    double ir23 = 1.0 / (r23_2 * sqrt(r23_2));

    dy[0] = y[6];  dy[1] = y[7];
    dy[2] = y[8];  dy[3] = y[9];
    dy[4] = y[10]; dy[5] = y[11];

    dy[6]  =  dx12*ir12 + dx13*ir13;
    dy[7]  =  dy12*ir12 + dy13*ir13;
    dy[8]  = -dx12*ir12 + dx23*ir23;
    dy[9]  = -dy12*ir12 + dy23*ir23;
    dy[10] = -dx13*ir13 - dx23*ir23;
    dy[11] = -dy13*ir13 - dy23*ir23;
}

static inline bool dopri5_step(double* y, double& t, double& h, double tol, double* rmin2, double hmax=0.05) {
    static const double a21=1.0/5.0;
    static const double a31=3.0/40.0, a32=9.0/40.0;
    static const double a41=44.0/45.0, a42=-56.0/15.0, a43=32.0/9.0;
    static const double a51=19372.0/6561.0, a52=-25360.0/2187.0, a53=64448.0/6561.0, a54=-212.0/729.0;
    static const double a61=9017.0/3168.0, a62=-355.0/33.0, a63=46732.0/5247.0, a64=49.0/176.0, a65=-5103.0/18656.0;
    static const double a71=35.0/384.0, a73=500.0/1113.0, a74=125.0/192.0, a75=-2187.0/6784.0, a76=11.0/84.0;
    static const double e1=71.0/57600.0, e3=-71.0/16695.0, e4=71.0/1920.0, e5=-17253.0/339200.0, e6=22.0/525.0, e7=-1.0/40.0;
    double k1[12], k2[12], k3[12], k4[12], k5[12], k6[12], k7[12], yt[12];
    rhs12(y, k1, rmin2);
    for (int att=0; att<22; ++att) {
        if (h < 1e-11) return false;
        for (int i=0;i<12;++i) yt[i] = y[i] + h*a21*k1[i];
        rhs12(yt, k2);
        for (int i=0;i<12;++i) yt[i] = y[i] + h*(a31*k1[i]+a32*k2[i]);
        rhs12(yt, k3);
        for (int i=0;i<12;++i) yt[i] = y[i] + h*(a41*k1[i]+a42*k2[i]+a43*k3[i]);
        rhs12(yt, k4);
        for (int i=0;i<12;++i) yt[i] = y[i] + h*(a51*k1[i]+a52*k2[i]+a53*k3[i]+a54*k4[i]);
        rhs12(yt, k5);
        for (int i=0;i<12;++i) yt[i] = y[i] + h*(a61*k1[i]+a62*k2[i]+a63*k3[i]+a64*k4[i]+a65*k5[i]);
        rhs12(yt, k6);
        for (int i=0;i<12;++i) yt[i] = y[i] + h*(a71*k1[i]+a73*k3[i]+a74*k4[i]+a75*k5[i]+a76*k6[i]);
        rhs12(yt, k7);
        double err = 0.0;
        for (int i=0;i<12;++i) {
            double ei = h*(e1*k1[i]+e3*k3[i]+e4*k4[i]+e5*k5[i]+e6*k6[i]+e7*k7[i]);
            double sc = tol * (1.0 + fabs(y[i]) + fabs(yt[i]));
            err += (ei/sc)*(ei/sc);
        }
        err = sqrt(err / 12.0);
        if (!isfinite(err)) { h *= 0.25; continue; }
        if (err <= 1.0) {
            memcpy(y, yt, 12*sizeof(double));
            t += h;
            h = min(hmax, h * ((err==0.0)?4.0:min(4.0, max(0.2, 0.9*pow(err, -0.2)))));
            return true;
        }
        h *= max(0.1, min(0.5, 0.9*pow(err, -0.25)));
    }
    return false;
}

static inline void init_state(double vx, double vy, double* y) {
    y[0] = -1.0; y[1] = 0.0;
    y[2] =  1.0; y[3] = 0.0;
    y[4] =  0.0; y[5] = 0.0;
    y[6]  = -vx;   y[7]  = -vy;
    y[8]  = -vx;   y[9]  = -vy;
    y[10] =  2*vx; y[11] =  2*vy;
}

static inline double rk_residual(const double* y, int k, double out[3]) {
    int idxk = 2*(k-1);
    int i1 = (k==1)?2:((k==2)?0:0);
    int i2 = (k==1)?4:((k==2)?4:2);
    out[0] = y[idxk];
    out[1] = y[idxk+1];
    double rx = y[i1], ry = y[i1+1];
    double r = sqrt(rx*rx + ry*ry);
    double dvx = y[6+i1] - y[6+i2];
    double dvy = y[7+i1] - y[7+i2];
    out[2] = (dvx*rx + dvy*ry) / (r + 1e-30);
    return sqrt(out[0]*out[0] + out[1]*out[1] + dvx*dvx + dvy*dvy);
}

static bool integrate_to(double* y, double T_target, double tol, double* rmin2_out = nullptr) {
    double t = 0.0, h = 0.01;
    double rmin2 = 1e9;
    int steps = 0;
    while (t < T_target - 1e-13 && steps < 80000) {
        if (t + h > T_target) h = T_target - t;
        if (!dopri5_step(y, t, h, tol, &rmin2)) return false;
        if (rmin2 < 1e-9) return false;
        steps++;
    }
    if (rmin2_out) *rmin2_out = rmin2;
    return (fabs(t - T_target) < 1e-10);
}

static bool refine_orbit(double& vx, double& vy, double& tau, int k, double& final_res, double& rmin_out) {
    double F[3], J[3][3];
    for (int iter = 0; iter < 18; ++iter) {
        if (vx < 0 || vy < 0 || vx*vx + vy*vy >= 5.0/6.0 - 1e-6 || tau <= 0.1) return false;
        double y0[12];
        init_state(vx, vy, y0);
        double rmin2 = 1e9;
        if (!integrate_to(y0, tau, 1e-12, &rmin2)) return false;
        double full_res = rk_residual(y0, k, F);
        final_res = full_res;
        rmin_out = sqrt(rmin2);
        if (full_res < 1e-10) return true;

        double eps = 1e-7;
        double y1[12], F1[3];
        init_state(vx+eps, vy, y1);
        if (!integrate_to(y1, tau, 1e-12)) return false;
        rk_residual(y1, k, F1);
        for (int r=0;r<3;++r) J[r][0] = (F1[r]-F[r])/eps;
        init_state(vx, vy+eps, y1);
        if (!integrate_to(y1, tau, 1e-12)) return false;
        rk_residual(y1, k, F1);
        for (int r=0;r<3;++r) J[r][1] = (F1[r]-F[r])/eps;
        memcpy(y1, y0, sizeof(y0));
        double dy[12]; rhs12(y0, dy);
        for (int i=0;i<12;++i) y1[i] = y0[i] + eps*dy[i];
        rk_residual(y1, k, F1);
        for (int r=0;r<3;++r) J[r][2] = (F1[r]-F[r])/eps;

        double A[3][4];
        for (int r=0;r<3;++r) { for (int c=0;c<3;++c) A[r][c] = J[r][c]; A[r][3] = -F[r]; }
        for (int p=0;p<3;++p) {
            int piv = p;
            for (int r=p+1;r<3;++r) if (fabs(A[r][p]) > fabs(A[piv][p])) piv = r;
            if (fabs(A[piv][p]) < 1e-15) return false;
            if (piv != p) for (int c=p;c<4;++c) swap(A[p][c], A[piv][c]);
            for (int r=p+1;r<3;++r) {
                double f = A[r][p]/A[p][p];
                for (int c=p;c<4;++c) A[r][c] -= f*A[p][c];
            }
        }
        double d[3];
        for (int r=2;r>=0;--r) {
            double s = A[r][3];
            for (int c=r+1;c<3;++c) s -= A[r][c]*d[c];
            d[r] = s / A[r][r];
        }
        double step_norm = sqrt(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]);
        double alpha = (step_norm > 0.04) ? (0.04 / step_norm) : 1.0;
        vx += alpha*d[0]; vy += alpha*d[1]; tau += alpha*d[2];
    }
    return final_res < 1e-9;
}

static inline void reduced_rhs(const double z[6], double dz[6]) {
    double q1=z[0], q2=z[1], q3=z[2], p1=z[3], p2=z[4], p3=z[5];
    double A = q2*p3 - q3*p2;
    double iq1 = 1.0/q1, iq1_2 = iq1*iq1, iq1_3 = iq1_2*iq1;
    double r13_2 = q2*q2 + q3*q3;
    double dq = q2 - q1;
    double r23_2 = dq*dq + q3*q3;
    double ir13_3 = 1.0 / (r13_2 * sqrt(r13_2));
    double ir23_3 = 1.0 / (r23_2 * sqrt(r23_2));
    double dH_dA = 2.0*A*iq1_2 - p3*iq1;
    dz[0] = 2.0*p1 + p2;
    dz[1] = 2.0*p2 + p1 - dH_dA*q3;
    dz[2] = 2.0*p3 - A*iq1 + dH_dA*q2;
    dz[3] = -(-2.0*A*A*iq1_3 + A*p3*iq1_2 + iq1_2 - dq*ir23_3);
    dz[4] = -(dH_dA*p3 + q2*ir13_3 + dq*ir23_3);
    dz[5] = -(-dH_dA*p2 + q3*ir13_3 + q3*ir23_3);
}

static bool reduced_dopri5_step(double z[6], double& t, double& h, double tol) {
    static const double a21=1.0/5.0;
    static const double a31=3.0/40.0, a32=9.0/40.0;
    static const double a41=44.0/45.0, a42=-56.0/15.0, a43=32.0/9.0;
    static const double a51=19372.0/6561.0, a52=-25360.0/2187.0, a53=64448.0/6561.0, a54=-212.0/729.0;
    static const double a61=9017.0/3168.0, a62=-355.0/33.0, a63=46732.0/5247.0, a64=49.0/176.0, a65=-5103.0/18656.0;
    static const double a71=35.0/384.0, a73=500.0/1113.0, a74=125.0/192.0, a75=-2187.0/6784.0, a76=11.0/84.0;
    static const double e1=71.0/57600.0, e3=-71.0/16695.0, e4=71.0/1920.0, e5=-17253.0/339200.0, e6=22.0/525.0, e7=-1.0/40.0;
    double k1[6], k2[6], k3[6], k4[6], k5[6], k6[6], k7[6], zt[6];
    reduced_rhs(z, k1);
    for (int att=0; att<22; ++att) {
        if (h < 1e-12) return false;
        for (int i=0;i<6;++i) zt[i] = z[i] + h*a21*k1[i];
        reduced_rhs(zt, k2);
        for (int i=0;i<6;++i) zt[i] = z[i] + h*(a31*k1[i]+a32*k2[i]);
        reduced_rhs(zt, k3);
        for (int i=0;i<6;++i) zt[i] = z[i] + h*(a41*k1[i]+a42*k2[i]+a43*k3[i]);
        reduced_rhs(zt, k4);
        for (int i=0;i<6;++i) zt[i] = z[i] + h*(a51*k1[i]+a52*k2[i]+a53*k3[i]+a54*k4[i]);
        reduced_rhs(zt, k5);
        for (int i=0;i<6;++i) zt[i] = z[i] + h*(a61*k1[i]+a62*k2[i]+a63*k3[i]+a64*k4[i]+a65*k5[i]);
        reduced_rhs(zt, k6);
        for (int i=0;i<6;++i) zt[i] = z[i] + h*(a71*k1[i]+a73*k3[i]+a74*k4[i]+a75*k5[i]+a76*k6[i]);
        reduced_rhs(zt, k7);
        double err = 0.0;
        for (int i=0;i<6;++i) {
            double ei = h*(e1*k1[i]+e3*k3[i]+e4*k4[i]+e5*k5[i]+e6*k6[i]+e7*k7[i]);
            double sc = tol*(1.0 + fabs(z[i]) + fabs(zt[i]));
            err += (ei/sc)*(ei/sc);
        }
        err = sqrt(err/6.0);
        if (!isfinite(err)) { h *= 0.25; continue; }
        if (err <= 1.0) {
            memcpy(z, zt, 6*sizeof(double));
            t += h;
            h = min(0.02, h * ((err==0.0)?4.0:min(4.0, max(0.2, 0.9*pow(err, -0.2)))));
            return true;
        }
        h *= max(0.1, min(0.5, 0.9*pow(err, -0.25)));
    }
    return false;
}

static bool poincare_map(double E, const double u[4], double T_approx, double u_out[4]) {
    double q1=u[0], q2=u[1], p1=u[2], p2=u[3];
    double c = 1.0 + (q2*q2)/(q1*q1) - q2/q1;
    double rhs_val = E - (p1*p1 + p2*p2 + p1*p2 - 1.0/q1 - 1.0/fabs(q2) - 1.0/fabs(q2-q1));
    if (rhs_val <= 0 || c <= 0) return false;
    double p3 = sqrt(rhs_val / c);
    double z[6] = {q1, q2, 0.0, p1, p2, p3};
    double t = 0.0, h = 0.005;
    int steps = 0;
    while (t < T_approx && steps < 400000) {
        if (t + h > T_approx) h = T_approx - t;
        if (!reduced_dopri5_step(z, t, h, 1e-12)) return false;
        steps++;
    }
    for (int it=0; it<12; ++it) {
        double dz[6]; reduced_rhs(z, dz);
        if (fabs(z[2]) < 1e-14) break;
        double dt = -z[2] / dz[2];
        if (fabs(dt) > 0.1) return false;
        double k1[6], k2[6], k3[6], k4[6], zt[6];
        reduced_rhs(z, k1);
        for (int i=0;i<6;++i) zt[i]=z[i]+0.5*dt*k1[i];
        reduced_rhs(zt, k2);
        for (int i=0;i<6;++i) zt[i]=z[i]+0.5*dt*k2[i];
        reduced_rhs(zt, k3);
        for (int i=0;i<6;++i) zt[i]=z[i]+dt*k3[i];
        reduced_rhs(zt, k4);
        for (int i=0;i<6;++i) z[i] += (dt/6.0)*(k1[i]+2*k2[i]+2*k3[i]+k4[i]);
    }
    u_out[0] = z[0]; u_out[1] = z[1]; u_out[2] = z[3]; u_out[3] = z[4];
    return fabs(z[2]) < 1e-11;
}

static bool compute_stability(double vx, double vy, double T, double& mu1, double& mu2, bool& stable, double& symp_err) {
    double E = 3.0*(vx*vx + vy*vy) - 2.5;
    double u0[4] = {2.0, 1.0, -vx, 2.0*vx};
    double M[4][4];
    double eps = 1e-7;
    for (int j=0;j<4;++j) {
        double up[4], um[4], fp[4], fm[4];
        for (int i=0;i<4;++i) { up[i]=u0[i]; um[i]=u0[i]; }
        up[j] += eps; um[j] -= eps;
        if (!poincare_map(E, up, T, fp)) return false;
        if (!poincare_map(E, um, T, fm)) return false;
        for (int i=0;i<4;++i) M[i][j] = (fp[i]-fm[i]) / (2.0*eps);
    }
    double J[4][4] = {{0,0,1,0},{0,0,0,1},{-1,0,0,0},{0,-1,0,0}};
    symp_err = 0.0;
    for (int i=0;i<4;++i) for (int j=0;j<4;++j) {
        double v = 0.0;
        for (int a=0;a<4;++a) for (int b=0;b<4;++b) v += M[a][i]*J[a][b]*M[b][j];
        symp_err = max(symp_err, fabs(v - J[i][j]));
    }
    double tr1 = M[0][0]+M[1][1]+M[2][2]+M[3][3];
    double tr2 = 0.0;
    for (int i=0;i<4;++i) for (int j=0;j<4;++j) tr2 += M[i][j]*M[j][i];
    double s = 0.5*(tr1*tr1 - tr2);
    double disc = tr1*tr1 - 4.0*(s - 2.0);
    if (disc <= 0.0) { stable = false; mu1 = mu2 = 1e9; return true; }
    double sd = sqrt(disc);
    mu1 = 0.5*(tr1 - sd);
    mu2 = 0.5*(tr1 + sd);
    stable = (mu1 > -2.0 && mu1 < 2.0 && mu2 > -2.0 && mu2 < 2.0);
    return true;
}

static string reduce_cyclic(string w) {
    bool changed = true;
    while (changed && !w.empty()) {
        changed = false;
        string nw;
        for (char c : w) {
            if (!nw.empty() && nw.back() == c) { nw.pop_back(); changed = true; }
            else nw.push_back(c);
        }
        while (nw.size() >= 2 && nw.front() == nw.back()) {
            nw.pop_back(); nw.erase(nw.begin()); changed = true;
        }
        w = nw;
    }
    return w;
}

static string primitive_root(const string& w) {
    int n = (int)w.size();
    if (n == 0) return "";
    for (int p = 1; p <= n; ++p) {
        if (n % p != 0) continue;
        bool ok = true;
        for (int i = p; i < n; ++i) if (w[i] != w[i % p]) { ok = false; break; }
        if (ok) return w.substr(0, p);
    }
    return w;
}

static string canonical_root(const string& root) {
    if (root.empty()) return "";
    static const char perms[6][4] = {"123","132","213","231","312","321"};
    string best;
    for (int rev = 0; rev < 2; ++rev) {
        string base = root;
        if (rev) reverse(base.begin(), base.end());
        int n = (int)base.size();
        for (int sh = 0; sh < n; ++sh) {
            string rot = base.substr(sh) + base.substr(0, sh);
            for (int p = 0; p < 6; ++p) {
                string m = rot;
                for (char& c : m) c = perms[p][c - '1'];
                if (best.empty() || m < best) best = m;
            }
        }
    }
    return best;
}

static string compute_syzygy_word(double vx, double vy, double T) {
    double y[12];
    init_state(vx, vy, y);
    double t = 0.0, h = 0.002;
    auto cross_area = [](const double* st) {
        return (st[2]-st[0])*(st[5]-st[1]) - (st[3]-st[1])*(st[4]-st[0]);
    };
    auto middle_body = [](const double* st) -> char {
        double d12 = (st[2]-st[0])*(st[2]-st[0]) + (st[3]-st[1])*(st[3]-st[1]);
        double d13 = (st[4]-st[0])*(st[4]-st[0]) + (st[5]-st[1])*(st[5]-st[1]);
        double d23 = (st[4]-st[2])*(st[4]-st[2]) + (st[5]-st[3])*(st[5]-st[3]);
        if (d12 >= d13 && d12 >= d23) return '3';
        if (d13 >= d12 && d13 >= d23) return '2';
        return '1';
    };
    string word;
    word.push_back('3');
    double prev_a = cross_area(y);
    double y_prev[12];
    int steps = 0;
    while (t < T - 1e-9 && steps < 500000) {
        memcpy(y_prev, y, sizeof(y));
        double t_prev = t;
        double h_use = min(h, T - t);
        if (h_use < 1e-11) break;
        double rmin2 = 1e9;
        if (!dopri5_step(y, t, h_use, 1e-11, &rmin2, 0.01)) break;
        h = min(0.005, h_use);
        double cur_a = cross_area(y);
        if (t_prev > 1e-4 && t < T - 1e-4 && prev_a * cur_a < 0.0) {
            double lam = fabs(prev_a) / (fabs(prev_a) + fabs(cur_a));
            double ym[12];
            for (int i=0;i<12;++i) ym[i] = (1.0-lam)*y_prev[i] + lam*y[i];
            word.push_back(middle_body(ym));
        }
        prev_a = cur_a;
        steps++;
    }
    return reduce_cyclic(word);
}

int main() {
    // Stage 1: Scale-invariant stability island map on 360x360 grid!
    // Require survival to T* = T * |E|^{3/2} >= 250 with scaled distance |E|*r_max < 25!
    const int N = 360;
    const double vmax = 0.90;
    struct Pt { double vx, vy, E; string syz_sample; double min_cd, t_cd; int k_cd; double rmin; };
    vector<Pt> stable_pts;

    fprintf(stderr, "Stage 1: Mapping true scale-invariant stability islands (T* >= 250) on %dx%d grid...\n", N, N);
    #pragma omp parallel
    {
        vector<Pt> loc;
        #pragma omp for schedule(dynamic, 4)
        for (int ix = 0; ix < N; ++ix) {
            double vx = 0.001 + (vmax - 0.001) * (ix + 0.5) / N;
            for (int iy = 0; iy < N; ++iy) {
                double vy = 0.001 + (vmax - 0.001) * (iy + 0.5) / N;
                double E = 3.0*(vx*vx + vy*vy) - 2.5;
                if (E >= -0.05) continue;
                double absE = -E;
                double T_goal = 250.0 / (absE * sqrt(absE));
                if (T_goal > 600.0) T_goal = 600.0;
                double rmax_cap = 25.0 / absE;
                double rmax_cap2 = rmax_cap * rmax_cap;

                double y[12];
                init_state(vx, vy, y);
                double t = 0.0, h = 0.02 / sqrt(absE), rmin2 = 1e9;
                double min_cd = 1e9, t_cd = 0.0; int k_cd = 0;
                bool ok = true;
                int steps = 0;
                while (t < T_goal && steps < 60000) {
                    if (!dopri5_step(y, t, h, 1e-6, &rmin2, 0.1/sqrt(absE))) { ok = false; break; }
                    double r2max = max(y[0]*y[0]+y[1]*y[1], max(y[2]*y[2]+y[3]*y[3], y[4]*y[4]+y[5]*y[5]));
                    if (r2max > rmax_cap2 || rmin2 < 1e-8) { ok = false; break; }
                    if (t > 0.3) {
                        double d1 = sqrt(y[0]*y[0]+y[1]*y[1] + (y[8]-y[10])*(y[8]-y[10]) + (y[9]-y[11])*(y[9]-y[11]));
                        double d2 = sqrt(y[2]*y[2]+y[3]*y[3] + (y[6]-y[10])*(y[6]-y[10]) + (y[7]-y[11])*(y[7]-y[11]));
                        if (d1 < min_cd) { min_cd = d1; t_cd = t; k_cd = 1; }
                        if (d2 < min_cd) { min_cd = d2; t_cd = t; k_cd = 2; }
                    }
                    steps++;
                }
                if (ok && t >= 0.99 * T_goal) {
                    // Check quick syzygy sequence over t in [0, min(T_goal, 25/absE^1.5)] to tell if it's in Figure-8 island!
                    string w = compute_syzygy_word(vx, vy, min(T_goal, 30.0 / (absE*sqrt(absE))));
                    loc.push_back({vx, vy, E, w, min_cd, t_cd, k_cd, sqrt(rmin2)});
                }
            }
        }
        #pragma omp critical
        stable_pts.insert(stable_pts.end(), loc.begin(), loc.end());
    }

    // Separate Figure-8 island (where sample word is pure 123123... / 213213...) vs NON-FIG8 islands!
    vector<Pt> non_fig8;
    int fig8_cnt = 0;
    for (const auto& p : stable_pts) {
        // Check if p.syz_sample is purely periodic of period 3 (i.e. every i has w[i]==w[i%3])
        bool is_123 = (p.syz_sample.size() >= 6);
        for (size_t i = 3; i < p.syz_sample.size(); ++i) {
            if (p.syz_sample[i] != p.syz_sample[i % 3]) { is_123 = false; break; }
        }
        if (is_123) fig8_cnt++;
        else non_fig8.push_back(p);
    }

    printf("Total true stability-island grid points (T* >= 250): %zu (Fig-8: %d, NON-FIG8: %zu)\n",
           stable_pts.size(), fig8_cnt, non_fig8.size());

    // Print bounding summary of NON-FIG8 islands and best choreography residuals inside NON-FIG8 islands!
    printf("\n=== NON-FIG8 STABILITY ISLANDS (binned by 0.05x0.05) ===\n");
    int grid[20][20] = {{0}};
    double best_rmin[20][20], best_cd[20][20];
    for (int i=0;i<20;++i) for (int j=0;j<20;++j) { best_rmin[i][j]=0; best_cd[i][j]=1e9; }
    for (const auto& p : non_fig8) {
        int bx = min(19, (int)(p.vx / 0.05));
        int by = min(19, (int)(p.vy / 0.05));
        grid[bx][by]++;
        best_rmin[bx][by] = max(best_rmin[bx][by], p.rmin);
        best_cd[bx][by] = min(best_cd[bx][by], p.min_cd);
    }
    for (int bx=0; bx<19; ++bx) for (int by=0; by<19; ++by) {
        if (grid[bx][by] > 0) {
            printf("box [%.2f,%.2f]x[%.2f,%.2f]: count=%4d max_rmin=%.4f min_chor_d=%.4f\n",
                   bx*0.05, (bx+1)*0.05, by*0.05, (by+1)*0.05, grid[bx][by], best_rmin[bx][by], best_cd[bx][by]);
        }
    }

    printf("\n=== BEST CHOREOGRAPHY PROXIMITY INSIDE NON-FIG8 STABILITY ISLANDS ===\n");
    sort(non_fig8.begin(), non_fig8.end(), [](const Pt& a, const Pt& b){ return a.min_cd < b.min_cd; });
    for (size_t i = 0; i < min((size_t)40, non_fig8.size()); ++i) {
        const auto& p = non_fig8[i];
        printf("vx=%.5f vy=%.5f E=%.4f rmin=%.4f chor_d=%.5f at t=%.4f (k=%d) syz=%s\n",
               p.vx, p.vy, p.E, p.rmin, p.min_cd, p.t_cd, p.k_cd, p.syz_sample.substr(0,24).c_str());
    }

    // Stage 2: Inside ALL non_fig8 points, search for ALL k=3 orbits with tau <= 16 (T <= 32)
    // AND ALL k=1,2 choreography candidates with min_cd < 0.25!
    struct Cand { int k; double vx, vy, tau, d; };
    vector<Cand> cands;
    #pragma omp parallel
    {
        vector<Cand> loc;
        #pragma omp for schedule(dynamic, 16)
        for (size_t idx = 0; idx < non_fig8.size(); ++idx) {
            double vx = non_fig8[idx].vx, vy = non_fig8[idx].vy;
            double y[12]; init_state(vx, vy, y);
            double t = 0.0, h = 0.008, rmin2 = 1e9;
            double prev_d[3] = {1e9,1e9,1e9}, prev2_d[3] = {1e9,1e9,1e9}, prev_t = 0.0;
            int steps = 0;
            while (t < 32.0 && steps < 80000) {
                if (!dopri5_step(y, t, h, 1e-8, &rmin2, 0.02)) break;
                double dummy[3];
                for (int kk = 1; kk <= 3; ++kk) {
                    if (kk == 3 && t > 16.5) continue;
                    double d = rk_residual(y, kk, dummy);
                    double thr = (kk < 3) ? 0.15 : 0.08;
                    if (t > 0.3 && prev_d[kk-1] < thr && prev_d[kk-1] < prev2_d[kk-1] && prev_d[kk-1] < d) {
                        loc.push_back({kk, vx, vy, prev_t, prev_d[kk-1]});
                    }
                    prev2_d[kk-1] = prev_d[kk-1];
                    prev_d[kk-1] = d;
                }
                prev_t = t;
                steps++;
            }
        }
        #pragma omp critical
        cands.insert(cands.end(), loc.begin(), loc.end());
    }

    sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b){ return a.d < b.d; });
    vector<Cand> dc;
    for (const auto& c : cands) {
        bool near = false;
        for (const auto& u : dc) {
            if (u.k == c.k && fabs(u.vx-c.vx)<0.004 && fabs(u.vy-c.vy)<0.004 && fabs(u.tau-c.tau)<0.1) { near=true; break; }
        }
        if (!near) dc.push_back(c);
    }
    fprintf(stderr, "Stage 2: Refining %zu deduplicated non-Fig8 candidates (from %zu raw)...\n", dc.size(), cands.size());

    struct Hit { int k; double vx, vy, tau, T, rmin, mu1, mu2, symp_err; bool stable; string root, word; };
    vector<Hit> hits;
    #pragma omp parallel
    {
        vector<Hit> loc;
        #pragma omp for schedule(dynamic, 4)
        for (size_t i = 0; i < dc.size(); ++i) {
            double vx=dc[i].vx, vy=dc[i].vy, tau=dc[i].tau;
            int k=dc[i].k;
            double res=1e9, rmin=0;
            if (!refine_orbit(vx, vy, tau, k, res, rmin) || res > 1e-9) continue;
            if (k == 3 && tau > 16.05) continue;
            double T = (k == 3) ? (2.0*tau) : (6.0*tau);
            double mu1=0, mu2=0, symp_err=0; bool stable=false;
            if (!compute_stability(vx, vy, T, mu1, mu2, stable, symp_err)) continue;
            if (!stable && k == 3) continue;
            string w = compute_syzygy_word(vx, vy, T);
            string crt = canonical_root(primitive_root(w));
            if (crt == "123") continue;
            loc.push_back({k, vx, vy, tau, T, rmin, mu1, mu2, symp_err, stable, crt, w});
        }
        #pragma omp critical
        hits.insert(hits.end(), loc.begin(), loc.end());
    }

    sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b){
        if (a.k != b.k) return a.k < b.k;
        return a.rmin > b.rmin;
    });
    vector<Hit> uniq;
    for (const auto& h : hits) {
        bool dup = false;
        for (const auto& u : uniq) {
            if (u.k==h.k && fabs(u.vx-h.vx)<1e-4 && fabs(u.vy-h.vy)<1e-4 && fabs(u.T-h.T)<1e-3) { dup=true; break; }
        }
        if (!dup) uniq.push_back(h);
    }

    printf("\n=== UNIQUE NON-123 HITS IN STABILITY ISLANDS (sorted by k, then LARGEST rmin): %zu ===\n", uniq.size());
    printf("k | stab |      vx      |      vy      |    tau    |     T     |   rmin   |    mu1     |    mu2     | symp_err | canon_root (len)\n");
    for (const auto& h : uniq) {
        printf("%d |  %s   | %12.9f | %12.9f | %9.5f | %9.5f | %8.5f | %10.6f | %10.6f | %8.1e | %s (%zu) [w=%zu]\n",
               h.k, h.stable ? "Y" : "N", h.vx, h.vy, h.tau, h.T, h.rmin, h.mu1, h.mu2, h.symp_err,
               h.root.c_str(), h.root.size(), h.word.size());
    }
    return 0;
}
