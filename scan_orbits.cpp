// Clean-room search for linearly stable periodic orbits and exact choreographies
// in the equal-mass zero-angular-momentum planar three-body problem.
//
// Initial condition family (Fix(R3), E = 3*(vx^2 + vy^2) - 5/2 < 0):
//   r1(0) = (-1, 0), r2(0) = (1, 0), r3(0) = (0, 0)
//   v1(0) = v2(0) = (-vx, -vy), v3(0) = (2*vx, 2*vy)
//
// Symmetries:
//   - k = 3 at tau = T/2: r3(tau) = (0,0) and (v1(tau) - v2(tau)) . r1(tau) = 0  [equivalently v1(tau) = v2(tau)]
//   - k = 1 at tau = T/6: r1(tau) = (0,0) and v2(tau) = v3(tau)  => exact choreography!
//   - k = 2 at tau = T/6: r2(tau) = (0,0) and v1(tau) = v3(tau)  => exact choreography!

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <set>
#include <map>
#include <omp.h>

using namespace std;

// State: [x1,y1, x2,y2, x3,y3, vx1,vy1, vx2,vy2, vx3,vy3] (12 doubles)
struct State12 {
    double s[12];
};

static inline void rhs12(const double* y, double* dy, double* rmin_out = nullptr) {
    double dx12 = y[2] - y[0], dy12 = y[3] - y[1];
    double dx13 = y[4] - y[0], dy13 = y[5] - y[1];
    double dx23 = y[4] - y[2], dy23 = y[5] - y[3];
    double r12_2 = dx12*dx12 + dy12*dy12;
    double r13_2 = dx13*dx13 + dy13*dy13;
    double r23_2 = dx23*dx23 + dy23*dy23;
    if (rmin_out) {
        double m2 = min(r12_2, min(r13_2, r23_2));
        if (m2 < *rmin_out) *rmin_out = m2;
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

// DOPRI54 adaptive step for 12-var system
static inline bool dopri5_step(double* y, double& t, double& h, double tol, double* rmin2) {
    static const double a21=1.0/5.0;
    static const double a31=3.0/40.0, a32=9.0/40.0;
    static const double a41=44.0/45.0, a42=-56.0/15.0, a43=32.0/9.0;
    static const double a51=19372.0/6561.0, a52=-25360.0/2187.0, a53=64448.0/6561.0, a54=-212.0/729.0;
    static const double a61=9017.0/3168.0, a62=-355.0/33.0, a63=46732.0/5247.0, a64=49.0/176.0, a65=-5103.0/18656.0;
    static const double a71=35.0/384.0, a73=500.0/1113.0, a74=125.0/192.0, a75=-2187.0/6784.0, a76=11.0/84.0;
    static const double e1=71.0/57600.0, e3=-71.0/16695.0, e4=71.0/1920.0, e5=-17253.0/339200.0, e6=22.0/525.0, e7=-1.0/40.0;

    double k1[12], k2[12], k3[12], k4[12], k5[12], k6[12], k7[12], yt[12];
    rhs12(y, k1, rmin2);
    for (int attempt = 0; attempt < 25; ++attempt) {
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
            double r = ei / sc;
            err += r*r;
        }
        err = sqrt(err / 12.0);
        if (!isfinite(err)) { h *= 0.25; continue; }
        if (err <= 1.0) {
            memcpy(y, yt, 12*sizeof(double));
            t += h;
            double fac = (err == 0.0) ? 4.0 : min(4.0, max(0.2, 0.9 * pow(err, -0.2)));
            h = min(0.05, h * fac);
            rhs12(y, k1, rmin2);
            return true;
        }
        h *= max(0.1, min(0.5, 0.9 * pow(err, -0.25)));
    }
    return false;
}

static inline void init_state(double vx, double vy, double* y) {
    y[0] = -1.0; y[1] = 0.0;
    y[2] =  1.0; y[3] = 0.0;
    y[4] =  0.0; y[5] = 0.0;
    y[6]  = -vx;    y[7]  = -vy;
    y[8]  = -vx;    y[9]  = -vy;
    y[10] =  2*vx;  y[11] =  2*vy;
}

static inline double rk_residual(const double* y, int k, double out[3]) {
    // k in {1,2,3}: body k at origin, other two i,j have vi = vj
    int idxk = 2*(k-1);
    int i1 = (k==1)?2:((k==2)?0:0);
    int i2 = (k==1)?4:((k==2)?4:2);
    out[0] = y[idxk];
    out[1] = y[idxk+1];
    // (vi - vj) . ri = 0 (since L=0, perpendicular component is automatic when rk=0,
    // wait: if rk != 0 slightly, use dot product with unit vector ri/|ri|, or full |vi-vj|!)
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
    while (t < T_target - 1e-13 && steps < 40000) {
        if (t + h > T_target) h = T_target - t;
        if (!dopri5_step(y, t, h, tol, &rmin2)) return false;
        if (rmin2 < 1e-8) return false;
        steps++;
    }
    if (rmin2_out) *rmin2_out = rmin2;
    return (fabs(t - T_target) < 1e-10);
}

// Refine (vx, vy, tau) for Fix(Rk) return using 3x3 finite-difference Newton
static bool refine_orbit(double& vx, double& vy, double& tau, int k, double& final_res, double& rmin_out) {
    double F[3], J[3][3];
    for (int iter = 0; iter < 16; ++iter) {
        if (vx < 0 || vy < 0 || vx*vx + vy*vy >= 5.0/6.0 - 1e-6 || tau <= 0.1) return false;
        double y0[12];
        init_state(vx, vy, y0);
        double rmin2 = 1e9;
        if (!integrate_to(y0, tau, 1e-11, &rmin2)) return false;
        double full_res = rk_residual(y0, k, F);
        final_res = full_res;
        rmin_out = sqrt(rmin2);
        if (full_res < 1e-10) return true;

        double eps = 1e-7;
        double y1[12], F1[3];
        // d/dvx
        init_state(vx+eps, vy, y1);
        if (!integrate_to(y1, tau, 1e-11)) return false;
        rk_residual(y1, k, F1);
        for (int r=0;r<3;++r) J[r][0] = (F1[r]-F[r])/eps;
        // d/dvy
        init_state(vx, vy+eps, y1);
        if (!integrate_to(y1, tau, 1e-11)) return false;
        rk_residual(y1, k, F1);
        for (int r=0;r<3;++r) J[r][1] = (F1[r]-F[r])/eps;
        // d/dtau
        memcpy(y1, y0, sizeof(y0));
        double dy[12]; rhs12(y0, dy);
        for (int i=0;i<12;++i) y1[i] = y0[i] + eps*dy[i];
        rk_residual(y1, k, F1);
        for (int r=0;r<3;++r) J[r][2] = (F1[r]-F[r])/eps;

        // Solve 3x3 linear system J * d = -F
        double A[3][4];
        for (int r=0;r<3;++r) {
            for (int c=0;c<3;++c) A[r][c] = J[r][c];
            A[r][3] = -F[r];
        }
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
        double alpha = (step_norm > 0.05) ? (0.05 / step_norm) : 1.0;
        vx += alpha*d[0]; vy += alpha*d[1]; tau += alpha*d[2];
    }
    return final_res < 1e-9;
}

// Reduced Hamiltonian (q1, q2, q3, p1, p2, p3) for monodromy on Poincare section q3 = 0
static inline void reduced_rhs(const double z[6], double dz[6]) {
    double q1=z[0], q2=z[1], q3=z[2], p1=z[3], p2=z[4], p3=z[5];
    double A = q2*p3 - q3*p2;
    double iq1 = 1.0/q1, iq1_2 = iq1*iq1, iq1_3 = iq1_2*iq1;
    // H = p1^2 + A^2/q1^2 + p2^2 + p3^2 + p1*p2 - A*p3/q1 - 1/q1 - 1/r13 - 1/r23
    // r13^2 = q2^2 + q3^2, r23^2 = (q2-q1)^2 + q3^2
    double r13_2 = q2*q2 + q3*q3;
    double dq = q2 - q1;
    double r23_2 = dq*dq + q3*q3;
    double ir13_3 = 1.0 / (r13_2 * sqrt(r13_2));
    double ir23_3 = 1.0 / (r23_2 * sqrt(r23_2));

    double dH_dA = 2.0*A*iq1_2 - p3*iq1;
    // dq/dt = dH/dp
    dz[0] = 2.0*p1 + p2;
    dz[1] = 2.0*p2 + p1 + dH_dA*(-q3);
    dz[2] = 2.0*p3 - A*iq1 + dH_dA*(q2);
    // dp/dt = -dH/dq
    double dH_dq1 = -2.0*A*A*iq1_3 + A*p3*iq1_2 + iq1_2 - dq*ir23_3;
    double dH_dq2 = dH_dA*p3 + q2*ir13_3 + dq*ir23_3;
    double dH_dq3 = dH_dA*(-p2) + q3*ir13_3 + q3*ir23_3;
    dz[3] = -dH_dq1;
    dz[4] = -dH_dq2;
    dz[5] = -dH_dq3;
}

static inline double reduced_H(const double z[6]) {
    double q1=z[0], q2=z[1], q3=z[2], p1=z[3], p2=z[4], p3=z[5];
    double A = q2*p3 - q3*p2;
    double dq = q2 - q1;
    return p1*p1 + (A*A)/(q1*q1) + p2*p2 + p3*p3 + p1*p2 - (A*p3)/q1
           - 1.0/q1 - 1.0/sqrt(q2*q2+q3*q3) - 1.0/sqrt(dq*dq+q3*q3);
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
    for (int att=0; att<25; ++att) {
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

// Compute Poincare return map on q3 = 0 at fixed energy E, near T_period
static bool poincare_map(double E, const double u[4], double T_approx, double u_out[4]) {
    // u = (q1, q2, p1, p2), q3 = 0; solve H(q1, q2, 0, p1, p2, p3) = E for p3 > 0
    // At q3 = 0: A = q2*p3, so H = (1 + q2^2/q1^2 - q2/q1) p3^2 + p1^2 + p2^2 + p1*p2 - 1/q1 - 1/|q2| - 1/|q2-q1|
    double q1=u[0], q2=u[1], p1=u[2], p2=u[3];
    double c = 1.0 + (q2*q2)/(q1*q1) - q2/q1;
    double rhs_val = E - (p1*p1 + p2*p2 + p1*p2 - 1.0/q1 - 1.0/fabs(q2) - 1.0/fabs(q2-q1));
    if (rhs_val <= 0 || c <= 0) return false;
    double p3 = sqrt(rhs_val / c);
    double z[6] = {q1, q2, 0.0, p1, p2, p3};
    double t = 0.0, h = 0.005;
    double T_pre = T_approx - 0.02;
    int steps = 0;
    while (t < T_pre && steps < 400000) {
        if (t + h > T_pre) h = T_pre - t;
        if (!reduced_dopri5_step(z, t, h, 1e-13)) return false;
        steps++;
    }
    // Step to T_approx then Newton-step on q3 = 0
    while (t < T_approx && steps < 400000) {
        if (t + h > T_approx) h = T_approx - t;
        if (!reduced_dopri5_step(z, t, h, 1e-13)) return false;
        steps++;
    }
    for (int it=0; it<12; ++it) {
        double dz[6]; reduced_rhs(z, dz);
        if (fabs(z[2]) < 1e-14) break;
        double dt = -z[2] / dz[2];
        if (fabs(dt) > 0.1) return false;
        // RK4 step of size dt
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
    return fabs(z[2]) < 1e-12;
}

// Compute 4x4 symplectic monodromy DP and stability indices mu1, mu2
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
    // Check symplecticity M^T J M = J
    double J[4][4] = {{0,0,1,0},{0,0,0,1},{-1,0,0,0},{0,-1,0,0}};
    symp_err = 0.0;
    for (int i=0;i<4;++i) for (int j=0;j<4;++j) {
        double v = 0.0;
        for (int a=0;a<4;++a) for (int b=0;b<4;++b) v += M[a][i]*J[a][b]*M[b][j];
        symp_err = max(symp_err, fabs(v - J[i][j]));
    }
    // Trace t = tr(M), s = (tr(M)^2 - tr(M^2))/2
    double tr1 = M[0][0]+M[1][1]+M[2][2]+M[3][3];
    double tr2 = 0.0;
    for (int i=0;i<4;++i) for (int j=0;j<4;++j) tr2 += M[i][j]*M[j][i];
    double s = 0.5*(tr1*tr1 - tr2);
    // mu^2 - tr1 * mu + (s - 2) = 0
    double disc = tr1*tr1 - 4.0*(s - 2.0);
    if (disc <= 0.0) {
        stable = false; mu1 = mu2 = 1e9;
        return true;
    }
    double sd = sqrt(disc);
    mu1 = 0.5*(tr1 - sd);
    mu2 = 0.5*(tr1 + sd);
    stable = (mu1 > -2.0 && mu1 < 2.0 && mu2 > -2.0 && mu2 < 2.0);
    return true;
}

// Compute reduced syzygy word and canonical primitive root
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
            nw.pop_back();
            nw.erase(nw.begin());
            changed = true;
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
    // Minimum over all cyclic shifts, reversals, and S3 relabelings of {1,2,3}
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
    // t=0 is a syzygy with body 3 in the middle!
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
        if (!dopri5_step(y, t, h_use, 1e-11, &rmin2)) break;
        h = min(0.005, h_use);
        double cur_a = cross_area(y);
        if (t_prev > 1e-4 && t < T - 1e-4 && prev_a * cur_a < 0.0) {
            // linear interp to zero crossing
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

struct OrbitHit {
    int k;
    double vx, vy, tau, T, rmin, mu1, mu2, symp_err, res;
    bool stable;
    string word, root, canon_root;
};

int main(int argc, char** argv) {
    // Mode 1: Global grid search across entire bounded region
    // Mode 2: Focused search in specified box [vx0, vx1] x [vy0, vy1] up to tau_max
    double vx_min = 0.005, vx_max = 0.90;
    double vy_min = 0.005, vy_max = 0.90;
    int Nx = 220, Ny = 220;
    double tau_max_k3 = 16.0;
    double tau_max_chor = 20.0;
    if (argc >= 7) {
        vx_min = atof(argv[1]); vx_max = atof(argv[2]);
        vy_min = atof(argv[3]); vy_max = atof(argv[4]);
        Nx = atoi(argv[5]); Ny = atoi(argv[6]);
        if (argc >= 8) tau_max_chor = atof(argv[7]);
        if (argc >= 9) tau_max_k3 = atof(argv[8]);
    }
    double tau_max = max(tau_max_k3, tau_max_chor);

    fprintf(stderr, "Scanning [%g,%g]x[%g,%g] (%dx%d), tau_k3<=%g, tau_chor<=%g on %d threads...\n",
            vx_min, vx_max, vy_min, vy_max, Nx, Ny, tau_max_k3, tau_max_chor, omp_get_max_threads());

    struct Cand { int k; double vx, vy, tau, d; };
    vector<Cand> cands;

    #pragma omp parallel
    {
        vector<Cand> local_cands;
        #pragma omp for schedule(dynamic, 4)
        for (int ix = 0; ix < Nx; ++ix) {
            double vx = vx_min + (vx_max - vx_min) * (ix + 0.5) / Nx;
            for (int iy = 0; iy < Ny; ++iy) {
                double vy = vy_min + (vy_max - vy_min) * (iy + 0.5) / Ny;
                if (vx*vx + vy*vy >= 5.0/6.0 - 0.01) continue;

                double y[12];
                init_state(vx, vy, y);
                double t = 0.0, h = 0.01, rmin2 = 1e9;
                double prev_d[3] = {1e9, 1e9, 1e9}, prev2_d[3] = {1e9, 1e9, 1e9};
                double prev_t = 0.0;
                int steps = 0;
                while (t < tau_max && steps < 60000) {
                    if (!dopri5_step(y, t, h, 1e-8, &rmin2)) break;
                    if (rmin2 < 1e-6) break;
                    // Check escape
                    double rmax2 = y[0]*y[0]+y[1]*y[1] + y[2]*y[2]+y[3]*y[3] + y[4]*y[4]+y[5]*y[5];
                    if (rmax2 > 400.0) break;

                    double dummy[3];
                    for (int kk = 1; kk <= 3; ++kk) {
                        if (kk == 3 && t > tau_max_k3) continue;
                        if (kk < 3 && t > tau_max_chor) continue;
                        double d = rk_residual(y, kk, dummy);
                        if (t > 0.3 && prev_d[kk-1] < 0.08 && prev_d[kk-1] < prev2_d[kk-1] && prev_d[kk-1] < d) {
                            local_cands.push_back({kk, vx, vy, prev_t, prev_d[kk-1]});
                        }
                        prev2_d[kk-1] = prev_d[kk-1];
                        prev_d[kk-1] = d;
                    }
                    prev_t = t;
                    steps++;
                }
            }
        }
        #pragma omp critical
        cands.insert(cands.end(), local_cands.begin(), local_cands.end());
    }

    fprintf(stderr, "Found %zu raw candidates; refining with Newton...\n", cands.size());

    // Deduplicate coarse candidates by binning before Newton (keep best d per bin)
    sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b){ return a.d < b.d; });
    vector<Cand> dedup_cands;
    dedup_cands.reserve(2000);
    for (const auto& c : cands) {
        if (c.d > 0.05) continue;
        bool near = false;
        for (const auto& u : dedup_cands) {
            if (u.k == c.k && fabs(u.vx - c.vx) < 0.008 && fabs(u.vy - c.vy) < 0.008 && fabs(u.tau - c.tau) < 0.15) {
                near = true; break;
            }
        }
        if (!near) dedup_cands.push_back(c);
    }
    fprintf(stderr, "Deduplicated %zu -> %zu candidates; refining with Newton...\n", cands.size(), dedup_cands.size());
    cands.swap(dedup_cands);
    vector<OrbitHit> hits;

    #pragma omp parallel
    {
        vector<OrbitHit> local_hits;
        #pragma omp for schedule(dynamic, 4)
        for (size_t idx = 0; idx < cands.size(); ++idx) {
            double vx = cands[idx].vx, vy = cands[idx].vy, tau = cands[idx].tau;
            int k = cands[idx].k;
            double res = 1e9, rmin = 0.0;
            if (!refine_orbit(vx, vy, tau, k, res, rmin)) continue;
            if (res > 1e-10) continue;
            if (k == 3 && tau > tau_max_k3 + 0.01) continue;
            if (k < 3 && tau > tau_max_chor + 0.01) continue;
            double T = (k == 3) ? (2.0 * tau) : (6.0 * tau);
            double mu1=0, mu2=0, symp_err=0;
            bool stable=false;
            if (!compute_stability(vx, vy, T, mu1, mu2, stable, symp_err)) continue;
            if (!stable && k == 3) continue; // keep all choreographies (even unstable) for inspection, but only stable k=3
            string w = compute_syzygy_word(vx, vy, T);
            string rt = primitive_root(w);
            string crt = canonical_root(rt);
            local_hits.push_back({k, vx, vy, tau, T, rmin, mu1, mu2, symp_err, res, stable, w, rt, crt});
        }
        #pragma omp critical
        hits.insert(hits.end(), local_hits.begin(), local_hits.end());
    }

    // Deduplicate refined hits by (k, vx, vy, T) within 1e-4
    sort(hits.begin(), hits.end(), [](const OrbitHit& a, const OrbitHit& b) {
        if (a.k != b.k) return a.k < b.k;
        return a.T < b.T;
    });
    vector<OrbitHit> uniq;
    for (const auto& h : hits) {
        bool dup = false;
        for (const auto& u : uniq) {
            if (u.k == h.k && fabs(u.vx - h.vx) < 1e-4 && fabs(u.vy - h.vy) < 1e-4 && fabs(u.T - h.T) < 1e-3) {
                dup = true; break;
            }
        }
        if (!dup) uniq.push_back(h);
    }

    printf("=== UNIQUE HITS: %zu ===\n", uniq.size());
    printf("k | stab |      vx      |      vy      |    tau    |     T     |   rmin   |    mu1     |    mu2     | symp_err | canon_root (len)\n");
    for (const auto& h : uniq) {
        printf("%d |  %s   | %12.9f | %12.9f | %9.5f | %9.5f | %8.5f | %10.6f | %10.6f | %8.1e | %s (%zu) [wordlen=%zu]\n",
               h.k, h.stable ? "Y" : "N", h.vx, h.vy, h.tau, h.T, h.rmin,
               h.mu1, h.mu2, h.symp_err, h.canon_root.c_str(), h.canon_root.size(), h.word.size());
    }
    return 0;
}
