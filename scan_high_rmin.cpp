// Clean-room search specifically targeting high-rmin (rmin >= 0.06) linearly stable
// non-123 orbits (k = 1, 2, 3) across the entire (vx, vy) plane up to tau <= 45.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <omp.h>

using namespace std;

static inline void rhs12(const double y[12], double dy[12]) {
    double x1=y[0], y1=y[1], x2=y[2], y2=y[3], x3=y[4], y3=y[5];
    dy[0]=y[6]; dy[1]=y[7]; dy[2]=y[8]; dy[3]=y[9]; dy[4]=y[10]; dy[5]=y[11];
    double dx12=x2-x1, dy12=y2-y1, r12_2=dx12*dx12+dy12*dy12;
    double dx13=x3-x1, dy13=y3-y1, r13_2=dx13*dx13+dy13*dy13;
    double dx23=x3-x2, dy23=y3-y2, r23_2=dx23*dx23+dy23*dy23;
    double i12 = 1.0/(r12_2*sqrt(r12_2));
    double i13 = 1.0/(r13_2*sqrt(r13_2));
    double i23 = 1.0/(r23_2*sqrt(r23_2));
    dy[6]  =  dx12*i12 + dx13*i13;
    dy[7]  =  dy12*i12 + dy13*i13;
    dy[8]  = -dx12*i12 + dx23*i23;
    dy[9]  = -dy12*i12 + dy23*i23;
    dy[10] = -dx13*i13 - dx23*i23;
    dy[11] = -dy13*i13 - dy23*i23;
}

static inline double min_r2_12(const double y[12]) {
    double dx12=y[2]-y[0], dy12=y[3]-y[1];
    double dx13=y[4]-y[0], dy13=y[5]-y[1];
    double dx23=y[4]-y[2], dy23=y[5]-y[3];
    return min({dx12*dx12+dy12*dy12, dx13*dx13+dy13*dy13, dx23*dx23+dy23*dy23});
}

static bool dopri5_step(double y[12], double& t, double& h, double tol, double* rmin2, double hmax=0.04) {
    static const double a21=1.0/5.0;
    static const double a31=3.0/40.0, a32=9.0/40.0;
    static const double a41=44.0/45.0, a42=-56.0/15.0, a43=32.0/9.0;
    static const double a51=19372.0/6561.0, a52=-25360.0/2187.0, a53=64448.0/6561.0, a54=-212.0/729.0;
    static const double a61=9017.0/3168.0, a62=-355.0/33.0, a63=46732.0/5247.0, a64=49.0/176.0, a65=-5103.0/18656.0;
    static const double a71=35.0/384.0, a73=500.0/1113.0, a74=125.0/192.0, a75=-2187.0/6784.0, a76=11.0/84.0;
    static const double e1=71.0/57600.0, e3=-71.0/16695.0, e4=71.0/1920.0, e5=-17253.0/339200.0, e6=22.0/525.0, e7=-1.0/40.0;
    double k1[12], k2[12], k3[12], k4[12], k5[12], k6[12], k7[12], yt[12];
    rhs12(y, k1);
    for (int att=0; att<20; ++att) {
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
            double sc = tol*(1.0 + fabs(y[i]) + fabs(yt[i]));
            err += (ei/sc)*(ei/sc);
        }
        err = sqrt(err/12.0);
        if (!isfinite(err)) { h *= 0.25; continue; }
        if (err <= 1.0) {
            memcpy(y, yt, 12*sizeof(double));
            t += h;
            if (rmin2) { double r2 = min_r2_12(y); if (r2 < *rmin2) *rmin2 = r2; }
            h = min(hmax, h * ((err==0.0)?4.0:min(4.0, max(0.2, 0.9*pow(err, -0.2)))));
            return true;
        }
        h *= max(0.1, min(0.5, 0.9*pow(err, -0.25)));
    }
    return false;
}

static inline void init_state(double vx, double vy, double y[12]) {
    y[0]=-1.0; y[1]=0.0; y[2]=1.0; y[3]=0.0; y[4]=0.0; y[5]=0.0;
    y[6]=vx; y[7]=vy; y[8]=vx; y[9]=vy; y[10]=-2.0*vx; y[11]=-2.0*vy;
}

static inline double rk_residual(const double y[12], int k, double F[3]) {
    int a = (k==1)?1:((k==2)?0:0);
    int b = (k==1)?2:((k==2)?2:1);
    int c = k-1;
    double xa=y[2*a], ya=y[2*a+1], xb=y[2*b], yb=y[2*b+1], xc=y[2*c], yc=y[2*c+1];
    double vxa=y[6+2*a], vya=y[6+2*a+1], vxb=y[6+2*b], vyb=y[6+2*b+1];
    double ux=xb-xa, uy=yb-ya;
    double r = sqrt(ux*ux + uy*uy);
    if (r < 1e-12) { F[0]=F[1]=F[2]=1e6; return 1e6; }
    double ex=ux/r, ey=uy/r;
    double nx=-ey, ny=ex;
    F[0] = (xc-xa)*nx + (yc-ya)*ny;
    F[1] = (xc-xa)*ex + (yc-ya)*ey - 0.5*r;
    F[2] = (vxa-vxb)*ex + (vya-vyb)*ey;
    double f3 = (vxa-vxb)*nx + (vya-vyb)*ny;
    return sqrt(F[0]*F[0] + F[1]*F[1] + F[2]*F[2] + f3*f3);
}

static bool integrate_to(double y[12], double T_target, double tol, double* rmin2_out=nullptr) {
    double t = 0.0, h = 0.005, rmin2 = 1e9;
    int steps = 0;
    while (t < T_target - 1e-14 && steps < 400000) {
        if (t + h > T_target) h = T_target - t;
        if (!dopri5_step(y, t, h, tol, &rmin2, 0.04)) return false;
        if (rmin2 < 1e-7) return false;
        steps++;
    }
    if (rmin2_out) *rmin2_out = rmin2;
    return (fabs(t - T_target) < 1e-10);
}

static bool refine_orbit(double& vx, double& vy, double& tau, int k, double& final_res, double& rmin_out) {
    double F[3], J[3][3];
    for (int iter = 0; iter < 20; ++iter) {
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
        double alpha = (step_norm > 0.05) ? (0.05 / step_norm) : 1.0;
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
            h = min(0.03, h * ((err==0.0)?4.0:min(4.0, max(0.2, 0.9*pow(err, -0.2)))));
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
        if (!reduced_dopri5_step(z, t, h, 1e-13)) return false;
        steps++;
    }
    for (int it = 0; it < 12; ++it) {
        double dz[6]; reduced_rhs(z, dz);
        if (fabs(dz[2]) < 1e-12) return false;
        double dt = -z[2] / dz[2];
        if (fabs(dt) < 1e-14) break;
        double dir = (dt > 0) ? 1.0 : -1.0;
        double rem = fabs(dt);
        double ts = 0.0, hs = min(rem, 0.005);
        while (ts < rem - 1e-15) {
            if (ts + hs > rem) hs = rem - ts;
            double hh = dir * hs;
            double k1[6], k2[6], k3[6], k4[6], zt[6];
            reduced_rhs(z, k1);
            for (int i=0;i<6;++i) zt[i] = z[i] + 0.5*hh*k1[i];
            reduced_rhs(zt, k2);
            for (int i=0;i<6;++i) zt[i] = z[i] + 0.5*hh*k2[i];
            reduced_rhs(zt, k3);
            for (int i=0;i<6;++i) zt[i] = z[i] + hh*k3[i];
            reduced_rhs(zt, k4);
            for (int i=0;i<6;++i) z[i] += (hh/6.0)*(k1[i]+2*k2[i]+2*k3[i]+k4[i]);
            ts += hs;
        }
    }
    u_out[0]=z[0]; u_out[1]=z[1]; u_out[2]=z[3]; u_out[3]=z[4];
    return true;
}

static bool compute_stability(double vx, double vy, double T, double& mu1, double& mu2, bool& stable, double& symp_err) {
    double E = 3.0*(vx*vx + vy*vy) - 2.5;
    double u0[4] = {2.0, 1.0, -vx, 2.0*vx};
    double M[4][4];
    double eps = 1e-6;
    for (int j = 0; j < 4; ++j) {
        double up[4], um[4], fp[4], fm[4];
        for (int i=0;i<4;++i) { up[i]=u0[i]; um[i]=u0[i]; }
        up[j] += eps; um[j] -= eps;
        if (!poincare_map(E, up, T, fp)) return false;
        if (!poincare_map(E, um, T, fm)) return false;
        for (int i=0;i<4;++i) M[i][j] = (fp[i]-fm[i])/(2.0*eps);
    }
    static const double J[4][4] = {{0,0,1,0},{0,0,0,1},{-1,0,0,0},{0,-1,0,0}};
    symp_err = 0.0;
    for (int a=0;a<4;++a) for (int b=0;b<4;++b) {
        double val = -J[a][b];
        for (int c=0;c<4;++c) for (int d=0;d<4;++d) val += M[c][a]*J[c][d]*M[d][b];
        symp_err = max(symp_err, fabs(val));
    }
    double tr = M[0][0]+M[1][1]+M[2][2]+M[3][3];
    double tr2 = 0.0;
    for (int i=0;i<4;++i) for (int j=0;j<4;++j) tr2 += M[i][j]*M[j][i];
    double s = 0.5*(tr*tr - tr2);
    double disc = tr*tr - 4.0*(s - 2.0);
    if (disc <= 0.0) { stable = false; mu1 = mu2 = 1e9; return true; }
    mu1 = 0.5*(tr - sqrt(disc));
    mu2 = 0.5*(tr + sqrt(disc));
    stable = (mu1 > -2.0 && mu1 < 2.0 && mu2 > -2.0 && mu2 < 2.0);
    return true;
}

static string compute_syzygy_word(double vx, double vy, double T) {
    double y[12]; init_state(vx, vy, y);
    auto cross_area = [](const double s[12]) {
        return (s[2]-s[0])*(s[5]-s[1]) - (s[3]-s[1])*(s[4]-s[0]);
    };
    auto letter = [](const double s[12]) -> char {
        double ux=s[2]-s[0], uy=s[3]-s[1];
        double r2 = ux*ux+uy*uy;
        double proj = ((s[4]-s[0])*ux + (s[5]-s[1])*uy) / r2;
        if (proj < 0.0) return '1';
        if (proj > 1.0) return '2';
        return '3';
    };
    string w;
    w.push_back('3');
    double t = 0.0, h = 0.005, prev_a = 0.0;
    double prev_y[12]; memcpy(prev_y, y, sizeof(y));
    int steps = 0;
    while (t < T - 1e-12 && steps < 400000) {
        if (t + h > T) h = T - t;
        if (!dopri5_step(y, t, h, 1e-11, nullptr, 0.02)) break;
        double a = cross_area(y);
        if (t > 1e-4 && t < T - 1e-4 && ((prev_a < 0 && a >= 0) || (prev_a > 0 && a <= 0))) {
            double frac = fabs(prev_a) / (fabs(prev_a) + fabs(a) + 1e-30);
            double ym[12];
            for (int i=0;i<12;++i) ym[i] = prev_y[i] + frac*(y[i]-prev_y[i]);
            char ch = letter(ym);
            if (w.empty() || w.back() != ch) w.push_back(ch);
        }
        prev_a = a;
        memcpy(prev_y, y, sizeof(y));
        steps++;
    }
    while (w.size() > 1 && w.front() == w.back()) w.pop_back();
    return w;
}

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
        if (rev) reverse(s.begin(), s.end());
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

int main() {
    // Scan the high-rmin region [0.25, 0.85] x [0.20, 0.80] (150x150) for k=3 with tau <= 45 and rmin >= 0.08
    // AND check if ANY k=3 orbit has tau <= 16 and rmin >= 0.08!
    const int NX = 160, NY = 160;
    struct Cand { double vx, vy, tau, d, rmin; };
    vector<Cand> cands;
    #pragma omp parallel
    {
        vector<Cand> loc;
        #pragma omp for schedule(dynamic, 2)
        for (int ix = 0; ix < NX; ++ix) {
            double vx = 0.15 + (0.85 - 0.15) * (ix + 0.5) / NX;
            for (int iy = 0; iy < NY; ++iy) {
                double vy = 0.15 + (0.80 - 0.15) * (iy + 0.5) / NY;
                double E = 3.0*(vx*vx + vy*vy) - 2.5;
                if (E >= -0.08) continue;
                double y[12]; init_state(vx, vy, y);
                double t = 0.0, h = 0.01, rmin2 = 1e9;
                double prev_d = 1e9, prev2_d = 1e9, prev_t = 0.0;
                int steps = 0;
                while (t < 45.0 && steps < 40000) {
                    if (!dopri5_step(y, t, h, 1e-8, &rmin2, 0.03)) break;
                    if (rmin2 < 0.06*0.06) break; // ONLY keep high-rmin orbits!
                    double dummy[3];
                    double d = rk_residual(y, 3, dummy);
                    if (t > 1.5 && prev_d < 0.08 && prev_d < prev2_d && prev_d < d) {
                        loc.push_back({vx, vy, prev_t, prev_d, sqrt(rmin2)});
                    }
                    prev2_d = prev_d; prev_d = d; prev_t = t;
                    steps++;
                }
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
            if (fabs(u.vx-c.vx)<0.005 && fabs(u.vy-c.vy)<0.005 && fabs(u.tau-c.tau)<0.15) { near=true; break; }
        }
        if (!near) dc.push_back(c);
    }
    fprintf(stderr, "High-rmin scan: %zu raw -> %zu dedup candidates; refining...\n", cands.size(), dc.size());

    struct Hit { double vx, vy, tau, T, rmin, mu1, mu2, symp_err; string root; size_t wlen; };
    vector<Hit> hits;
    #pragma omp parallel
    {
        vector<Hit> loc;
        #pragma omp for schedule(dynamic, 4)
        for (size_t i = 0; i < dc.size(); ++i) {
            double vx=dc[i].vx, vy=dc[i].vy, tau=dc[i].tau, res=1e9, rmin=0;
            if (!refine_orbit(vx, vy, tau, 3, res, rmin) || res > 1e-9 || rmin < 0.06) continue;
            double T = 2.0*tau;
            string w = compute_syzygy_word(vx, vy, T);
            string crt = canonical_root(primitive_root(w));
            if (crt == "123") continue;
            double mu1=0, mu2=0, symp_err=0; bool stable=false;
            if (!compute_stability(vx, vy, T, mu1, mu2, stable, symp_err)) continue;
            if (!stable) continue;
            loc.push_back({vx, vy, tau, T, rmin, mu1, mu2, symp_err, crt, w.size()});
        }
        #pragma omp critical
        hits.insert(hits.end(), loc.begin(), loc.end());
    }

    sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b){
        if (a.tau <= 16.0 != b.tau <= 16.0) return a.tau <= 16.0;
        return a.rmin > b.rmin;
    });
    vector<Hit> uniq;
    for (const auto& h : hits) {
        bool dup = false;
        for (const auto& u : uniq) {
            if (fabs(u.vx-h.vx)<1e-4 && fabs(u.vy-h.vy)<1e-4 && fabs(u.T-h.T)<1e-3) { dup=true; break; }
        }
        if (!dup) uniq.push_back(h);
    }

    printf("=== LINEARLY STABLE NON-123 k=3 ORBITS WITH rmin >= 0.06 (tau <= 45): %zu ===\n", uniq.size());
    printf("     vx      |      vy      |    tau    |     T     |   rmin   |    mu1     |    mu2     | symp_err | canon_root (len)\n");
    for (const auto& h : uniq) {
        printf("%12.9f | %12.9f | %9.5f | %9.5f | %8.5f | %10.6f | %10.6f | %8.1e | %s (%zu) [w=%zu]\n",
               h.vx, h.vy, h.tau, h.T, h.rmin, h.mu1, h.mu2, h.symp_err, h.root.c_str(), h.root.size(), h.wlen);
    }
    return 0;
}
