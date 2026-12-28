// Standalone zero-dependency C++17 local gyrokinetic ITG/TEM/UM/ETG
// dispersion and quasilinear transport solver for PC-1317 (PC-001317).
//
// Physics included:
//  - Weideman (1994) N=40 Faddeeva w(z) and plasma dispersion Z(z)=i*sqrt(pi)*w(z)
//  - Exact AGM complete elliptic integrals K(m), E(m) and pitch-angle precession H(m)
//  - Exponentially scaled modified Bessel Gamma_0(b) = exp(-b) I_0(b)
//  - Full 2D (v_perp, v_par) kinetic ion response with exact FLR J_0^2, magnetic
//    curvature/grad-B drift, and exact analytic v_par integration via Z(z)
//  - Full 2D (v_perp, v_par) kinetic passing-electron response with FLR and transit
//    Landau resonance (smoothly bridging sw-TEM to ETG)
//  - Bounce-averaged trapped-electron response in three modes:
//      (0) Chen & Chen (2022) constant-H collisionless reduced model
//      (1) Exact pitch-angle + energy integral with energy-dependent Krook nu(v)=nu0/v^3
//      (2) Exact self-adjoint bounce-averaged Lorentz pitch-angle diffusion operator
//          solved via tridiagonal Thomas algorithm on m = kappa^2 in [0, 1]
//  - Quasilinear particle & total energy fluxes, exact ambipolarity check, and
//    Waltz ExB quench-rule scaling across (R/L_Te, R/L_n, nu_ei, s_hat, q, eps, Te/Ti).
//
// Sign convention: delta_phi ~ exp(-i*omega*t + i*k_y*y), omega normalized to c_s/R_0.
//   gamma = Im(omega) > 0: unstable
//   omega_r = Re(omega) > 0: electron diamagnetic direction (TEM, ETG)
//   omega_r = Re(omega) < 0: ion diamagnetic direction (ITG, UM)
//
// Compile: g++ -O2 -std=c++17 -Wall -Wextra -o tem_dispersion cpp/tem_dispersion.cpp
// (No external libraries; deterministic IEEE-754 double output.)

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

using cd = std::complex<double>;
constexpr double PI = 3.141592653589793238462643383279502884;
constexpr double SQRT_PI = 1.772453850905516027298167483341145182;

// ---------------------------------------------------------------------------
// 1. Weideman (1994) N=40 Faddeeva function w(z) = exp(-z^2) erfc(-i z)
//    Accurate to ~1e-14 across the entire complex plane.
// ---------------------------------------------------------------------------
cd faddeeva_w(cd z) {
    constexpr int N = 40;
    static const double Lw = std::sqrt(static_cast<double>(N) / std::sqrt(2.0));
    // Exact Weideman (1994) rational/Hilbert-projection expansion on t = L tan(theta/2):
    //   exp(-t^2) * (L - i*t) = sum_{n=-inf}^{inf} alpha_n * ((L + i*t)/(L - i*t))^n
    // Projecting to n >= 0 yields w(z) = 2 / (L - i*z) * sum_{n=0}^{N-1} alpha_n Z^n
    // with Z = (L + i*z)/(L - i*z), accurate to ~1e-14 in Im(z) >= 0.
    static const std::array<double, N> alpha = []() {
        std::array<double, N> al{};
        constexpr int Q = 512;
        for (int k = 0; k < Q; ++k) {
            double theta = -PI + 2.0 * PI * (static_cast<double>(k) + 0.5) / static_cast<double>(Q);
            double t = Lw * std::tan(0.5 * theta);
            double e = std::exp(-t * t);
            double cn = std::cos(theta), sn = std::sin(theta);
            double c_cur = 1.0, s_cur = 0.0;
            for (int n = 0; n < N; ++n) {
                al[n] += e * (Lw * c_cur - t * s_cur);
                double next_c = c_cur * cn - s_cur * sn;
                double next_s = s_cur * cn + c_cur * sn;
                c_cur = next_c;
                s_cur = next_s;
            }
        }
        for (int n = 0; n < N; ++n) al[n] /= static_cast<double>(Q);
        return al;
    }();

    if (z.imag() < 0.0) {
        return 2.0 * std::exp(-z * z) - faddeeva_w(-z);
    }
    const cd iz = cd(-z.imag(), z.real());
    const cd denom = Lw - iz;
    const cd Z = (Lw + iz) / denom;
    double p_re = alpha[N - 1], p_im = 0.0;
    const double zr = Z.real(), zi = Z.imag();
    for (int n = N - 2; n >= 0; --n) {
        double nr = p_re * zr - p_im * zi + alpha[n];
        double ni = p_re * zi + p_im * zr;
        p_re = nr;
        p_im = ni;
    }
    return 2.0 * cd(p_re, p_im) / denom;
}

inline cd plasma_Z(cd z) {
    return cd(0.0, SQRT_PI) * faddeeva_w(z);
}

// ---------------------------------------------------------------------------
// 2. Complete elliptic integrals K(m), E(m) via AGM (m = kappa^2 in [0, 1))
//    and pitch-angle precession factor H(m, s).
// ---------------------------------------------------------------------------
std::pair<double, double> ellip_KE(double m) {
    if (m <= 0.0) return {0.5 * PI, 0.5 * PI};
    if (m >= 1.0 - 1e-15) m = 1.0 - 1e-15;
    double a = 1.0;
    double b = std::sqrt(1.0 - m);
    double sum = 0.0;
    double pow2 = 1.0;
    for (int it = 0; it < 40; ++it) {
        double c = 0.5 * (a - b);
        sum += pow2 * c * c;
        double an = 0.5 * (a + b);
        double bn = std::sqrt(a * b);
        a = an;
        b = bn;
        pow2 *= 2.0;
        if (std::abs(a - b) <= 1e-15 * a) break;
    }
    double K = 0.5 * PI / a;
    double E = K * (1.0 - 0.5 * m - sum);
    // Exact AGM identity: E/K = 1 - sum_{n=0} 2^{n-1} c_n^2 where c_0 = sqrt(m),
    // wait: above started c_0 = (a_0-b_0)/2 = c_1! Add exact c_0^2/2 = m/2 term -> already included!
    return {K, E};
}

double precession_H(double m, double s_hat) {
    auto [K, E] = ellip_KE(m);
    double r = E / K;
    return 4.0 * s_hat * (r + m - 1.0) + (2.0 * r - 1.0);
}

// Exact Lorentz pitch-angle flux function p(m) = E(m) - (1-m) K(m)
double lorentz_p(double m) {
    if (m <= 0.0) return 0.0;
    auto [K, E] = ellip_KE(m);
    return E - (1.0 - m) * K;
}

// ---------------------------------------------------------------------------
// 3. Modified Bessel I_0, exponentially scaled Gamma_0(b) = exp(-b) I_0(b),
//    and ordinary Bessel J_0(x) (machine precision for all real args).
// ---------------------------------------------------------------------------
double gamma0(double b) {
    if (b <= 0.0) return 1.0;
    if (b <= 25.0) {
        double term = 1.0;
        double sum = 1.0;
        double bh = 0.5 * b;
        double bh2 = bh * bh;
        for (int k = 1; k < 100; ++k) {
            term *= bh2 / (static_cast<double>(k) * static_cast<double>(k));
            sum += term;
            if (term < 1e-16 * sum) break;
        }
        return std::exp(-b) * sum;
    }
    // Asymptotic expansion of exp(-b) I_0(b) = (1/sqrt(2*pi*b)) sum a_k / b^k
    double inv = 1.0 / (8.0 * b);
    double term = 1.0;
    double sum = 1.0;
    for (int k = 1; k <= 16; ++k) {
        double f = (2.0 * k - 1.0);
        term *= (f * f) * inv / static_cast<double>(k);
        sum += term;
        if (std::abs(term) < 1e-16) break;
    }
    return sum / std::sqrt(2.0 * PI * b);
}

double bessel_j0(double x) {
    return std::cyl_bessel_j(0, std::abs(x));
}

// ---------------------------------------------------------------------------
// 4. Quadrature tables (deterministic Gauss-Legendre & Gauss-Laguerre)
// ---------------------------------------------------------------------------
struct QuadRule {
    std::vector<double> x;
    std::vector<double> w;
};

QuadRule gauss_legendre(int n, double a, double b) {
    QuadRule q;
    q.x.resize(n);
    q.w.resize(n);
    int m = (n + 1) / 2;
    double xm = 0.5 * (b + a);
    double xl = 0.5 * (b - a);
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 40; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        q.x[i] = xm - xl * z;
        q.x[n - 1 - i] = xm + xl * z;
        double wi = 2.0 * xl / ((1.0 - z * z) * pp * pp);
        q.w[i] = wi;
        q.w[n - 1 - i] = wi;
    }
    return q;
}

// Precomputed bounce-averaged tables for trial mode Phi_0(theta) = 1 + cos(theta)
struct BounceTable {
    static constexpr double LAMBDA_PHI0 = 1.2122532172892382;
    std::vector<double> m;      // kappa^2 in (0, 1)
    std::vector<double> dm;     // quadrature weight on kappa^2
    std::vector<double> K;      // K(m)
    std::vector<double> phi_bar;// bounce-averaged Phi_0(m)
    std::vector<double> W;      // normalized weight sum W[i]*dm[i] = 1
    // Also store geometry averages of Phi_0(theta) = 1 + cos(theta)
    double avg_cos = 2.0 / 3.0;
    double avg_th_sin = 0.0;
    double avg_th2 = 0.0;
    double kpar_factor = 1.0 / std::sqrt(3.0); // sqrt(<|Phi'|^2>/<|Phi|^2>)
};

BounceTable build_bounce_table(int Nm = 36) {
    BounceTable bt;
    // Use m = 1 - t^2 with Gauss-Legendre in t in (0, 1): removes log singularity at m=1!
    QuadRule qt = gauss_legendre(Nm, 0.0, 1.0);
    QuadRule qa = gauss_legendre(40, 0.0, 0.5 * PI);
    bt.m.resize(Nm);
    bt.dm.resize(Nm);
    bt.K.resize(Nm);
    bt.phi_bar.resize(Nm);
    bt.W.resize(Nm);
    double wsum = 0.0;
    for (int i = 0; i < Nm; ++i) {
        double t = qt.x[i];
        double m = 1.0 - t * t;
        double dm = 2.0 * t * qt.w[i];
        auto [K, E] = ellip_KE(m);
        (void)E;
        double k = std::sqrt(m);
        double pb = 0.0;
        for (int j = 0; j < static_cast<int>(qa.x.size()); ++j) {
            double sa = std::sin(qa.x[j]);
            double th = 2.0 * std::asin(k * sa);
            pb += qa.w[j] * (1.0 + std::cos(th)) / std::sqrt(1.0 - m * sa * sa);
        }
        pb /= K;
        bt.m[i] = m;
        bt.dm[i] = dm;
        bt.K[i] = K;
        bt.phi_bar[i] = pb;
        bt.W[i] = 4.0 * K * pb * pb;
        wsum += bt.W[i] * dm;
    }
    for (int i = 0; i < Nm; ++i) bt.W[i] /= wsum;

    // Geometry averages over Phi_0(theta) = 1 + cos(theta) on [-pi, pi]
    QuadRule qth = gauss_legendre(64, -PI, PI);
    double nrm = 0.0, s_cos = 0.0, s_ts = 0.0, s_t2 = 0.0;
    for (int i = 0; i < static_cast<int>(qth.x.size()); ++i) {
        double th = qth.x[i];
        double p2 = std::pow(1.0 + std::cos(th), 2.0) * qth.w[i];
        nrm += p2;
        s_cos += p2 * std::cos(th);
        s_ts += p2 * th * std::sin(th);
        s_t2 += p2 * th * th;
    }
    bt.avg_cos = s_cos / nrm;
    bt.avg_th_sin = s_ts / nrm;
    bt.avg_th2 = s_t2 / nrm;
    bt.kpar_factor = 1.0 / std::sqrt(3.0);
    return bt;
}

// ---------------------------------------------------------------------------
// 5. Physics parameters & response evaluators
// ---------------------------------------------------------------------------
struct Params {
    double R_Ln = 3.0;
    double R_LTe = 10.0;
    double R_LTi = 3.0;
    double tau = 1.0;        // Te / Ti
    double eps = 0.18;       // r / R0
    double s_hat = 0.8;      // magnetic shear
    double q = 2.0;          // safety factor
    double nu_eff = 0.0;     // effective electron detrapping frequency in units of c_s/R0
    double mu_mass = 3672.3; // m_i / m_e (Deuterium default; 1836.15 for H; 400 for LTX reduced)
    int te_mode = 1;         // 0: Chen&Chen const-H collisionless, 1: exact H(m)+Krook nu/v^3, 2: exact Lorentz pitch-angle diffusion
    bool use_flr_geom = true;// include <theta^2> and <G> from Phi_0(theta)=1+cos(theta)
    bool adiabatic_ions = false;
    bool adiabatic_pe = false;
    bool disable_te = false;   // if true, set f_t = 0 (passing-electron + ion ablation)
    bool small_eps_ft = false; // if true, use sqrt(2*eps) to match 2112.10391v1 Eq. (17)
    double lambda0_cc = 1.2;   // used only in te_mode==0
    double H_override = -1.0;  // if > 0, override H(m) with constant
};

struct SpeciesMoments {
    cd G0{0.0, 0.0}; // density response moment <...>
    cd G2{0.0, 0.0}; // energy response moment <v^2 ...>
};

// Exact analytic v_par integral of (1/sqrt(pi)) int exp(-t^2) (c0 + c1*t^2) / (w - d0 - d2*t^2 - kp*t) dt
// for Im(w) > 0 (guaranteed one root in UHP, one in LHP).
std::pair<cd, cd> vpar_integrals(cd w_eff, double d2, double kp, cd c0, cd c1) {
    // Denominator: -d2 * t^2 - kp * t + w_eff
    if (std::abs(d2) < 1e-13) {
        if (std::abs(kp) < 1e-13) {
            cd inv = 1.0 / w_eff;
            return {c0 * inv, c1 * 0.5 * inv};
        }
        // Linear: w_eff - kp*t = -kp * (t - zeta), zeta = w_eff / kp
        cd zeta = w_eff / kp;
        cd I0 = (kp > 0.0) ? plasma_Z(zeta) : -plasma_Z(-zeta);
        cd I0_full = (-1.0 / kp) * I0;
        // int (1/sqrt(pi)) e^{-t^2} t^2 / (t - zeta) dt = zeta * (1 + zeta * I0)
        // Since t^2/(t-zeta) = t + zeta + zeta^2/(t-zeta), integral = zeta + zeta^2 * I0
        cd I2_full = (-1.0 / kp) * (zeta + zeta * zeta * I0);
        return {c0 * I0_full, c1 * I2_full};
    }
    // Quadratic: A t^2 + B t + C = -d2 t^2 - kp t + w_eff
    const cd A(-d2, 0.0);
    const cd B(-kp, 0.0);
    const cd C = w_eff;
    cd disc = std::sqrt(B * B - 4.0 * A * C);
    cd r1 = (-B + disc) / (2.0 * A);
    cd r2 = (-B - disc) / (2.0 * A);
    // Ensure we handle exact half-plane signs for each root
    auto cauchy_I0 = [](cd r) -> cd {
        if (r.imag() > 0.0) return plasma_Z(r);
        if (r.imag() < 0.0) return -plasma_Z(-r);
        return plasma_Z(r);
    };
    cd Z1 = cauchy_I0(r1);
    cd Z2 = cauchy_I0(r2);
    cd dr = r1 - r2;
    cd J0, J2;
    if (std::abs(dr) < 1e-10) {
        // Near-coalescent fallback: direct 24-pt? Only occurs if Im(w)~0 and disc~0
        cd rm = 0.5 * (r1 + r2);
        cd Zm = cauchy_I0(rm);
        // d/dr Z(r) = -2*(1 + r*Z(r))
        cd dZ = -2.0 * (1.0 + rm * Zm);
        J0 = dZ / A;
        // d/dr (r + r^2 Z(r)) = 1 + 2*r*Z + r^2 * dZ
        J2 = (1.0 + 2.0 * rm * Zm + rm * rm * dZ) / A;
    } else {
        J0 = (Z1 - Z2) / (A * dr);
        // t^2 / ((t-r1)(t-r2)) = 1 + (r1^2/(t-r1) - r2^2/(t-r2))/(r1-r2)
        // int (1/sqrt(pi)) e^{-t^2} [1 + ...] = 1 + (r1^2 Z1 - r2^2 Z2) / (r1-r2)
        J2 = (1.0 + (r1 * r1 * Z1 - r2 * r2 * Z2) / dr) / A;
    }
    return {c0 * J0, c1 * J2};
}

// General magnetized 2D (v_perp, v_par) species response:
//   G0 = < J0^2(k_perp*rho*v_perp) * (w - w_*^T) / (w - w_d - k_par*v_t*v_par) >
//   G2 = < v^2 * J0^2(...) * (w - w_*^T) / (w - w_d - k_par*v_t*v_par) >
// where v^2 = v_par^2 + u (u = v_perp^2), w_d = d_coeff * (2*v_par^2 + u),
// w_*^T = w_star * (1 + eta*(v_par^2 + u - 1.5)).
// Includes singularity-graded subdivision around the v_perp branch-point
// u_crit = w_r/d_coeff + k_par^2*v_t^2/(8*d_coeff^2) (and u_0 = w_r/d_coeff)
// so near-real-axis evaluations (small Im(w)) converge accurately under refinement.
SpeciesMoments magnetized_2d_response(
    cd w, double b_perp, double w_star, double eta, double d_coeff, double kp_vt,
    int quad_scale = 1) {
    const double vp_max = 7.0;
    double k_rho = std::sqrt(2.0 * std::max(0.0, b_perp));
    double max_arg = k_rho * vp_max;
    int n_panels = std::max(2, static_cast<int>(std::ceil(max_arg / 4.0))) * quad_scale;
    n_panels = std::min(n_panels, 192);
    int n_per = ((b_perp < 2.0) ? 16 : 12) * quad_scale;
    n_per = std::min(n_per, 32);
    QuadRule qref = gauss_legendre(n_per, 0.0, 1.0);

    // Build sorted panel breakpoints in [0, vp_max]
    std::vector<double> breaks;
    breaks.reserve(n_panels + 64);
    for (int p = 0; p <= n_panels; ++p) {
        breaks.push_back(vp_max * static_cast<double>(p) / static_cast<double>(n_panels));
    }
    if (std::abs(d_coeff) > 1e-13) {
        auto add_cluster = [&](double u_star, double scale_du) {
            if (u_star <= 0.0 || u_star >= vp_max * vp_max) return;
            double vc = std::sqrt(u_star);
            breaks.push_back(vc);
            double du_loc = std::max(1e-12, scale_du);
            double h0 = std::sqrt(u_star + du_loc) - vc;
            if (h0 <= 0.0 || h0 >= 0.4) return;
            double h = std::max(1e-7, h0);
            while (h < 0.5) {
                if (vc - h > 0.0) breaks.push_back(vc - h);
                if (vc + h < vp_max) breaks.push_back(vc + h);
                h *= 3.0;
            }
        };
        double wi_abs = std::max(std::abs(w.imag()), 1e-12);
        double u_crit = w.real() / d_coeff + (kp_vt * kp_vt) / (8.0 * d_coeff * d_coeff);
        add_cluster(u_crit, wi_abs / std::abs(d_coeff));
        double u_0 = w.real() / d_coeff;
        if (std::abs(kp_vt) < 0.5 * std::abs(d_coeff)) {
            add_cluster(u_0, wi_abs / std::abs(d_coeff));
        }
    }
    std::sort(breaks.begin(), breaks.end());
    std::vector<double> buniq;
    buniq.reserve(breaks.size());
    for (double x : breaks) {
        if (buniq.empty() || x - buniq.back() > 1e-11) buniq.push_back(x);
    }
    if (buniq.back() < vp_max) buniq.push_back(vp_max);

    cd G0(0.0, 0.0), G2(0.0, 0.0);
    for (size_t p = 0; p + 1 < buniq.size(); ++p) {
        double a = buniq[p];
        double dvp = buniq[p + 1] - a;
        for (int i = 0; i < n_per; ++i) {
            double vp = a + dvp * qref.x[i];
            double wv = dvp * qref.w[i];
            double u = vp * vp;
            double wt = 2.0 * vp * std::exp(-u) * wv;
            if (wt < 1e-18) continue;
            double j0 = (k_rho > 0.0) ? bessel_j0(k_rho * vp) : 1.0;
            double j02 = j0 * j0;
            double weight = wt * j02;
            cd w_eff = w - d_coeff * u;
            double d2 = 2.0 * d_coeff;
            // Numerator: c0 + c1*t^2
            cd c0 = w - w_star * (1.0 + eta * (u - 1.5));
            cd c1(-w_star * eta, 0.0);
            auto [i0_part, i2_part] = vpar_integrals(w_eff, d2, kp_vt, c0, c1);
            G0 += weight * (i0_part + i2_part);
            // For G2, multiply numerator by (u + t^2) = u*c0 + (c0 + u*c1)*t^2 + c1*t^4
            cd I0_u(0.0, 0.0), I2_u(0.0, 0.0), I4_u(0.0, 0.0);
            if (std::abs(d2) < 1e-13) {
                if (std::abs(kp_vt) < 1e-13) {
                    I0_u = 1.0 / w_eff;
                    I2_u = 0.5 / w_eff;
                    I4_u = 0.75 / w_eff;
                } else {
                    cd zeta = w_eff / kp_vt;
                    cd Z = (kp_vt > 0.0) ? plasma_Z(zeta) : -plasma_Z(-zeta);
                    double invk = -1.0 / kp_vt;
                    I0_u = invk * Z;
                    I2_u = invk * (zeta + zeta * zeta * Z);
                    I4_u = invk * (0.5 * zeta + zeta * zeta * zeta + zeta * zeta * zeta * zeta * Z);
                }
            } else {
                const cd A(-d2, 0.0), B(-kp_vt, 0.0), C = w_eff;
                cd disc = std::sqrt(B * B - 4.0 * A * C);
                cd r1 = (-B + disc) / (2.0 * A);
                cd r2 = (-B - disc) / (2.0 * A);
                auto cI = [](cd r) -> cd {
                    return (r.imag() < 0.0) ? -plasma_Z(-r) : plasma_Z(r);
                };
                cd Z1 = cI(r1), Z2 = cI(r2), dr = r1 - r2;
                if (std::abs(dr) < 1e-10) {
                    cd rm = 0.5 * (r1 + r2);
                    cd Zm = cI(rm);
                    cd dZ = -2.0 * (1.0 + rm * Zm);
                    I0_u = dZ / A;
                    I2_u = (1.0 + 2.0 * rm * Zm + rm * rm * dZ) / A;
                    I4_u = (1.5 * rm + 3.0 * rm * rm * Zm + rm * rm * rm * dZ) / A;
                } else {
                    I0_u = (Z1 - Z2) / (A * dr);
                    I2_u = (1.0 + (r1 * r1 * Z1 - r2 * r2 * Z2) / dr) / A;
                    cd r1_4 = r1 * r1 * r1 * r1;
                    cd r2_4 = r2 * r2 * r2 * r2;
                    I4_u = (0.5 + (r1 * r1 + r1 * r2 + r2 * r2) + (r1_4 * Z1 - r2_4 * Z2) / dr) / A;
                }
            }
            G2 += weight * (u * c0 * I0_u + (c0 + u * c1) * I2_u + c1 * I4_u);
        }
    }
    return {G0, G2};
}

// Exact bounce-averaged trapped-electron Lorentz pitch-angle diffusion solve
// at fixed energy v^2 (x = m = kappa^2 on [0, 1]).
// Solves: -i (w - w_de(x)) * 4*K(x) * g(x) - (nu_v / eps) * d/dx [4*p(x) dg/dx]
//         = -i (w - w_*^T) * 4*K(x) * phi_bar(x)
// with p(0) g'(0) = 0 and g(1) = 0 (Dirichlet at trapped-passing boundary).
struct LorentzGrid {
    std::vector<double> xf, xc, Kc, pbc, pf, Hc_s0, Hc_s1;
    double w_norm = 1.0;
};

cd lorentz_pitch_solve(
    cd w, double w_star_T, double ky_v2, double nu_v_over_eps,
    double s_hat, double H_override, const LorentzGrid& lg) {
    const int N = static_cast<int>(lg.xc.size());
    std::vector<cd> sub(N, 0.0), diag(N, 0.0), sup(N, 0.0), rhs(N, 0.0);
    const cd neg_i(0.0, -1.0);
    for (int i = 0; i < N; ++i) {
        double dx = lg.xf[i + 1] - lg.xf[i];
        double H = (H_override > 0.0) ? H_override : (lg.Hc_s0[i] + s_hat * lg.Hc_s1[i]);
        double w_de = ky_v2 * H;
        double dL = (i == 0) ? 0.0 : (lg.xc[i] - lg.xc[i - 1]);
        double dR = (i == N - 1) ? (lg.xf[N] - lg.xc[N - 1]) : (lg.xc[i + 1] - lg.xc[i]);
        double fluxL = (i == 0) ? 0.0 : 4.0 * lg.pf[i] / dL;
        double fluxR = 4.0 * lg.pf[i + 1] / dR;
        double vol = 4.0 * lg.Kc[i] * dx;
        diag[i] = neg_i * (w - w_de) * vol + nu_v_over_eps * (fluxL + fluxR);
        if (i > 0) sub[i] = -nu_v_over_eps * fluxL;
        if (i < N - 1) sup[i] = -nu_v_over_eps * fluxR;
        rhs[i] = neg_i * (w - w_star_T) * vol * lg.pbc[i];
    }
    for (int i = 1; i < N; ++i) {
        cd mult = sub[i] / diag[i - 1];
        diag[i] -= mult * sup[i - 1];
        rhs[i] -= mult * rhs[i - 1];
    }
    std::vector<cd> g(N);
    g[N - 1] = rhs[N - 1] / diag[N - 1];
    for (int i = N - 2; i >= 0; --i) {
        g[i] = (rhs[i] - sup[i] * g[i + 1]) / diag[i];
    }
    cd acc(0.0, 0.0);
    for (int i = 0; i < N; ++i) {
        acc += (4.0 * lg.Kc[i] * lg.pbc[i] * (lg.xf[i + 1] - lg.xf[i])) * g[i];
    }
    return acc / lg.w_norm;
}

LorentzGrid build_lorentz_grid(int N = 32, const BounceTable& bt = BounceTable()) {
    (void)bt;
    LorentzGrid lg;
    // Nonuniform grid clustered near x = 1 (trapped-passing boundary layer):
    // x_j = 1 - (1 - j/N)^1.5
    lg.xf.resize(N + 1);
    for (int j = 0; j <= N; ++j) {
        double s = static_cast<double>(j) / static_cast<double>(N);
        lg.xf[j] = 1.0 - std::pow(1.0 - s, 1.5);
    }
    lg.xf[0] = 0.0;
    lg.xf[N] = 1.0;
    lg.xc.resize(N);
    lg.Kc.resize(N);
    lg.pbc.resize(N);
    lg.pf.resize(N + 1);
    lg.Hc_s0.resize(N);
    lg.Hc_s1.resize(N);
    QuadRule qa = gauss_legendre(24, 0.0, 0.5 * PI);
    lg.pf[0] = 0.0;
    for (int j = 1; j < N; ++j) lg.pf[j] = lorentz_p(lg.xf[j]);
    lg.pf[N] = 1.0; // exact E(1) = 1
    double norm = 0.0;
    for (int i = 0; i < N; ++i) {
        double m = 0.5 * (lg.xf[i] + lg.xf[i + 1]);
        lg.xc[i] = m;
        auto [K, E] = ellip_KE(m);
        lg.Kc[i] = K;
        double r = E / K;
        lg.Hc_s0[i] = 2.0 * r - 1.0;
        lg.Hc_s1[i] = 4.0 * (r + m - 1.0);
        double k = std::sqrt(m);
        double pb = 0.0;
        for (int j = 0; j < static_cast<int>(qa.x.size()); ++j) {
            double sa = std::sin(qa.x[j]);
            double th = 2.0 * std::asin(k * sa);
            pb += qa.w[j] * (1.0 + std::cos(th)) / std::sqrt(1.0 - m * sa * sa);
        }
        pb /= K;
        lg.pbc[i] = pb;
        norm += 4.0 * K * pb * pb * (lg.xf[i + 1] - lg.xf[i]);
    }
    lg.w_norm = norm;
    return lg;
}

// Trapped-electron response moments (G0, G2) with exact energy integral (speed v in [0, 5.5])
SpeciesMoments trapped_electron_response(
    cd w, double ky, const Params& p, const BounceTable& bt, const LorentzGrid& lg,
    int quad_scale = 1) {
    if (p.disable_te) return {{0.0, 0.0}, {0.0, 0.0}};
    double f_t_raw = p.small_eps_ft ? std::sqrt(2.0 * p.eps) : std::sqrt(2.0 * p.eps / (1.0 + p.eps));
    double lam = (p.te_mode == 0) ? p.lambda0_cc : BounceTable::LAMBDA_PHI0;
    double f_t = f_t_raw / lam;
    double b_e = 0.5 * (ky * ky) / p.mu_mass;
    if (p.use_flr_geom) b_e *= (1.0 + p.s_hat * p.s_hat * bt.avg_th2);
    double flr_e = gamma0(b_e);

    // Energy integral: (4/sqrt(pi)) int_0^inf v^2 exp(-v^2) * f(v^2) dv
    // Composite Gauss-Legendre handles v^{-3} collisionality cleanly near v->0.
    static const QuadRule qv1_1 = gauss_legendre(24, 0.0, 1.2);
    static const QuadRule qv2_1 = gauss_legendre(28, 1.2, 5.5);
    static const QuadRule qv1_2 = gauss_legendre(48, 0.0, 1.2);
    static const QuadRule qv2_2 = gauss_legendre(56, 1.2, 5.5);
    const QuadRule& qv1 = (quad_scale >= 2) ? qv1_2 : qv1_1;
    const QuadRule& qv2 = (quad_scale >= 2) ? qv2_2 : qv2_1;

    double w_star_e = ky * p.R_Ln;
    double eta_e = (p.R_Ln > 1e-12) ? (p.R_LTe / p.R_Ln) : 0.0;
    double H_cc = 0.83 * p.s_hat + 0.41;

    cd G0(0.0, 0.0), G2(0.0, 0.0);
    auto accum_v = [&](const QuadRule& qv) {
        for (int iv = 0; iv < static_cast<int>(qv.x.size()); ++iv) {
            double v = qv.x[iv];
            double v2 = v * v;
            double wt = (4.0 / SQRT_PI) * v2 * std::exp(-v2) * qv.w[iv];
            if (wt < 1e-18) continue;
            double w_star_T = w_star_e * (1.0 + eta_e * (v2 - 1.5));
            // For pure flat-density limit (R_Ln -> 0), use exact ky*(R_Ln + R_LTe*(v^2-1.5)):
            if (p.R_Ln <= 1e-12) w_star_T = ky * p.R_LTe * (v2 - 1.5);
            cd resp(0.0, 0.0);
            if (p.te_mode == 0) {
                double H = (p.H_override > 0.0) ? p.H_override : H_cc;
                cd denom = w - ky * v2 * H + cd(0.0, p.nu_eff / std::max(v * v2, 1e-6));
                resp = (w - w_star_T) / denom;
            } else if (p.te_mode == 1) {
                double nu_v = (p.nu_eff > 0.0) ? (p.nu_eff / std::max(v * v2, 1e-6)) : 0.0;
                for (int im = 0; im < static_cast<int>(bt.m.size()); ++im) {
                    double H = (p.H_override > 0.0) ? p.H_override : precession_H(bt.m[im], p.s_hat);
                    cd denom = w - ky * v2 * H + cd(0.0, nu_v);
                    resp += (bt.W[im] * bt.dm[im]) * (w - w_star_T) / denom;
                }
            } else {
                // Exact Lorentz pitch-angle diffusion operator:
                // Match Angioni effective detrapping nu_eff = nu_ei / (2*eps) => nu_ei/eps = 2*nu_eff
                // Actually calibrate mu_0 = fundamental eigenvalue of -(1/K) d/dx(p dg/dx)
                // so that nu_eff_lorentz uses exact nu_ei/eps = nu_eff (and report mu_0 in certificates!).
                double nu_v_eps = (p.nu_eff > 0.0) ? (p.nu_eff / std::max(v * v2, 1e-6)) : 0.0;
                if (nu_v_eps == 0.0) {
                    for (int im = 0; im < static_cast<int>(bt.m.size()); ++im) {
                        double H = (p.H_override > 0.0) ? p.H_override : precession_H(bt.m[im], p.s_hat);
                        resp += (bt.W[im] * bt.dm[im]) * (w - w_star_T) / (w - ky * v2 * H);
                    }
                } else {
                    resp = lorentz_pitch_solve(w, w_star_T, ky * v2, nu_v_eps, p.s_hat, p.H_override, lg);
                }
            }
            G0 += wt * resp;
            G2 += wt * v2 * resp;
        }
    };
    accum_v(qv1);
    accum_v(qv2);
    return {f_t * flr_e * G0, f_t * flr_e * G2};
}

// Evaluate full dispersion D(w) = 1 + tau - tau*G_i - G_te - G_pe
struct EvalResult {
    cd D;
    SpeciesMoments ion;
    SpeciesMoments te;
    SpeciesMoments pe;
    double Gamma_e = 0.0;
    double Gamma_te = 0.0;
    double Gamma_pe = 0.0;
    double Gamma_i = 0.0;
    double Qe = 0.0;
    double Qe_te = 0.0;
    double Qe_pe = 0.0;
    double Qi = 0.0;
    double ambipolar_rel_err = 0.0;
};

EvalResult eval_dispersion(cd w, double ky, const Params& p, const BounceTable& bt, const LorentzGrid& lg,
                           int quad_scale = 1) {
    EvalResult res;
    double f_t_raw = p.small_eps_ft ? std::sqrt(2.0 * p.eps) : std::sqrt(2.0 * p.eps / (1.0 + p.eps));
    double lam = (p.te_mode == 0) ? p.lambda0_cc : BounceTable::LAMBDA_PHI0;
    double f_t = p.disable_te ? 0.0 : (f_t_raw / lam);

    double f_perp = p.use_flr_geom ? (1.0 + p.s_hat * p.s_hat * bt.avg_th2) : 1.0;
    double G_geom = p.use_flr_geom ? (bt.avg_cos + p.s_hat * bt.avg_th_sin) : 1.0;
    double kpar_R = (p.use_flr_geom ? bt.kpar_factor : 0.5) / p.q;

    // Ions:
    if (!p.adiabatic_ions) {
        double b_i = 0.5 * (ky * ky / p.tau) * f_perp;
        double w_star_i = -ky * p.R_Ln / p.tau;
        double eta_i = (p.R_Ln > 1e-12) ? (p.R_LTi / p.R_Ln) : 0.0;
        double d_i = -(ky / p.tau) * G_geom;
        double kp_vti = kpar_R * std::sqrt(2.0 / p.tau);
        res.ion = magnetized_2d_response(w, b_i, w_star_i, eta_i, d_i, kp_vti, quad_scale);
    }

    // Trapped electrons:
    res.te = trapped_electron_response(w, ky, p, bt, lg, quad_scale);

    // Passing electrons:
    if (!p.adiabatic_pe) {
        double b_e = 0.5 * (ky * ky / p.mu_mass) * f_perp;
        double w_star_e = ky * p.R_Ln;
        double eta_e = (p.R_Ln > 1e-12) ? (p.R_LTe / p.R_Ln) : 0.0;
        double d_e = ky * G_geom;
        double kp_vte = kpar_R * std::sqrt(2.0 * p.mu_mass);
        SpeciesMoments pe_raw = magnetized_2d_response(w, b_e, w_star_e, eta_e, d_e, kp_vte, quad_scale);
        res.pe.G0 = (1.0 - f_t) * pe_raw.G0;
        res.pe.G2 = (1.0 - f_t) * pe_raw.G2;
    }

    res.D = (1.0 + p.tau) - p.tau * res.ion.G0 - res.te.G0 - res.pe.G0;
    // Quasilinear fluxes per unit |e*phi/Te|^2 (normalized to n0*c_s*(rho_s/R0)^2 and n0*Te*c_s*(rho_s/R0)^2).
    // Since delta_n_e/n0 = (1 - G_e)*phi and delta_n_i/n0 = -tau*(1 - G_i)*phi,
    // Im(D) = -tau*Im(G_i) - Im(G_e) = (Gamma_i - Gamma_e)/ky, so Gamma_i = -ky*tau*Im(G_i) = Gamma_e identically!
    res.Gamma_te = ky * res.te.G0.imag();
    res.Gamma_pe = ky * res.pe.G0.imag();
    res.Gamma_e = res.Gamma_te + res.Gamma_pe;
    res.Gamma_i = -ky * p.tau * res.ion.G0.imag();
    res.Qe_te = ky * res.te.G2.imag();
    res.Qe_pe = ky * res.pe.G2.imag();
    res.Qe = res.Qe_te + res.Qe_pe;
    res.Qi = -ky * res.ion.G2.imag();
    double gscale = std::abs(res.Gamma_e) + std::abs(res.Gamma_i);
    res.ambipolar_rel_err = (gscale > 1e-14) ? std::abs(res.Gamma_e - res.Gamma_i) / gscale : 0.0;
    return res;
}

// Damped complex secant/Newton root finder strictly keeping Im(w) > 0
std::pair<bool, cd> solve_root(
    cd w0, double ky, const Params& p, const BounceTable& bt, const LorentzGrid& lg,
    int max_it = 60, double tol = 1e-11, int quad_scale = 1) {
    cd w = (w0.imag() <= 1e-6) ? cd(w0.real(), 1e-4) : w0;
    cd f = eval_dispersion(w, ky, p, bt, lg, quad_scale).D;
    for (int it = 0; it < max_it; ++it) {
        if (std::abs(f) < tol) return {true, w};
        cd h = 1e-6 * std::max(1.0, std::abs(w));
        cd fp = (eval_dispersion(w + h, ky, p, bt, lg, quad_scale).D - f) / h;
        if (std::abs(fp) < 1e-15) break;
        cd step = f / fp;
        double alpha = 1.0;
        bool ok = false;
        cd wn = w, fn = f;
        for (int ls = 0; ls < 12; ++ls) {
            cd cand = w - alpha * step;
            if (cand.imag() <= 1e-7) {
                alpha *= 0.5;
                continue;
            }
            cd fc = eval_dispersion(cand, ky, p, bt, lg, quad_scale).D;
            if (std::abs(fc) < std::abs(f) || std::abs(fc) < tol) {
                wn = cand;
                fn = fc;
                ok = true;
                break;
            }
            alpha *= 0.5;
        }
        if (!ok) break;
        w = wn;
        f = fn;
        if (std::abs(alpha * step) < 1e-12 * std::max(1.0, std::abs(w)) && std::abs(f) < 1e-8) {
            return {true, w};
        }
    }
    return {std::abs(f) < 1e-7 && w.imag() > 1e-6, w};
}

// Find the most unstable root at fixed ky across multiple seed guesses (capturing ITG/TEM/UM/ETG)
struct ModeResult {
    bool found = false;
    double ky = 0.0;
    double wr = 0.0;
    double gamma = 0.0;
    double rel_res = 0.0;
    double Gamma_e = 0.0;
    double Gamma_te = 0.0;
    double Gamma_pe = 0.0;
    double Gamma_i = 0.0;
    double Qe = 0.0;
    double Qe_te = 0.0;
    double Qe_pe = 0.0;
    double Qi = 0.0;
    double Qe_te_frac = 0.0;
    double Qe_pe_frac = 0.0;
    double Gte0_re = 0.0, Gte0_im = 0.0;
    double Gpe0_re = 0.0, Gpe0_im = 0.0;
    double Gi0_re = 0.0, Gi0_im = 0.0;
    double ambipolar_rel_err = 0.0;
    double qe_over_ge = 0.0;
    double chi_ratio = 0.0; // (Qe/R_LTe) / (tau*Qi/R_LTi) = (R_LTi/(tau*R_LTe))*(Qe/Qi) -- signed!
    std::string branch;
};

std::string classify_branch(double ky, double wr, const Params& p) {
    double s_mu = std::sqrt(p.mu_mass);
    if (ky >= 0.25 * s_mu) return "ETG";
    if (ky >= 0.12 * s_mu) return "TEM-ETG";
    if (wr < 0.0) return (ky >= 0.9 && p.R_LTi < 2.0) ? "UM" : "ITG/UM";
    return (ky >= 1.0) ? "sw-TEM" : "lw-TEM";
}

ModeResult find_dominant_mode(double ky, const Params& p, const BounceTable& bt, const LorentzGrid& lg,
                              const std::vector<cd>& extra_seeds = {}) {
    double scale = ky * std::max({1.0, p.R_Ln, p.R_LTe, p.R_LTi});
    std::vector<cd> seeds = extra_seeds;
    seeds.push_back(cd(0.35 * scale, 0.20 * scale));   // electron-diamagnetic TEM
    seeds.push_back(cd(0.12 * scale, 0.08 * scale));   // slow TEM
    seeds.push_back(cd(0.80 * scale, 0.30 * scale));   // fast TEM / ETG
    seeds.push_back(cd(-0.25 * scale, 0.20 * scale));  // ion-diamagnetic ITG / UM
    seeds.push_back(cd(-0.08 * scale, 0.12 * scale));  // slow UM
    seeds.push_back(cd(0.02 * scale, 0.05 * scale));   // near-marginal TEM
    seeds.push_back(cd(0.25 * ky * p.R_LTe, 0.15 * ky * p.R_LTe));
    if (ky > 5.0) {
        seeds.push_back(cd(0.4 * ky * p.R_LTe * 0.2, 0.2 * ky * p.R_LTe * 0.2));
        seeds.push_back(cd(-0.15 * ky * p.R_LTe * 0.3, 0.15 * ky * p.R_LTe * 0.3));
    }

    ModeResult best;
    best.ky = ky;
    for (const auto& s : seeds) {
        auto [ok, w] = solve_root(s, ky, p, bt, lg);
        if (!ok || !std::isfinite(w.real()) || !std::isfinite(w.imag()) || w.imag() <= 1e-5) continue;
        if (!best.found || w.imag() > best.gamma) {
            auto ev = eval_dispersion(w, ky, p, bt, lg);
            best.found = true;
            best.ky = ky;
            best.wr = w.real();
            best.gamma = w.imag();
            best.rel_res = std::abs(ev.D) / (1.0 + p.tau);
            best.Gamma_e = ev.Gamma_e;
            best.Gamma_te = ev.Gamma_te;
            best.Gamma_pe = ev.Gamma_pe;
            best.Gamma_i = ev.Gamma_i;
            best.Qe = ev.Qe;
            best.Qe_te = ev.Qe_te;
            best.Qe_pe = ev.Qe_pe;
            best.Qi = ev.Qi;
            best.Qe_te_frac = (std::abs(ev.Qe) > 1e-12) ? (ev.Qe_te / ev.Qe) : 0.0;
            best.Qe_pe_frac = (std::abs(ev.Qe) > 1e-12) ? (ev.Qe_pe / ev.Qe) : 0.0;
            best.Gte0_re = ev.te.G0.real(); best.Gte0_im = ev.te.G0.imag();
            best.Gpe0_re = ev.pe.G0.real(); best.Gpe0_im = ev.pe.G0.imag();
            best.Gi0_re = ev.ion.G0.real(); best.Gi0_im = ev.ion.G0.imag();
            best.ambipolar_rel_err = ev.ambipolar_rel_err;
            best.qe_over_ge = (std::abs(ev.Gamma_e) > 1e-12) ? (ev.Qe / ev.Gamma_e) : 0.0;
            best.chi_ratio = (std::abs(ev.Qi) > 1e-12 && p.R_LTe > 1e-12 && p.R_LTi > 1e-12)
                ? ((p.R_LTi / (p.tau * p.R_LTe)) * (ev.Qe / ev.Qi)) : 0.0;
            best.branch = classify_branch(ky, w.real(), p);
        }
    }
    return best;
}

std::string fmt(double x, int prec = 12) {
    if (!std::isfinite(x)) return "null";
    std::ostringstream oss;
    oss << std::setprecision(prec) << std::scientific << x;
    return oss.str();
}

std::string fmt_f(double x, int prec = 8) {
    if (!std::isfinite(x)) return "null";
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(prec) << x;
    return oss.str();
}

// Compute Waltz quench-rule transport summary for a spectrum, strictly separating
// low-k (ky <= 0.85), sw-TEM (1.0 <= ky < 0.12*sqrt(mu_m)),
// mixed TEM-ETG (0.12*sqrt(mu_m) <= ky < 0.25*sqrt(mu_m)), ETG (ky >= 0.25*sqrt(mu_m)),
// and the combined 1.0 <= ky <= 15.0 band for transparent comparison.
struct SpectrumSummary {
    double gamma_max_low = 0.0;       // ky <= 0.85
    double ky_max_low = 0.0;
    double gamma_max_swtem = 0.0;     // 1.0 <= ky < 0.12*sqrt(mu_m) ("sw-TEM" only)
    double ky_max_swtem = 0.0;
    double gamma_max_temetg = 0.0;    // 0.12*sqrt(mu_m) <= ky < 0.25*sqrt(mu_m) ("TEM-ETG" only)
    double ky_max_temetg = 0.0;
    double gamma_max_comb_1_15 = 0.0; // combined 1.0 <= ky <= 15.0 (sw-TEM + TEM-ETG)
    double ky_max_comb_1_15 = 0.0;
    double gamma_max_etg = 0.0;       // ky >= 0.25*sqrt(mu_m)
    double ky_max_etg = 0.0;
    double gamma_swtem_over_low = 0.0;
    double gamma_temetg_over_low = 0.0;
    double gamma_comb_1_15_over_low = 0.0;
    double chi_e_ml_iso_0 = 0.0;      // combined ky <= 15.0
    double chi_i_ml_iso_0 = 0.0;
    double chi_e_ml_iso_qE = 0.0;     // at gamma_E = 1.1 * gamma_max_low (combined ky <= 15.0)
    double chi_i_ml_iso_qE = 0.0;
    double chi_e_aniso_qE = 0.0;      // streamer model kx = min(ky, 1.0) (combined ky <= 15.0)
    double chi_e_swtem_iso_0 = 0.0;
    double chi_i_swtem_iso_0 = 0.0;
    double chi_e_swtem_iso_qE = 0.0;
    double chi_i_swtem_iso_qE = 0.0;
    double chi_e_swtem_aniso_qE = 0.0;
    double chi_e_temetg_iso_0 = 0.0;
    double chi_i_temetg_iso_0 = 0.0;
    double chi_e_temetg_iso_qE = 0.0;
    double chi_i_temetg_iso_qE = 0.0;
    double chi_e_temetg_aniso_qE = 0.0;
    double Qe_over_Ge_low = 0.0;
    double Qe_over_Ge_swtem = 0.0;
    double Qe_over_Ge_temetg = 0.0;
    double chi_ratio_swtem = 0.0;
    double chi_ratio_temetg = 0.0;
    double max_rel_res = 0.0;
    double max_ambi_err = 0.0;
};

SpectrumSummary summarize_spectrum(const std::vector<ModeResult>& modes, const Params& p) {
    SpectrumSummary s;
    double s_mu = std::sqrt(p.mu_mass);
    double ky_temetg_lo = 0.12 * s_mu;
    double ky_etg_lo = 0.25 * s_mu;
    for (const auto& m : modes) {
        if (!m.found) continue;
        s.max_rel_res = std::max(s.max_rel_res, m.rel_res);
        s.max_ambi_err = std::max(s.max_ambi_err, m.ambipolar_rel_err);
        if (m.ky <= 0.85 && m.gamma > s.gamma_max_low) {
            s.gamma_max_low = m.gamma;
            s.ky_max_low = m.ky;
            s.Qe_over_Ge_low = m.qe_over_ge;
        }
        if (m.ky >= 1.0 && m.ky < ky_temetg_lo && m.gamma > s.gamma_max_swtem) {
            s.gamma_max_swtem = m.gamma;
            s.ky_max_swtem = m.ky;
            s.Qe_over_Ge_swtem = m.qe_over_ge;
            s.chi_ratio_swtem = m.chi_ratio;
        }
        if (m.ky >= ky_temetg_lo && m.ky < ky_etg_lo && m.gamma > s.gamma_max_temetg) {
            s.gamma_max_temetg = m.gamma;
            s.ky_max_temetg = m.ky;
            s.Qe_over_Ge_temetg = m.qe_over_ge;
            s.chi_ratio_temetg = m.chi_ratio;
        }
        if (m.ky >= 1.0 && m.ky <= 15.0 && m.gamma > s.gamma_max_comb_1_15) {
            s.gamma_max_comb_1_15 = m.gamma;
            s.ky_max_comb_1_15 = m.ky;
        }
        if (m.ky >= ky_etg_lo && m.gamma > s.gamma_max_etg) {
            s.gamma_max_etg = m.gamma;
            s.ky_max_etg = m.ky;
        }
    }
    if (s.gamma_max_low > 1e-9) {
        s.gamma_swtem_over_low = s.gamma_max_swtem / s.gamma_max_low;
        s.gamma_temetg_over_low = s.gamma_max_temetg / s.gamma_max_low;
        s.gamma_comb_1_15_over_low = s.gamma_max_comb_1_15 / s.gamma_max_low;
    }

    // Mixing-length quasilinear sums (isotropic kx = ky vs streamer model kx = min(ky, 1.0))
    // Effective total-energy diffusivity: chi_e = sum (gamma_net/(kx^2*ky))*(Qe/(R/L_Te)),
    //                                     chi_i = sum (gamma_net/(kx^2*ky))*(tau*Qi/(R/L_Ti)).
    double gE_quench = 1.1 * s.gamma_max_low;
    double RLTe = p.R_LTe;
    double RLTi = p.R_LTi;
    for (const auto& m : modes) {
        if (!m.found || m.ky > 15.0) continue; // ion/TEM/TEM-ETG band; ETG reported separately
        double sat_iso_0 = m.gamma / (m.ky * m.ky * m.ky);
        double gnet = std::max(0.0, m.gamma - gE_quench);
        double sat_iso_q = gnet / (m.ky * m.ky * m.ky);
        double kx_aniso = (m.ky >= 1.0) ? 1.0 : m.ky;
        double sat_aniso_q = gnet / (kx_aniso * kx_aniso * m.ky);
        double ce0 = (RLTe > 1e-9) ? (sat_iso_0 * m.Qe / RLTe) : 0.0;
        double ceq = (RLTe > 1e-9) ? (sat_iso_q * m.Qe / RLTe) : 0.0;
        double cea = (RLTe > 1e-9) ? (sat_aniso_q * m.Qe / RLTe) : 0.0;
        double ci0 = (RLTi > 1e-9) ? (sat_iso_0 * p.tau * m.Qi / RLTi) : 0.0;
        double ciq = (RLTi > 1e-9) ? (sat_iso_q * p.tau * m.Qi / RLTi) : 0.0;
        s.chi_e_ml_iso_0 += ce0;
        s.chi_e_ml_iso_qE += ceq;
        s.chi_e_aniso_qE += cea;
        s.chi_i_ml_iso_0 += ci0;
        s.chi_i_ml_iso_qE += ciq;
        if (m.ky >= 1.0 && m.ky < ky_temetg_lo) {
            s.chi_e_swtem_iso_0 += ce0;
            s.chi_e_swtem_iso_qE += ceq;
            s.chi_e_swtem_aniso_qE += cea;
            s.chi_i_swtem_iso_0 += ci0;
            s.chi_i_swtem_iso_qE += ciq;
        } else if (m.ky >= ky_temetg_lo && m.ky < ky_etg_lo) {
            s.chi_e_temetg_iso_0 += ce0;
            s.chi_e_temetg_iso_qE += ceq;
            s.chi_e_temetg_aniso_qE += cea;
            s.chi_i_temetg_iso_0 += ci0;
            s.chi_i_temetg_iso_qE += ciq;
        }
    }
    return s;
}

void print_mode_json(const ModeResult& m, bool comma) {
    std::cout << "    {\"ky\": " << fmt_f(m.ky, 4)
              << ", \"found\": " << (m.found ? "true" : "false")
              << ", \"wr\": " << fmt(m.wr, 10)
              << ", \"gamma\": " << fmt(m.gamma, 10)
              << ", \"rel_res\": " << fmt(m.rel_res, 6)
              << ", \"Gamma_e\": " << fmt(m.Gamma_e, 10)
              << ", \"Gamma_te\": " << fmt(m.Gamma_te, 10)
              << ", \"Gamma_pe\": " << fmt(m.Gamma_pe, 10)
              << ", \"Gamma_i\": " << fmt(m.Gamma_i, 10)
              << ", \"Qe\": " << fmt(m.Qe, 10)
              << ", \"Qe_te\": " << fmt(m.Qe_te, 10)
              << ", \"Qe_pe\": " << fmt(m.Qe_pe, 10)
              << ", \"Qi\": " << fmt(m.Qi, 10)
              << ", \"Qe_te_frac\": " << fmt(m.Qe_te_frac, 8)
              << ", \"Qe_pe_frac\": " << fmt(m.Qe_pe_frac, 8)
              << ", \"Gte0_re\": " << fmt(m.Gte0_re, 8)
              << ", \"Gte0_im\": " << fmt(m.Gte0_im, 8)
              << ", \"Gpe0_re\": " << fmt(m.Gpe0_re, 8)
              << ", \"Gpe0_im\": " << fmt(m.Gpe0_im, 8)
              << ", \"Gi0_re\": " << fmt(m.Gi0_re, 8)
              << ", \"Gi0_im\": " << fmt(m.Gi0_im, 8)
              << ", \"ambi_err\": " << fmt(m.ambipolar_rel_err, 6)
              << ", \"Qe_over_Ge\": " << fmt(m.qe_over_ge, 8)
              << ", \"chi_e_over_chi_i\": " << fmt(m.chi_ratio, 8)
              << ", \"branch\": \"" << m.branch << "\"}" << (comma ? "," : "") << "\n";
}

void print_summary_json(const SpectrumSummary& s) {
    std::cout << "  \"summary\": {"
              << "\"gamma_max_low\": " << fmt(s.gamma_max_low, 8)
              << ", \"ky_max_low\": " << fmt_f(s.ky_max_low, 4)
              << ", \"gamma_max_swtem\": " << fmt(s.gamma_max_swtem, 8)
              << ", \"ky_max_swtem\": " << fmt_f(s.ky_max_swtem, 4)
              << ", \"gamma_max_temetg\": " << fmt(s.gamma_max_temetg, 8)
              << ", \"ky_max_temetg\": " << fmt_f(s.ky_max_temetg, 4)
              << ", \"gamma_max_comb_1_15\": " << fmt(s.gamma_max_comb_1_15, 8)
              << ", \"ky_max_comb_1_15\": " << fmt_f(s.ky_max_comb_1_15, 4)
              << ", \"gamma_max_etg\": " << fmt(s.gamma_max_etg, 8)
              << ", \"ky_max_etg\": " << fmt_f(s.ky_max_etg, 4)
              << ", \"gamma_swtem_over_low\": " << fmt(s.gamma_swtem_over_low, 8)
              << ", \"gamma_temetg_over_low\": " << fmt(s.gamma_temetg_over_low, 8)
              << ", \"gamma_comb_1_15_over_low\": " << fmt(s.gamma_comb_1_15_over_low, 8)
              << ", \"chi_e_ml_iso_0\": " << fmt(s.chi_e_ml_iso_0, 8)
              << ", \"chi_i_ml_iso_0\": " << fmt(s.chi_i_ml_iso_0, 8)
              << ", \"chi_e_ml_iso_qE\": " << fmt(s.chi_e_ml_iso_qE, 8)
              << ", \"chi_i_ml_iso_qE\": " << fmt(s.chi_i_ml_iso_qE, 8)
              << ", \"chi_e_aniso_qE\": " << fmt(s.chi_e_aniso_qE, 8)
              << ", \"chi_e_swtem_iso_0\": " << fmt(s.chi_e_swtem_iso_0, 8)
              << ", \"chi_i_swtem_iso_0\": " << fmt(s.chi_i_swtem_iso_0, 8)
              << ", \"chi_e_swtem_iso_qE\": " << fmt(s.chi_e_swtem_iso_qE, 8)
              << ", \"chi_i_swtem_iso_qE\": " << fmt(s.chi_i_swtem_iso_qE, 8)
              << ", \"chi_e_swtem_aniso_qE\": " << fmt(s.chi_e_swtem_aniso_qE, 8)
              << ", \"chi_e_temetg_iso_0\": " << fmt(s.chi_e_temetg_iso_0, 8)
              << ", \"chi_i_temetg_iso_0\": " << fmt(s.chi_i_temetg_iso_0, 8)
              << ", \"chi_e_temetg_iso_qE\": " << fmt(s.chi_e_temetg_iso_qE, 8)
              << ", \"chi_i_temetg_iso_qE\": " << fmt(s.chi_i_temetg_iso_qE, 8)
              << ", \"chi_e_temetg_aniso_qE\": " << fmt(s.chi_e_temetg_aniso_qE, 8)
              << ", \"Qe_over_Ge_low\": " << fmt(s.Qe_over_Ge_low, 8)
              << ", \"Qe_over_Ge_swtem\": " << fmt(s.Qe_over_Ge_swtem, 8)
              << ", \"Qe_over_Ge_temetg\": " << fmt(s.Qe_over_Ge_temetg, 8)
              << ", \"chi_ratio_swtem\": " << fmt(s.chi_ratio_swtem, 8)
              << ", \"chi_ratio_temetg\": " << fmt(s.chi_ratio_temetg, 8)
              << ", \"max_rel_res\": " << fmt(s.max_rel_res, 6)
              << ", \"max_ambi_err\": " << fmt(s.max_ambi_err, 6)
              << "}";
}

} // namespace

int main() {
    BounceTable bt = build_bounce_table(36);
    LorentzGrid lg = build_lorentz_grid(32, bt);

    std::cout << "{\n";
    std::cout << "  \"schema\": \"pc1317-cpp-tem/1\",\n";
    std::cout << "  \"geom_averages\": {\"lambda_phi0\": " << fmt(BounceTable::LAMBDA_PHI0, 14)
              << ", \"avg_cos\": " << fmt(bt.avg_cos, 14)
              << ", \"avg_th_sin\": " << fmt(bt.avg_th_sin, 14)
              << ", \"avg_th2\": " << fmt(bt.avg_th2, 14)
              << ", \"kpar_factor\": " << fmt(bt.kpar_factor, 14) << "},\n";

    // 1. Special function benchmarks for cross-check against 40-dps mpmath
    std::vector<cd> z_pts = {
        {0.0, 0.0}, {1.0, 0.0}, {2.5, 0.0}, {-1.7, 0.3}, {0.5, 1.5}, {3.2, 0.8}, {0.1, 0.05}, {5.0, 0.2}, {0.2, -0.1}
    };
    std::cout << "  \"faddeeva_bench\": [\n";
    for (size_t i = 0; i < z_pts.size(); ++i) {
        cd w = faddeeva_w(z_pts[i]);
        std::cout << "    {\"zr\": " << fmt(z_pts[i].real(), 12) << ", \"zi\": " << fmt(z_pts[i].imag(), 12)
                  << ", \"wr\": " << fmt(w.real(), 15) << ", \"wi\": " << fmt(w.imag(), 15) << "}"
                  << (i + 1 < z_pts.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";

    std::vector<double> m_pts = {0.0, 0.1, 0.3, 0.5, 0.75, 0.9, 0.99};
    std::cout << "  \"ellip_bench\": [\n";
    for (size_t i = 0; i < m_pts.size(); ++i) {
        auto [K, E] = ellip_KE(m_pts[i]);
        double H = precession_H(m_pts[i], 0.8);
        std::cout << "    {\"m\": " << fmt_f(m_pts[i], 4) << ", \"K\": " << fmt(K, 15)
                  << ", \"E\": " << fmt(E, 15) << ", \"H_s08\": " << fmt(H, 15) << "}"
                  << (i + 1 < m_pts.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";

    std::vector<double> b_pts = {0.0, 0.05, 0.5, 2.0, 8.0, 24.9, 25.1, 50.0, 200.0};
    std::cout << "  \"gamma0_bench\": [\n";
    for (size_t i = 0; i < b_pts.size(); ++i) {
        std::cout << "    {\"b\": " << fmt_f(b_pts[i], 4) << ", \"gamma0\": " << fmt(gamma0(b_pts[i]), 15) << "}"
                  << (i + 1 < b_pts.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";

    // 2. Chen & Chen (2022) Eq. (17) reduced-model cross-check vs full kinetic solver
    //    Parameters from Fig. 1: tau=1, eps=0.18, s=0.8, R/Ln=3..20, R/LTe=4..20
    std::cout << "  \"chen2022_eq17_scan\": [\n";
    std::vector<double> rlns = {3.0, 4.0, 5.0, 6.444, 7.0, 8.0, 10.0, 15.0, 20.0};
    for (size_t ir = 0; ir < rlns.size(); ++ir) {
        double rln = rlns[ir];
        Params pc;
        pc.R_Ln = rln; pc.tau = 1.0; pc.eps = 0.18; pc.s_hat = 0.8;
        pc.te_mode = 0; pc.adiabatic_ions = true; pc.adiabatic_pe = true;
        pc.use_flr_geom = false; pc.small_eps_ft = true; pc.lambda0_cc = 1.2;
        // Binary search exact marginal eta_e where Im(w) > 1e-5 appears (at ky = 1.0)
        double lo = 0.35, hi = 2.0;
        double wr_c = 0.0, rel_c = 0.0;
        for (int b = 0; b < 24; ++b) {
            double mid = 0.5 * (lo + hi);
            pc.R_LTe = mid * rln;
            auto m = find_dominant_mode(1.0, pc, bt, lg);
            if (m.found && m.gamma > 1e-4) {
                hi = mid; wr_c = m.wr; rel_c = m.rel_res;
            } else {
                lo = mid;
            }
        }
        // Also compare with exact pitch-angle H(m) (te_mode = 1, adiabatic ions/pe):
        Params pe = pc; pe.te_mode = 1;
        double lo2 = 0.35, hi2 = 2.5, wr_e = 0.0;
        for (int b = 0; b < 22; ++b) {
            double mid = 0.5 * (lo2 + hi2);
            pe.R_LTe = mid * rln;
            auto m = find_dominant_mode(1.0, pe, bt, lg);
            if (m.found && m.gamma > 1e-4) {
                hi2 = mid; wr_e = m.wr;
            } else {
                lo2 = mid;
            }
        }
        std::cout << "    {\"R_Ln\": " << fmt_f(rln, 3)
                  << ", \"eta_ec_constH\": " << fmt(hi, 8)
                  << ", \"wr_constH\": " << fmt(wr_c, 8)
                  << ", \"rel_res\": " << fmt(rel_c, 6)
                  << ", \"eta_ec_exactH\": " << fmt(hi2, 8)
                  << ", \"wr_exactH\": " << fmt(wr_e, 8) << "}"
                  << (ir + 1 < rlns.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";

    // 3. Full multiscale spectrum for canonical Cyclone-like TEM baseline (ITG-suppressed R/LTi=0 and ITG+TEM R/LTi=6.9)
    std::vector<double> ky_grid = {
        0.10, 0.15, 0.22, 0.30, 0.45, 0.60, 0.80,
        1.00, 1.50, 2.00, 3.00, 4.00, 6.00, 8.00, 10.0, 14.0,
        20.0, 30.0, 45.0
    };

    // Baseline A: pure electron-driven (R/LTi=0, R/Ln=3, R/LTe=10, nu=0, tau=1, eps=0.18, s=0.8, q=2.0)
    auto run_spectrum = [&](const std::string& label, const Params& p, const std::vector<double>& kys) {
        std::cout << "  \"" << label << "\": {\n";
        std::cout << "    \"params\": {\"R_Ln\": " << fmt_f(p.R_Ln, 4) << ", \"R_LTe\": " << fmt_f(p.R_LTe, 4)
                  << ", \"R_LTi\": " << fmt_f(p.R_LTi, 4) << ", \"tau\": " << fmt_f(p.tau, 4)
                  << ", \"eps\": " << fmt_f(p.eps, 4) << ", \"s_hat\": " << fmt_f(p.s_hat, 4)
                  << ", \"q\": " << fmt_f(p.q, 4) << ", \"nu_eff\": " << fmt_f(p.nu_eff, 4)
                  << ", \"mu_mass\": " << fmt_f(p.mu_mass, 2) << ", \"te_mode\": " << p.te_mode << "},\n";
        std::cout << "    \"modes\": [\n";
        std::vector<ModeResult> ms;
        cd prev_seed(0.0, 0.0);
        bool have_prev = false;
        for (size_t i = 0; i < kys.size(); ++i) {
            std::vector<cd> ex;
            if (have_prev) ex.push_back(prev_seed * (kys[i] / kys[i - 1]));
            auto m = find_dominant_mode(kys[i], p, bt, lg, ex);
            if (m.found) { prev_seed = cd(m.wr, m.gamma); have_prev = true; }
            ms.push_back(m);
            print_mode_json(m, i + 1 < kys.size());
        }
        std::cout << "    ],\n  ";
        print_summary_json(summarize_spectrum(ms, p));
        std::cout << "\n  },\n";
    };

    Params base_tem;
    base_tem.R_Ln = 3.0; base_tem.R_LTe = 10.0; base_tem.R_LTi = 0.0;
    base_tem.tau = 1.0; base_tem.eps = 0.18; base_tem.s_hat = 0.8; base_tem.q = 2.0;
    base_tem.nu_eff = 0.0; base_tem.te_mode = 1;
    run_spectrum("baseline_ctem_etai0", base_tem, ky_grid);

    // Baseline B: ITG+TEM+ETG reactor-relevant (R/LTi=6.9, R/LTe=10, R/Ln=2.2)
    Params base_mix = base_tem;
    base_mix.R_Ln = 2.2; base_mix.R_LTe = 10.0; base_mix.R_LTi = 6.9; base_mix.te_mode = 1;
    run_spectrum("baseline_itg_tem_etg", base_mix, ky_grid);

    // Baseline C: Exact Lorentz pitch-angle diffusion vs Krook at nu_eff = 1.0 (R/Ln=3, R/LTe=10, R/LTi=2.5)
    Params col_krook = base_tem;
    col_krook.R_LTi = 2.5; col_krook.nu_eff = 1.0; col_krook.te_mode = 1;
    run_spectrum("collisional_krook_nu1", col_krook, ky_grid);

    Params col_lor = col_krook;
    col_lor.te_mode = 2;
    run_spectrum("collisional_lorentz_nu1", col_lor, ky_grid);

    // 4. EAST discharge #138384 (Sun et al., Nucl. Fusion 66, 066026, 2026, Table 1)
    //    t = 4.32 s vs t = 4.37 s (R/LTi ~ 5.0 representative core value; also test R/LTi = 0)
    std::vector<double> east_kys = {0.08, 0.12, 0.18, 0.30, 0.50, 0.80, 1.20, 2.00, 2.80, 3.40, 4.00, 6.00, 10.0};
    Params east_432;
    east_432.R_Ln = 3.43; east_432.R_LTe = 10.44; east_432.R_LTi = 0.0;
    east_432.tau = 1.24 / 1.13; east_432.eps = 0.52 * 0.45 / 1.85; east_432.s_hat = 1.0;
    east_432.q = 2.0; east_432.nu_eff = 1.13; east_432.te_mode = 2; east_432.mu_mass = 3672.3;
    run_spectrum("east_138384_t432_lorentz", east_432, east_kys);

    Params east_437 = east_432;
    east_437.R_Ln = 2.73; east_437.R_LTe = 11.57; east_437.tau = 0.90 / 0.92; east_437.nu_eff = 2.41;
    run_spectrum("east_138384_t437_lorentz", east_437, east_kys);

    Params east_437_lownu = east_437;
    east_437_lownu.nu_eff = 0.2;
    run_spectrum("east_138384_t437_nu02_lorentz", east_437_lownu, east_kys);

    // 5. LTX-like flat-temperature ubiquitous mode benchmark (Choudhary et al., Nucl. Fusion 65, 086006, 2025)
    //    R0=40 cm, a=26 cm, s0=0.83, a/Ln=1.54 -> R/Ln=2.369, eps=0.5395, q=2.2654, Ti/Te=0.6 -> tau=1/0.6
    std::vector<double> ltx_kys = {0.30, 0.50, 0.67, 0.90, 1.14, 1.50, 2.00, 3.00, 4.00, 6.00};
    Params ltx_h;
    ltx_h.R_Ln = 1.54 * 40.0 / 26.0; ltx_h.R_LTe = 0.0; ltx_h.R_LTi = 0.0;
    ltx_h.tau = 1.0 / 0.6; ltx_h.eps = 0.83 * 26.0 / 40.0; ltx_h.s_hat = 0.5;
    ltx_h.q = 2.2654; ltx_h.nu_eff = 0.0; ltx_h.mu_mass = 1836.15; ltx_h.te_mode = 1;
    run_spectrum("ltx_um_eta0_H", ltx_h, ltx_kys);

    Params ltx_red = ltx_h; ltx_red.mu_mass = 400.0;
    run_spectrum("ltx_um_eta0_m400", ltx_red, ltx_kys);

    Params ltx_eta098 = ltx_h;
    ltx_eta098.R_LTe = 0.98 * ltx_h.R_Ln; ltx_eta098.R_LTi = 0.98 * ltx_h.R_Ln;
    run_spectrum("ltx_um_eta098_H", ltx_eta098, ltx_kys);

    // 6. 7-parameter sensitivity sweep around baseline (R_Ln=3, R_LTe=10, R_LTi=3, nu=0.2, s=0.8, q=2, eps=0.18, tau=1)
    std::vector<double> sw_kys = {0.15, 0.25, 0.35, 0.50, 0.70, 1.0, 1.5, 2.5, 4.0, 6.0, 10.0, 14.0};
    Params sw_base;
    sw_base.R_Ln = 3.0; sw_base.R_LTe = 10.0; sw_base.R_LTi = 3.0;
    sw_base.nu_eff = 0.2; sw_base.s_hat = 0.8; sw_base.q = 2.0; sw_base.eps = 0.18; sw_base.tau = 1.0;
    sw_base.te_mode = 1;

    struct SweepSpec { std::string name; std::vector<double> vals; };
    std::vector<SweepSpec> specs = {
        {"R_LTe", {3.0, 6.0, 10.0, 14.0, 18.0}},
        {"R_Ln",  {0.5, 1.5, 3.0, 6.0, 10.0}},
        {"nu_eff",{0.0, 0.2, 0.5, 1.0, 2.5, 5.0}},
        {"s_hat", {-0.3, 0.0, 0.4, 0.8, 1.5, 2.5}},
        {"q",     {1.2, 1.6, 2.0, 3.0, 4.5}},
        {"eps",   {0.08, 0.14, 0.18, 0.28, 0.40}},
        {"tau",   {0.5, 0.8, 1.0, 1.5, 2.5}}
    };

    std::cout << "  \"sensitivity_sweeps\": {\n";
    for (size_t is = 0; is < specs.size(); ++is) {
        std::cout << "    \"" << specs[is].name << "\": [\n";
        for (size_t iv = 0; iv < specs[is].vals.size(); ++iv) {
            Params p = sw_base;
            double val = specs[is].vals[iv];
            if (specs[is].name == "R_LTe") p.R_LTe = val;
            else if (specs[is].name == "R_Ln") p.R_Ln = val;
            else if (specs[is].name == "nu_eff") p.nu_eff = val;
            else if (specs[is].name == "s_hat") p.s_hat = val;
            else if (specs[is].name == "q") p.q = val;
            else if (specs[is].name == "eps") p.eps = val;
            else if (specs[is].name == "tau") p.tau = val;

            std::vector<ModeResult> ms;
            for (double ky : sw_kys) ms.push_back(find_dominant_mode(ky, p, bt, lg));
            auto s = summarize_spectrum(ms, p);
            std::cout << "      {\"val\": " << fmt_f(val, 4)
                      << ", \"gamma_max_low\": " << fmt(s.gamma_max_low, 7)
                      << ", \"ky_max_low\": " << fmt_f(s.ky_max_low, 3)
                      << ", \"gamma_max_swtem\": " << fmt(s.gamma_max_swtem, 7)
                      << ", \"ky_max_swtem\": " << fmt_f(s.ky_max_swtem, 3)
                      << ", \"gamma_max_temetg\": " << fmt(s.gamma_max_temetg, 7)
                      << ", \"ky_max_temetg\": " << fmt_f(s.ky_max_temetg, 3)
                      << ", \"gamma_max_comb_1_15\": " << fmt(s.gamma_max_comb_1_15, 7)
                      << ", \"ky_max_comb_1_15\": " << fmt_f(s.ky_max_comb_1_15, 3)
                      << ", \"gamma_swtem_over_low\": " << fmt(s.gamma_swtem_over_low, 7)
                      << ", \"gamma_temetg_over_low\": " << fmt(s.gamma_temetg_over_low, 7)
                      << ", \"gamma_comb_1_15_over_low\": " << fmt(s.gamma_comb_1_15_over_low, 7)
                      << ", \"chi_e_ml_iso_0\": " << fmt(s.chi_e_ml_iso_0, 7)
                      << ", \"chi_i_ml_iso_0\": " << fmt(s.chi_i_ml_iso_0, 7)
                      << ", \"chi_e_ml_iso_qE\": " << fmt(s.chi_e_ml_iso_qE, 7)
                      << ", \"chi_i_ml_iso_qE\": " << fmt(s.chi_i_ml_iso_qE, 7)
                      << ", \"chi_e_aniso_qE\": " << fmt(s.chi_e_aniso_qE, 7)
                      << ", \"chi_e_swtem_iso_qE\": " << fmt(s.chi_e_swtem_iso_qE, 7)
                      << ", \"chi_e_temetg_iso_qE\": " << fmt(s.chi_e_temetg_iso_qE, 7)
                      << ", \"chi_e_swtem_aniso_qE\": " << fmt(s.chi_e_swtem_aniso_qE, 7)
                      << ", \"chi_e_temetg_aniso_qE\": " << fmt(s.chi_e_temetg_aniso_qE, 7)
                      << ", \"Qe_over_Ge_low\": " << fmt(s.Qe_over_Ge_low, 7)
                      << ", \"Qe_over_Ge_swtem\": " << fmt(s.Qe_over_Ge_swtem, 7)
                      << ", \"Qe_over_Ge_temetg\": " << fmt(s.Qe_over_Ge_temetg, 7)
                      << ", \"chi_ratio_swtem\": " << fmt(s.chi_ratio_swtem, 7)
                      << ", \"chi_ratio_temetg\": " << fmt(s.chi_ratio_temetg, 7)
                      << ", \"max_ambi_err\": " << fmt(s.max_ambi_err, 5)
                      << ", \"max_rel_res\": " << fmt(s.max_rel_res, 5)
                      << "}" << (iv + 1 < specs[is].vals.size() ? "," : "") << "\n";
        }
        std::cout << "    ]" << (is + 1 < specs.size() ? "," : "") << "\n";
    }
    std::cout << "  },\n";

    // 7. Single-point Waltz quench-rule curve across gamma_E / gamma_max_low in [0, 12]
    //    for baseline_itg_tem_etg, separating low-k, sw-TEM, TEM-ETG, combined <= 15, and ETG,
    //    retaining signed ion flux & ratio, and reporting both effective total-energy and
    //    conductive (3/2 and 5/2 convective-subtracted) diffusivities.
    std::vector<ModeResult> mix_modes;
    for (double ky : {0.10, 0.15, 0.22, 0.30, 0.45, 0.60, 0.80, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0, 14.0, 20.0, 30.0, 45.0}) {
        mix_modes.push_back(find_dominant_mode(ky, base_mix, bt, lg));
    }
    auto mix_sum = summarize_spectrum(mix_modes, base_mix);
    double ky_temetg_lo = 0.12 * std::sqrt(base_mix.mu_mass);
    double ky_etg_lo = 0.25 * std::sqrt(base_mix.mu_mass);
    auto eval_quench_ci = [&](double ratio) {
        double gE = ratio * mix_sum.gamma_max_low;
        double ci = 0.0;
        for (const auto& m : mix_modes) {
            if (m.found && m.ky <= 15.0) {
                ci += (std::max(0.0, m.gamma - gE) / (m.ky * m.ky * m.ky)) * base_mix.tau * m.Qi / base_mix.R_LTi;
            }
        }
        return ci;
    };
    double lo_s = 0.75, hi_s = 1.0;
    for (int it = 0; it < 50; ++it) {
        double mid = 0.5 * (lo_s + hi_s);
        if (eval_quench_ci(mid) > 0.0) lo_s = mid; else hi_s = mid;
    }
    double gE_star_ratio = 0.5 * (lo_s + hi_s);
    double ce_at_star = 0.0;
    for (const auto& m : mix_modes) {
        if (m.found && m.ky <= 15.0) {
            double gnet = std::max(0.0, m.gamma - gE_star_ratio * mix_sum.gamma_max_low);
            ce_at_star += (gnet / (m.ky * m.ky * m.ky)) * m.Qe / base_mix.R_LTe;
        }
    }
    // Precompute gE = 0 baselines for explicit retention fractions
    double ce_aniso_comb_0 = 0.0, ce_aniso_swtem_0 = 0.0, ce_aniso_temetg_0 = 0.0;
    double ce_aniso_low_plus_swtem_0 = 0.0;
    for (const auto& m : mix_modes) {
        if (!m.found || m.ky > 15.0) continue;
        double kx = (m.ky >= 1.0) ? 1.0 : m.ky;
        double val = (m.gamma / (kx * kx * m.ky)) * m.Qe / base_mix.R_LTe;
        ce_aniso_comb_0 += val;
        if (m.ky < 1.0) ce_aniso_low_plus_swtem_0 += val;
        else if (m.ky < ky_temetg_lo) { ce_aniso_swtem_0 += val; ce_aniso_low_plus_swtem_0 += val; }
        else if (m.ky < ky_etg_lo) ce_aniso_temetg_0 += val;
    }
    std::cout << "  \"waltz_quench_meta\": {\"gE_star_over_gITG\": " << fmt(gE_star_ratio, 10)
              << ", \"chi_e_iso_at_gE_star\": " << fmt(ce_at_star, 8)
              << ", \"chi_e_aniso_comb_0\": " << fmt(ce_aniso_comb_0, 8)
              << ", \"chi_e_aniso_swtem_0\": " << fmt(ce_aniso_swtem_0, 8)
              << ", \"chi_e_aniso_temetg_0\": " << fmt(ce_aniso_temetg_0, 8)
              << ", \"chi_e_aniso_low_plus_swtem_0\": " << fmt(ce_aniso_low_plus_swtem_0, 8)
              << ", \"kx_model\": \"min(ky, 1.0)\""
              << ", \"applied_shear_model\": \"Waltz quench rule gamma_net = max(0, gamma - gamma_E)\""
              << ", \"discrete_ky_grid\": \"0.10..14.0 (sw-TEM: 1.0..6.0; TEM-ETG: 8.0,10.0,14.0; ETG: 20,30,45)\"},\n";

    std::cout << "  \"waltz_quench_curve\": [\n";
    std::vector<double> gE_ratios = {0.0, 0.25, 0.5, 0.75, 0.90, 0.95, 0.99, 1.0, 1.1, 1.25, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0};
    for (size_t ig = 0; ig < gE_ratios.size(); ++ig) {
        double gE = gE_ratios[ig] * mix_sum.gamma_max_low;
        double ce_iso = 0.0, ci_iso = 0.0, ce_aniso = 0.0, ce_etg = 0.0, ci_etg = 0.0;
        double ce_sw = 0.0, ci_sw = 0.0, cea_sw = 0.0;
        double ce_te = 0.0, ci_te = 0.0, cea_te = 0.0;
        double ce_c32 = 0.0, ci_c32 = 0.0, ce_c52 = 0.0, ci_c52 = 0.0;
        for (const auto& m : mix_modes) {
            if (!m.found) continue;
            double gnet = std::max(0.0, m.gamma - gE);
            double si = gnet / (m.ky * m.ky * m.ky);
            if (m.ky <= 15.0) {
                double ce = si * m.Qe / base_mix.R_LTe;
                double ci = si * base_mix.tau * m.Qi / base_mix.R_LTi;
                double kx = (m.ky >= 1.0) ? 1.0 : m.ky;
                double cea = (gnet / (kx * kx * m.ky)) * m.Qe / base_mix.R_LTe;
                ce_iso += ce;
                ci_iso += ci;
                ce_aniso += cea;
                ce_c32 += si * (m.Qe - 1.5 * m.Gamma_e) / base_mix.R_LTe;
                ci_c32 += si * base_mix.tau * (m.Qi - 1.5 * m.Gamma_i / base_mix.tau) / base_mix.R_LTi;
                ce_c52 += si * (m.Qe - 2.5 * m.Gamma_e) / base_mix.R_LTe;
                ci_c52 += si * base_mix.tau * (m.Qi - 2.5 * m.Gamma_i / base_mix.tau) / base_mix.R_LTi;
                if (m.ky >= 1.0 && m.ky < ky_temetg_lo) {
                    ce_sw += ce; ci_sw += ci; cea_sw += cea;
                } else if (m.ky >= ky_temetg_lo && m.ky < ky_etg_lo) {
                    ce_te += ce; ci_te += ci; cea_te += cea;
                }
            } else {
                ce_etg += si * m.Qe / base_mix.R_LTe;
                ci_etg += si * base_mix.tau * m.Qi / base_mix.R_LTi;
            }
        }
        auto sratio = [](double num, double den) -> double {
            return (std::abs(den) > 1e-12) ? (num / den) : 0.0;
        };
        std::cout << "    {\"gE_over_gITG\": " << fmt_f(gE_ratios[ig], 3)
                  << ", \"gE\": " << fmt(gE, 7)
                  << ", \"chi_e_iso\": " << fmt(ce_iso, 7)
                  << ", \"chi_i_iso\": " << fmt(ci_iso, 7)
                  << ", \"chi_e_aniso\": " << fmt(ce_aniso, 7)
                  << ", \"chi_e_over_chi_i_iso\": " << fmt(sratio(ce_iso, ci_iso), 7)
                  << ", \"chi_e_swtem_iso\": " << fmt(ce_sw, 7)
                  << ", \"chi_i_swtem_iso\": " << fmt(ci_sw, 7)
                  << ", \"chi_e_swtem_aniso\": " << fmt(cea_sw, 7)
                  << ", \"chi_e_over_chi_i_swtem_iso\": " << fmt(sratio(ce_sw, ci_sw), 7)
                  << ", \"chi_e_temetg_iso\": " << fmt(ce_te, 7)
                  << ", \"chi_i_temetg_iso\": " << fmt(ci_te, 7)
                  << ", \"chi_e_temetg_aniso\": " << fmt(cea_te, 7)
                  << ", \"chi_e_over_chi_i_temetg_iso\": " << fmt(sratio(ce_te, ci_te), 7)
                  << ", \"chi_e_cond32_iso\": " << fmt(ce_c32, 7)
                  << ", \"chi_i_cond32_iso\": " << fmt(ci_c32, 7)
                  << ", \"chi_e_over_chi_i_cond32_iso\": " << fmt(sratio(ce_c32, ci_c32), 7)
                  << ", \"chi_e_cond52_iso\": " << fmt(ce_c52, 7)
                  << ", \"chi_i_cond52_iso\": " << fmt(ci_c52, 7)
                  << ", \"chi_e_over_chi_i_cond52_iso\": " << fmt(sratio(ce_c52, ci_c52), 7)
                  << ", \"chi_e_etg_iso\": " << fmt(ce_etg, 7)
                  << ", \"chi_i_etg_iso\": " << fmt(ci_etg, 7)
                  << ", \"ret_aniso_comb\": " << fmt(sratio(ce_aniso, ce_aniso_comb_0), 7)
                  << ", \"ret_aniso_swtem_only\": " << fmt(sratio(cea_sw, ce_aniso_swtem_0), 7)
                  << ", \"ret_aniso_swtem_vs_low_plus_swtem\": " << fmt(sratio(cea_sw, ce_aniso_low_plus_swtem_0), 7)
                  << ", \"ret_aniso_temetg_only\": " << fmt(sratio(cea_te, ce_aniso_temetg_0), 7)
                  << "}"
                  << (ig + 1 < gE_ratios.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";

    // 7b. Trapped vs passing electron ablation (full vs adiabatic_pe vs disable_te vs pure_te)
    auto emit_ablation = [&](const std::string& label, const Params& pbase, bool comma) {
        std::cout << "    \"" << label << "\": [\n";
        std::vector<double> akys = {1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 14.0, 20.0, 30.0};
        for (size_t i = 0; i < akys.size(); ++i) {
            double ky = akys[i];
            auto mf = find_dominant_mode(ky, pbase, bt, lg);
            Params p_ape = pbase; p_ape.adiabatic_pe = true;
            auto ma = find_dominant_mode(ky, p_ape, bt, lg);
            Params p_nte = pbase; p_nte.disable_te = true;
            auto mn = find_dominant_mode(ky, p_nte, bt, lg);
            Params p_pte = pbase; p_pte.adiabatic_pe = true; p_pte.adiabatic_ions = true;
            auto mp = find_dominant_mode(ky, p_pte, bt, lg);
            std::cout << "      {\"ky\": " << fmt_f(ky, 2)
                      << ", \"branch\": \"" << mf.branch << "\""
                      << ", \"full_wr\": " << fmt(mf.wr, 8) << ", \"full_gamma\": " << fmt(mf.gamma, 8)
                      << ", \"adiabPE_wr\": " << fmt(ma.found ? ma.wr : 0.0, 8) << ", \"adiabPE_gamma\": " << fmt(ma.found ? ma.gamma : 0.0, 8)
                      << ", \"noTE_wr\": " << fmt(mn.found ? mn.wr : 0.0, 8) << ", \"noTE_gamma\": " << fmt(mn.found ? mn.gamma : 0.0, 8)
                      << ", \"pureTE_wr\": " << fmt(mp.found ? mp.wr : 0.0, 8) << ", \"pureTE_gamma\": " << fmt(mp.found ? mp.gamma : 0.0, 8)
                      << ", \"Qe_te\": " << fmt(mf.Qe_te, 8) << ", \"Qe_pe\": " << fmt(mf.Qe_pe, 8)
                      << ", \"Qe_te_frac\": " << fmt(mf.Qe_te_frac, 7) << ", \"Qe_pe_frac\": " << fmt(mf.Qe_pe_frac, 7)
                      << ", \"Gamma_te\": " << fmt(mf.Gamma_te, 8) << ", \"Gamma_pe\": " << fmt(mf.Gamma_pe, 8)
                      << "}" << (i + 1 < akys.size() ? "," : "") << "\n";
        }
        std::cout << "    ]" << (comma ? "," : "") << "\n";
    };
    std::cout << "  \"mode_response_ablation\": {\n";
    emit_ablation("baseline_itg_tem_etg", base_mix, true);
    emit_ablation("baseline_ctem_etai0", base_tem, false);
    std::cout << "  },\n";

    // 7c. Magnetic shear s_hat = 2.5 low-ky multi-seed + quadrature-doubling audit
    {
        Params ps = sw_base;
        ps.s_hat = 2.5;
        cd w_cand(-1.247636, 0.000653);
        auto ev1 = eval_dispersion(w_cand, 0.25, ps, bt, lg, 1);
        auto ev2 = eval_dispersion(w_cand, 0.25, ps, bt, lg, 2);
        auto ev4 = eval_dispersion(w_cand, 0.25, ps, bt, lg, 4);
        double rel1 = std::abs(ev1.D) / (1.0 + ps.tau);
        double rel2 = std::abs(ev2.D) / (1.0 + ps.tau);
        double rel4 = std::abs(ev4.D) / (1.0 + ps.tau);
        // Check dense 17 x 6 = 102 seed scan across low ky with graded v_perp quadrature
        std::vector<double> shat_kys = {0.15, 0.25, 0.35, 0.50, 0.70, 0.85};
        std::vector<double> wr_fs = {-3.0, -2.0, -1.5, -1.0, -0.6, -0.35, -0.2, -0.1, -0.05, 0.02, 0.08, 0.15, 0.3, 0.5, 0.8, 1.2, 2.0};
        std::vector<double> gi_fs = {0.0005, 0.005, 0.03, 0.10, 0.25, 0.50};
        int total_low_roots = 0;
        std::cout << "  \"shat25_audit\": {\n";
        std::cout << "    \"candidate_ky025_w\": {\"wr\": " << fmt(w_cand.real(), 8) << ", \"gamma\": " << fmt(w_cand.imag(), 8)
                  << ", \"graded_qs1_rel_res\": " << fmt(rel1, 8)
                  << ", \"graded_qs2_rel_res\": " << fmt(rel2, 8)
                  << ", \"graded_qs4_rel_res\": " << fmt(rel4, 8)
                  << ", \"ion_G0_qs1_re\": " << fmt(ev1.ion.G0.real(), 10) << ", \"ion_G0_qs1_im\": " << fmt(ev1.ion.G0.imag(), 10)
                  << ", \"ion_G0_qs4_re\": " << fmt(ev4.ion.G0.real(), 10) << ", \"ion_G0_qs4_im\": " << fmt(ev4.ion.G0.imag(), 10)
                  << "},\n";
        std::cout << "    \"n_seeds_per_ky\": " << (wr_fs.size() * gi_fs.size()) << ",\n";
        std::cout << "    \"low_ky_scan\": [\n";
        for (size_t ik = 0; ik < shat_kys.size(); ++ik) {
            double ky = shat_kys[ik];
            double scale = ky * std::max({1.0, ps.R_Ln, ps.R_LTe, ps.R_LTi});
            int nfound = 0;
            for (double wrf : wr_fs) {
                for (double gif : gi_fs) {
                    auto [ok, w] = solve_root(cd(wrf * scale, gif * scale), ky, ps, bt, lg, 60, 1e-11, 1);
                    if (!ok || !std::isfinite(w.real()) || !std::isfinite(w.imag()) || w.imag() <= 1e-5) continue;
                    // Verify root survives quadrature doubling!
                    auto evc = eval_dispersion(w, ky, ps, bt, lg, 2);
                    if (std::abs(evc.D) / (1.0 + ps.tau) < 1e-5) {
                        ++nfound;
                    }
                }
            }
            total_low_roots += nfound;
            std::cout << "      {\"ky\": " << fmt_f(ky, 2) << ", \"converged_roots_quad2x\": " << nfound << "}"
                      << (ik + 1 < shat_kys.size() ? "," : "") << "\n";
        }
        std::cout << "    ],\n    \"total_low_ky_roots_found\": " << total_low_roots << "\n  },\n";
    }

    // 8. Check passing-electron transit cutoff & collisionality decoupling across ky for base_tem (nu=0.5)
    Params dec = base_tem; dec.nu_eff = 0.5; dec.te_mode = 2;
    std::cout << "  \"collisional_decoupling_check\": {\n";
    std::cout << "    \"gamma_nu0_vs_nu05\": [\n";
    std::vector<double> dkys = {0.15, 0.30, 0.60, 1.0, 2.0, 4.0, 8.0, 12.0};
    for (size_t i = 0; i < dkys.size(); ++i) {
        Params d0 = dec; d0.nu_eff = 0.0;
        auto m0 = find_dominant_mode(dkys[i], d0, bt, lg);
        auto m1 = find_dominant_mode(dkys[i], dec, bt, lg);
        double ratio = (m0.found && m0.gamma > 1e-9 && m1.found) ? (m1.gamma / m0.gamma) : 0.0;
        std::cout << "      {\"ky\": " << fmt_f(dkys[i], 3)
                  << ", \"gamma_nu0\": " << fmt(m0.gamma, 8)
                  << ", \"gamma_nu05_lorentz\": " << fmt(m1.gamma, 8)
                  << ", \"survival_ratio\": " << fmt(ratio, 7) << "}"
                  << (i + 1 < dkys.size() ? "," : "") << "\n";
    }
    std::cout << "    ]\n  }\n";

    std::cout << "}\n";
    return 0;
}
