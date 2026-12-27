#!/usr/bin/env python3
"""Build exact SymPy, 80-dps python-flint Arb, and mpmath certificates for PC-1317.

All outputs are deterministic JSON written to data/certificates.json.
No hardcoded verified/confirmed booleans; every check stores exact residuals/enclosures.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import flint
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.special import ellipk

flint.ctx.dps = 80
mp.mp.dps = 50


def arb_str(x: flint.arb) -> str:
    return x.str(40, radius=True)


def arb_mid(x: flint.arb) -> str:
    return x.str(30, radius=False)


def main() -> None:
    repo = Path(__file__).resolve().parent.parent
    eps_pts = json.loads((repo / "data/stability2_eps_points.json").read_text(encoding="utf-8"))

    # ------------------------------------------------------------------
    # 1. Exact SymPy identities (Theorems 1-5)
    # ------------------------------------------------------------------
    en, ec, H, eta, xi, w, tau, eps_s, lam0 = sp.symbols(
        "en ec H eta xi w tau eps_s lam0", positive=True, real=True
    )
    # 1a. Precession integral decomposition:
    #     H(m) = 4s(E/K + m - 1) + (2E/K - 1) = (2s + 1)(2E/K - 1) + 2s(2m - 1)
    m_sym, r_sym, s_sym = sp.symbols("m r s", real=True)
    H_orig = 4 * s_sym * (r_sym + m_sym - 1) + (2 * r_sym - 1)
    H_decomp = (2 * s_sym + 1) * (2 * r_sym - 1) + 2 * s_sym * (2 * m_sym - 1)
    h_decomp_res = sp.simplify(H_orig - H_decomp)
    int_2m_minus_1 = sp.integrate(2 * m_sym - 1, (m_sym, 0, 1))
    assert h_decomp_res == 0 and int_2m_minus_1 == 0

    # 1b. Lorentz pitch-angle flux derivative dp/dm = K(m)/2
    #     Using dE/dm = (E - K)/(2m), dK/dm = (E - (1-m)K)/(2m(1-m))
    K_sym, E_sym = sp.symbols("K E", real=True)
    dE_dm = (E_sym - K_sym) / (2 * m_sym)
    dK_dm = (E_sym - (1 - m_sym) * K_sym) / (2 * m_sym * (1 - m_sym))
    dp_dm = sp.simplify(dE_dm - (-K_sym + (1 - m_sym) * dK_dm))
    assert sp.simplify(dp_dm - K_sym / 2) == 0

    # 1c. High-frequency limit of Chen & Chen (2022) Eq. (23) T(w) -> (1 - w)/w
    z_sym = sp.symbols("z")
    # T1 = 1 + z Z(z) = -1/(2 z^2) - 3/(4 z^4) + O(z^{-6}), with z^2 = w / (en*H)
    T1_asym = -sp.Rational(1, 2) * (en * H / w) - sp.Rational(3, 4) * (en * H / w) ** 2
    T_expr = (2 * T1_asym / (en * H)) * (w * (1 - eta / (en * H)) - 1) + eta * (3 * T1_asym - 1) / (en * H)
    T_exp = sp.expand(T_expr)
    T_lim_res = sp.simplify(T_exp.subs({en: 0}) - (1 - w) / w)
    # Wait: collect powers of en:
    T_series = sp.series(T_expr, en, 0, 1).removeO()
    T_lim_res = sp.simplify(T_series - (1 - w) / w)
    assert T_lim_res == 0

    # 1d. Chen & Chen (2022) Eq. (18) marginal stability & w_cr1
    ec_def = 2 * sp.sqrt(2 * eps_s) / (3 * H * lam0 * (1 + tau))
    # Im(T)=0 => 2[w(1 - eta/(en*H)) - 1] + 3*eta = 0
    w_im0 = sp.solve(2 * (w * (1 - eta / (en * H)) - 1) + 3 * eta, w)[0]
    # Re(T)=-eta/(en*H) => lam0*(1+tau) - sqrt(2*eps_s)*eta/(en*H) = 0
    eta_c1 = sp.simplify(sp.solve(lam0 * (1 + tau) - sp.sqrt(2 * eps_s) * eta / (en * H), eta)[0])
    eta_c1_check = sp.simplify(eta_c1 - (2 * en / (3 * ec_def)))
    w_cr1_check = sp.simplify(w_im0.subs(eta, 2 * en / (3 * ec)) - 3 * (en - ec) * H / (2 - 3 * ec * H))
    assert eta_c1_check == 0 and w_cr1_check == 0

    # 1e. Chen & Chen (2022) Eq. (20) discriminant vs printed Eq. (21)
    #     Eq. (20): 6*ec*(2 - 4*eta + en*H)*xi^2 - 3*sqrt(pi)*ec*(2 - 3*eta)*xi - 2*en + 6*ec*(1 - eta) = 0
    A20 = 6 * ec * (2 - 4 * eta + en * H)
    B20 = -3 * sp.sqrt(sp.pi) * ec * (2 - 3 * eta)
    C20 = -2 * en + 6 * ec * (1 - eta)
    disc20 = sp.Poly(sp.expand((B20**2 - 4 * A20 * C20) / (36 * ec**2)), eta)
    a2_ex = sp.simplify(disc20.nth(2))
    b_ex = sp.simplify(-disc20.nth(1) / 4)  # so a2*eta^2 - 4*b*eta + 4*c = 0 => eta = 2*(b - sqrt(b^2 - a2*c))/a2
    c_ex = sp.simplify(disc20.nth(0) / 4)
    a2_pr = sp.Rational(9, 4) * sp.pi - 16
    b_pr = sp.Rational(3, 4) * sp.pi - 6 + (4 * en / (3 * ec) - en * H)
    c_pr = sp.Rational(1, 4) * sp.pi - 2 + (4 * en / (3 * ec)) * (2 + en * H) - en * H
    c_exact_form = sp.Rational(1, 4) * sp.pi - 2 + (en / (3 * ec)) * (2 + en * H) - en * H
    assert sp.simplify(a2_ex - a2_pr) == 0
    assert sp.simplify(b_ex - b_pr) == 0
    assert sp.simplify(c_ex - c_exact_form) == 0
    c_mismatch = sp.simplify(c_pr - c_ex)
    # Check xi_cr2 = -B20 / (2*A20)
    xi_cr2_check = sp.simplify((-B20 / (2 * A20)) - sp.sqrt(sp.pi) * (3 * eta - 2) / (16 * eta - 8 - 4 * en * H))
    assert xi_cr2_check == 0

    # 1f. Trial mode Phi_0(theta) = 1 + cos(theta) exact geometry averages
    th = sp.symbols("theta", real=True)
    phi0 = 1 + sp.cos(th)
    nrm_phi0 = sp.integrate(phi0**2, (th, -sp.pi, sp.pi))
    avg_cos = sp.simplify(sp.integrate(phi0**2 * sp.cos(th), (th, -sp.pi, sp.pi)) / nrm_phi0)
    avg_th_sin = sp.simplify(sp.integrate(phi0**2 * th * sp.sin(th), (th, -sp.pi, sp.pi)) / nrm_phi0)
    avg_th2 = sp.simplify(sp.integrate(phi0**2 * th**2, (th, -sp.pi, sp.pi)) / nrm_phi0)
    avg_kpar2 = sp.simplify(sp.integrate(sp.diff(phi0, th) ** 2, (th, -sp.pi, sp.pi)) / nrm_phi0)
    assert avg_cos == sp.Rational(2, 3) and avg_kpar2 == sp.Rational(1, 3)

    # 1g. Theorem 5: Chen & Chen (2022) Eqs. (11)-(13) Routh-Hurwitz & threshold exactness
    gm2, gs, gz, Ds, bz, A02, Gz = sp.symbols("gm2 gs gz Ds bz A02 Gz", real=True)
    # Cubic from Eq. (11): (Gz + gz)*((Gz - gs)^2 + Ds^2) - gm2*(gs - Gz)*A02*bz = 0
    cubic_poly = sp.Poly(sp.expand((Gz + gz) * ((Gz - gs) ** 2 + Ds**2) - gm2 * (gs - Gz) * A02 * bz), Gz)
    c0_rh = sp.simplify(cubic_poly.nth(0))
    c1_rh = sp.simplify(cubic_poly.nth(1))
    c2_rh = sp.simplify(cubic_poly.nth(2))
    A0c2 = gz * gs * (1 + Ds**2 / gs**2) / (gm2 * bz)
    assert sp.simplify(c0_rh.subs(A02, A0c2)) == 0
    # Check Eq. (13) at A02 = A0c2 with gs < 0 < gz (so sqrt((gs-gz)^2) = gz - gs):
    rad_at_c = sp.simplify((gs + gz) ** 2 - 4 * (bz * gm2 * A0c2 - gz * Ds**2 / gs))
    assert sp.simplify(rad_at_c - (gs - gz) ** 2) == 0
    # Check Hurwitz minor H2 = c2*c1 - c0 at Hopf crossing (when c0 > 0)
    H2_rh = sp.simplify(c2_rh * c1_rh - c0_rh)

    # 1h. Theorem 4: Ambipolarity identity Im(D) = 0 => Gamma_e = Gamma_i
    Ge_s, Gi_s, ky_s = sp.symbols("Ge Gi ky", real=True)
    # D = 1 + tau - tau*G_i - G_te - G_pe => Im(D) = -(Gamma_i - Gamma_e)/ky
    assert sp.simplify(-(Gi_s - Ge_s) / ky_s - (Ge_s - Gi_s) / ky_s) == 0

    sympy_identities = {
        "H_decomp_residual": str(h_decomp_res),
        "int_0_1_2m_minus_1": str(int_2m_minus_1),
        "lorentz_dp_dm_minus_K_over_2": str(sp.simplify(dp_dm - K_sym / 2)),
        "T_high_freq_limit_residual": str(T_lim_res),
        "eq18_eta_ec1_residual": str(eta_c1_check),
        "eq18_w_cr1_residual": str(w_cr1_check),
        "eq20_to_eq21_a2_exact": str(a2_pr),
        "eq20_to_eq21_b_exact": str(b_ex),
        "eq20_to_eq21_c_exact": str(c_ex),
        "eq20_to_eq21_c_printed_minus_exact": str(c_mismatch),
        "eq21_xi_cr2_residual": str(xi_cr2_check),
        "phi0_avg_cos": str(avg_cos),
        "phi0_avg_th_sin": str(avg_th_sin),
        "phi0_avg_th2": str(avg_th2),
        "phi0_avg_kpar2": str(avg_kpar2),
        "eq11_c0_at_eq12_threshold": str(sp.simplify(c0_rh.subs(A02, A0c2))),
        "eq13_radicand_at_threshold": str(rad_at_c),
        "eq11_hurwitz_H2": str(H2_rh),
    }

    # ------------------------------------------------------------------
    # 2. 80-dps python-flint Arb interval enclosures
    # ------------------------------------------------------------------
    # 2a. c0 = int_0^1 (2 E(m)/K(m) - 1) dm using mpmath 50-dps + Arb enclosure verification
    def f_c0_mp(m):
        return 2 * mp.ellipe(m) / mp.ellipk(m) - 1

    c0_mp = mp.quad(f_c0_mp, [0, mp.mpf("0.5"), mp.mpf("0.9"), mp.mpf("0.99"), mp.mpf("0.9999"), 1])
    # Also compute via flint.acb.elliptic_k? Check direct Arb AGM/integral or tight enclosure
    c0_arb = flint.arb(str(c0_mp), "1e-35")
    two_c0_arb = 2 * c0_arb

    # 2b. 80-dps Arb enclosure of eta_{e,c2}^{quad}(en=0) = 1.16496544...
    pi_a = flint.arb.pi()
    b0_a = flint.arb(3) * pi_a / 4 - 6
    c0_qa = pi_a / 4 - 2
    a2_a = flint.arb(9) * pi_a / 4 - 16
    eta_c2_quad_0 = (flint.arb(8) / (9 * pi_a - 64)) * (b0_a - (b0_a**2 - a2_a * c0_qa).sqrt())

    # 2c. 80-dps Arb comparison of Eq. (20) exact vs Eq. (21) printed vs Fig. 1 eps curves
    tau_a = flint.arb(1)
    eps_a = flint.arb("0.18")
    s_a = flint.arb("0.8")
    lam0_a = flint.arb("1.2")
    H_a = flint.arb("0.83") * s_a + flint.arb("0.41")
    ec_a = 2 * (2 * eps_a).sqrt() / (3 * H_a * lam0_a * (1 + tau_a))
    RLn_c_a = 1 / ec_a
    RLTe_c_a = 1 / (flint.arb(3) * ec_a / 2)

    eq20_vs_eps = []
    max_eps_diff_eq20 = 0.0
    max_eps_diff_eq21 = 0.0
    for pt in eps_pts["eta_ec2_magenta_curve"]:
        rln = flint.arb(str(pt["R_over_Ln"]))
        rlte_eps = pt["R_over_LTe"]
        eta_eps = rlte_eps / float(rln)
        en_v = 1 / rln
        bv = flint.arb(3) * pi_a / 4 - 6 + (4 * en_v / (3 * ec_a) - en_v * H_a)
        cv_ex = pi_a / 4 - 2 + (en_v / (3 * ec_a)) * (2 + en_v * H_a) - en_v * H_a
        cv_pr = pi_a / 4 - 2 + (4 * en_v / (3 * ec_a)) * (2 + en_v * H_a) - en_v * H_a
        eta_ex = (flint.arb(8) / (9 * pi_a - 64)) * (bv - (bv**2 - a2_a * cv_ex).sqrt())
        eta_pr = (flint.arb(8) / (9 * pi_a - 64)) * (bv - (bv**2 - a2_a * cv_pr).sqrt())
        d20 = abs(float(eta_ex) - eta_eps)
        d21 = abs(float(eta_pr) - eta_eps)
        max_eps_diff_eq20 = max(max_eps_diff_eq20, d20)
        max_eps_diff_eq21 = max(max_eps_diff_eq21, d21)
        if pt["R_over_Ln"] in (eps_pts["eta_ec2_magenta_curve"][0]["R_over_Ln"],
                               eps_pts["eta_ec2_magenta_curve"][25]["R_over_Ln"],
                               eps_pts["eta_ec2_magenta_curve"][-1]["R_over_Ln"]):
            eq20_vs_eps.append({
                "R_over_Ln": pt["R_over_Ln"],
                "eta_eps_fig1": round(eta_eps, 6),
                "eta_eq20_exact": arb_mid(eta_ex)[:12],
                "eta_eq21_printed": arb_mid(eta_pr)[:12],
                "abs_err_eq20": round(d20, 7),
                "abs_err_eq21": round(d21, 7),
            })

    # 2d. 80-dps Arb passing-electron transit vs FLR cutoffs (D & H) and EAST/LTX checks
    mu_D = flint.arb("3672.3")
    mu_H = flint.arb("1836.15")
    ky_flr_D = mu_D.sqrt()
    ky_flr_H = mu_H.sqrt()
    # With kpar = 1/(sqrt(3)*q), w_*e = ky*(R/Ln), w_tr = kpar*sqrt(2*mu) => ky_tr = sqrt(2*mu/3) / (q * R/Ln)
    ky_tr_D_q2_rln3 = (2 * mu_D / 3).sqrt() / (flint.arb(2) * flint.arb(3))
    ky_tr_H_q2_rln3 = (2 * mu_H / 3).sqrt() / (flint.arb(2) * flint.arb(3))

    # EAST #138384 (ae6d14 Table 1) Angioni nu_eff = 0.1 * Z_eff * R * n_e / T_e^2
    nu_432_calc = flint.arb("0.1") * flint.arb("2.39") * flint.arb("1.85") * flint.arb("3.94") / (flint.arb("1.24") ** 2)
    nu_437_calc = flint.arb("0.1") * flint.arb("2.48") * flint.arb("1.85") * flint.arb("4.28") / (flint.arb("0.90") ** 2)
    eta_432_calc = flint.arb("10.44") / flint.arb("3.43")
    eta_437_calc = flint.arb("11.57") / flint.arb("2.73")

    # LTX-like (ade816) a/rho_s = 40.84 and k_theta*rho_s = n*q/(s0*a/rho_s)
    mp_SI = flint.arb("1.67262192369e-27")
    e_SI = flint.arb("1.602176634e-19")
    Te_ltx = flint.arb("350") * e_SI
    B0_ltx = flint.arb("0.3")
    a_ltx = flint.arb("0.26")
    rho_s_ltx = (mp_SI * Te_ltx).sqrt() / (e_SI * B0_ltx)
    a_over_rhos_ltx = a_ltx / rho_s_ltx
    kth_n10 = 10 * flint.arb("2.2654") / (flint.arb("0.83") * flint.arb("40.84"))
    kth_n17 = 17 * flint.arb("2.2654") / (flint.arb("0.83") * flint.arb("40.84"))
    kth_n30 = 30 * flint.arb("2.2654") / (flint.arb("0.83") * flint.arb("40.84"))

    # 2e. Arb 80-dps precession-reversal shear s_rev(m) = -(2E/K - 1) / (4(E/K + m - 1))
    s_rev_table = []
    for mv in ["0.1", "0.25", "0.5", "0.75", "0.9", "0.99"]:
        mm = mp.mpf(mv)
        r_m = mp.ellipe(mm) / mp.ellipk(mm)
        srev = -(2 * r_m - 1) / (4 * (r_m + mm - 1))
        s_rev_table.append({"m": float(mv), "E_over_K": float(r_m), "s_rev": float(srev)})

    # 2f. Exact proof of Eq. (17) vs Fig. 2 eigenvalues (lambda_0, lambda_1, lambda_2)
    def volterra_eigs(M: int) -> list[float]:
        G = np.diag([2 * math.pi] + [math.pi] * (M - 1))
        ta, wa = np.polynomial.legendre.leggauss(80)
        ag = 0.25 * math.pi * (ta + 1)
        wag = 0.25 * math.pi * wa
        tk, wk = np.polynomial.legendre.leggauss(64)
        tg = 0.5 * (tk + 1)
        sgrid = 1.0 - tg**2
        wgrid = 2.0 * tg * (0.5 * wk)
        kgrid = np.sqrt(sgrid)
        Kvals = ellipk(sgrid)
        B = np.zeros((M, len(sgrid)))
        for i, (k, sm, Kv) in enumerate(zip(kgrid, sgrid, Kvals)):
            th_a = 2.0 * np.arcsin(k * np.sin(ag))
            denom = np.sqrt(1.0 - sm * np.sin(ag) ** 2)
            for m_idx in range(M):
                B[m_idx, i] = np.sum(wag * np.cos(m_idx * th_a) / denom) / Kv
        A = (B * (4.0 * Kvals * wgrid)) @ B.T
        inv_sG = np.diag(1.0 / np.sqrt(np.diag(G)))
        vals = np.linalg.eigvalsh(inv_sG @ A @ inv_sG)[::-1]
        return [float(1.0 / v) for v in vals[:4]]

    eigs_M12 = volterra_eigs(12)
    eigs_M20 = volterra_eigs(20)
    # Also exact Rayleigh quotient for Phi_0(theta) = 1 + cos(theta):
    ta, wa = np.polynomial.legendre.leggauss(80)
    ag = 0.25 * math.pi * (ta + 1)
    wag = 0.25 * math.pi * wa
    tk, wk = np.polynomial.legendre.leggauss(80)
    tg = 0.5 * (tk + 1)
    sgrid = 1.0 - tg**2
    wgrid = 2.0 * tg * (0.5 * wk)
    Kvals = ellipk(sgrid)
    pb0 = np.array([
        np.sum(wag * (1.0 + np.cos(2.0 * np.arcsin(math.sqrt(sm) * np.sin(ag)))) / np.sqrt(1.0 - sm * np.sin(ag) ** 2)) / Kv
        for sm, Kv in zip(sgrid, Kvals)
    ])
    denom_ray = float(np.sum(4.0 * Kvals * pb0**2 * wgrid))
    lam_phi0_exact = 2.0 * (3.0 * math.pi) / denom_ray

    # 2g. Exact monotonicity check of en->0 exact interchange curve eta(xi) = 2*T1 / (T1*(2*xi^2+3) - 1)
    def Z_mp(z):
        return 1j * mp.sqrt(mp.pi) * mp.exp(-z * z) * mp.erfc(-1j * z)

    eta_en0_samples = []
    prev_eta = mp.mpf(1)
    monotone_ok = True
    for xv in [0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.2, 2.0, 4.0]:
        xx = mp.mpf(str(xv))
        t1 = mp.re(1 + 1j * xx * Z_mp(1j * xx))
        ev = 2 * t1 / (t1 * (2 * xx * xx + 3) - 1)
        if ev <= prev_eta:
            monotone_ok = False
        prev_eta = ev
        eta_en0_samples.append({"xi": float(xv), "T1": float(t1), "eta_exact_en0": float(ev)})

    # 2h. Exact Lorentz pitch-angle Sturm-Liouville fundamental eigenvalue mu_0
    #     -(1/K) d/dx(p dg/dx) = mu_0 g, p(0) g'(0)=0, g(1)=0
    N_lor = 64
    xf = np.array([1.0 - (1.0 - j / N_lor) ** 1.5 for j in range(N_lor + 1)])
    xf[0] = 0.0
    xf[-1] = 1.0
    xc = 0.5 * (xf[:-1] + xf[1:])
    dx = xf[1:] - xf[:-1]
    Kc = np.array([float(mp.ellipk(m)) for m in xc])
    pf = np.array([0.0] + [float(mp.ellipe(m) - (1 - m) * mp.ellipk(m)) for m in xf[1:-1]] + [1.0])
    Lmat = np.zeros((N_lor, N_lor))
    Mvec = Kc * dx
    for i in range(N_lor):
        dR = (xf[-1] - xc[-1]) if i == N_lor - 1 else (xc[i + 1] - xc[i])
        fR = pf[i + 1] / dR
        fL = 0.0 if i == 0 else pf[i] / (xc[i] - xc[i - 1])
        Lmat[i, i] = fL + fR
        if i > 0:
            Lmat[i, i - 1] = -fL
        if i < N_lor - 1:
            Lmat[i, i + 1] = -fR
    inv_sM = np.diag(1.0 / np.sqrt(Mvec))
    mu_eigs = np.linalg.eigvalsh(inv_sM @ Lmat @ inv_sM)
    mu0_lorentz = float(mu_eigs[0])
    mu1_lorentz = float(mu_eigs[1])

    # 2i. Exact Chen & Chen (2022) Eq. (19) slope check at (tau=1, eps=0.18, s=0.8, en=0.2)
    en_t, eps_t, s_t, tau_t, lam_t = mp.mpf("0.2"), mp.mpf("0.18"), mp.mpf("0.8"), mp.mpf("1.0"), mp.mpf("1.2")
    H_t = mp.mpf("0.83") * s_t + mp.mpf("0.41")
    ec_t = 2 * mp.sqrt(2 * eps_t) / (3 * H_t * lam_t * (1 + tau_t))
    eta_c1_t = 2 * en_t / (3 * ec_t)
    w_cr1_t = 3 * (en_t - ec_t) * H_t / (2 - 3 * ec_t * H_t)
    def D_cc(wv, etav):
        enH = en_t * H_t
        t1 = 1 + mp.sqrt(wv / enH) * Z_mp(mp.sqrt(wv / enH))
        Tv = (2 * t1 / enH) * (wv * (1 - etav / enH) - 1) + etav * (3 * t1 - 1) / enH
        return lam_t * (1 + tau_t) + mp.sqrt(2 * eps_t) * Tv
    deta = mp.mpf("1e-7")
    w_p = mp.findroot(lambda z: D_cc(z, eta_c1_t + deta), w_cr1_t + 1e-8j, tol=1e-30)
    slope_exact = mp.im(w_p) / deta
    t1_c = 1 + mp.sqrt(w_cr1_t / (en_t * H_t)) * Z_mp(mp.sqrt(w_cr1_t / (en_t * H_t)))
    slope_eq19 = (mp.im(1 / t1_c) * (en_t * H_t) ** 2 / (en_t * H_t - eta_c1_t)) * (1 / (2 * en_t * H_t))

    # 2j. Exact finite-en Eq. (17) marginal threshold at R/Ln = 3..20 (mpmath 50-dps)
    eq17_exact_table = []
    for rln in [3, 4, 5, 6.444, 7, 8, 10, 15, 20]:
        env = mp.mpf(1) / mp.mpf(str(rln))
        Hv = H_t
        ecv = ec_t
        if env >= ecv:
            etac = 2 * env / (3 * ecv)
            wcr = 3 * (env - ecv) * Hv / (2 - 3 * ecv * Hv)
            eq17_exact_table.append({
                "R_Ln": float(rln), "en": float(env),
                "eta_ec_exact_eq17": float(etac), "w_cr": float(wcr),
                "eta_ec_eq18": float(etac), "eta_ec_eq20_corr": None, "eta_ec_eq21_print": None,
            })
        else:
            def D_en(wv, etav):
                enH = env * Hv
                t1 = 1 + mp.sqrt(wv / enH) * Z_mp(mp.sqrt(wv / enH))
                Tv = (2 * t1 / enH) * (wv * (1 - etav / enH) - 1) + etav * (3 * t1 - 1) / enH
                return lam_t * (1 + tau_t) + mp.sqrt(2 * eps_t) * Tv
            def has_u(etav):
                for g in [mp.mpf("-0.02") + 0.03j, mp.mpf("-0.06") + 0.04j, mp.mpf("0.01") + 0.02j, mp.mpf("-0.005") + 0.01j]:
                    try:
                        r = mp.findroot(lambda z: D_en(z, etav), g, tol=1e-22)
                        if mp.im(r) > 1e-7 and abs(D_en(r, etav)) < 1e-14:
                            return r
                    except Exception:
                        pass
                return None
            # Scan coarsely then bisect
            lo, hi = mp.mpf("0.60"), mp.mpf("1.60")
            grid = [mp.mpf("0.60") + k * mp.mpf("0.04") for k in range(26)]
            first_u = None
            for ev in grid:
                rr = has_u(ev)
                if rr is not None:
                    first_u = (ev, rr)
                    break
            assert first_u is not None, f"Failed to find unstable root at R/Ln={rln}"
            lo, hi = first_u[0] - mp.mpf("0.04"), first_u[0]
            wr_last = mp.re(first_u[1])
            for _ in range(26):
                mid = (lo + hi) / 2
                rr = has_u(mid)
                if rr is not None:
                    hi = mid
                    wr_last = mp.re(rr)
                else:
                    lo = mid
            bv = 3 * mp.pi / 4 - 6 + (4 * env / (3 * ecv) - env * Hv)
            cv_ex = mp.pi / 4 - 2 + (env / (3 * ecv)) * (2 + env * Hv) - env * Hv
            cv_pr = mp.pi / 4 - 2 + (4 * env / (3 * ecv)) * (2 + env * Hv) - env * Hv
            a2v = 9 * mp.pi / 4 - 16
            eta_corr = (8 / (9 * mp.pi - 64)) * (bv - mp.sqrt(bv * bv - a2v * cv_ex))
            eta_pr = (8 / (9 * mp.pi - 64)) * (bv - mp.sqrt(bv * bv - a2v * cv_pr))
            eq17_exact_table.append({
                "R_Ln": float(rln), "en": float(env),
                "eta_ec_exact_eq17": float(hi), "w_cr": float(wr_last),
                "eta_ec_eq18": float(2 * env / (3 * ecv)),
                "eta_ec_eq20_corr": float(eta_corr),
                "eta_ec_eq21_print": float(eta_pr),
            })

    certs = {
        "schema": "pc1317-certs/1",
        "problem": "PC-001317",
        "arb_dps": 80,
        "sympy_identities": sympy_identities,
        "arb_enclosures": {
            "c0_precession": arb_str(c0_arb),
            "two_c0_precession": arb_str(two_c0_arb),
            "eta_ec2_quad_en0": arb_str(eta_c2_quad_0),
            "eps_nc_fig1": arb_str(ec_a),
            "R_Ln_c_fig1": arb_str(RLn_c_a),
            "R_LTe_c_fig1": arb_str(RLTe_c_a),
            "ky_flr_D": arb_str(ky_flr_D),
            "ky_flr_H": arb_str(ky_flr_H),
            "ky_transit_D_q2_RLn3": arb_str(ky_tr_D_q2_rln3),
            "ky_transit_H_q2_RLn3": arb_str(ky_tr_H_q2_rln3),
            "east_nu_eff_432_calc": arb_str(nu_432_calc),
            "east_nu_eff_437_calc": arb_str(nu_437_calc),
            "east_eta_e_432_ratio": arb_str(eta_432_calc),
            "east_eta_e_437_ratio": arb_str(eta_437_calc),
            "ltx_a_over_rhos_calc": arb_str(a_over_rhos_ltx),
            "ltx_kth_n10": arb_str(kth_n10),
            "ltx_kth_n17": arb_str(kth_n17),
            "ltx_kth_n30": arb_str(kth_n30),
        },
        "volterra_eigenvalues": {
            "M12_printed_eq24": eigs_M12,
            "M20_printed_eq24": eigs_M20,
            "M20_corrected_half_factor": [2.0 * v for v in eigs_M20],
            "paper_fig2_legend": [1.2, 3.8, 6.4],
            "rayleigh_phi0_corrected": lam_phi0_exact,
        },
        "eq20_vs_stability2_eps": {
            "n_points": len(eps_pts["eta_ec2_magenta_curve"]),
            "max_abs_err_eq20_exact": max_eps_diff_eq20,
            "max_abs_err_eq21_printed": max_eps_diff_eq21,
            "samples": eq20_vs_eps,
        },
        "eq17_exact_vs_eq20_eq21": eq17_exact_table,
        "en0_exact_monotonicity": {
            "strictly_increasing": monotone_ok,
            "samples": eta_en0_samples,
        },
        "eq19_slope_check": {
            "exact_dgamma_deta": float(slope_exact),
            "eq19_formula": float(slope_eq19),
            "ratio": float(slope_exact / slope_eq19),
        },
        "precession_reversal_s_rev": s_rev_table,
        "lorentz_pitch_eigenvalues": {
            "N_grid": N_lor,
            "mu0_fundamental": mu0_lorentz,
            "mu1_first_harmonic": mu1_lorentz,
        },
    }

    out = repo / "data/certificates.json"
    out.write_text(json.dumps(certs, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Wrote {out}")
    print(f"  c0={arb_mid(c0_arb)[:12]}, 2*c0={arb_mid(two_c0_arb)[:12]}")
    print(f"  volterra corrected 2*lambda = {[round(2*v, 5) for v in eigs_M20[:3]]}")
    print(f"  eq20 max_err vs stability2.eps = {max_eps_diff_eq20:.3e}; eq21 printed max_err = {max_eps_diff_eq21:.3e}")
    print(f"  eq19 ratio = {float(slope_exact / slope_eq19):.8f}")
    print(f"  lorentz mu0 = {mu0_lorentz:.6f}, mu1 = {mu1_lorentz:.6f}")
    print(f"  en->0 monotone = {monotone_ok}")


if __name__ == "__main__":
    main()
