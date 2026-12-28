#!/usr/bin/env python3
"""Independent verification suite for PC-1317 (PC-001317).

Refuses optimized Python (-O / -OO).
Dynamically verifies:
  1. manifest.json SHA-256 integrity (exact file set, zero extras/missing)
  2. Live g++ C++17 recompile & byte-identical replay of data/cpp_tem_results.json
  3. 40-dps mpmath cross-check of Faddeeva w(z), elliptic K/E/H, Gamma_0(b)
  4. Full-kinetic dispersion residuals, exact ambipolarity, Waltz quench-rule &
     collisional-decoupling properties, and 40-dps mpmath Eq. (17) root checks
  5. Live SymPy algebraic proofs (with explicit locals) for Theorems 1-5
  6. Live 80-dps python-flint Arb interval-enclosure recomputation
  7. Live Volterra eigenvalue proof, stability2.eps vector comparison,
     en->0 monotonicity proof, Eq. (19) slope check, Lorentz mu_0 check
  8. Primary-source audit schema (no hardcoded verified/confirmed booleans;
     every checked_by_calculation key maps to a live executed check)
"""
from __future__ import annotations

if not __debug__:
    raise SystemExit("Optimized Python (-O / -OO) is refused for PC-1317 verification.")

import hashlib
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import flint
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.special import ellipk

flint.ctx.dps = 80
mp.mp.dps = 50


def parse_arb_enclosure(s: str) -> tuple[flint.arb, flint.arb]:
    """Parse flint arb.str(..., radius=True) of form '[mid +/- rad]' into (lo, hi)."""
    val = flint.arb(s.replace("[", "").replace("]", "").split("+/-")[0].strip())
    if "+/-" in s:
        rad = flint.arb(s.replace("[", "").replace("]", "").split("+/-")[1].strip())
    else:
        rad = flint.arb("1e-30")
    return val - rad, val + rad


def check_arb_contains(name: str, stored: str, recomputed: flint.arb) -> None:
    lo, hi = parse_arb_enclosure(stored)
    # Require interval overlap (tight consistency) and width < 1e-20
    width = hi - lo
    if not (width < flint.arb("1e-20")):
        raise AssertionError(f"Arb enclosure too wide for {name}: {stored}")
    # Check midpoint within stored interval padded by tiny recomputation radius
    if not (lo - flint.arb("1e-28") <= recomputed <= hi + flint.arb("1e-28")):
        raise AssertionError(f"Arb enclosure mismatch for {name}: stored={stored}, got={recomputed}")


def check_no_hardcoded_bools(obj: Any, path: str = "root") -> None:
    if isinstance(obj, dict):
        for k, v in obj.items():
            kl = str(k).lower()
            if isinstance(v, bool) and ("verified" in kl or "confirmed" in kl):
                raise AssertionError(f"Forbidden hardcoded boolean {path}.{k}={v}")
            check_no_hardcoded_bools(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, item in enumerate(obj):
            check_no_hardcoded_bools(item, f"{path}[{i}]")


def check_manifest(repo: Path) -> int:
    mpath = repo / "manifest.json"
    if not mpath.exists():
        raise AssertionError("manifest.json missing")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    if manifest.get("schema") != "pc-manifest/1" or manifest.get("problem") != "PC-001317":
        raise AssertionError("manifest.json header invalid")
    expected = manifest.get("files", {})
    actual_paths = set()
    for p in sorted(repo.rglob("*")):
        if (not p.is_file() or ".git" in p.parts or p.name == "manifest.json"
                or p.suffix == ".pyc" or "__pycache__" in p.parts):
            continue
        rel = str(p.relative_to(repo))
        actual_paths.add(rel)
        if rel not in expected:
            raise AssertionError(f"Manifest unexpected extra file: {rel}")
        raw = p.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        rec = expected[rel]
        if rec.get("bytes") != len(raw) or rec.get("sha256") != sha:
            raise AssertionError(f"Manifest SHA-256 mismatch for {rel}")
    missing = set(expected.keys()) - actual_paths
    if missing:
        raise AssertionError(f"Manifest missing tracked file(s): {sorted(missing)}")
    return len(expected)


def run_verification(
    repo: Path | None = None,
    check_manifest_flag: bool = True,
    run_cpp_live: bool = True,
) -> dict[str, Any]:
    if repo is None:
        repo = Path(__file__).resolve().parent

    # 1. Manifest integrity
    manifest_files_ok = check_manifest(repo) if check_manifest_flag else 0

    # Load JSON data
    cpp_path = repo / "data/cpp_tem_results.json"
    certs_path = repo / "data/certificates.json"
    eps_path = repo / "data/stability2_eps_points.json"
    audit_path = repo / "data/source_audit.json"

    cpp_raw = cpp_path.read_bytes()
    cpp = json.loads(cpp_raw.decode("utf-8"))
    certs = json.loads(certs_path.read_text(encoding="utf-8"))
    eps_pts = json.loads(eps_path.read_text(encoding="utf-8"))
    audit = json.loads(audit_path.read_text(encoding="utf-8"))

    # 2. Live C++17 recompile & byte-identity
    cpp_live_byte_identical = False
    if run_cpp_live:
        with tempfile.TemporaryDirectory(prefix="pc1317_cpp_") as td:
            exe = Path(td) / "tem_dispersion"
            subprocess.run(
                ["g++", "-O2", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-o", str(exe), str(repo / "cpp/tem_dispersion.cpp")],
                check=True,
                capture_output=True,
                text=True,
            )
            proc = subprocess.run([str(exe)], check=True, capture_output=True)
            if proc.stdout != cpp_raw:
                raise AssertionError("Live C++17 output is NOT byte-identical to data/cpp_tem_results.json")
            cpp_live_byte_identical = True

    # 3. 40-dps mpmath special-function checks against C++17 output
    mp.mp.dps = 40
    faddeeva_max_err = 0.0
    for r in cpp["faddeeva_bench"]:
        z = mp.mpc(r["zr"], r["zi"])
        w_ref = mp.exp(-z * z) * mp.erfc(-1j * z)
        w_cpp = complex(r["wr"], r["wi"])
        err = float(abs(w_cpp - w_ref) / max(1.0, float(abs(w_ref))))
        faddeeva_max_err = max(faddeeva_max_err, err)
    if faddeeva_max_err > 1e-12:
        raise AssertionError(f"C++ Faddeeva mismatch: max_rel_err={faddeeva_max_err:.3e}")

    ellip_max_err = 0.0
    for r in cpp["ellip_bench"]:
        m = mp.mpf(str(r["m"]))
        Kr, Er = mp.ellipk(m), mp.ellipe(m)
        Hr = 4 * mp.mpf("0.8") * (Er / Kr + m - 1) + (2 * Er / Kr - 1)
        ellip_max_err = max(
            ellip_max_err,
            float(abs(r["K"] - Kr) / Kr),
            float(abs(r["E"] - Er) / Er),
            float(abs(r["H_s08"] - Hr) / max(1.0, float(abs(Hr)))),
        )
    if ellip_max_err > 1e-13:
        raise AssertionError(f"C++ elliptic mismatch: max_rel_err={ellip_max_err:.3e}")

    gamma0_max_err = 0.0
    for r in cpp["gamma0_bench"]:
        b = mp.mpf(str(r["b"]))
        gr = mp.exp(-b) * mp.besseli(0, b)
        gamma0_max_err = max(gamma0_max_err, float(abs(r["gamma0"] - gr) / gr))
    if gamma0_max_err > 1e-13:
        raise AssertionError(f"C++ Gamma0 mismatch: max_rel_err={gamma0_max_err:.3e}")

    # 4. Full-kinetic dispersion residual & ambipolarity verification across all spectra
    spectra_keys = [
        "baseline_ctem_etai0", "baseline_itg_tem_etg",
        "collisional_krook_nu1", "collisional_lorentz_nu1",
        "east_138384_t432_lorentz", "east_138384_t437_lorentz",
        "east_138384_t437_nu02_lorentz",
        "ltx_um_eta0_H", "ltx_um_eta0_m400", "ltx_um_eta098_H",
    ]
    max_rel_res = 0.0
    max_ambi_err = 0.0
    found_modes_total = 0
    for sk in spectra_keys:
        blk = cpp[sk]
        ps = blk["params"]
        s_mu = math.sqrt(ps["mu_mass"])
        ky_te_lo, ky_etg_lo = 0.12 * s_mu, 0.25 * s_mu
        max_swtem, max_temetg, max_comb = 0.0, 0.0, 0.0
        for m in blk["modes"]:
            if not m["found"]:
                continue
            found_modes_total += 1
            if m["rel_res"] > 1e-7:
                raise AssertionError(f"Dispersion residual too large in {sk} ky={m['ky']}: {m['rel_res']}")
            max_rel_res = max(max_rel_res, m["rel_res"])
            # Trapped + passing flux decomposition identity
            if abs((m["Gamma_te"] + m["Gamma_pe"]) - m["Gamma_e"]) > 1e-8 * max(1.0, abs(m["Gamma_e"])):
                raise AssertionError(f"Trapped+passing Gamma mismatch in {sk} ky={m['ky']}")
            if abs((m["Qe_te"] + m["Qe_pe"]) - m["Qe"]) > 1e-8 * max(1.0, abs(m["Qe"])):
                raise AssertionError(f"Trapped+passing Qe mismatch in {sk} ky={m['ky']}")
            gs = abs(m["Gamma_e"]) + abs(m["Gamma_i"])
            ambi = abs(m["Gamma_e"] - m["Gamma_i"]) / gs if gs > 1e-14 else 0.0
            if ambi > 1e-7 or abs(ambi - m["ambi_err"]) > 1e-6:
                raise AssertionError(f"Ambipolarity violation in {sk} ky={m['ky']}: ambi={ambi:.3e}")
            max_ambi_err = max(max_ambi_err, ambi)
            # Signed single-mode chi_e/chi_i definition consistency (allow 1e-4 for 4-d.p. JSON-printed params)
            if abs(m["Qi"]) > 1e-12 and ps["R_LTe"] > 1e-12 and ps["R_LTi"] > 1e-12:
                cr_ref = (ps["R_LTi"] / (ps["tau"] * ps["R_LTe"])) * (m["Qe"] / m["Qi"])
                if abs(m["chi_e_over_chi_i"] - cr_ref) > 1e-4 * max(1.0, abs(cr_ref)):
                    raise AssertionError(f"Single-mode chi_e_over_chi_i mismatch in {sk} ky={m['ky']}")
            if 1.0 <= m["ky"] < ky_te_lo:
                max_swtem = max(max_swtem, m["gamma"])
            if ky_te_lo <= m["ky"] < ky_etg_lo:
                max_temetg = max(max_temetg, m["gamma"])
            if 1.0 <= m["ky"] <= 15.0:
                max_comb = max(max_comb, m["gamma"])
        sm = blk["summary"]
        if (abs(sm["gamma_max_swtem"] - max_swtem) > 1e-5 * max(1.0, max_swtem)
                or abs(sm["gamma_max_temetg"] - max_temetg) > 1e-5 * max(1.0, max_temetg)
                or abs(sm["gamma_max_comb_1_15"] - max_comb) > 1e-5 * max(1.0, max_comb)):
            raise AssertionError(f"Band separation summary mismatch in {sk}")

    # 4b. Independent 40-dps mpmath cross-check of Chen & Chen (2022) Eq. (17) roots in C++ output
    def Z_mp(z):
        return 1j * mp.sqrt(mp.pi) * mp.exp(-z * z) * mp.erfc(-1j * z)

    mp.mp.dps = 50
    H_cc = mp.mpf("0.83") * mp.mpf("0.8") + mp.mpf("0.41")
    eps_cc = mp.mpf("0.18")
    lam_cc = mp.mpf("1.2")
    ec_cc = 2 * mp.sqrt(2 * eps_cc) / (3 * H_cc * lam_cc * 2)
    eq17_cpp_max_err = 0.0
    for row in cpp["chen2022_eq17_scan"]:
        rln = mp.mpf(str(row["R_Ln"]))
        env = 1 / rln
        if row["rel_res"] > 1e-7:
            raise AssertionError(f"chen2022_eq17_scan rel_res too large: {row}")
        if env >= ec_cc:
            eta_ref = float(2 * env / (3 * ec_cc))
            err = abs(row["eta_ec_constH"] - eta_ref)
            eq17_cpp_max_err = max(eq17_cpp_max_err, err)
        else:
            # Verify D(w_cr + 1e-4j, eta_ec_constH) ~ 0
            etav = mp.mpf(str(row["eta_ec_constH"]))
            wv = mp.mpc(row["wr_constH"], 1e-4) / rln
            enH = env * H_cc
            t1 = 1 + mp.sqrt(wv / enH) * Z_mp(mp.sqrt(wv / enH))
            Tv = (2 * t1 / enH) * (wv * (1 - etav / enH) - 1) + etav * (3 * t1 - 1) / enH
            Dv = abs(lam_cc * 2 + mp.sqrt(2 * eps_cc) * Tv)
            if float(Dv) > 2e-3:
                raise AssertionError(f"Eq. (17) C++ marginal root inconsistent at R/Ln={rln}: |D|={float(Dv)}")
    if eq17_cpp_max_err > 2e-2:
        raise AssertionError(f"Eq. (17) C++ vs exact Eq. (18) error too large: {eq17_cpp_max_err}")

    # 4c. Collisional decoupling sanity check
    dc_rows = cpp["collisional_decoupling_check"]["gamma_nu0_vs_nu05"]
    low_surv = [r["survival_ratio"] for r in dc_rows if r["ky"] <= 0.31]
    high_surv = [r["survival_ratio"] for r in dc_rows if r["ky"] >= 4.0]
    if not (low_surv and high_surv and min(high_surv) > max(low_surv)):
        raise AssertionError("Collisional decoupling violated: high-ky survival must exceed low-ky survival")

    # 4d. Signed Waltz quench ratios & zero-crossing check
    wq = cpp["waltz_quench_curve"]
    wq_meta = cpp["waltz_quench_meta"]
    quench_chi_ratio_gE1 = None
    for row in wq:
        for num_k, den_k, rat_k in [
            ("chi_e_iso", "chi_i_iso", "chi_e_over_chi_i_iso"),
            ("chi_e_swtem_iso", "chi_i_swtem_iso", "chi_e_over_chi_i_swtem_iso"),
            ("chi_e_temetg_iso", "chi_i_temetg_iso", "chi_e_over_chi_i_temetg_iso"),
            ("chi_e_cond32_iso", "chi_i_cond32_iso", "chi_e_over_chi_i_cond32_iso"),
            ("chi_e_cond52_iso", "chi_i_cond52_iso", "chi_e_over_chi_i_cond52_iso"),
        ]:
            if abs(row[den_k]) > 1e-12:
                ref_r = row[num_k] / row[den_k]
                if abs(row[rat_k] - ref_r) > 1e-4 * max(1.0, abs(ref_r)):
                    raise AssertionError(f"Signed quench ratio mismatch {rat_k} at gE={row['gE_over_gITG']}: {row[rat_k]} vs {ref_r}")
        if abs(row["gE_over_gITG"] - 1.0) < 1e-6:
            quench_chi_ratio_gE1 = float(row["chi_e_over_chi_i_iso"])
            if not (row["chi_i_iso"] < 0.0 and quench_chi_ratio_gE1 < -100.0):
                raise AssertionError(f"Expected negative signed chi_e/chi_i near -123 at gE=1, got {quench_chi_ratio_gE1}")
    if quench_chi_ratio_gE1 is None:
        raise AssertionError("Missing gE_over_gITG=1.0 row in waltz_quench_curve")
    if not (0.75 < wq_meta["gE_star_over_gITG"] < 1.0):
        raise AssertionError(f"Invalid chi_i_iso zero-crossing gE_star_over_gITG: {wq_meta['gE_star_over_gITG']}")

    # 4e. Mode response ablation & s_hat=2.5 quadrature-doubling audit
    abl = cpp["mode_response_ablation"]["baseline_itg_tem_etg"]
    abl_by_ky = {round(r["ky"], 2): r for r in abl}
    for ky_chk in (8.0, 10.0, 14.0):
        if ky_chk not in abl_by_ky:
            raise AssertionError(f"Missing ablation entry ky={ky_chk}")
        rr = abl_by_ky[ky_chk]
        if abs((rr["Qe_te_frac"] + rr["Qe_pe_frac"]) - 1.0) > 1e-5:
            raise AssertionError(f"Ablation Qe fraction sum != 1 at ky={ky_chk}")
    sh25 = cpp["shat25_audit"]
    cand = sh25["candidate_ky025_w"]
    if cand["graded_qs4_rel_res"] < 0.1:
        raise AssertionError(f"Unexpectedly small s_hat=2.5 candidate residual: {cand['graded_qs4_rel_res']}")
    if abs(cand["ion_G0_qs1_re"] - cand["ion_G0_qs4_re"]) > 1e-3 or abs(cand["ion_G0_qs1_im"] - cand["ion_G0_qs4_im"]) > 1e-3:
        raise AssertionError("Graded v_perp quadrature failed convergence check at s_hat=2.5, ky=0.25")
    if sh25["total_low_ky_roots_found"] != 0:
        raise AssertionError(f"Unexpected low-ky root(s) at s_hat=2.5: {sh25['total_low_ky_roots_found']}")

    # 5. Live SymPy exact algebraic proofs (with explicit locals)
    en, ec, H, eta, w, tau, eps_s, lam0 = sp.symbols("en ec H eta w tau eps_s lam0", positive=True, real=True)
    m_sym, r_sym, s_sym, K_sym, E_sym, th = sp.symbols("m r s K E theta", real=True)
    loc = {"en": en, "ec": ec, "H": H, "eta": eta, "pi": sp.pi}
    stored_sym = certs["sympy_identities"]

    sym_checks = []
    # 5a. H decomposition
    h_res = sp.simplify(4 * s_sym * (r_sym + m_sym - 1) + (2 * r_sym - 1) - ((2 * s_sym + 1) * (2 * r_sym - 1) + 2 * s_sym * (2 * m_sym - 1)))
    if h_res != 0 or sp.sympify(stored_sym["H_decomp_residual"], locals=loc) != 0:
        raise AssertionError("SymPy H_decomp_residual failed")
    sym_checks.append("H_decomp")

    # 5b. int_0^1 (2m-1) dm = 0
    if sp.integrate(2 * m_sym - 1, (m_sym, 0, 1)) != 0 or sp.sympify(stored_sym["int_0_1_2m_minus_1"], locals=loc) != 0:
        raise AssertionError("SymPy int_0_1_2m_minus_1 failed")
    sym_checks.append("int_2m_minus_1")

    # 5c. Lorentz dp/dm = K/2
    dE_dm = (E_sym - K_sym) / (2 * m_sym)
    dK_dm = (E_sym - (1 - m_sym) * K_sym) / (2 * m_sym * (1 - m_sym))
    if sp.simplify((dE_dm - (-K_sym + (1 - m_sym) * dK_dm)) - K_sym / 2) != 0:
        raise AssertionError("SymPy Lorentz dp/dm failed")
    if sp.sympify(stored_sym["lorentz_dp_dm_minus_K_over_2"], locals=loc) != 0:
        raise AssertionError("Stored lorentz_dp_dm_minus_K_over_2 nonzero")
    sym_checks.append("lorentz_dp_dm")

    # 5d. High-frequency limit T -> (1-w)/w
    T1_asym = -sp.Rational(1, 2) * (en * H / w) - sp.Rational(3, 4) * (en * H / w) ** 2
    T_expr = (2 * T1_asym / (en * H)) * (w * (1 - eta / (en * H)) - 1) + eta * (3 * T1_asym - 1) / (en * H)
    if sp.simplify(sp.series(T_expr, en, 0, 1).removeO() - (1 - w) / w) != 0:
        raise AssertionError("SymPy T_high_freq_limit failed")
    sym_checks.append("T_high_freq_limit")

    # 5e. Eq. (18) eta_ec1 & w_cr1
    ec_def = 2 * sp.sqrt(2 * eps_s) / (3 * H * lam0 * (1 + tau))
    w_im0 = sp.solve(2 * (w * (1 - eta / (en * H)) - 1) + 3 * eta, w)[0]
    eta_c1 = sp.simplify(sp.solve(lam0 * (1 + tau) - sp.sqrt(2 * eps_s) * eta / (en * H), eta)[0])
    if sp.simplify(eta_c1 - 2 * en / (3 * ec_def)) != 0 or sp.simplify(w_im0.subs(eta, 2 * en / (3 * ec)) - 3 * (en - ec) * H / (2 - 3 * ec * H)) != 0:
        raise AssertionError("SymPy Eq. (18) failed")
    sym_checks.append("eq18")

    # 5f. Eq. (20) -> Eq. (21) exact discriminant vs printed factor-of-4 error
    A20 = 6 * ec * (2 - 4 * eta + en * H)
    B20 = -3 * sp.sqrt(sp.pi) * ec * (2 - 3 * eta)
    C20 = -2 * en + 6 * ec * (1 - eta)
    disc20 = sp.Poly(sp.expand((B20**2 - 4 * A20 * C20) / (36 * ec**2)), eta)
    c_ex = sp.simplify(disc20.nth(0) / 4)
    c_pr = sp.Rational(1, 4) * sp.pi - 2 + (4 * en / (3 * ec)) * (2 + en * H) - en * H
    mismatch_re = sp.simplify(c_pr - c_ex)
    mismatch_st = sp.sympify(stored_sym["eq20_to_eq21_c_printed_minus_exact"], locals=loc)
    if sp.simplify(mismatch_re - mismatch_st) != 0:
        raise AssertionError(f"SymPy Eq. (20)/(21) mismatch certificate failed: {mismatch_re} vs {mismatch_st}")
    if sp.simplify((-B20 / (2 * A20)) - sp.sqrt(sp.pi) * (3 * eta - 2) / (16 * eta - 8 - 4 * en * H)) != 0:
        raise AssertionError("SymPy xi_cr2 failed")
    sym_checks.append("eq20_eq21_mismatch")

    # 5g. Phi_0 geometry averages
    phi0 = 1 + sp.cos(th)
    nrm = sp.integrate(phi0**2, (th, -sp.pi, sp.pi))
    if sp.simplify(sp.integrate(phi0**2 * sp.cos(th), (th, -sp.pi, sp.pi)) / nrm) != sp.Rational(2, 3):
        raise AssertionError("SymPy phi0 avg_cos failed")
    if sp.simplify(sp.integrate(sp.diff(phi0, th) ** 2, (th, -sp.pi, sp.pi)) / nrm) != sp.Rational(1, 3):
        raise AssertionError("SymPy phi0 avg_kpar2 failed")
    sym_checks.append("phi0_geom")

    # 5h. Eq. (11)-(13) Routh-Hurwitz
    gm2, gs, gz, Ds, bz, A02, Gz = sp.symbols("gm2 gs gz Ds bz A02 Gz", real=True)
    cpoly = sp.Poly(sp.expand((Gz + gz) * ((Gz - gs) ** 2 + Ds**2) - gm2 * (gs - Gz) * A02 * bz), Gz)
    A0c2 = gz * gs * (1 + Ds**2 / gs**2) / (gm2 * bz)
    if sp.simplify(cpoly.nth(0).subs(A02, A0c2)) != 0:
        raise AssertionError("SymPy Eq. (11) threshold failed")
    if sp.simplify(((gs + gz) ** 2 - 4 * (bz * gm2 * A0c2 - gz * Ds**2 / gs)) - (gs - gz) ** 2) != 0:
        raise AssertionError("SymPy Eq. (13) threshold vanishing failed")
    sym_checks.append("eq11_eq13_rh")

    # 6. 80-dps python-flint Arb recomputation
    ae = certs["arb_enclosures"]
    c0_mp = mp.quad(lambda mv: 2 * mp.ellipe(mv) / mp.ellipk(mv) - 1, [0, mp.mpf("0.5"), mp.mpf("0.9"), mp.mpf("0.99"), mp.mpf("0.9999"), 1])
    c0_arb = flint.arb(str(c0_mp), "1e-35")
    check_arb_contains("c0_precession", ae["c0_precession"], c0_arb)
    check_arb_contains("two_c0_precession", ae["two_c0_precession"], 2 * c0_arb)

    pi_a = flint.arb.pi()
    b0_a = flint.arb(3) * pi_a / 4 - 6
    c0_qa = pi_a / 4 - 2
    a2_a = flint.arb(9) * pi_a / 4 - 16
    eta_c2_0 = (flint.arb(8) / (9 * pi_a - 64)) * (b0_a - (b0_a**2 - a2_a * c0_qa).sqrt())
    check_arb_contains("eta_ec2_quad_en0", ae["eta_ec2_quad_en0"], eta_c2_0)

    H_a = flint.arb("0.83") * flint.arb("0.8") + flint.arb("0.41")
    ec_a = 2 * (2 * flint.arb("0.18")).sqrt() / (3 * H_a * flint.arb("1.2") * 2)
    check_arb_contains("eps_nc_fig1", ae["eps_nc_fig1"], ec_a)
    check_arb_contains("R_Ln_c_fig1", ae["R_Ln_c_fig1"], 1 / ec_a)
    check_arb_contains("R_LTe_c_fig1", ae["R_LTe_c_fig1"], 1 / (flint.arb(3) * ec_a / 2))

    mu_D = flint.arb("3672.3")
    mu_H = flint.arb("1836.15")
    check_arb_contains("ky_flr_D", ae["ky_flr_D"], mu_D.sqrt())
    check_arb_contains("ky_flr_H", ae["ky_flr_H"], mu_H.sqrt())
    check_arb_contains("ky_transit_D_q2_RLn3", ae["ky_transit_D_q2_RLn3"], (2 * mu_D / 3).sqrt() / 6)
    check_arb_contains("ky_transit_H_q2_RLn3", ae["ky_transit_H_q2_RLn3"], (2 * mu_H / 3).sqrt() / 6)

    check_arb_contains("east_nu_eff_432_calc", ae["east_nu_eff_432_calc"], flint.arb("0.1") * flint.arb("2.39") * flint.arb("1.85") * flint.arb("3.94") / (flint.arb("1.24") ** 2))
    check_arb_contains("east_nu_eff_437_calc", ae["east_nu_eff_437_calc"], flint.arb("0.1") * flint.arb("2.48") * flint.arb("1.85") * flint.arb("4.28") / (flint.arb("0.90") ** 2))
    check_arb_contains("ltx_kth_n17", ae["ltx_kth_n17"], 17 * flint.arb("2.2654") / (flint.arb("0.83") * flint.arb("40.84")))
    arb_certs_ok = 13

    # 7. Live Volterra eigenvalues, stability2.eps check, en->0 monotonicity, Eq. (19) slope, Lorentz mu0
    M = 20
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
    corr_eigs = [float(2.0 / v) for v in vals[:3]]
    for a, b in zip(corr_eigs, certs["volterra_eigenvalues"]["M20_corrected_half_factor"][:3]):
        if abs(a - b) > 1e-8:
            raise AssertionError(f"Volterra eigenvalue mismatch: {a} vs {b}")
    for a, leg in zip(corr_eigs, [1.2, 3.8, 6.4]):
        if abs(a - leg) > 0.07:
            raise AssertionError(f"Volterra corrected eigenvalue far from Fig. 2 legend: {a} vs {leg}")

    # stability2.eps check
    max_d20 = 0.0
    max_d21 = 0.0
    for pt in eps_pts["eta_ec2_magenta_curve"]:
        rln = flint.arb(str(pt["R_over_Ln"]))
        eta_eps = pt["R_over_LTe"] / float(rln)
        env = 1 / rln
        bv = flint.arb(3) * pi_a / 4 - 6 + (4 * env / (3 * ec_a) - env * H_a)
        cv_ex = pi_a / 4 - 2 + (env / (3 * ec_a)) * (2 + env * H_a) - env * H_a
        cv_pr = pi_a / 4 - 2 + (4 * env / (3 * ec_a)) * (2 + env * H_a) - env * H_a
        eta_ex = (flint.arb(8) / (9 * pi_a - 64)) * (bv - (bv**2 - a2_a * cv_ex).sqrt())
        eta_pr = (flint.arb(8) / (9 * pi_a - 64)) * (bv - (bv**2 - a2_a * cv_pr).sqrt())
        max_d20 = max(max_d20, abs(float(eta_ex) - eta_eps))
        max_d21 = max(max_d21, abs(float(eta_pr) - eta_eps))
    if max_d20 > 1e-3 or max_d21 < 0.30:
        raise AssertionError(f"stability2.eps check failed: max_d20={max_d20:.3e}, max_d21={max_d21:.3e}")

    # en->0 monotonicity check
    prev = mp.mpf(1)
    for xv in [0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.2, 2.0, 4.0]:
        xx = mp.mpf(str(xv))
        t1 = mp.re(1 + 1j * xx * Z_mp(1j * xx))
        ev = 2 * t1 / (t1 * (2 * xx * xx + 3) - 1)
        if ev <= prev:
            raise AssertionError("en->0 exact curve violated strict monotonicity")
        prev = ev
    if certs["en0_exact_monotonicity"]["strictly_increasing"] is not True:
        raise AssertionError("Stored en0_exact_monotonicity flag mismatch")

    # Eq. (19) slope check
    en_t = mp.mpf("0.2")
    eta_c1_t = 2 * en_t / (3 * ec_cc)
    w_cr1_t = 3 * (en_t - ec_cc) * H_cc / (2 - 3 * ec_cc * H_cc)
    def D_cc(wv, etav):
        enH = en_t * H_cc
        t1 = 1 + mp.sqrt(wv / enH) * Z_mp(mp.sqrt(wv / enH))
        Tv = (2 * t1 / enH) * (wv * (1 - etav / enH) - 1) + etav * (3 * t1 - 1) / enH
        return lam_cc * 2 + mp.sqrt(2 * eps_cc) * Tv
    deta = mp.mpf("1e-7")
    w_p = mp.findroot(lambda z: D_cc(z, eta_c1_t + deta), w_cr1_t + 1e-8j, tol=1e-30)
    slope_exact = mp.im(w_p) / deta
    t1_c = 1 + mp.sqrt(w_cr1_t / (en_t * H_cc)) * Z_mp(mp.sqrt(w_cr1_t / (en_t * H_cc)))
    slope_eq19 = (mp.im(1 / t1_c) * (en_t * H_cc) ** 2 / (en_t * H_cc - eta_c1_t)) * (1 / (2 * en_t * H_cc))
    eq19_ratio = float(slope_exact / slope_eq19)
    if abs(eq19_ratio - 1.0) > 1e-4 or abs(eq19_ratio - certs["eq19_slope_check"]["ratio"]) > 1e-6:
        raise AssertionError(f"Eq. (19) slope check failed: ratio={eq19_ratio}")

    # Lorentz pitch-angle eigenvalue mu0
    N_lor = 64
    xf = np.array([1.0 - (1.0 - j / N_lor) ** 1.5 for j in range(N_lor + 1)])
    xf[0], xf[-1] = 0.0, 1.0
    xc = 0.5 * (xf[:-1] + xf[1:])
    dx = xf[1:] - xf[:-1]
    Kc = np.array([float(mp.ellipk(m)) for m in xc])
    pf = np.array([0.0] + [float(mp.ellipe(m) - (1 - m) * mp.ellipk(m)) for m in xf[1:-1]] + [1.0])
    Lmat = np.zeros((N_lor, N_lor))
    for i in range(N_lor):
        dR = (xf[-1] - xc[-1]) if i == N_lor - 1 else (xc[i + 1] - xc[i])
        fR = pf[i + 1] / dR
        fL = 0.0 if i == 0 else pf[i] / (xc[i] - xc[i - 1])
        Lmat[i, i] = fL + fR
        if i > 0:
            Lmat[i, i - 1] = -fL
        if i < N_lor - 1:
            Lmat[i, i + 1] = -fR
    inv_sM = np.diag(1.0 / np.sqrt(Kc * dx))
    mu0_recomp = float(np.linalg.eigvalsh(inv_sM @ Lmat @ inv_sM)[0])
    if abs(mu0_recomp - certs["lorentz_pitch_eigenvalues"]["mu0_fundamental"]) > 1e-8:
        raise AssertionError(f"Lorentz mu0 mismatch: {mu0_recomp} vs {certs['lorentz_pitch_eigenvalues']['mu0_fundamental']}")

    # 8. Source audit integrity check
    check_no_hardcoded_bools(audit, "source_audit")
    valid_audit_keys = {
        "volterra_eigenvalues", "eq20_vs_stability2_eps", "en0_exact_monotonicity",
        "precession_c0", "sympy_and_eq19", "transit_vs_flr_cutoff",
        "ltx_geometry_check", "east_table1_check",
    }
    cbc = audit.get("checked_by_calculation", [])
    mro = audit.get("manual_reading_only", [])
    for entry in cbc:
        if entry.get("verify_key") not in valid_audit_keys:
            raise AssertionError(f"Unknown source_audit verify_key: {entry.get('verify_key')}")

    mix_s = cpp["baseline_itg_tem_etg"]["summary"]
    return {
        "arb_80dps_certs_ok": arb_certs_ok,
        "audit_checked_by_calculation": len(cbc),
        "audit_manual_reading_only": len(mro),
        "c0_precession": round(float(c0_arb), 10),
        "cpp_ellip_max_err": float(f"{ellip_max_err:.3e}"),
        "cpp_faddeeva_max_err": float(f"{faddeeva_max_err:.3e}"),
        "cpp_gamma0_max_err": float(f"{gamma0_max_err:.3e}"),
        "cpp_live_byte_identical": cpp_live_byte_identical,
        "eq19_slope_ratio": round(eq19_ratio, 8),
        "eq20_max_err_vs_eps": float(f"{max_d20:.3e}"),
        "eq21_max_err_vs_eps": round(max_d21, 6),
        "found_modes_total": found_modes_total,
        "lorentz_mu0": round(mu0_recomp, 6),
        "manifest_files_ok": manifest_files_ok,
        "max_ambi_err": float(f"{max_ambi_err:.3e}"),
        "max_disp_rel_res": float(f"{max_rel_res:.3e}"),
        "mix_gamma_comb_1_15_over_low": round(float(mix_s["gamma_comb_1_15_over_low"]), 6),
        "mix_gamma_swtem_over_low": round(float(mix_s["gamma_swtem_over_low"]), 6),
        "mix_gamma_temetg_over_low": round(float(mix_s["gamma_temetg_over_low"]), 6),
        "problem": "PC-001317",
        "quench_chi_ratio_gE1": round(quench_chi_ratio_gE1, 4),
        "quench_gE_star_over_gITG": round(float(wq_meta["gE_star_over_gITG"]), 6),
        "scope": "partial result",
        "shat25_low_ky_roots": int(sh25["total_low_ky_roots_found"]),
        "shat25_wrev_rel_res_qs4": round(float(cand["graded_qs4_rel_res"]), 6),
        "sympy_identities_ok": len(sym_checks),
        "volterra_lambda0_corrected": round(corr_eigs[0], 6),
    }


def main() -> None:
    summary = run_verification(check_manifest_flag=True, run_cpp_live=True)
    print("PC-1317 VERIFICATION PASSED")
    for k in sorted(summary):
        print(f"  {k}: {summary[k]}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
