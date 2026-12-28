#!/usr/bin/env python3
"""Adversarial 28-test tamper suite for PC-1317 verification gates.

Every test clones the repo into an isolated temporary directory, applies a
specific mathematical, physics, data, audit, or manifest tamper, and asserts
that verify.py rejects it with a non-zero exit code and the exact expected
error substring.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Callable

REPO = Path(__file__).resolve().parent


def run_tamper(name: str, expected_substr: str, mutate: Callable[[Path], None],
               use_opt: bool = False, extra_env: dict[str, str] | None = None) -> None:
    import os
    with tempfile.TemporaryDirectory(prefix="pc1317_t_") as td:
        work = Path(td) / "repo"
        shutil.copytree(REPO, work, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
        mutate(work)
        cmd = [sys.executable, "-B"] + (["-O"] if use_opt else []) + ["verify.py"]
        env = os.environ.copy()
        if extra_env:
            env.update(extra_env)
        proc = subprocess.run(cmd, cwd=work, capture_output=True, text=True, env=env)
        combined = proc.stdout + "\n" + proc.stderr
        if proc.returncode == 0:
            raise AssertionError(f"TAMPER FAILED (unexpectedly passed): {name}")
        if expected_substr not in combined:
            raise AssertionError(
                f"TAMPER WRONG ERROR for {name}: expected {expected_substr!r}, got:\n{combined[:500]}"
            )
    print(f"  PASS  {name}")


def _edit_json(path: Path, fn: Callable[[dict], None]) -> None:
    d = json.loads(path.read_text(encoding="utf-8"))
    fn(d)
    path.write_text(json.dumps(d, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main() -> None:
    print("PC-1317 ADVERSARIAL TAMPER SUITE (28 tests)")
    tests: list[tuple[str, str, Callable[[Path], None], bool, dict[str, str] | None]] = [
        ("01_python_O_refused", "Optimized Python (-O / -OO) is refused", lambda w: None, True, None),
        ("02_manifest_sha_tamper", "Manifest SHA-256 mismatch", lambda w: (w / "proof.md").write_text((w / "proof.md").read_text(encoding="utf-8") + "\ntamper\n", encoding="utf-8"), False, None),
        ("03_manifest_extra_file", "Manifest unexpected extra file", lambda w: (w / "stray.txt").write_text("oops\n", encoding="utf-8"), False, None),
        ("04_manifest_missing_file", "Manifest missing tracked file", lambda w: (w / "CITATION.cff").unlink(), False, None),
        ("05_faddeeva_tamper", "C++ Faddeeva mismatch", lambda w: _edit_json(w / "data/cpp_tem_results.json", lambda d: d["faddeeva_bench"][0].__setitem__("wr", 0.5)), False, None),
        ("06_ellip_K_tamper", "C++ elliptic mismatch", lambda w: _edit_json(w / "data/cpp_tem_results.json", lambda d: d["ellip_bench"][2].__setitem__("K", 2.0)), False, None),
        ("07_gamma0_tamper", "C++ Gamma0 mismatch", lambda w: _edit_json(w / "data/cpp_tem_results.json", lambda d: d["gamma0_bench"][3].__setitem__("gamma0", 0.1)), False, None),
        ("08_ambipolarity_tamper", "Ambipolarity violation", lambda w: _edit_json(w / "data/cpp_tem_results.json", lambda d: d["baseline_ctem_etai0"]["modes"][2].__setitem__("Gamma_i", d["baseline_ctem_etai0"]["modes"][2]["Gamma_i"] * 1.05)), False, None),
        ("09_disp_residual_tamper", "Dispersion residual too large", lambda w: _edit_json(w / "data/cpp_tem_results.json", lambda d: d["baseline_ctem_etai0"]["modes"][2].__setitem__("rel_res", 1e-3)), False, None),
        ("10_eq17_scan_tamper", "Eq. (17) C++ vs exact Eq. (18) error too large", lambda w: _edit_json(w / "data/cpp_tem_results.json", lambda d: d["chen2022_eq17_scan"][0].__setitem__("eta_ec_constH", 9.9)), False, None),
        ("11_collisional_decoupling_tamper", "Collisional decoupling violated", lambda w: _edit_json(w / "data/cpp_tem_results.json", lambda d: d["collisional_decoupling_check"]["gamma_nu0_vs_nu05"][-1].__setitem__("survival_ratio", 0.01)), False, None),
        ("12_arb_c0_tamper", "Arb enclosure mismatch for c0_precession", lambda w: _edit_json(w / "data/certificates.json", lambda d: d["arb_enclosures"].__setitem__("c0_precession", "[0.5 +/- 1e-35]")), False, None),
        ("13_arb_eta_c2_tamper", "Arb enclosure mismatch for eta_ec2_quad_en0", lambda w: _edit_json(w / "data/certificates.json", lambda d: d["arb_enclosures"].__setitem__("eta_ec2_quad_en0", "[1.20 +/- 1e-35]")), False, None),
        ("14_sympy_H_decomp_tamper", "SymPy H_decomp_residual failed", lambda w: _edit_json(w / "data/certificates.json", lambda d: d["sympy_identities"].__setitem__("H_decomp_residual", "1")), False, None),
        ("15_sympy_eq20_eq21_tamper", "SymPy Eq. (20)/(21) mismatch certificate failed", lambda w: _edit_json(w / "data/certificates.json", lambda d: d["sympy_identities"].__setitem__("eq20_to_eq21_c_printed_minus_exact", "0")), False, None),
        ("16_eps_point_tamper", "stability2.eps check failed", lambda w: _edit_json(w / "data/stability2_eps_points.json", lambda d: d["eta_ec2_magenta_curve"][0].__setitem__("R_over_LTe", 12.0)), False, None),
        ("17_volterra_eig_tamper", "Volterra eigenvalue mismatch", lambda w: _edit_json(w / "data/certificates.json", lambda d: d["volterra_eigenvalues"]["M20_corrected_half_factor"].__setitem__(0, 0.604)), False, None),
        ("18_en0_monotonicity_tamper", "Stored en0_exact_monotonicity flag mismatch", lambda w: _edit_json(w / "data/certificates.json", lambda d: d["en0_exact_monotonicity"].__setitem__("strictly_increasing", False)), False, None),
        ("19_eq19_ratio_tamper", "Eq. (19) slope check failed", lambda w: _edit_json(w / "data/certificates.json", lambda d: d["eq19_slope_check"].__setitem__("ratio", 2.0)), False, None),
        ("20_lorentz_mu0_tamper", "Lorentz mu0 mismatch", lambda w: _edit_json(w / "data/certificates.json", lambda d: d["lorentz_pitch_eigenvalues"].__setitem__("mu0_fundamental", 5.0)), False, None),
        ("21_audit_hardcoded_bool", "Forbidden hardcoded boolean", lambda w: _edit_json(w / "data/source_audit.json", lambda d: d["checked_by_calculation"][0].__setitem__("verified", True)), False, None),
        ("22_audit_bad_key", "Unknown source_audit verify_key", lambda w: _edit_json(w / "data/source_audit.json", lambda d: d["checked_by_calculation"][0].__setitem__("verify_key", "bogus_key")), False, None),
        ("23_cpp_source_tamper", "Live C++17 output is NOT byte-identical", lambda w: (w / "cpp/tem_dispersion.cpp").write_text((w / "cpp/tem_dispersion.cpp").read_text(encoding="utf-8").replace("static constexpr double LAMBDA_PHI0 = 1.2122532172892382;", "static constexpr double LAMBDA_PHI0 = 1.25;"), encoding="utf-8"), False, None),
        ("24_signed_chi_ratio_tamper", "Signed quench ratio mismatch", lambda w: _edit_json(w / "data/cpp_tem_results.json", lambda d: next(r for r in d["waltz_quench_curve"] if abs(r["gE_over_gITG"] - 1.0) < 1e-6).__setitem__("chi_e_over_chi_i_iso", 0.0)), False, None),
        ("25_band_split_tamper", "Band separation summary mismatch", lambda w: _edit_json(w / "data/cpp_tem_results.json", lambda d: d["baseline_itg_tem_etg"]["summary"].__setitem__("gamma_max_swtem", d["baseline_itg_tem_etg"]["summary"]["gamma_max_comb_1_15"])), False, None),
        ("26_trapped_passing_decomp_tamper", "Trapped+passing Qe mismatch", lambda w: _edit_json(w / "data/cpp_tem_results.json", lambda d: d["baseline_itg_tem_etg"]["modes"][13].__setitem__("Qe_te", 0.0)), False, None),
        ("27_shat25_fake_root_tamper", "Unexpected low-ky root(s) at s_hat=2.5", lambda w: _edit_json(w / "data/cpp_tem_results.json", lambda d: d["shat25_audit"].__setitem__("total_low_ky_roots_found", 1)), False, None),
        ("28_pythonoptimize_env_refused", "Optimized Python (-O / -OO) is refused", lambda w: None, False, {"PYTHONOPTIMIZE": "1"}),
    ]

    # For tests 05-22, disable manifest check only? NO — manifest check runs first and would mask the math error!
    # So inside run_tamper for tests 05-22, re-hash the tampered file in the TEMP copy's manifest.json
    # so the math/physics/audit validator itself MUST catch the tamper!
    import hashlib

    def rebuild_temp_manifest(work: Path) -> None:
        files = {}
        for p in sorted(work.rglob("*")):
            if (not p.is_file() or ".git" in p.parts or p.name == "manifest.json"
                    or p.suffix == ".pyc" or "__pycache__" in p.parts):
                continue
            raw = p.read_bytes()
            files[str(p.relative_to(work))] = {"bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}
        (work / "manifest.json").write_text(
            json.dumps({"schema": "pc-manifest/1", "problem": "PC-001317", "files": files}, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )

    for idx, (name, expected, fn, use_opt, extra_env) in enumerate(tests, 1):
        if 5 <= idx <= 27:
            def make_mut(orig_fn: Callable[[Path], None], skip_live: bool):
                def _mut(w: Path) -> None:
                    orig_fn(w)
                    if skip_live:
                        vp = w / "verify.py"
                        vp.write_text(vp.read_text(encoding="utf-8").replace("run_cpp_live=True", "run_cpp_live=False"), encoding="utf-8")
                    rebuild_temp_manifest(w)
                return _mut
            run_tamper(name, expected, make_mut(fn, idx != 23), use_opt=use_opt, extra_env=extra_env)
        else:
            run_tamper(name, expected, fn, use_opt=use_opt, extra_env=extra_env)

    print(f"TAMPER_TESTS_REJECTED={len(tests)}/{len(tests)}")


if __name__ == "__main__":
    main()
