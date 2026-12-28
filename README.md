# PC-1317: Short-Wavelength Trapped-Electron Turbulence and Flow-Shear Quench Bounds

**Physics Commons problem:** [PC-1317 (`PC-001317`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1317) — *"Can short-wavelength trapped-electron turbulence explain tokamak heat transport that is insensitive to flow shear?"*  
**Scope:** **Partial result.** This repository provides analytical proofs (`proof.md`), exact SymPy and 80-dps `python-flint` Arb certificates (`data/certificates.json`), a standalone zero-dependency C++17 local gyrokinetic ITG/TEM/UM/ETG dispersion and quasilinear transport solver with an exact bounce-averaged Lorentz pitch-angle collision operator (`cpp/tem_dispersion.cpp`), and a split primary-source audit (`data/source_audit.json`). Global electromagnetic multi-scale nonlinear gyrokinetic simulations matched to dedicated experimental $E \times B$-shear scans remain open.

## Key Findings

1. **Answer (nuanced, quantitative):**
   - **Survival & decoupling — Yes (band-separated):** Under steep $R/L_{Te}$, moderate $R/L_n$, or finite collisionality $\nu_{\mathrm{eff}}$, short-wavelength modes outgrow low-$k$ ITG/TEM (`sw-TEM` `1.0 <= ky < 7.27`: `8.0x–80.5x` across $\nu_{\mathrm{eff}}=0\text{–}2.5$; mixed `TEM-ETG` `ky = 8, 10, 14`: `26.1x–450.5x`) and survive **externally applied** Waltz quench-rule shear $\gamma_E \ge \gamma_{\max}^{\mathrm{low}}$ (whereas Theorem 5's $|A_{0,c}|^2$ separately describes **self-generated** zonal-flow shear). In `baseline_itg_tem_etg` ($R/L_n=2.2, R/L_{Te}=10, R/L_{Ti}=6.9$), $\gamma_{\max}^{\mathrm{sw\text{-}TEM}} = 10.5389$ (`ky = 6.0`, `11.83x`) and $\gamma_{\max}^{\mathrm{TEM\text{-}ETG}} = 35.3102$ (`ky = 14.0`, `39.63x`). Raising externally applied $\gamma_E/\gamma_{\max}^{\mathrm{low}}$ from `0` to `1.0` drives effective total-energy $\chi_i^{\mathrm{eff,iso}}$ from `+8.202` across zero (`gE*/gITG = 0.993675`) to `-0.004026` (signed ratio **`-123.13`**; conductive `3/2` ratio `+18.28`, `5/2` ratio `+10.68`).
   - **Trapped vs. passing check at `ky = 8, 10, 14` (`mode_response_ablation`):** In `baseline_itg_tem_etg`, `sw-TEM` modes `ky = 1, 2, 4` are trapped-electron-dominated (`Qe_te/Qe = 84.7%, 78.3%, 62.6%`), while `ky = 6` is already hybrid (`49.8%/50.2%`). At `ky = 8, 10, 14` (`TEM-ETG`), `Qe_te/Qe = 50.9%, 53.6%, 57.4%` with strongly canceling particle fluxes (`Gam_te` outward vs. `Gam_pe` inward), and removing trapped electrons (`disable_te`) leaves `37.5%, 70.7%, 87.1%` of $\gamma$ intact (`adiabatic_pe` leaves `41.2%, 37.1%, 34.0%`). They are therefore reported separately as mixed `TEM-ETG` modes.
   - **Magnitude — Mixing-length paradox (spectrum/scale-qualified):** Because $\gamma(k_y) \propto k_y$, **isotropic** combined `ky <= 14.0` mixing-length diffusivity retains `8.3%` at $\gamma_E/\gamma_{\max}^{\mathrm{low}}=1.0$ (`6.008 -> 0.496`: `sw-TEM` `0.314`, `TEM-ETG` `0.181`). Under the specific discrete grid ($k_y \in \{0.10,\ldots,14.0\}$), assumed radial wavenumber $k_x\rho_s = \min(k_y\rho_s, 1.0)$, and specified externally applied shear $\gamma_E/\gamma_{\max}^{\mathrm{low}} = 1.0$ (`5.0`), combined anisotropic retention is `77.6%` (`31.978 -> 24.829`, `59.2%` at `5.0`), of which `TEM-ETG` accounts for `19.741` (`79.5%`) and `sw-TEM` for `5.088` (`20.5%`; `80.8%` of `sw-TEM`-only `gE=0`, or `44.2%` of `low-k + sw-TEM` `gE=0`).
2. **Collisionality decoupling, Lorentz vs. Krook, and `s_hat = 2.5` audit:** At $\hat{\nu}_{\mathrm{eff}} = 0.5$, `ky = 0.15` retains `45.0%`, `ky = 4.0` (`sw-TEM`) `73.3%`, `ky = 8.0` (`TEM-ETG`) `89.4%`, and `ky = 12.0` (`TEM-ETG`) `93.9%`. At $\hat{\nu}_{\mathrm{eff}} = 1.0$, naive Krook over-damps `ky = 0.80` by `2.22×` (`0.0822` vs. exact Lorentz `0.1822`, $\mu_0 = 0.743919$). With singularity-graded $v_\perp$ quadrature (`shat25_audit`), the ungraded candidate `w = -1.247636 + 0.000653i` at `s_hat = 2.5, ky = 0.25` has converged residual `|D|/(1+tau) = 0.364865` (`1×/2×/4×` identical to 11 digits), and `612` searches (`102` seeds across `ky = 0.15..0.85`) find `0` growing roots under quadrature doubling.
3. **Benchmarks against the two Nuclear Fusion card sources:**
   - **EAST #138384 (`doi:10.1088/1741-4326/ae6d14`, Table 1):** Advancing $t=4.32\,\mathrm{s} \to 4.37\,\mathrm{s}$ ($\nu_{\mathrm{eff}}: 1.13 \to 2.41$) suppresses `gamma_max_low` by `-77.6%` (`0.3853 -> 0.0861`, stabilizing `ky = 0.80, 1.20`), while `sw-TEM` (`ky = 6.0`, `Qe_pe/Qe = 68.9%, 61.8%`) rises `+25.5%` (`7.0777 -> 8.8815`, ratio `18.37× -> 103.10×`) and mixed `TEM-ETG` (`ky = 10.0`, `Qe_pe/Qe = 55.8%, 53.8%`) rises `+21.0%` (`20.5292 -> 24.8305`, ratio `53.28× -> 288.25×`). Angioni $\nu_{\mathrm{eff}} = 0.1 Z_{\mathrm{eff}} R n_e/T_e^2$ matches printed values to `< 0.6%`.
   - **LTX-like flat-$T$ UM (`doi:10.1088/1741-4326/ade816`):** Reproduces the conventional-TEM ($\omega_r > 0$) to ubiquitous-mode ($\omega_r < 0$) reversal right between $k_\theta\rho_s = 1.14$ (`+0.0192`) and $1.50$ (`-0.0289`), matching `n > 17` (`k_theta rho_s > 1.14`), and confirms $m_i/m_e = 400$ agrees with hydrogen (`1836.15`) to `< 2%` (`0.6126` vs. `0.6236` low-$k$; `0.7216` vs. `0.7260` sw).
4. **Primary-source catches in `arXiv:2112.10391v1` (PDF-printed equations):**
   - **PDF Eqs. (16), (22), (24):** Omitted factor $1/2$ in front of the trapped-electron integral. Printed Eq. (24) gives `(0.6044, 1.8961, 3.1702)`; restoring $1/2$ gives `(1.2089, 3.7923, 6.3405)`, matching Fig. 2 legend `(1.2, 3.8, 6.4)`.
   - **PDF Eq. (20) $\to$ Eq. (21):** Factor-of-4 coefficient typo in $C_{21}$ (`4*en/(3*ec)` printed vs. `en/(3*ec)` exact; difference `en*(H*en + 2)/ec`). Exact Eq. (20) matches all 50 plotted magenta points of `stability2.eps` (Fig. 1) to `1.085e-07`, while printed Eq. (21) errs by up to `0.879629`.
   - **PDF Eq. (17) vs. $\eta_{e,c2} \simeq 1.165$:** The $\epsilon_n \to 0$ universal threshold `1.16496544` is an artifact of the $\mathcal{O}(\xi^2)$ truncation of $T_1(i\xi)$; the untruncated curve rises strictly monotonically from `1` to $+\infty$, and at $R/L_n = 20$ exact Eq. (17) gives `1.41267` vs. corrected Eq. (20) `0.98919` (`-30.0%`).
   - **Passing-electron transit cutoff:** At $q=2, R/L_n=3$, adiabaticity breaks at $k_{y,\mathrm{tr}}\rho_s \approx 8.25$ (D) / `5.83` (H), far below $k_y\rho_e \sim 1$ (`60.6` / `42.9`).

## Repository Layout

- `proof.md` — Theorems 1–5 with exact derivations and PDF-printed equation numbers
- `log.md` — chronological research log and documented self-corrections
- `cpp/tem_dispersion.cpp` — standalone zero-dependency C++17 solver
- `scripts/build_certificates.py` — SymPy, 80-dps `python-flint` Arb, and `mpmath` generator
- `data/cpp_tem_results.json` — deterministic C++17 output across all spectra & 7-parameter sweeps
- `data/certificates.json` — SymPy identities, Arb enclosures, Volterra/Lorentz eigenvalues, `stability2.eps` audit
- `data/stability2_eps_points.json` — numeric curve coordinates extracted from `arXiv:2112.10391v1` `stability2.eps`
- `data/source_audit.json` — split `checked_by_calculation` vs. `manual_reading_only` audit (no hardcoded booleans)
- `verify.py` / `verify.sh` — full independent verification (refuses `python3 -O`, checks `manifest.json` SHA-256, live-recompiles C++17)
- `tamper_test.py` — 28-test adversarial tamper suite (exact expected error substrings)
- `manifest.json` — `pc-manifest/1` SHA-256 hashes of every file in the repository
- `check_output.txt` / `summary.json` — canonical verification outputs
- `trace/events.jsonl` — redacted `pc-trace/1` trajectory

## Reproducing

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
python3 -B tamper_test.py
```

Requirements: `g++` (C++17), Python 3.10+ with `sympy`, `python-flint`, `mpmath`, `numpy`, and `scipy`.

## Citation & License

Xiao Huang, Duke University (`https://orcid.org/0000-0002-8680-7029`). Code is licensed under Apache-2.0; text, proofs, and derived data under CC BY 4.0 (see `LICENSE` and `CITATION.cff`).
