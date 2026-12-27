# PC-1317: Short-Wavelength Trapped-Electron Turbulence and Flow-Shear Quench Bounds

**Physics Commons problem:** [PC-1317 (`PC-001317`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1317) — *"Can short-wavelength trapped-electron turbulence explain tokamak heat transport that is insensitive to flow shear?"*  
**Scope:** **Partial result.** This repository provides analytical proofs (`proof.md`), exact SymPy and 80-dps `python-flint` Arb certificates (`data/certificates.json`), a standalone zero-dependency C++17 local gyrokinetic ITG/TEM/UM/ETG dispersion and quasilinear transport solver with an exact bounce-averaged Lorentz pitch-angle collision operator (`cpp/tem_dispersion.cpp`), and a split primary-source audit (`data/source_audit.json`). Global electromagnetic multi-scale nonlinear gyrokinetic simulations matched to dedicated experimental $E \times B$-shear scans remain open.

## Key Findings

1. **Answer (nuanced, quantitative):**
   - **Survival & decoupling — Yes:** Under steep $R/L_{Te}$, moderate $R/L_n$, or finite collisionality $\nu_{\mathrm{eff}}$, short-wavelength TEM ($\gamma_{\max}^{\mathrm{sw}}/\gamma_{\max}^{\mathrm{low}} \approx 26\text{–}451\times$) survives Waltz quench-rule flow shear $\gamma_E \ge \gamma_{\max}^{\mathrm{ITG}}$ that collapses ion heat transport by $> 10^3\times$, and avoids self-generated zonal-flow suppression ($|A_{0,c}|^2$ elevated by $\mathcal{O}(\pi^{1/2}k_{\perp 0}^3\rho_i^3)$). In our reactor-like baseline (`baseline_itg_tem_etg`: $R/L_n=2.2, R/L_{Te}=10, R/L_{Ti}=6.9$), raising $\gamma_E/\gamma_{\mathrm{ITG}}$ from `0` to `1.0` collapses $\chi_i^{\mathrm{iso}}$ from `+8.202` to `-0.0040`, while sw-TEM drives inward particle pinch and $\chi_e/\chi_i$ decouples sharply.
   - **Magnitude — Mixing-length paradox:** Because $\gamma(k_y) \propto k_y$ in the sw-TEM band, **isotropic** mixing-length diffusivity ($\gamma/k_y^2 \propto k_y^{-1}$) retains only `8.3%` at $\gamma_E/\gamma_{\mathrm{ITG}}=1.0$ (`6.008 -> 0.496`, decaying slowly to `0.215` at `5.0`). Sustaining $\mathcal{O}(1)$ gyro-Bohm electron heat transport requires weak-ZF **radial streamer anisotropy** ($k_x \ll k_y$; e.g., $k_x = 1$ retains `77.6%` at `1.0` and `59.2%` at `5.0`), inverse cascading (`doi:10.1088/1741-4326/ade816`), or electron-scale ETG turbulence.
2. **Collisionality decoupling & Lorentz vs. Krook:** Because $\hat{\nu}_{\mathrm{eff}}/\hat{\omega}_{*e} \propto (k_y\rho_s)^{-1}$, Lorentz pitch-angle scattering at $\hat{\nu}_{\mathrm{eff}} = 0.5$ cuts `ky = 0.15` growth to `45.0%` while `ky = 12.0` retains `93.9%`. At $\hat{\nu}_{\mathrm{eff}} = 1.0$, naive Krook over-damps low-$k$ TEM by `2.22×` (`0.0822` vs. exact Lorentz `0.1822`, fundamental eigenvalue $\mu_0 = 0.743919$).
3. **Benchmarks against the two Nuclear Fusion card sources:**
   - **EAST #138384 (`doi:10.1088/1741-4326/ae6d14`, Table 1):** Advancing $t=4.32\,\mathrm{s} \to 4.37\,\mathrm{s}$ ($\nu_{\mathrm{eff}}: 1.13 \to 2.41$) suppresses `gamma_max_low` by `-77.6%` (`0.3853 -> 0.0861`, completely stabilizing `ky = 0.80, 1.20`) while `gamma_max_sw` rises `+20.9%` (`20.53 -> 24.83`), raising `gamma_sw/gamma_low` from `53.3×` to `288.2×` with strictly electron-diamagnetic propagation ($\omega_r > 0$). Angioni $\nu_{\mathrm{eff}} = 0.1 Z_{\mathrm{eff}} R n_e/T_e^2$ matches printed values to `< 0.6%`.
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
- `tamper_test.py` — 23-test adversarial tamper suite (exact expected error substrings)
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
