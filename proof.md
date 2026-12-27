# Analytical Proofs and Primary-Source Derivations for PC-1317

**Problem:** [PC-1317 (`PC-001317`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1317) — *"Can short-wavelength trapped-electron turbulence explain tokamak heat transport that is insensitive to flow shear?"*  
**Scope:** **Partial result.** Analytical theorems, exact SymPy/Arb certificates, a zero-dependency C++17 local gyrokinetic dispersion and quasilinear transport solver (with exact bounce-averaged Lorentz pitch-angle diffusion), and a primary-source audit. Global electromagnetic multi-scale nonlinear gyrokinetic simulations matched to experimental $E \times B$-shear scans remain open.

All equation numbers cited from `arXiv:2112.10391v1` (H. Chen and L. Chen, *Phys. Rev. Lett.* **128**, 025003, 2022) refer strictly to the **PDF-printed equation numbers** of `arXiv:2112.10391v1`.

---

## Theorem 1 — Exact Bounce-Averaged Trapped-Electron Operator, Precession Moments, and `arXiv:2112.10391v1` Errata

### 1.1 Exact velocity-space Jacobian (factor of $1/2$ omitted in PDF Eqs. (16), (22), (24))

For a large-aspect-ratio circular tokamak with $B(\theta) = B_0(1 - \epsilon\cos\theta)$, normalized speed $v = |\mathbf{v}|/v_{te}$ with Maxwellian $F_0 = \pi^{-3/2}e^{-v^2}$, and pitch-angle variable $\Lambda = \mu B_0/E$, define $\kappa^2 \in [0, 1]$ by
$$1 - \Lambda B(\theta)/B_0 \simeq 2\epsilon\bigl(\kappa^2 - \sin^2(\theta/2)\bigr), \qquad |d\Lambda| \simeq 2\epsilon\,d\kappa^2.$$
Summing over both signs of $v_\parallel$, the velocity-space element is
$$\sum_{\sigma = \pm 1} \frac{\pi B\,|d\Lambda|}{|v_\parallel|} v^2\,dv\,F_0 = \frac{2\sqrt{2\epsilon}}{\sqrt{\pi}}\,v^2 e^{-v^2}\,dv\,\frac{d\kappa^2}{\sqrt{\kappa^2 - \sin^2(\theta/2)}}.$$
Since $\int_0^\infty v^2 e^{-v^2}\,dv = \sqrt{\pi}/4$, the energy normalization factor is $\frac{2}{\sqrt{\pi}} \cdot \frac{\sqrt{\pi}}{4} = \frac{1}{2}$. Check at $\theta = 0$: the trapped-electron fraction is
$$f_t(\theta = 0) = \frac{\sqrt{2\epsilon}}{2}\int_0^1 \frac{d\kappa^2}{\kappa} = \frac{\sqrt{2\epsilon}}{2}\cdot 2 = \sqrt{2\epsilon}.$$
Consequently, reducing `arXiv:2112.10391v1` PDF Eq. (5) in the adiabatic-ion limit yields
$$(1+\tau)\Phi(\theta) + \frac{\sqrt{2\epsilon}}{2}\int_{\sin^2(\theta/2)}^1 \frac{T(\omega,\kappa^2)\,\overline{\Phi}(\kappa^2)}{\sqrt{\kappa^2 - \sin^2(\theta/2)}}\,d\kappa^2 = 0,$$
where $\overline{\Phi}(\kappa^2) = [4K(\kappa)]^{-1}\int_{-\theta_b}^{\theta_b} \Phi(\vartheta)[\kappa^2 - \sin^2(\vartheta/2)]^{-1/2}\,d\vartheta$ and $\theta_b = 2\sin^{-1}\kappa$. PDF Eqs. (16), (22), and (24) omit the factor $1/2$ in front of the integral.

For constant $H$, define the compact symmetric operator $(\mathcal{K}\Phi)(\theta) = \frac{1}{2}\int_{\sin^2(\theta/2)}^1 [\kappa^2 - \sin^2(\theta/2)]^{-1/2}\overline{\Phi}(\kappa^2)\,d\kappa^2$. Integrating against $\Phi^*(\theta)$ over $[-\pi,\pi]$ gives
$$\langle \Phi, \mathcal{K}\Phi \rangle = \frac{1}{2}\int_0^1 4K(\kappa)\,|\overline{\Phi}(\kappa^2)|^2\,d\kappa^2 \ge 0,$$
so $\mathcal{K}$ is self-adjoint and positive semi-definite in $L^2([-\pi,\pi])$, yielding orthogonal real eigenmodes for distinct eigenvalues $\lambda_i = -\sqrt{2\epsilon}\,T/(1+\tau)$. Expanding in the even cosine basis $\{\cos(m\theta)\}_{m=0}^{M-1}$ ($M = 20$) reproduces:
- Without the factor $1/2$ (literally printed PDF Eq. (24)): $\lambda_0 = 0.604426$, $\lambda_1 = 1.896141$, $\lambda_2 = 3.170243$ (`M20_printed_eq24`).
- With the exact factor $1/2$ ($2\lambda_i^{\mathrm{pr}}$): $\lambda_0 = 1.208851$, $\lambda_1 = 3.792282$, $\lambda_2 = 6.340485$ (`M20_corrected_half_factor`), matching the PDF Fig. 2 legend $(\lambda_0, \lambda_1, \lambda_2) = (1.2, 3.8, 6.4)$ to within $0.06$ for all three modes, and the Rayleigh quotient of $\Phi_0(\theta) = 1 + \cos\theta$ equals $\lambda_{\Phi_0} = 1.212253217\ldots$ (`data/certificates.json`).

### 1.2 Exact pitch-angle precession average and reversal boundary

In `arXiv:2112.10391v1` SM (PDF p. 5), the pitch-angle dependence of toroidal precession is
$$H(m; s) = 4s\left(\frac{E(m)}{K(m)} + m - 1\right) + \left(\frac{2E(m)}{K(m)} - 1\right), \qquad m \equiv \kappa^2 \in [0, 1).$$
This satisfies the exact algebraic decomposition (proved in SymPy, residual $0$):
$$H(m; s) = (2s + 1)\left(\frac{2E(m)}{K(m)} - 1\right) + 2s(2m - 1).$$
Because $\int_0^1 (2m - 1)\,dm = 0$ identically,
$$\int_0^1 H(m; s)\,dm = c_0(2s + 1), \qquad c_0 \equiv \int_0^1 \left(\frac{2E(m)}{K(m)} - 1\right)dm.$$
Numerical 50-dps quadrature enclosed in 80-dps Arb gives $c_0 = 0.4130692489\ldots$ and $2c_0 = 0.8261384977\ldots$, confirming the rounded PDF value $0.83s + 0.41$. However, $H(m; s)$ vanishes at the exact **precession-reversal shear**
$$s_{\mathrm{rev}}(m) = -\frac{2E(m)/K(m) - 1}{4[E(m)/K(m) + m - 1]},$$
which is positive near the trapped-passing boundary ($m \to 1$, where $2E/K - 1 \to -1$ and $E/K + m - 1 \to 0^+$, though $H(0.99; s=0) = -0.450$). Thus, for low or negative magnetic shear ($s \lesssim 0.3$), constant-$H$ averaging misses the reversal of toroidal electron precession.

### 1.3 High-frequency limit, marginal stability Eqs. (18)–(19), and Eq. (20) $\to$ Eq. (21) erratum

With $T_1 = 1 + \sqrt{\omega/(\epsilon_n H)}\,Z(\sqrt{\omega/(\epsilon_n H)})$ and `arXiv:2112.10391v1` PDF Eq. (23):
$$T(\omega) = \frac{2T_1}{\epsilon_n H}\left[\omega\left(1 - \frac{\eta_e}{\epsilon_n H}\right) - 1\right] + \frac{\eta_e(3T_1 - 1)}{\epsilon_n H}.$$
1. **High-frequency limit:** Substituting $Z(z) = -z^{-1} - \frac{1}{2}z^{-3} - \frac{3}{4}z^{-5} - \cdots$ yields $T(\omega) \to (1 - \omega)/\omega$ as $\epsilon_n H \to 0$ (SymPy residual $0$).
2. **Electron-diamagnetic threshold ($\omega_{cr} > 0$, PDF Eq. (18)):** Since $\mathrm{Im}\,T_1(z) = \sqrt{\pi}z e^{-z^2} > 0$ for real $z > 0$, $\mathrm{Im}\,T = 0$ forces $2[\omega(1 - \eta_e/(\epsilon_n H)) - 1] + 3\eta_e = 0$, leaving $\mathrm{Re}\,T = -\eta_e/(\epsilon_n H)$. Solving $\lambda_0(1+\tau) + \sqrt{2\epsilon}\,T = 0$ gives $\eta_{e,c1} = 2\epsilon_n/(3\epsilon_{nc})$ and $\omega_{cr1} = 3(\epsilon_n - \epsilon_{nc})H/(2 - 3\epsilon_{nc}H)$ identically, where $\epsilon_{nc} \equiv 2\sqrt{2\epsilon}/[3H\lambda_0(1+\tau)]$ (SymPy residuals $0$).
3. **Marginal growth rate slope (PDF Eq. (19)):** Differentiating PDF Eq. (17) at $\omega_{cr1}$ yields an exact-to-formula ratio of `1.00000006` at $(\tau=1, \epsilon=0.18, s=0.8, \epsilon_n=0.2)$ (`eq19_slope_check`).
4. **Exact discriminant of PDF Eq. (20) vs. printed PDF Eq. (21):** Expanding around $\xi \equiv \sqrt{-\omega_{cr}/(\epsilon_n H)} \ll 1$ yields the quadratic PDF Eq. (20):
   $$6\epsilon_{nc}(2 - 4\eta_e + \epsilon_n H)\xi^2 - 3\sqrt{\pi}\epsilon_{nc}(2 - 3\eta_e)\xi - 2\epsilon_n + 6\epsilon_{nc}(1 - \eta_e) = 0.$$
   Setting its discriminant $B^2 - 4AC = 0$ and dividing by $36\epsilon_{nc}^2$ produces $a_2\eta_e^2 - 4b\eta_e + 4c = 0$, whose exact coefficients are:
   $$a_2 = \frac{9\pi}{4} - 16, \qquad b = \frac{3\pi}{4} - 6 + \left(\frac{4\epsilon_n}{3\epsilon_{nc}} - \epsilon_n H\right),$$
   $$c_{\mathrm{exact}} = \frac{\pi}{4} - 2 + \frac{\epsilon_n}{3\epsilon_{nc}}(2 + \epsilon_n H) - \epsilon_n H.$$
   By contrast, **printed PDF Eq. (21)** contains $\frac{4\epsilon_n}{3\epsilon_{nc}}(2 + \epsilon_n H)$ instead of $\frac{\epsilon_n}{3\epsilon_{nc}}(2 + \epsilon_n H)$ — a **factor-of-4 coefficient typo** of magnitude
   $$c_{\mathrm{printed}} - c_{\mathrm{exact}} = \frac{\epsilon_n(2 + \epsilon_n H)}{\epsilon_{nc}}$$
   proved identically in SymPy. Comparing both formulas against all 50 plotted magenta-curve coordinates extracted from `arXiv:2112.10391v1`'s vector figure `stability2.eps` (Fig. 1) shows that $c_{\mathrm{exact}}$ reproduces the plotted curve with maximum absolute error `1.085e-07`, whereas printed Eq. (21) diverges sharply with maximum error `0.879629` (at $\epsilon_n = \epsilon_{nc}$, where printed Eq. (21) gives `1.546192` vs. Fig. 1 `0.666563`).
5. **The $\eta_{e,c2} \simeq 1.165$ asymptote is a quadratic-truncation artifact:** Setting $\epsilon_n \to 0$ in Eq. (21) yields the algebraic number
   $$\eta_{e,c2}^{\mathrm{quad}}(0) = \frac{8}{9\pi - 64}\left[\frac{3\pi}{4} - 6 - \sqrt{\left(\frac{3\pi}{4}-6\right)^2 - \left(\frac{9\pi}{4}-16\right)\left(\frac{\pi}{4}-2\right)}\right] = 1.16496544\ldots$$
   However, for the **untruncated** $T_1(i\xi) = 1 - \sqrt{\pi}\xi e^{\xi^2}\mathrm{erfc}(\xi)$ in the $\epsilon_n \to 0$ limit of PDF Eq. (17), the real-axis curve
   $$\eta(\xi) = \frac{2T_1(i\xi)}{T_1(i\xi)(2\xi^2 + 3) - 1}$$
   increases **strictly monotonically** from $\eta(0) = 1$ to $+\infty$ (e.g., `1.00089` at $\xi = 0.001$, `1.09225` at $\xi = 0.1$, `2.29898` at $\xi = 1.0$) with no turning point. The local maximum that generates the discriminant root at $1.165$ exists solely because of the $\mathcal{O}(\xi^2)$ truncation $T_1(i\xi) \approx 1 - \sqrt{\pi}\xi + 2\xi^2$. At finite steep density gradients, 50-dps solutions of PDF Eq. (17) diverge substantially from even the corrected Eq. (20) root: at $R/L_n = 10$ ($\epsilon_n = 0.10$), exact Eq. (17) gives `0.85991` vs. corrected Eq. (20) `0.82096` vs. printed Eq. (21) `1.44651`; at $R/L_n = 20$ ($\epsilon_n = 0.05$), exact Eq. (17) gives `1.41267` ($\omega_{cr} = -0.06657$) vs. corrected Eq. (20) `0.98919` (`-30.0%`) vs. printed Eq. (21) `1.33395`.
   Meanwhile, the exact precession-reversal shear $s_{\mathrm{rev}}(m)$ equals `-0.5000` at $m = 0.5$, `-0.0988` at $m = 0.75$, `+0.1088` at $m = 0.9$, and `+0.4248` at $m = 0.99$.

---

## Theorem 2 — Multiscale Dispersion, Passing-Electron Transit Cutoff, and Collisional Decoupling

We solve the full local electrostatic quasineutrality dispersion relation with $\delta\phi \propto e^{-i\omega t + ik_y y}$, frequencies normalized to $c_s/R_0$, and $k_y \equiv k_\theta\rho_s$:
$$D(\hat{\omega}) = (1 + \tau) - \tau\mathcal{G}_i(\hat{\omega}) - \mathcal{G}_{te}(\hat{\omega}; \hat{\nu}_{\mathrm{eff}}) - \mathcal{G}_{pe}(\hat{\omega}) = 0.$$
Using the strong-ballooning trial mode $\Phi_0(\theta) = 1 + \cos\theta$ on $[-\pi,\pi]$ gives the exact averages (SymPy):
$$\langle\cos\theta\rangle = \frac{2}{3}, \qquad \langle\theta\sin\theta\rangle = \frac{5}{9}, \qquad \langle\theta^2\rangle = \frac{\pi^2}{3} - \frac{5}{2}, \qquad k_{\parallel,\mathrm{eff}}R_0 = \frac{1}{\sqrt{3}\,q}.$$

1. **Scale-invariant growth scaling and exact upper cutoff:** In the collisionless adiabatic-ion window ($b_i \gg 1$, $k_\parallel v_{te} \gg |\hat{\omega}|$, $b_e \ll 1$), $\mathcal{G}_i \to 0$ and $\mathcal{G}_{pe} \to 0$, so every frequency in $D(\hat{\omega})$ scales linearly with $k_y$:
   $$\hat{\omega}(k_y) = k_y\,\hat{\omega}_*(\tau, \epsilon, s, R/L_{Te}, R/L_n), \qquad \hat{\gamma}(k_y) = k_y\,\hat{\gamma}_*(\tau, \epsilon, s, R/L_{Te}, R/L_n).$$
   Passing electrons break adiabaticity at the **transit-resonance crossover** $|\hat{\omega}| \sim k_{\parallel,\mathrm{eff}} v_{te}$, giving
   $$k_{y,\mathrm{tr}}\rho_s = \sqrt{\frac{2\mu_m}{3}}\,\frac{1}{q\,(R/L_n)} \qquad \left(\mu_m \equiv \frac{m_i}{m_e}\right),$$
   which for $q = 2, R/L_n = 3$ is $k_{y,\mathrm{tr}}\rho_s \approx 8.25$ (D) or $5.83$ (H) — far below the electron FLR scale $k_{y,\mathrm{FLR}}\rho_s = \sqrt{\mu_m} \approx 60.6$ (D) or $42.9$ (H). Thus passing-electron transit resonance reshapes and terminates the pure short-wavelength CTEM scaling well before $k_y\rho_e \sim 1$, transitioning smoothly into TEM–ETG and ETG modes.

2. **Exact collisionality-decoupling theorem:** Because the pitch-angle detrapping rate $\hat{\nu}_{\mathrm{eff}}(v) = \hat{\nu}_{\mathrm{eff},0} v^{-3}$ is independent of $k_y$ whereas $\hat{\omega}_{*e}, \bar{\omega}_{de} \propto k_y$, the dimensionless collisionality parameter scales inversely with wavenumber:
   $$\frac{\hat{\nu}_{\mathrm{eff}}}{\hat{\omega}_{*e}} = \frac{\hat{\nu}_{\mathrm{eff},0}}{k_y(R/L_n)}.$$
   Defining $k_{y,\mathrm{coll}}\rho_s \equiv \hat{\nu}_{\mathrm{eff},0}/(R/L_n)$, modes with $k_y\rho_s \ll k_{y,\mathrm{coll}}\rho_s$ (long-$\lambda$ TEM) are strongly damped by detrapping, while modes with $k_y\rho_s \gg k_{y,\mathrm{coll}}\rho_s$ (short-$\lambda$ TEM) remain essentially collisionless.

3. **Exact Sturm–Liouville Lorentz pitch-angle flux derivative:** For the bounce-averaged Lorentz pitch-angle operator $\overline{\mathcal{C}(g)} = \frac{\nu_{ei}(v)}{4\epsilon K(m)}\partial_m[4p(m)\partial_m g]$ with $p(m) = E(m) - (1-m)K(m)$, differentiating with standard elliptic-integral identities gives $dp/dm = \frac{1}{2}K(m) > 0$ identically (SymPy residual $0$), guaranteeing a regular natural boundary condition $p(0)g'(0) = 0$ at $\kappa = 0$ and a finite absorbing detrapping boundary at $m = 1$ ($p(1) = E(1) = 1$). The resulting discrete flux-conservative operator ($N = 64$ clustered grid) is strictly symmetric positive definite with fundamental eigenvalue $\mu_0 = 0.743919$ and first harmonic $\mu_1 = 3.641813$ (`data/certificates.json`), explaining why a naive Krook operator over-damps low-$k$ TEM relative to exact Lorentz diffusion at the same nominal $\nu_{\mathrm{eff}}$ (at $\nu_{\mathrm{eff}} = 1.0$, $\gamma_{\max}^{\mathrm{low}} = 0.0822$ for Krook vs. $0.1822$ for exact Lorentz, a factor of $2.22\times$).

---

## Theorem 3 — Waltz Quench-Rule Thresholds and the Mixing-Length Paradox

Under the Waltz quench rule $\gamma_{\mathrm{net}}(k_y) = \max(0, \gamma(k_y) - \alpha_E \gamma_E)$ ($\alpha_E \in [0.5, 1.0]$):

1. **Shear-separated persistence condition:** Ion-scale ITG/lw-TEM modes are fully quenched once $\alpha_E \gamma_E \ge \gamma_{\max}^{\mathrm{low}}$, whereas short-wavelength TEM/UM and ETG modes survive whenever $\gamma_{\max}^{\mathrm{low}} \le \alpha_E \gamma_E < \gamma_{\max}^{\mathrm{sw}}$ (since $\gamma_{\max}^{\mathrm{sw}}/\gamma_{\max}^{\mathrm{low}} \sim \mathcal{O}(10\text{–}40)$ in steep-$R/L_{Te}$ regimes, and even larger when moderate collisionality suppresses low-$k$ TEM).

2. **Isotropic mixing-length paradox vs. weak-ZF radial anisotropy:** Because $\gamma(k_y) \propto k_y$ inside the sw-TEM band, the isotropic mixing-length diffusivity obeys
   $$\chi^{\mathrm{ML,iso}}(k_y) \sim \frac{\gamma(k_y)}{k_y^2} \propto \frac{1}{k_y},$$
   which **decreases** with increasing $k_y$ (accumulating only logarithmically as $\int_{k_1}^{k_2} k_y^{-1}\,dk_y = \ln(k_2/k_1)$). By contrast, when zonal-flow excitation is suppressed (Theorem 5), radial correlation length is no longer sheared down to $k_y^{-1}$, allowing $k_x \ll k_y$ and an anisotropic diffusivity
   $$\chi^{\mathrm{ML,aniso}}(k_y) \sim \frac{\gamma(k_y)}{k_x^2} = \left(\frac{k_y}{k_x}\right)^2 \chi^{\mathrm{ML,iso}}(k_y).$$
   Thus, **can short-wavelength TEM explain shear-insensitive tokamak electron heat transport?** **Yes for survival above $\gamma_E$ and decoupling from $\chi_i$**, because $\gamma^{\mathrm{sw}} \gg \gamma^{\mathrm{ITG}}$ and weak ZF excitation decouples sw-TEM from self-generated shear; **however, isotropic mixing-length saturation alone under-predicts gyro-Bohm-scale $\chi_e$** unless augmented by radial streamer elongation ($k_x \ll k_y$), inverse cascading back toward lower $k_y$ (as in `doi:10.1088/1741-4326/ade816`), or electron-scale ETG turbulence.

---

## Theorem 4 — Exact Ambipolarity, Particle-Pinch Reversal, and $\chi_e/\chi_i$ Decoupling

For unit normalized potential $|e\phi/T_e| = 1$, the quasilinear particle and total energy fluxes are
$$\hat{\Gamma}_e = k_y\,\mathrm{Im}\bigl(\mathcal{G}_{te}^{(0)} + \mathcal{G}_{pe}^{(0)}\bigr), \qquad \hat{\Gamma}_i = -k_y\tau\,\mathrm{Im}\bigl(\mathcal{G}_i^{(0)}\bigr),$$
$$\hat{Q}_e = k_y\,\mathrm{Im}\bigl(\mathcal{G}_{te}^{(2)} + \mathcal{G}_{pe}^{(2)}\bigr), \qquad \hat{Q}_i = -k_y\,\mathrm{Im}\bigl(\mathcal{G}_i^{(2)}\bigr).$$

1. **Exact ambipolarity:** Since $\mathrm{Im}\,D(\hat{\omega}) = -\tau\,\mathrm{Im}\,\mathcal{G}_i^{(0)} - \mathrm{Im}(\mathcal{G}_{te}^{(0)} + \mathcal{G}_{pe}^{(0)}) = (\hat{\Gamma}_i - \hat{\Gamma}_e)/k_y$, any eigenmode root $D(\hat{\omega}) = 0$ satisfies $\hat{\Gamma}_e \equiv \hat{\Gamma}_i$ identically.
2. **Exact $\chi_e/\chi_i$ growth and $D_e/\chi_e$ decoupling:** For $b_i = k_\perp^2\rho_i^2/2 \gg 1$, the ion FLR factor decays as $\Gamma_0(b_i) = e^{-b_i}I_0(b_i) \sim (2\pi b_i)^{-1/2} = (\sqrt{\pi}\,k_\perp\rho_i)^{-1}$, bounding $|\mathrm{Im}\,\mathcal{G}_i^{(0)}|$ and $|\mathrm{Im}\,\mathcal{G}_i^{(2)}|$ by $\mathcal{O}((k_\perp\rho_i)^{-1})$, while $\mathcal{G}_{te}^{(2)}$ remains $\mathcal{O}(1)$ up to $k_{y,\mathrm{tr}}\rho_s$. Therefore:
   - $\chi_e/\chi_i = \tau (R/L_{Ti})/(R/L_{Te}) \cdot (\hat{Q}_e/\hat{Q}_i)$ grows algebraically as $\mathcal{O}(k_\perp\rho_i)$ in the sw-TEM band (and diverges once $\alpha_E\gamma_E \ge \gamma_{\max}^{\mathrm{low}}$ quenches ITG).
   - By exact ambipolarity $\hat{\Gamma}_e = \hat{\Gamma}_i = \mathcal{O}((k_\perp\rho_i)^{-1})$, the ratio $|\hat{\Gamma}_e / \hat{Q}_e| = \mathcal{O}((k_\perp\rho_i)^{-1}) \to 0$, mathematically explaining the decoupling of electron thermal diffusivity $\chi_e$ from particle diffusivity $D_e$ noted in `arXiv:2112.10391v1` (p. 5, citing Petty et al. 2002).
3. **Inward particle pinch:** In the electron-diamagnetic branch ($\hat{\omega}_r > 0$), resonance occurs near $v^2 = \hat{\omega}_r / (k_y H)$; when $R/L_{Te}$ is steep and $R/L_n$ is moderate/weak so that $\hat{\omega}_{*e}^T(v) = k_y[R/L_n + R/L_{Te}(v^2 - 3/2)] < 0$ at the resonant energy, $\hat{\Gamma}_e$ turns negative (inward pinch) while $\hat{Q}_e$ remains strongly positive (outward heat flux).

---

## Theorem 5 — Zonal-Flow Modulational Instability and Short-Wavelength Suppression

From `arXiv:2112.10391v1` PDF Eq. (11), clearing denominators gives the cubic polynomial in $\Gamma_z$:
$$\Gamma_z^3 + c_2\Gamma_z^2 + c_1\Gamma_z + c_0 = 0,$$
with constant term $c_0 = \gamma_z(\gamma_s^2 + \Delta_s^2) - \gamma_m^2\gamma_s|A_0|^2\mathrm{Re}(\beta_z)$. Setting $c_0 = 0$ reproduces the stationary-neutral threshold PDF Eq. (12) identically:
$$|A_{0,c}|^2 = \frac{\gamma_z\gamma_s(1 + \Delta_s^2/\gamma_s^2)}{\gamma_m^2\,\mathrm{Re}(\beta_z)} > 0 \qquad (\gamma_s < 0, \; \mathrm{Re}\,\beta_z < 0).$$
At $|A_0| = |A_{0,c}|$, the radicand in PDF Eq. (13) simplifies identically to $(\gamma_s - \gamma_z)^2$ (SymPy residual $0$), yielding $\Gamma_z = 0$ for $\gamma_s < 0 < \gamma_z$. As in the Routh–Hurwitz criterion for any real cubic, stationary onset $c_0 = 0$ governs stability only if the Hurwitz determinant $H_2 = c_2 c_1 - c_0 > 0$; otherwise oscillatory (Hopf) crossings precede $c_0 = 0$. (Our analysis stays strictly disjoint from PC-766's finite-box uniform onset optimization.) Comparing PDF Eqs. (14) and (15), the short-wavelength ion gyromotion averaging suppresses $\beta_z$ by $\mathcal{O}(\pi^{-1/2}k_{\perp 0}^{-3}\rho_i^{-3})$, elevating the zonal-flow excitation threshold $|A_{0,c}|^2$ by at least $\mathcal{O}(\pi^{1/2}k_{\perp 0}^3\rho_i^3)$ — reinforcing the weak zonal-flow excitation seen in `doi:10.1088/1741-4326/ade816` ($\langle|\gamma_{E\times B}|\rangle \sim 0.5 < \gamma_{\mathrm{UM}}$).
