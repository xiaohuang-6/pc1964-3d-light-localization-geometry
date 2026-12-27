# Quantitative Role of Wavelength-Scale Local Geometrical Complexity in 3D Vector Light Localization (PC-1964)

**Status:** Partial result. This document proves three exact wave-scattering and optics theorems directly linking grain shape, narrow inter-grain gaps, short-range spatial correlations, and longitudinal/transverse vector fields in dense nonmagnetic 3D dielectrics ($\varepsilon(\mathbf{r})\in\{1,n^2\}$, $n=3$), presents a verbatim primary-source and CC-BY-4.0 Zenodo (`10.5281/zenodo.20937859`) audit of Grynko & Förstner (arXiv:2605.25098), Grynko et al. (arXiv:2312.14393), and Yamilov et al. (arXiv:2203.02842; *Nature Physics* 19, 1308–1313, 2023), and reports 71 controlled full-vector 3D Maxwell FDTD passive-sponge slab simulations across 7 packing/boundary ensembles at matched $n=3.0$, $\rho=0.44$, and volume-equivalent radius $r_{\mathrm{eq}}=1.0$. It does **not** prove an asymptotic $L\to\infty$ 3D Anderson mobility edge for random dielectric ensembles or certify continuum quasinormal modes for 9,000-grain irregular slabs.

---

## 1. Exact Variational Helmholtz–Hodge Longitudinal/Transverse Decomposition (Theorem 1)

### 1.1 Stated Decomposition and Domain

Consider the source-free, nonmagnetic, lossless 3D Maxwell operator on a periodic-in-$XY$, open-in-$Z$ slab domain $\Omega = [0,L_x)\times[0,L_y)\times(-Z_0,Z_0)$ containing a piecewise-constant dielectric packing $\varepsilon(\mathbf{r})\in\{1, n^2\}$ ($n=3$, $\varepsilon_2 = n^2 = 9$, bulk fill fraction $\rho = 0.44$) embedded in uniform background $\varepsilon_1 = 1$ near $z = \pm Z_0$:
$$\nabla\times(\nabla\times\mathbf{E}) = k_0^2 \varepsilon(\mathbf{r})\mathbf{E}, \qquad \nabla\cdot(\varepsilon\mathbf{E}) = 0.$$

Every finite-energy field $\mathbf{E}\in L^2(\Omega;\mathbb{C}^3)$ with vanishing normal potential trace on $z = \pm Z_0$ admits the unique $L^2$-orthogonal Helmholtz–Hodge decomposition:
$$\mathbf{E} = \mathbf{E}_T + \mathbf{E}_L, \qquad \nabla\cdot\mathbf{E}_T = 0, \qquad \mathbf{E}_L = -\nabla\phi, \qquad \langle \mathbf{E}_L, \mathbf{E}_T \rangle_{L^2} = 0,$$
with $\phi$ periodic in $(x,y)$ and $\phi|_{z=\pm Z_0} = 0$. The divergence-free displacement law $\nabla\cdot(\varepsilon\mathbf{E}) = 0$ imposes the exact interface-charge equation:
$$-\nabla\cdot(\varepsilon\nabla\phi) = \nabla\cdot(\varepsilon\mathbf{E}_T) = (\nabla\varepsilon)\cdot\mathbf{E}_T = \sum_{\partial G} (\varepsilon_2 - \varepsilon_1)\,(\hat{\mathbf{n}}\cdot\mathbf{E}_T)\,\delta_{\partial G}.$$
Thus $\mathbf{E}_L \equiv 0$ identically whenever $(\nabla\varepsilon)\cdot\mathbf{E}_T = 0$ (uniform media or pure 2D TE polarization). Conversely, high-contrast grain–air interfaces $\partial G$ directly generate the longitudinal near field $\mathbf{E}_L$ through the surface-charge density $\sigma_s \propto (n^2 - 1)(\hat{\mathbf{n}}\cdot\mathbf{E}_T)$.

### 1.2 Exact Pythagorean Identity and Frequency-Stiffening Theorem

Multiplying $\nabla\cdot(\varepsilon\mathbf{E}) = 0$ by $\phi^*$ and integrating by parts (the boundary term $\int_{\partial\Omega}\phi^*(\varepsilon\mathbf{E}\cdot\hat{\mathbf{n}})\,dA = 0$ vanishes by $XY$-periodicity and $\phi|_{z=\pm Z_0} = 0$) gives exact $\varepsilon$-orthogonality:
$$\langle \mathbf{E}_L, \varepsilon\mathbf{E} \rangle_{L^2} = -\int_\Omega \nabla\phi^*\cdot(\varepsilon\mathbf{E})\,dV = \int_\Omega \phi^*\nabla\cdot(\varepsilon\mathbf{E})\,dV = 0.$$
Substituting $\mathbf{E} = \mathbf{E}_T + \mathbf{E}_L$ immediately yields two exact identities:
$$\langle \mathbf{E}_L, \varepsilon\mathbf{E}_L \rangle = -\langle \mathbf{E}_L, \varepsilon\mathbf{E}_T \rangle, \qquad \langle \mathbf{E}_T, \varepsilon\mathbf{E}_T \rangle = \langle \mathbf{E}, \varepsilon\mathbf{E} \rangle + \langle \mathbf{E}_L, \varepsilon\mathbf{E}_L \rangle.$$

Define the three dimensionless longitudinal near-field metrics:
$$f_L \equiv \frac{\|\mathbf{E}_L\|_{L^2}^2}{\|\mathbf{E}_L\|_{L^2}^2 + \|\mathbf{E}_T\|_{L^2}^2}, \qquad f_L^{(\varepsilon)} \equiv \frac{\langle \mathbf{E}_L, \varepsilon\mathbf{E}_L \rangle}{\langle \mathbf{E}, \varepsilon\mathbf{E} \rangle}, \qquad \tilde{f}_L^{(\varepsilon)} \equiv \frac{\langle \mathbf{E}_L, \varepsilon\mathbf{E}_L \rangle}{\langle \mathbf{E}_T, \varepsilon\mathbf{E}_T \rangle} = \frac{f_L^{(\varepsilon)}}{1 + f_L^{(\varepsilon)}}.$$

Because $\nabla\times\mathbf{E}_L = 0$ identically, for any real-frequency eigenmode (or energy-normalized Rayleigh quotient) the curl energy depends solely on $\mathbf{E}_T$:
$$\frac{\omega^2}{c^2} = \frac{\|\nabla\times\mathbf{E}_T\|_{L^2}^2}{\langle \mathbf{E}, \varepsilon\mathbf{E} \rangle} = \frac{\|\nabla\times\mathbf{E}_T\|_{L^2}^2}{\langle \mathbf{E}_T, \varepsilon\mathbf{E}_T \rangle}\left(1 + f_L^{(\varepsilon)}\right) = \frac{\omega_T^2}{c^2}\left(1 + f_L^{(\varepsilon)}\right).$$
Hence every nonzero longitudinal surface charge strictly stiffens (blue-shifts) the Maxwell eigenvalue relative to its divergence-free projection $\mathbf{E}_T$ by the exact factor $1 + f_L^{(\varepsilon)}$ (equivalently reducing the effective permittivity seen by $\mathbf{E}_T$ via the Schur complement $\varepsilon_{\mathrm{eff}}^T = \varepsilon - \varepsilon\nabla(\nabla\cdot\varepsilon\nabla)^{-1}\nabla\cdot\varepsilon$).

### 1.3 Sharp Contrast Bounds (Geometry-Independent and Attained by Narrow Air Slots)

**Theorem 1.** For every piecewise-constant $\varepsilon(\mathbf{r})\in\{1, n^2\}$ ($n>1$) and every $\mathbf{E}\in L^2(\Omega;\mathbb{C}^3)$ satisfying $\nabla\cdot(\varepsilon\mathbf{E}) = 0$ with vanishing boundary trace $\int_{\partial\Omega}\phi^*(\varepsilon\mathbf{E}\cdot\hat{\mathbf{n}})\,dA = 0$:
$$f_L \le \left(\frac{n^2 - 1}{n^2 + 1}\right)^2, \qquad \tilde{f}_L^{(\varepsilon)} \le \left(\frac{n^2 - 1}{n^2 + 1}\right)^2, \qquad f_L^{(\varepsilon)} \le \frac{(n^2 - 1)^2}{4n^2}, \qquad \frac{\omega_T^2}{\omega^2} \ge \frac{4n^2}{(n^2 + 1)^2}.$$
At $n = 3$ ($\varepsilon_2 = 9$):
$$f_L \le \frac{16}{25} = 0.6400, \qquad \tilde{f}_L^{(\varepsilon)} \le \frac{16}{25} = 0.6400, \qquad f_L^{(\varepsilon)} \le \frac{16}{9} \approx 1.7778, \qquad \frac{\omega_T^2}{\omega^2} \ge \frac{9}{25} = 0.3600.$$

*Proof.*
1. **Weighted bound ($\tilde{f}_L^{(\varepsilon)}$ and $f_L^{(\varepsilon)}$):** Since $\langle \mathbf{E}_L, \mathbf{E}_T \rangle = 0$, for any real constant $m$, $\langle \mathbf{E}_L, \varepsilon\mathbf{E}_L \rangle = -\langle \mathbf{E}_L, (\varepsilon - m)\mathbf{E}_T \rangle = -\langle \sqrt{\varepsilon}\mathbf{E}_L, \frac{\varepsilon - m}{\varepsilon}\sqrt{\varepsilon}\mathbf{E}_T \rangle$. Choosing the harmonic mean $m = \frac{2n^2}{n^2+1}$ ($= 1.80$ at $n=3$) equalizes $\left|\frac{1 - m}{1}\right| = \left|\frac{n^2 - m}{n^2}\right| = \frac{n^2 - 1}{n^2 + 1}$ ($= 4/5$). Cauchy–Schwarz yields $\tilde{f}_L^{(\varepsilon)} \le \left(\frac{n^2-1}{n^2+1}\right)^2$, and $f_L^{(\varepsilon)} = \tilde{f}_L^{(\varepsilon)} / (1 - \tilde{f}_L^{(\varepsilon)}) \le \frac{(n^2-1)^2}{4n^2}$.
2. **Bare $L^2$ bound ($f_L$):** Write $a = \int_{\varepsilon=1}|\mathbf{E}_L|^2$, $b = \int_{\varepsilon=n^2}|\mathbf{E}_L|^2$, $c = \int_{\varepsilon=1}|\mathbf{E}_T|^2$, $d = \int_{\varepsilon=n^2}|\mathbf{E}_T|^2$, and $I = \int_{\varepsilon=1}\mathbf{E}_L\cdot\mathbf{E}_T = -\int_{\varepsilon=n^2}\mathbf{E}_L\cdot\mathbf{E}_T$. Then $a + n^2 b = -(n^2 - 1)I$ and $|I|^2 \le \min(ac, bd)$. Setting $\beta = a/(a+b)\in[0,1]$, $\alpha = c/(c+d)\in[0,1]$, and $R = (a+b)/(c+d)$ gives
   $$R\,[\beta + n^2(1-\beta)]^2 \le (n^2 - 1)^2 \min\!\big(\beta\alpha, (1-\beta)(1-\alpha)\big) \le (n^2 - 1)^2 \beta(1-\beta),$$
   since $\max_{\alpha\in[0,1]}\min(\beta\alpha, (1-\beta)(1-\alpha))$ occurs at $\alpha = 1-\beta$. Setting $u = \beta / [n^2(1-\beta)] > 0$ gives $\frac{\beta(1-\beta)}{[\beta + n^2(1-\beta)]^2} = \frac{u}{n^2(1+u)^2} \le \frac{1}{4n^2}$, uniquely attained at $\beta^* = \frac{n^2}{n^2+1}$ ($= 0.90$ at $n=3$). Thus $R \le \frac{(n^2-1)^2}{4n^2}$ and $f_L = \frac{R}{1+R} \le \left(\frac{n^2-1}{n^2+1}\right)^2$.
3. **Sharpness (1D planar air-gap laminate):** Take $\mathbf{E} = E_z(z)\hat{\mathbf{z}}$ with $D_z = \varepsilon E_z = 1$, dielectric fraction $\rho$, and air fraction $1-\rho$. Then $E_T = (1-\rho) + \rho/n^2$, $f_L^{(\varepsilon)} = \frac{\rho(1-\rho)(n^2-1)^2}{n^2}$ (hitting $16/9$ at $\rho = 1/2$, and $1.752178$ at $\rho = 0.44$ — $98.6\%$ of the global maximum!), and $\langle\varepsilon\rangle\langle\varepsilon^{-1}\rangle = 1 + f_L^{(\varepsilon)}$ (exactly matching the TE/TM laminate index splitting $n_{\mathrm{TE}} = \sqrt{4.52} = 2.12603$ vs. $n_{\mathrm{TM}} = 1.28154$ at $\rho=0.44, n=3$). For bare $f_L$, the laminate achieves
   $$f_L^{\mathrm{lam}}(\rho, n) = \frac{\rho(1-\rho)(n^2-1)^2}{[n^2(1-\rho)+\rho]^2 + \rho(1-\rho)(n^2-1)^2},$$
   which equals $0.344314$ at $\rho=0.44, n=3$ and attains the exact upper bound $0.6400$ at **$\rho^* = \frac{n^2}{n^2+1} = 0.90$** — i.e., **high-index dielectric separated by thin ($10\%$) air slots**!

Verified symbolically in SymPy and to 80 decimal digits in `python-flint` Arb (`data/analytic_results.json`, `CHECK_THEOREM1=PASS`). Because sub-cell directional effective permittivities satisfy $\varepsilon_e \in [1, n^2]$, the exact same upper bound $0.6400$ holds strictly on every Yee FDTD mesh in Section 4.

---

## 2. Single-Sphere Mie Poles ($n=3$), Two-Sphere Gap Enhancement, Spheroid Depolarization, and Shape Perturbation (Theorem 2)

### 2.1 Exact $n = 3.0$ Mie Complex QNM Poles (80-dps Arb)

Exact roots of the outgoing Mie denominators $D_l^a(kr) = n\,\psi_l(nkr)\xi_l'(kr) - \xi_l(kr)\psi_l'(nkr) = 0$ (electric multipoles $a_l$) and $D_l^b(kr) = \psi_l(nkr)\xi_l'(kr) - n\,\xi_l(kr)\psi_l'(nkr) = 0$ (magnetic multipoles $b_l$) at $n = 3.0$ (residuals $< 10^{-60}$, lossless optical-theorem unitarity $|Q_{\mathrm{ext}} - Q_{\mathrm{sca}}| < 10^{-70}$):

| Mode | Multipole | $\mathrm{Re}(kr_p)$ | $\mathrm{Im}(kr_p)$ | $Q = -\mathrm{Re}/(2\,\mathrm{Im})$ |
|---|---|---|---|---|
| `MD_b1` | Magnetic dipole ($b_1$) | `0.987118` | `-0.060579` | `8.1474` |
| `ED_a1` | Electric dipole ($a_1$) | `1.441744` | `-0.179469` | `4.0167` |
| `MQ_b2` | Magnetic quadrupole ($b_2$) | `1.434214` | `-0.027170` | `26.3933` |
| `EQ_a2` | Electric quadrupole ($a_2$) | `1.760843` | `-0.075907` | `11.5987` |
| `MO_b3` | Magnetic octupole ($b_3$) | `1.865416` | `-0.010606` | `87.9415` |

The late-time localized spectral window reported in arXiv:2605.25098, $kr \in [0.62, 0.78]$, lies strictly **below** the isolated sphere `MD_b1` pole (`0.9871`). Thus localized modes in that window require cooperative redshift via effective-medium loading, narrow-gap bonding hybridization, and/or non-spherical grain geometry.

### 2.2 Converged Two-Sphere Axial Gap Amplification ($n = 3.0$, $L = 64$ Multipole Series)

For two identical dielectric spheres of radius $r=1$ and $\varepsilon = 9$ separated by center distance $R = 2 + h/r$ in an axial quasistatic field $\mathbf{E}_0 = E_0\hat{\mathbf{z}}$ (symmetric bonding mode, $q_l^{(2)} = (-1)^{l+1} q_l^{(1)}$), exact multipole matching yields the linear system
$$\frac{q_l}{\alpha_l} - \sum_{k=1}^{L}\binom{l+k}{l}\frac{q_k}{R^{l+k+1}} = \delta_{l,1}\,E_0, \qquad \alpha_l = \frac{l(\varepsilon - 1)}{l(\varepsilon + 1) + 1} r^{2l+1}.$$
At convergence ($L = 64$, verified against $L = 12, 24, 48$ in `data/zenodo_audit.json`):

| Gap $h/r$ | $\alpha_{\parallel,\mathrm{eff}} / \alpha_1$ | $\alpha_{\perp,\mathrm{dip}} / \alpha_1$ | $E_{\mathrm{gap,mid}}/E_0$ | $I_{\mathrm{gap,mid}}/I_0$ | $I_{\mathrm{gap,mid}} / n^4$ ($n^4=81$) |
|---|---|---|---|---|---|
| `2.00` | `1.02335` | `0.98859` | `1.37533` | `1.892` | `0.023` |
| `1.00` | `1.05802` | `0.97321` | `1.95456` | `3.820` | `0.047` |
| `0.50` | `1.10866` | `0.95547` | `2.92205` | `8.538` | `0.105` |
| `0.20` | `1.18212` | `0.93700` | `4.94902` | `24.493` | `0.302` |
| `0.10` | `1.22999` | `0.92865` | `7.19681` | `51.794` | `0.639` |
| `0.05` | `1.26615` | `0.92389` | `10.11026` | `102.217` | `1.262` |
| `0.02` | `1.29650` | `0.92081` | `14.75214` | `217.626` | `2.687` |
| `0.01` | `1.30940` | `0.91974` | `18.42269` | `339.395` | `4.190` |

Closing the gap from $h/r = 2.0$ to $0.01$ amplifies midpoint gap intensity **179×**, reaching $I_{\mathrm{gap}}/I_0 = 339.4$ (**$4.19\times$ above** the planar continuity ceiling $n^4 = 81$!) while enhancing axial polarizability by $+30.9\%$ (redshifting the longitudinal bonding resonance) and suppressing the transverse dipole polarizability by $-8.0\%$. This directly explains why *non-overlapping* grains with narrow gaps qualitatively alter longitudinal near-field coupling compared to overlapping/fused spheres (`overlap_sphere`) or widely separated spheres (`hard_sphere_gap`).

### 2.3 Spheroid Depolarization Anisotropy and Cross-Polarization Mixing

For a randomly oriented prolate spheroid of aspect ratio $u = a/b > 1$ (eccentricity $e = \sqrt{1 - u^{-2}}$, $L_\parallel = \frac{1-e^2}{e^3}(\operatorname{atanh}e - e)$, $L_\perp = \frac{1-L_\parallel}{2}$, $L_\parallel + 2L_\perp = 1$), exact Haar-$SO(3)$ integration (verified symbolically in SymPy) gives polarized and depolarized scattering weights
$$\langle|\alpha_{xx}|^2\rangle = \bar{\alpha}^2 + \frac{4}{45}(\alpha_\parallel - \alpha_\perp)^2, \qquad \langle|\alpha_{yx}|^2\rangle = \frac{1}{15}(\alpha_\parallel - \alpha_\perp)^2, \qquad \rho_{VH} = \frac{3(\alpha_\parallel - \alpha_\perp)^2}{45\bar{\alpha}^2 + 4(\alpha_\parallel - \alpha_\perp)^2} \in \left[0, \tfrac{1}{3}\right].$$
At $n = 3$ ($\varepsilon = 9$), spheres ($u = 1$) have $\rho_{VH} \equiv 0$, whereas prolate $2:1:1$ spheroids have $\alpha_\parallel / \alpha_\perp = 1.8027$, single-scattering depolarization $\rho_{VH} = 0.02581$, and a **$+26.9\%$** orientation-averaged total scattering enhancement over equal-volume spheres (rising to $+71.2\%$ at $u=3$ and $+153.4\%$ at $u=5$, $\rho_{VH} = 0.0983$).

By the Hadamard / Johnson boundary-perturbation theorem for a normal surface displacement $\delta h$ of a lossless grain boundary $\partial G$,
$$\frac{\delta\omega}{\omega} = -\frac{1}{2}\frac{\int_{\partial G}\!\left[(\varepsilon_2 - \varepsilon_1)|\mathbf{E}_\parallel|^2 - (\varepsilon_2^{-1} - \varepsilon_1^{-1})|\mathbf{D}_\perp|^2\right]\delta h\,dA}{\int_\Omega \varepsilon|\mathbf{E}|^2\,dV},$$
the tangential (transverse-dominated) and normal (longitudinal/gap-dominated) terms enter with **opposite signs**, broadening the local resonant frequency distribution across irregular shapes and tortuous interfaces.

---

## 3. Exact Percus–Yevick Short-Range Order Crossover and Extrapolation-Length Audit (Theorem 3)

### 3.1 Exact Wertheim–Ashcroft–Lekner $S_{\mathrm{PY}}(q;\eta)$ Sign Crossover

For hard spheres of diameter $d = 2r$ at packing fraction $\eta$, the exact Percus–Yevick structure factor $S_{\mathrm{PY}}(qd;\eta) = [1 - n_d c_{\mathrm{PY}}(qd;\eta)]^{-1}$ (evaluated to 80 dps in Arb) gives:
- At $\eta = 0.44$: $S_{\mathrm{PY}}(0;0.44) = \frac{(1-\eta)^4}{(1+2\eta)^2} = 0.027825$ (**$35.94\times$ suppression** relative to Poisson $S=1$), with first peak $S_{\max} = 2.4043$ at $q_{\max} d = 6.7785$.
- At $\eta_{\mathrm{gap}} = 0.44 \times 1.08^3 = 0.55409$ (modeling an excluded gap $\delta_{\min} = 0.16\,r$): $S_{\mathrm{PY}}(0) = 0.008896$ (**$112.4\times$ suppression**), with $S_{\max} = 4.5669$ at $q_{\max} d = 7.2305$.

Weighting the exact $n=3$ Mie differential cross-section $|S_1(\theta)|^2 + |S_2(\theta)|^2$ by $S_{\mathrm{PY}}(4 n_{\mathrm{eff}} kr \sin(\theta/2); \eta)(1-\cos\theta)\sin\theta$ via 64-point Gauss–Legendre quadrature yields the correlated transport mean-free-path ratio $l^*_{\mathrm{PY}} / l^*_{\mathrm{Poisson}}$ (at $n_{\mathrm{eff}} = 1.87$):

| $kr$ | $2k_{\mathrm{eff}} d$ | $l^*_{\mathrm{PY}(0.44)} / l^*_{\mathrm{Poisson}}$ | $l^*_{\mathrm{PY}(0.554)} / l^*_{\mathrm{Poisson}}$ | Effect of SRO on transport |
|---|---|---|---|---|
| `0.62` | `4.638` | `10.101` | `35.212` | Strongly suppresses scattering (hinders localization) |
| `0.70` | `5.236` | `6.738` | `24.508` | Strongly suppresses scattering |
| `0.78` | `5.834` | `4.351` | `16.470` | Moderately suppresses scattering |
| `1.00` | `7.480` | `0.965` | `0.874` | **Sign reversal:** enhances backscattering (favors localization) |
| `1.20` | `8.976` | `0.976` | `0.877` | Enhances backscattering |

**Physical implication for PC-1964:** Hard-core short-range order is **not** uniformly localizing or delocalizing; it exhibits a sharp crossover around $2k_{\mathrm{eff}}d \approx q_{\max}d \approx 6.78$ ($kr \approx 0.91$ at $n_{\mathrm{eff}} = 1.87$, just below `MD_b1`). In the $kr\in[0.62, 0.78]$ window, single-scattering $S(q)$ theory *penalizes* ordered/gapped packings by $4.4\text{--}35.2\times$, so any confinement there must stem from **dependent near-field, gap, and irregular-grain effects** beyond independent-scatterer $f(\theta)S(q)$ transport (and/or slab boundary reflections). Conversely, near and above the `MD_b1` resonance ($kr \gtrsim 1.0$), the first $S(q)$ peak actively *shortens* $l^*$.

### 3.2 Exact Zhu–Pine–Weitz Fresnel Extrapolation-Length Audit

For a slab of effective refractive index $n_{\mathrm{eff}} > 1$ bounded by vacuum ($n_0 = 1$), exact unpolarized internal Fresnel reflection (including total internal reflection for $\mu < \mu_c = \sqrt{1 - n_{\mathrm{eff}}^{-2}}$) defines $C_1 = 2\int_0^1 \mu R(\mu)\,d\mu$, $C_2 = 3\int_0^1 \mu^2 R(\mu)\,d\mu$, $R_{\mathrm{eff}} = \frac{C_2 + C_1}{2 + C_2 - C_1}$, and extrapolation length $\frac{z_e}{l^*} = \frac{2}{3}\frac{1+C_2}{1-C_1}$. Evaluated to 80 dps via split 128-point Gauss–Legendre quadrature:

| $n_{\mathrm{eff}}$ | Model | $R_{\mathrm{eff}}$ | $z_e/l^*$ | $kl^*_{\mathrm{true}}$ ($kL=16, kl^*_{\mathrm{unc}}=1.21$) | $kl^*_{\mathrm{true}}$ ($kL=100.5$) |
|---|---|---|---|---|---|
| `1.0000` | Index-matched | `0.00000` | `0.66667` | `1.5406` (+27.3%) | `1.2505` (+3.3%) |
| `1.5530` | Maxwell–Garnett | `0.59119` (at 1.5363) | `2.5948` | No real root | `1.3899` |
| `1.7862` | Bruggeman | `0.68398` (at 1.7146) | `3.5525` | No real root | `1.4755` |
| `1.8700` | Grynko & Förstner (2026) | `0.74270` | `4.5154` | **No real root** ($\Delta = -1.732$) | `1.5771` (+30.3%) |
| `2.1260` | Vol-avg $\sqrt{4.52}$ | `0.81065` | `6.3751` | **No real root** | `1.8410` (+52.1%) |

Because the self-consistent relation $kl^*_{\mathrm{unc}} = kl^*_{\mathrm{true}}\big(1 + \frac{2(z_e/l^*)kl^*_{\mathrm{true}}}{kL}\big)^{-2}$ has discriminant $1 - 8(z_e/l^*)kl^*_{\mathrm{unc}}/kL \ge 0$, omitting $2z_e$ imposes a hard ceiling $kl^*_{\mathrm{unc}} \le kL/(8 z_e/l^*)$. At $n_{\mathrm{eff}}=1.87$ and $kL=16$, that ceiling is **$0.4429 < 1.21$**, proving no real self-consistent $kl^*_{\mathrm{true}}$ exists unless $kL$ is substantially larger than $16$ (or $v_E \ll c/n_{\mathrm{eff}}$).

---

## 4. Controlled 71-Run Full-Vector 3D Maxwell FDTD Benchmark (`geom_maxwell3d.cpp`, Revision v3)

### 4.1 Numerical Formulation, Physical-Unit Geometry Fix, Signed Flux Normalization, and Verification

`geom_maxwell3d.cpp` solves the full-vector 3D Maxwell equations on a periodic-in-$XY$, open-in-$Z$ Yee grid with:
- Exact matched parameters: $c = \varepsilon_0 = \mu_0 = 1$, $n = 3.0$ ($\varepsilon_2 = 9.0$), target bulk filling fraction $\rho = 0.440$ (realized $\rho_{\mathrm{box}} \in [0.4390, 0.4404]$ across all 63 primary runs; total-equivalent slab fill $\rho_{\mathrm{tot,eq}} \in [0.4398, 0.4470]$), volume-equivalent grain radius $r_{\mathrm{eq}} = 1.0$ ($v_p = 4\pi/3$), transverse size $L_x = L_y = 64/6 = 128/12 = 10.667\,r_{\mathrm{eq}}$, slab thicknesses $L_z \in \{9, 12, 15\}\,r_{\mathrm{eq}}$ (plus $L_z = 6$ mesh-convergence pairs), broadband $E_x$-polarized pulse centered at $kr = 1.00$ ($\sigma_k r = 0.28$).
- **Physical-unit slab geometry (revision-1 fix):** Previous revision v2 filled grains up to `14` cells beyond each nominal face (`2.33 r_eq` at $\Delta x = 1/6$ vs. `1.17 r_eq` at $\Delta x = 1/12$), causing the two meshes to simulate different samples and allowing dielectric lobes to intersect `k_mon_t` and `k_src`. Revision v3 retains **whole grains** strictly by physical center coordinate $z_c \in [0, L_z)$ (completely independent of $\Delta x$, verified by exact 64-bit FNV-1a `grain_list_hash` equality across meshes), removes all cell-based and hardcoded $z$-cutoffs in `fill_permittivity_yee`, fixes the bucket-lookup stencil margin (`1.6 dx`), places all buffers strictly in physical units ($L_{\mathrm{air}} = 5.5\,r_{\mathrm{eq}}$, reflection monitor $z_R = -4.5\,r_{\mathrm{eq}}$, TFSF source $z_{\mathrm{src}} = -3.5\,r_{\mathrm{eq}}$, transmission monitor $z_T = L_z + 3.5\,r_{\mathrm{eq}}$, Helmholtz–Hodge subdomain $[z_{\mathrm{slab},0}-2.5,\,z_{\mathrm{slab},1}+2.5]\,r_{\mathrm{eq}}$), sizes the 1D auxiliary TFSF grid dynamically from $t_{\mathrm{clear}}/\Delta t$, and hard-asserts **zero dielectric cells** on `k_mon_r - 1..k_mon_r`, `k_src - 1..k_src + 1`, and `k_mon_t - 1..k_mon_t` (`0` violations across all 71 runs; realized minimum dielectric-to-plane clearance `2.000 r_eq` at source and transmission monitor, `3.000 r_eq` at reflection monitor).
- **Signed, incident-normalized Poynting flux & energy conservation (revision-1 fix):** Revision v2 accumulated unnormalized $\max(0, S_z)$ rectified flux and gated reflection by $t > t_0 + 2\sigma_t$. Revision v3 computes **time- and space-centered signed Yee Poynting flux** over the full run with zero clipping ($T_{\mathrm{flux}} = F_T / F_{\mathrm{inc}}$, $R_{\mathrm{flux}} = F_R / F_{\mathrm{inc}}$), normalized directly by the forward incident flux $F_{\mathrm{inc}}$ of the matched 1D auxiliary wave (`3.173705` for $n_{\mathrm{bg}} = 1$, `30.897563` for $n_{\mathrm{bg}} = 2.126$), and explicitly measures the remaining electromagnetic energy fraction $U_{\mathrm{rem}}/F_{\mathrm{inc}}$ inside $[k_{\mathrm{mon},r}, k_{\mathrm{mon},t}]$ at $t_{\max}$.
- **Directional Farjadpour sub-cell permittivity averaging** ($4\times 4\times 4$ subgrid per Yee edge; harmonic along edge axis, arithmetic transverse), preserving $\varepsilon_e \in [1, 9]$ strictly.
- **Strictly passive impedance-matched exponential-integrator absorbing sponge** ($n_{\mathrm{pml}} = 32$, $m = 3.5$, $\sigma_{\max} = 4.5\times 0.6/(\Delta x / n_{\mathrm{bg}})$, replacing the initially unstable zero-CFS CPML that grew at $kr \in [0.532, 0.574] < 2\pi/L_x = 0.5890$).
- **Self-test & lossless control checks (compute node):**
  - Vacuum ($\Delta x = 1/6, n_{\mathrm{bg}} = 1$): $T_{\mathrm{flux}} = 1.000000000000$, $R_{\mathrm{flux}} = 1.30\times 10^{-14}$, $U_{\mathrm{rem}}/F_{\mathrm{inc}} = 1.02\times 10^{-13}$, energy error `+4.26e-14`, TFSF leak `1.68e-14`, sponge reflection `1.53e-13`.
  - Uniform index-matched ($n_{\mathrm{bg}} = 2.126$, $\varepsilon_{\mathrm{bg}} = 4.52$): $T_{\mathrm{flux}} = 0.999999999999$, $R_{\mathrm{flux}} = 1.66\times 10^{-13}$, energy error `+2.40e-14`.
  - Vacuum ($\Delta x = 1/12, n_{\mathrm{bg}} = 1$): $T_{\mathrm{flux}} = 1.000000000000$, $R_{\mathrm{flux}} = 7.47\times 10^{-15}$, energy error `-1.92e-14`, TFSF leak `7.77e-15`, sponge reflection `7.12e-14`.
  - Lossless 1D planar laminate ($L_z = 6, \Delta x = 1/6, \rho = 0.44$): $T_{\mathrm{flux}} = 0.468527$, $R_{\mathrm{flux}} = 0.531473$, $T + R = 0.9999999969$, energy error `-3.13e-9`.
- **Global production audits across all 71 runs (`213` discrete HH decompositions):**
  - **`0 / 213` Theorem 1 violations**, `max div_ET_rel = 6.98e-15`, `max orth_LT_rel = 3.58e-15`.
  - **`0` non-overlap violations** across all `62` non-overlapping runs on the 162-point Fibonacci verification sphere (down from `18` grazing pairs in v2 and `8,728` in v1 after extending polish iterations from `160` to `600`).
  - **`0` dielectric cells** on source or monitor planes; `T + R` $\in [0.99591, 0.99999]$, `max U_rem = 4.08e-3`, **`max |T + R + U_rem - 1| = 1.31e-5`**.

### 4.2 Controlled 7-Ensemble Results (Pooled $L_z \in \{9, 12, 15\}$, 9 Realizations Each = 63 Primary Runs)

All entries report pooled `mean ± SE` across 9 realizations ($L_z \in \{9, 12, 15\}$, seeds `101, 202, 303`; `grf_irregular` mean $\Psi = 0.8274$ vs. `Fig1.ply`'s `0.8222`).

| Family | $\Psi$ | $\langle\delta_{\mathrm{nn}}\rangle/r$ | $S(0)$ | $T_{\mathrm{flux}}$ | $R_{\mathrm{flux}}$ | $T+R$ | $d\ln T/dL_z$ | $f_L(0.70)$ | $f_L^{(\varepsilon)}(0.70)$ | $f_L^{\mathrm{diel}}(0.70)$ | `xpol_T` | $\mathrm{IPR}(0.70)$ | `p99/p10` | $\langle g_{\mathrm{full}}\rangle$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `overlap_sphere` | `1.000` | `-0.924` | `1.216` | `0.3914±0.0118` | `0.6081±0.0117` | `0.9995` | `-0.0326±0.0042` | `0.2736±0.0044` | `0.2755±0.0041` | `0.2748±0.0052` | `0.4747±0.0047` | `3.40±0.12` | `4.61±0.06` | `0.67±0.16` |
| `hard_sphere_touch` | `1.000` | `+0.033` | `0.111` | `0.4587±0.0104` | `0.5403±0.0101` | `0.9990` | `-0.0229±0.0048` | `0.3512±0.0031` | `0.4461±0.0060` | `0.5321±0.0131` | `0.3662±0.0074` | `4.97±0.16` | `6.15±0.05` | `0.77±0.08` |
| `hard_sphere_gap` | `1.000` | `+0.176` | `0.012` | `0.5207±0.0104` | `0.4771±0.0100` | `0.9978` | `-0.0210±0.0036` | `0.3867±0.0040` | `0.5459±0.0031` | `0.7558±0.0095` | `0.2592±0.0078` | `5.10±0.25` | `6.67±0.07` | `1.24±0.33` |
| `ellipsoid_2_1` | `0.929` | `+0.091` | `0.022` | `0.4667±0.0126` | `0.5328±0.0125` | `0.9994` | `-0.0261±0.0058` | `0.3361±0.0026` | `0.4125±0.0080` | `0.4783±0.0168` | `0.4014±0.0083` | `4.24±0.15` | `5.97±0.07` | `0.53±0.08` |
| `grf_irregular` | `0.827` | `+0.108` | `0.027` | `0.4769±0.0091` | `0.5227±0.0090` | `0.9996` | `-0.0200±0.0032` | `0.3134±0.0022` | `0.3606±0.0043` | `0.3914±0.0069` | `0.3925±0.0093` | `4.05±0.11` | `6.65±0.07` | `0.79±0.12` |
| `jittered_sro` | `1.000` | `+0.047` | `0.072` | `0.4786±0.0104` | `0.5195±0.0100` | `0.9981` | `-0.0240±0.0030` | `0.3685±0.0038` | `0.5057±0.0054` | `0.6734±0.0134` | `0.2757±0.0161` | `4.54±0.10` | `6.17±0.06` | `0.72±0.12` |
| `grf_irregular_matched` | `0.827` | `+0.108` | `0.027` | `0.7651±0.0102` | `0.2349±0.0102` | `0.9999` | `-0.0148±0.0017` | `0.0334±0.0002` | `0.0330±0.0002` | `0.0354±0.0003` | `0.1639±0.0082` | `1.89±0.03` | `1.89±0.03` | `0.55±0.12` |

### 4.3 Deep Late-Time Stability ($t_{\max} = 5000$, 60,000 Steps, $L_z = 12$, Seed 101)

| Family | $T_{\mathrm{flux}}$ | $R_{\mathrm{flux}}$ | $T+R$ | $U_{\mathrm{rem}}/F_{\mathrm{inc}}$ | E-bal err | $T_{\mathrm{end}}/T_{\mathrm{peak}}$ | $\beta_D^{\mathrm{late}}$ | $f_L(0.70)$ | $\mathrm{IPR}(0.70)$ | $\langle g_{\mathrm{full}}\rangle$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `overlap_sphere` | `0.39418` | `0.60582` | `0.999991` | `8.60e-6` | `-4.38e-8` | `3.60e-6` | `-0.033` | `0.2677` | `3.844` | `0.245` |
| `hard_sphere_touch` | `0.45288` | `0.54705` | `0.999932` | `6.73e-5` | `-4.77e-7` | `3.30e-6` | `+0.541` | `0.3534` | `4.479` | `0.789` |
| `jittered_sro` | `0.48522` | `0.51458` | `0.999796` | `2.05e-4` | `+1.12e-6` | `4.21e-6` | `-0.286` | `0.3826` | `4.212` | `0.510` |
| `grf_irregular` | `0.45221` | `0.54772` | `0.999932` | `6.81e-5` | `+3.39e-7` | `2.66e-6` | `+0.483` | `0.3133` | `3.828` | `0.733` |

All four deep runs conserve energy to `<= 1.12e-6` and decay cleanly by **5.4–5.6 orders of magnitude** with zero numerical growth. Because single-realization late-time exponential tails dominate $d\ln T/dt$ around $T/T_{\mathrm{peak}} \sim 3\times 10^{-6}$, $\beta_D^{\mathrm{late}}$ flips sign between $t_{\max} = 3000$ and $5000$ (e.g., `hard_sphere_touch` `-0.210` pooled vs. `+0.541` deep; `grf_irregular` `-0.302` vs. `+0.483`), confirming it is not a reliable asymptotic ordering diagnostic at this slab size.

### 4.4 Identical-Geometry Mesh Convergence ($L_z = 6$, Seed 101, $\Delta x = 1/6$ vs. $1/12 = 25.1\text{ cells}/\lambda_n$, $t_{\max} = 1250$)

Both meshes share the **bit-for-bit identical grain list** (`grain_list_hash` `faab667d849ee9e1` with `72` grains for `hard_sphere_touch`; `489962b5937c7785` with `74` grains for `grf_irregular`), identical monitor/source physical coordinates, and `0` dielectric cells on all source/monitor planes. Dielectric z-extents relative to `[z_slab0, z_slab1]` match identically to within one coarse cell: `[-0.833, 1.000]` vs. `[-0.833, 0.917]` (`hard_sphere_touch`) and `[-1.167, 1.333]` vs. `[-1.167, 1.333]` (`grf_irregular`).

| Family | $T_{\mathrm{flux}}$ (`1/6 → 1/12`) | Rel. diff | $R_{\mathrm{flux}}$ (`1/6 → 1/12`) | Rel. diff | $f_L(0.70)$ | $f_L^{(\varepsilon)}(0.70)$ | `xpol_T` | $\mathrm{IPR}(0.70)$ | `p99/p10` | $D_{\mathrm{early}}$ | $\langle g_{\mathrm{full}}\rangle$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `hard_sphere_touch` | `0.5291 → 0.5253` | **`0.72%`** | `0.4691 → 0.4731` | **`0.84%`** | `0.3497 → 0.3896` (`+0.0399`) | `0.4564 → 0.5253` (`+0.0689`) | `0.2693 → 0.2601` | `5.13 → 8.09` (`+2.96`) | `6.16 → 8.20` (`+2.03`) | `0.0843 → 0.0680` | `0.344 → 0.472` |
| `grf_irregular` | `0.6057 → 0.6122` | **`1.06%`** | `0.3933 → 0.3870` | **`1.65%`** | `0.3085 → 0.3543` (`+0.0459`) | `0.3830 → 0.4407` (`+0.0578`) | `0.3203 → 0.3188` | `3.76 → 5.46` (`+1.70`) | `6.76 → 9.18` (`+2.42`) | `0.0637 → 0.0697` | `0.299 → 0.864` |

Fixing the sample geometry and signed flux normalization collapses the `grf_irregular` mesh discrepancy in transmission from **`124.3%` (v2) to `1.06%` (v3)** and eliminates the spurious v2 claim of a `3.07×` lower fine-mesh $D_{\mathrm{early}}$ (`0.0697` vs. `0.0680`, ratio `1.024`). Meanwhile, field-localization peak quantities shift systematically upward upon refinement ($f_L$: `+0.040..+0.046`; $f_L^{(\varepsilon)}$: `+0.058..+0.069`; `IPR`: `+1.70..+2.96`; `p99/p10`: `+2.03..+2.42`), and $\langle g_{\mathrm{full}}\rangle$ / $\beta_D^{\mathrm{late}}$ exhibit large mesh sensitivity (`max |Δ| = 0.566` and `1.343`). `verify.py` now enforces `< 3%` convergence on both `T_flux` and `R_flux`.

### 4.5 Uncertainty-Audited Conclusions: Orderings Exceeding Both Seed (`2·SE`) and Mesh Uncertainty

In `data/slurm_3d_benchmarks.json` (`pairwise_uncertainty_audit`), a pairwise difference $|\bar{A} - \bar{B}|$ is classified as **resolved** *only* when it exceeds **both** $2\sqrt{\mathrm{SE}_A^2 + \mathrm{SE}_B^2}$ (seed uncertainty across $n=9$ runs/family) **and** $\max_{\mathrm{HS,GRF}} |X(\Delta x = 1/6) - X(\Delta x = 1/12)|$ (conservative mesh uncertainty).

**Strictly resolved orderings (exceeding both seed and mesh uncertainty):**
1. **Flux transmission $T_{\mathrm{flux}}$** (max mesh `0.0065` / `1.06%`; $R_{\mathrm{flux}}$ is the exact mirror image with max mesh `0.0064` / `1.65%`):
   $$\text{\texttt{overlap\_sphere}}\;(0.3914) < \big\{\text{\texttt{hard\_sphere\_touch}}\;(0.4587),\,\text{\texttt{ellipsoid\_2\_1}}\;(0.4667),\,\text{\texttt{grf\_irregular}}\;(0.4769),\,\text{\texttt{jittered\_sro}}\;(0.4786)\big\} < \text{\texttt{hard\_sphere\_gap}}\;(0.5207) \ll \text{\texttt{grf\_irregular\_matched}}\;(0.7651).$$
   No ordering is resolved among the four bracketed families (`|t| <= 1.36`).
2. **Transmitted cross-polarization `xpol_T`** (max mesh `0.0092` / `3.52%`):
   $$\text{\texttt{grf\_irregular\_matched}}\;(0.1639) < \big\{\text{\texttt{hard\_sphere\_gap}}\;(0.2592),\,\text{\texttt{jittered\_sro}}\;(0.2757)\big\} < \text{\texttt{hard\_sphere\_touch}}\;(0.3662) < \big\{\text{\texttt{grf\_irregular}}\;(0.3925),\,\text{\texttt{ellipsoid\_2\_1}}\;(0.4014)\big\} < \text{\texttt{overlap\_sphere}}\;(0.4747).$$
   Both non-spherical shapes raise depolarization relative to touching hard spheres (`t = +3.17` for `ellipsoid_2_1`, `t = +2.21` for `grf_irregular`), consistent with Theorem 2.3.
3. **Energy-weighted longitudinal fraction $f_L^{(\varepsilon)}(0.70)$** (max mesh `0.0689` / `13.1%`):
   $$\text{\texttt{grf\_irregular\_matched}}\;(0.0330) \ll \text{\texttt{overlap\_sphere}}\;(0.2755) < \text{\texttt{grf\_irregular}}\;(0.3606) < \text{\texttt{hard\_sphere\_touch}}\;(0.4461) < \text{\texttt{hard\_sphere\_gap}}\;(0.5459).$$
   (Every adjacent gap is `0.085–0.242 > 0.0689`, $|t| \ge 11.6$. Both `ellipsoid_2_1` `0.4125` and `jittered_sro` `0.5057` lie within `0.0689` of `hard_sphere_touch`, so no mesh-resolved ordering is claimed for them vs. `hard_sphere_touch`.) Similarly, on $f_L^{\mathrm{diel}}(0.70)$ (max mesh `0.1235`), `grf_irregular_matched` (`0.0354`) $\ll$ `overlap_sphere` (`0.2748`) $<$ `hard_sphere_touch` (`0.5321`) $<$ `{jittered_sro (0.6734), hard_sphere_gap (0.7558)}`, and `grf_irregular` (`0.3914`) $<$ `hard_sphere_touch`. On bare $f_L(0.70)$ (max mesh `0.0459`), only `grf_irregular_matched` (`0.0334`) $\ll$ `overlap_sphere` (`0.2736`) $<$ `hard_sphere_touch` (`0.3512`) is resolved.
4. **Dominant boundary-condition effect (`grf_irregular` vs. `grf_irregular_matched`, $n_B: 1.0 \to 2.126$):** Vacuum boundaries sharply amplify every resolved near-field and transport contrast: $T_{\mathrm{flux}}$ `-37.7%` (`0.4769` vs. `0.7651`, `t = -21.1`), $R_{\mathrm{flux}}$ `2.23×` (`0.5227` vs. `0.2349`, `t = +21.2`), $f_L(0.70)$ **`9.38×`** (`0.3134` vs. `0.0334`), $f_L^{(\varepsilon)}(0.70)$ **`10.9×`** (`0.3606` vs. `0.0330`), $f_L^{\mathrm{diel}}(0.70)$ **`11.1×`** (`0.3914` vs. `0.0354`), `xpol_T` **`2.40×`** (`0.3925` vs. `0.1639`), `p99/p10` **`3.52×`** (`6.65` vs. `1.89`, `t = +66.1`, `> 2.42` mesh), `D_early` **`2.12×` slower** (`0.0779` vs. `0.1653`, `t = -3.61`), and `T_tail_end_over_peak` **`46.1×` higher** (`2.69e-5` vs. `5.83e-7`).
5. **Early diffusion `D_early`** (max mesh `0.0163`): `overlap_sphere` (`0.0440`) and `hard_sphere_gap` (`0.0500`) $<$ `hard_sphere_touch` (`0.0907`) $\ll$ `grf_irregular_matched` (`0.1653`), with no resolved difference between `hard_sphere_touch` and either non-spherical family (`ellipsoid_2_1` `0.0512`, `grf_irregular` `0.0779`) or `jittered_sro` (`0.1118`).

**Explicitly unresolved metrics (no ordering claimed across morphological families):**
- **Size attenuation $d\ln T_{\mathrm{flux}}/dL_z$:** all 7 families are negative (`-0.0148` to `-0.0326`), but zero pairwise differences exceed $2\cdot\mathrm{SE}_{\mathrm{diff}}$ (and mesh uncertainty on the slope is unmeasured because mesh pairs are at $L_z = 6$ only). Revision v2's positive `ellipsoid_2_1` slope (`+0.0108`) and "steepest" `jittered_sro` slope (`-0.0407`) were artifacts of the old geometry/flux bugs.
- **Spectral isolation $\langle g_{\mathrm{full}}\rangle$, spacing ratio $\langle\tilde{r}_{\mathrm{full}}\rangle$, `D_late`, `beta_D_late`, `m070_ipr`, and `p99/p10` (among vacuum-background families):** all fail the combined `> 2*SE` and `> max_mesh_abs_diff` criterion (`m070_ipr` and `p99/p10` exceed `2*SE` for several contrasts, e.g., `overlap_sphere` vs. `hard_sphere_touch`, but fall below the conservative `max_mesh_abs_diff` of `2.96` and `2.42` because mesh refinement raises peak contrast uniformly on both tested families). Consequently, these 71 finite-slab runs establish **no resolved localization advantage** of irregular GRF shapes, prolate spheroids, or jittered SRO over touching hard spheres in $T_{\mathrm{flux}}$, $R_{\mathrm{flux}}$, $d\ln T/dL_z$, $D_{\mathrm{early}}$, $D_{\mathrm{late}}$, $\beta_D^{\mathrm{late}}$, or $\langle g_{\mathrm{full}}\rangle$.

---

## 5. Verbatim Primary-Source & CC-BY-4.0 Zenodo (`10.5281/zenodo.20937859`) Audit

Primary OA arXiv `.tex` sources inspected (in scratch, deleted before commit; zero third-party source or raw data redistributed):

1. **Grynko & Förstner (2026), arXiv:2605.25098** (`main_prl_with_supplement.tex`) + **Zenodo `10.5281/zenodo.20937859`** (CC-BY-4.0):
   - **Conflicting framing vs. Yamilov et al. (2023):** Four parameters change simultaneously between arXiv:2605.25098 and arXiv:2203.02842: (i) irregular GRF grains vs. spheres, (ii) non-overlapping `Bullet`-settled packings vs. freely overlapping Poisson spheres, (iii) hard-core excluded-volume SRO vs. $S(q)=1$, and (iv) vacuum-bounded slab ($n_B = 1$, $R_{\mathrm{eff}} = 0.743$ at $n_{\mathrm{eff}}=1.87$) with narrow aspect ratio $X_d/X_L = 18/16 = 1.125$ (`0.845` at $X_L=21.3$) vs. index-matched background $n_B = n_{\mathrm{eff}}$ (`loc3d_Nature_Physics.tex` L78, L235: *"we surround it by a uniform medium with the refractive index equal to the effective index of the slab"*) and wide aspect $L_x/L = 3.0$.
   - **Direct `Fig1.ply` 9,000-grain mesh audit** (`416,027` vertices, `796,054` faces, exactly `9,000` connected components, `27–62` verts/grain):
     - Mean circumscribing radius $r_{\mathrm{circ}} = 2.1362 \pm 0.0677$ (CV `3.17%`), mean equivalent radius $r_{\mathrm{eq}} = 1.2354 \pm 0.1658$ (CV **`13.42%`** polydispersity!).
     - Mean $r_{\mathrm{eq}} / r_{\mathrm{circ}} = 0.5794 \pm 0.0822$ ($V_{\mathrm{grain}}/V_{\mathrm{circ}} = 0.2059$).
     - Mean sphericity **$\Psi = 0.8222 \pm 0.0755$** (min `0.6852`, max `0.9156`), dimensionless surface-to-volume ratio $S_V r_{\mathrm{eq}} = 3.4823$ (`+16.1%` over sphere `3.000`).
     - Bounding-box aspect `span_x / span_y = 1.0377` (vs. paper `18/16 = 1.1250`), `span_x / r_circ = 27.876`, `span_x / r_eq = 48.201`, interior core fill `0.3842` (coarse decimated preview mesh), first $g(r)$ peak `1.599` at `r = 3.10` (`1.255 * 2 r_eq`, `0.726 * 2 r_circ`), low-$q$ $S(q)$ mean `0.05211` (**`19.2×`** suppression below Poisson!).
   - **Finding A — `kl*_eff = 1.21` omits Fresnel extrapolation length $2z_e$:** Line 155 uses `D \approx L^2 s / \pi^2` and `kl^*_{eff} \approx 3 k n_{eff} D / c \approx 1.21` with `n_{eff} \approx 1.87`. By Theorem 3.2, $z_e/l^* = 4.5154$, so no real self-consistent $kl^*_{\mathrm{true}}$ exists at $kL = 16$ (ceiling `0.443 < 1.21`), and even at $kL = 100.5$ the correction shifts $kl^*$ by $+30.3\%$ to `1.577`.
   - **Finding B — `Fig2_spacing_histrogram.txt` off-by-one normalization (`142/141`):** All 15 entries times `141` are exact integers (`[60, 40, 16, 8, 5, 4, 1, 1, 4, 2, 0, 0, 0, 0, 1]`, max residual `5.8e-5`), summing to **`142`** (matching line 165's *"142 nearest-neighbor spacings pooled over the four spectra"*). Consequently, the raw file sums to **`142/141 = 1.00709260`** (bin probability divided by $N-1$, not unit-area density $P(s/\langle s\rangle)$ with $\Delta \approx 0.4085$).
   - **Finding C — Finite-window & overlap-merging bias in `Fig2_Spectra.txt`:** Peak spacing ratios $\langle\tilde{r}\rangle$ in $kr\in[0.62,0.78]$ depend strongly on prominence threshold: `0.7115 ± 0.0119` at zero prominence (`278` spacings, dominated by finite-window ripples with `frac(s<0.5) = 0.025`), `0.6078 ± 0.0217` at `1.5%` prominence (`126` spacings), and `0.5300 ± 0.0255` at `3.0%` prominence (`95` spacings). Crucially, a controlled synthetic test of **pure Poisson poles** ($n=36$, $\langle g\rangle = 0.35$, exponential random amplitudes) proves that Lorentzian peak merging alone biases $\langle\tilde{r}\rangle$ from **`0.3885`** up to **`0.5148`** ($+0.126$, nearly reaching GOE `0.5307`!). Thus `Fig2_Spectra.txt` neither cleanly confirms pure Poisson statistics nor cleanly refutes them without time-pole extraction (e.g., harmonic inversion / Prony).
   - **Finding D — `Fig_A4_Dt.csv` thickness-dependent late-time slope:** On the final $30\%$ of the time window, `XL=10.6` reaches $d\ln D/d\ln t = -1.1683$, `XL=16` reaches $-1.0654$, and `XL=21.3` reaches only **`-0.6787`** (32% shallower than `-1.00`, confirming the paper's caveat that the thickest slab has not fully settled into asymptotic $1/t$ scaling by $t = 163.7\,t_a$). Meanwhile, `Fig2_Dt.txt` average curve gives `-1.1605` on $t\in[100,155]$.
   - **Finding E — `Fig3_radial_mode_profiles.csv` & core-fit sensitivity:** Across the 10 exported radial profiles, full-range log-linear fits yield mean $k\xi/2 = 3.359$, versus the short-range core value `2.21` quoted in line 179 (illustrating the sensitivity to residual modal-tail overlap acknowledged in line 178).
   - **Verified arithmetic consistency:** `184,320 / (12 * 120) = 128` cores/node (Noctua 2); `k\xi/2 = 2.21 => \xi/\lambda = 4.42/(2\pi) = 0.7035`, `n_{eff}\xi/\lambda = 1.3155` (text: `0.7`, `1.31`); `N/X_L = 566.0, 562.5, 563.4` for `X_L = 10.6, 16, 21.3`; `Fig_A3_correlation.csv` reaches `1.0` at 100 cycles in all three planes.

2. **Grynko, Siebert, Sperling & Förstner (2023/2026), arXiv:2312.14393** (`apssamp.tex`):
   - Line 167: `X_r = 1.1`, `X_R = 22.1`, `X_L = 19.5`, $\rho = 0.48$, $N = 20{,}000$; line 217: $\langle g_{Th}\rangle \approx 0.36$ at $\rho = 0.44$; line 228: *"n must be larger than 2.5 for a non-exponential decay"*.

3. **Yamilov, Skipetrov, Hughes, Minkov, Yu & Cao (2023), arXiv:2203.02842 / *Nature Physics* 19, 1308–1313** (`loc3d_Nature_Physics.tex`):
   - Line 64: *"absence of localization for dielectric spheres with a refractive index contrast up to 10."*
   - Line 78: $n = 3.5$, overlapping Poisson spheres ($r = 100$ nm, $\lambda = 650$ nm $\implies kr = 0.9666$), $n_{\mathrm{eff}} = \sqrt{(1-f)+fn^2}$ index-matched boundaries, minimum $k_{\mathrm{eff}}\ell_s \simeq 0.9$ at $f = 38\%$, minimum $k_{\mathrm{eff}}\ell_t$ at $f = 18\text{--}29\%$.
   - Line 80: exponential decay over 12 orders of magnitude; *"We therefore rule out a possibility of AL in uncorrelated ensembles of dielectric spheres with $n=3.5$."*

---

## 6. Honest Scope and Limitations

1. Finite transverse aspect ratio ($L_x = L_y = 10.67\,r_{\mathrm{eq}}$, $L_z \in \{9,12,15\}\,r_{\mathrm{eq}}$, $N_{\mathrm{slab}} \approx 108\text{--}179$ grains) captures wavelength-scale local resonant physics and controlled family differences at matched $(n,\rho,r_{\mathrm{eq}})$ with exact vector Maxwell fields, but cannot establish asymptotic $L\to\infty$ mobility-edge scaling or replace $6\times 10^7$-DOF `DGTD` simulations of $9{,}000$-grain slabs.
2. In the FDTD benchmark, `grf_irregular` uses star-shaped $l=2\text{--}4$ Gaussian random fields with matched volume-equivalent radius $r_{\mathrm{eq}} = 1.0$ and mean sphericity $\Psi \approx 0.82\text{--}0.85$ (matching `Fig1.ply`'s $\Psi = 0.8222$), without gravitational settling or `13.4%` polydispersity.
3. Because finite-window transmission spectra blend overlapping resonances, $\langle g\rangle$ and $\langle\tilde{r}\rangle$ are reported as conservative finite-system diagnostics alongside $D(t)$ slowdown, $T_{\mathrm{int}}(L_z)$ scaling, cross-polarization, IPR, dark-channel contrast, and exact discrete Helmholtz–Hodge $f_L$ decompositions.
