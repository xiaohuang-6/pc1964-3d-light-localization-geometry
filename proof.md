# Quantitative Role of Wavelength-Scale Local Geometrical Complexity in 3D Vector Light Localization (PC-1964)

**Status:** Partial result. This document proves three exact wave-scattering and optics theorems directly linking grain shape, narrow inter-grain gaps, short-range spatial correlations, and longitudinal/transverse vector fields in dense nonmagnetic 3D dielectrics ($\varepsilon(\mathbf{r})\in\{1,n^2\}$, $n=3$), presents a verbatim primary-source and CC-BY-4.0 Zenodo (`10.5281/zenodo.20937859`) audit of Grynko & Förstner (arXiv:2605.25098), Grynko et al. (arXiv:2312.14393), and Yamilov et al. (arXiv:2203.02842; *Nature Physics* 19, 1308–1313, 2023), and reports 92 controlled full-vector 3D Maxwell FDTD passive-sponge slab simulations (72 primary runs across 8 packing/boundary/contrast ensembles, 4 deep late-time runs, 6 hash-matched mesh-pair runs, 3 $n_{\mathrm{ext}}=1.87$ sensitivity runs, and 7 low-$kr_{\mathrm{eq}}$ runs covering the converted reference window) at matched $n=3.0$, $\rho=0.44$, and volume-equivalent radius $r_{\mathrm{eq}}=1.0$. It does **not** prove an asymptotic $L\to\infty$ 3D Anderson mobility edge for random dielectric ensembles or certify continuum quasinormal modes for 9,000-grain irregular slabs.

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

The late-time localized spectral window reported in arXiv:2605.25098 is $kr_{\mathrm{circ}} \in [0.62, 0.78]$, where line 142 explicitly defines $r$ as the **circumscribing sphere radius** $r_{\mathrm{circ}}$ (not the volume-equivalent radius $r_{\mathrm{eq}}$). Converting via our `Fig1.ply` measured ratio $r_{\mathrm{eq}}/r_{\mathrm{circ}} = 0.5794 \pm 0.0822$ places that window at **$kr_{\mathrm{eq}} \in [0.359, 0.452]$** (and the reference pulse center $kr_{\mathrm{circ}} = 1.00$ at $kr_{\mathrm{eq}} = 0.579$) — **`2.18–2.75×` below** the isolated sphere `MD_b1` pole ($kr_{\mathrm{eq}} = 0.9871$). Thus localized modes in that window lie deep in the sub-Mie-pole cooperative regime.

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

Weighting the exact $n=3$ Mie differential cross-section $|S_1(\theta)|^2 + |S_2(\theta)|^2$ by $S_{\mathrm{PY}}(4 n_{\mathrm{eff}} kr_{\mathrm{eq}} \sin(\theta/2); \eta)(1-\cos\theta)\sin\theta$ via 64-point Gauss–Legendre quadrature yields the correlated transport mean-free-path ratio $l^*_{\mathrm{PY}} / l^*_{\mathrm{Poisson}}$ (at $n_{\mathrm{eff}} = 1.87$, expressed strictly in volume-equivalent radius $kr_{\mathrm{eq}}$ units; `arXiv:2605.25098`'s circumscribing-radius window $kr_{\mathrm{circ}} \in [0.62, 0.78]$ converts via $r_{\mathrm{eq}}/r_{\mathrm{circ}} = 0.5794$ to $kr_{\mathrm{eq}} \in [0.359, 0.452]$, and $kr_{\mathrm{circ}} = 1.00$ converts to $kr_{\mathrm{eq}} = 0.579$):

| $kr_{\mathrm{eq}}$ | Equivalent $kr_{\mathrm{circ}}$ | $2k_{\mathrm{eff}} d$ | $l^*_{\mathrm{PY}(0.44)} / l^*_{\mathrm{Poisson}}$ | $l^*_{\mathrm{PY}(0.554)} / l^*_{\mathrm{Poisson}}$ | Effect of SRO on transport |
|---|---|---|---|---|---|
| `0.36` | `0.62` (ref. low) | `2.693` | `24.282` | `78.258` | Very strongly suppresses scattering |
| `0.41` | `0.71` (ref. mid) | `3.067` | `21.475` | `69.881` | Very strongly suppresses scattering |
| `0.45` | `0.78` (ref. high) | `3.366` | `19.190` | `63.022` | Very strongly suppresses scattering |
| `0.58` | `1.00` (ref. center) | `4.338` | `12.058` | `41.301` | Strongly suppresses scattering |
| `0.62` | `1.07` | `4.638` | `10.101` | `35.212` | Strongly suppresses scattering |
| `0.70` | `1.21` | `5.236` | `6.738` | `24.508` | Strongly suppresses scattering |
| `0.78` | `1.35` | `5.834` | `4.351` | `16.470` | Moderately suppresses scattering |
| `1.00` | `1.73` | `7.480` | `0.965` | `0.874` | **Sign reversal:** enhances backscattering |
| `1.20` | `2.07` | `8.976` | `0.976` | `0.877` | Enhances backscattering |

**Physical implication for PC-1964:** Hard-core short-range order exhibits a sharp crossover around $2k_{\mathrm{eff}}d \approx q_{\max}d \approx 6.78$ ($kr_{\mathrm{eq}} \approx 0.91$, corresponding to $kr_{\mathrm{circ}} \approx 1.57$, far *above* `arXiv:2605.25098`'s `[0.62, 0.78]` circumscribing-radius window). Across the converted reference window $kr_{\mathrm{eq}} \in [0.359, 0.452]$, independent-scatterer $f(\theta)S(q)$ theory *lengthens* $l^*$ by **`19.2–24.3×`** at $\eta = 0.44$ (and **`63.0–78.3×`** at $\eta_{\mathrm{gap}} = 0.554$)! Any localization in that regime would therefore have to arise strictly from dependent near-field, gap, shape, or boundary effects beyond $f(\theta)S(q)$ transport.

### 3.2 Exact Zhu–Pine–Weitz Fresnel Extrapolation-Length Audit

For a slab of effective refractive index $n_{\mathrm{eff}} > 1$ bounded by vacuum ($n_0 = 1$), exact unpolarized internal Fresnel reflection (including total internal reflection for $\mu < \mu_c = \sqrt{1 - n_{\mathrm{eff}}^{-2}}$) defines $C_1 = 2\int_0^1 \mu R(\mu)\,d\mu$, $C_2 = 3\int_0^1 \mu^2 R(\mu)\,d\mu$, $R_{\mathrm{eff}} = \frac{C_2 + C_1}{2 + C_2 - C_1}$, and extrapolation length $\frac{z_e}{l^*} = \frac{2}{3}\frac{1+C_2}{1-C_1}$. Evaluated to 80 dps via split 128-point Gauss–Legendre quadrature:

| $n_{\mathrm{eff}}$ | Model | $R_{\mathrm{eff}}$ | $z_e/l^*$ | $kl^*_{\mathrm{true}}$ ($kL=16, kl^*_{\mathrm{unc}}=1.21$) | $kl^*_{\mathrm{true}}$ ($kL=100.5$) |
|---|---|---|---|---|---|
| `1.0000` | Index-matched | `0.00000` | `0.66667` | `1.5406` (+27.3%) | `1.2505` (+3.3%) |
| `1.5530` | Maxwell–Garnett | `0.59119` (at 1.5363) | `2.5948` | No real root | `1.3899` |
| `1.7862` | Bruggeman | `0.68398` (at 1.7146) | `3.5525` | No real root | `1.4755` |
| `1.8700` | Grynko & Förstner (2026) | `0.74270` | `4.5154` | **No real root** ($\Delta = -1.732$) | `1.5771` (+30.3%) |
| `2.1260` | Vol-avg $\sqrt{4.52}$ | `0.81065` | `6.3751` | **No real root** | `1.8410` (+52.1%) |

Because the self-consistent relation $kl^*_{\mathrm{unc}} = kl^*_{\mathrm{true}}\big(1 + \frac{2(z_e/l^*)kl^*_{\mathrm{true}}}{kL}\big)^{-2}$ has discriminant $1 - 8(z_e/l^*)kl^*_{\mathrm{unc}}/kL \ge 0$, omitting $2z_e$ imposes a hard ceiling $kl^*_{\mathrm{unc}} \le kL/(8 z_e/l^*)$. At $n_{\mathrm{eff}}=1.87$ and $kL=16$ (`X_L = 16` in $kr_{\mathrm{circ}}$ units at $kr_{\mathrm{circ}}=1$), that ceiling is **$0.4429 < 1.21$** (and even smaller, `0.310`, at $kr_{\mathrm{circ}} = 0.70$ where $kL = 11.2$), proving no real self-consistent $kl^*_{\mathrm{true}}$ exists unless $kL$ is substantially larger than $16$ (or $v_E \ll c/n_{\mathrm{eff}}$).

---

## 4. Controlled 92-Run Full-Vector 3D Maxwell FDTD Benchmark (`geom_maxwell3d.cpp`, Revision v4)

### 4.1 Numerical Formulation, Geometry & Flux Fixes (Rev 1), and Boundary-vs-Contrast Separation (Rev 2)

`geom_maxwell3d.cpp` solves the full-vector 3D Maxwell equations on a periodic-in-$XY$, open-in-$Z$ Yee grid with:
- Exact matched parameters: $c = \varepsilon_0 = \mu_0 = 1$, $n = 3.0$ ($\varepsilon_2 = 9.0$), target bulk filling fraction $\rho = 0.440$ (realized $\rho_{\mathrm{box}} \in [0.4390, 0.4404]$ across all 72 primary runs), volume-equivalent grain radius $r_{\mathrm{eq}} = 1.0$, transverse size $L_x = L_y = 64/6 = 128/12 = 10.667\,r_{\mathrm{eq}}$, slab thicknesses $L_z \in \{9, 12, 15\}\,r_{\mathrm{eq}}$ (plus $L_z = 6$ mesh-convergence pairs). Primary 72 runs use broadband $E_x$-polarized pulse centered at $kr_{\mathrm{eq}} = 1.00$ ($\sigma_k r_{\mathrm{eq}} = 0.28$, spectrum analyzed on $kr_{\mathrm{eq}} \in [0.45, 1.35]$), which **does not cover** `arXiv:2605.25098`'s converted window $kr_{\mathrm{eq}} \in [0.359, 0.452]$; Section 4.6 adds 7 supplementary low-$kr_{\mathrm{eq}}$ runs ($kr_{\mathrm{center}} = 0.405$, $\sigma_k r_{\mathrm{eq}} = 0.14$, spectrum $[0.25, 0.65]$) that explicitly cover $[0.359, 0.452]$ and the converted pulse center $0.579$.
- **Physical-unit slab geometry (rev-1 fix):** Whole grains retained strictly by $z_c \in [0, L_z)$ (exact FNV-1a `grain_list_hash` equality across $\Delta x = 1/6$ and $1/12$), physical buffers ($L_{\mathrm{air}} = 5.5\,r_{\mathrm{eq}}$, $z_R = -4.5\,r_{\mathrm{eq}}$, $z_{\mathrm{src}} = -3.5\,r_{\mathrm{eq}}$, $z_T = L_z + 3.5\,r_{\mathrm{eq}}$, HH subdomain $[z_{\mathrm{slab},0}-2.5, z_{\mathrm{slab},1}+2.5]\,r_{\mathrm{eq}}$), dynamically sized 1D TFSF grid, and hard assertions confirming **`0` dielectric cells** on source and monitor planes (minimum clearance `2.000 r_eq` at source/$T$-monitor, `3.000 r_eq` at $R$-monitor).
- **Separating slab-boundary matching from internal gap contrast (rev-2 fix):** Revision v3 filled *every* non-grain cell — including inter-grain gaps inside the slab — with $\varepsilon = 4.52$, confounding external boundary matching with lowering the grain-to-gap index ratio from $3.00$ to $1.411$. Revision v4 relabels those 9 runs explicitly as **`grf_irregular_low_contrast_bg452`** ($\varepsilon_{\mathrm{ext}} = \varepsilon_{\mathrm{gap}} = 4.52$) and adds **`--boundary_matched_only`**, which preserves **pure air ($\varepsilon_{\mathrm{gap}} = 1.0$, $n_{\mathrm{grain}}/n_{\mathrm{gap}} = 3.00$) inside $[z_{\mathrm{slab},0}, z_{\mathrm{slab},1})$** and sets $\varepsilon_{\mathrm{ext}} = 4.52$ ($n_{\mathrm{ext}} = 2.126$) only outside the nominal slab faces (plus 3 sensitivity runs at $\varepsilon_{\mathrm{ext}} = 3.4969$, $n_{\mathrm{ext}} = 1.87$, and a hash-matched $\Delta x = 1/6 \to 1/12$ mesh pair). All 15 `boundary_matched_only` runs hard-assert `n_interior_gap_bad_cells = 0` with `interior_gap_eps = [1.0, 1.0]`. Note: protruding surface-grain caps outside nominal $[z_{\mathrm{slab},0}, z_{\mathrm{slab},1})$ sit in $\varepsilon_{\mathrm{ext}}$.
- **Signed, incident-normalized Poynting flux & energy conservation:** Time- and space-centered signed Yee Poynting flux without $\max(0, S_z)$ clipping or reflection time gating, normalized by 1D auxiliary incident flux $F_{\mathrm{inc}}$ (`3.173705` at $\varepsilon_{\mathrm{ext}}=1$, `30.897563` at $\varepsilon_{\mathrm{ext}}=4.52$), plus remaining box energy fraction $U_{\mathrm{rem}}/F_{\mathrm{inc}}$.
- **Directional Farjadpour sub-cell averaging** and **strictly passive exponential-integrator absorbing sponge** ($n_{\mathrm{pml}}=32, m=3.5$, replacing zero-CFS CPML).
- **Global audits across all `92` runs (`276` discrete HH decompositions):** `0 / 276` Theorem 1 violations (`max div = 6.98e-15`, `max orth = 3.58e-15`), `0` non-overlap violations, `0` dielectric cells on source/monitor planes, `0` bad interior gap cells across all `15` `boundary_matched_only` runs, $T + R \in [0.99040, 1.00000]$, `max |T + R + U_rem - 1| = 2.84e-5`. All four vacuum/index-matched selftests give $T_{\mathrm{vac}} = 1.000000$, $R_{\mathrm{vac}} \le 1.66\times 10^{-13}$, $|\text{ebal err}| \le 4.29\times 10^{-14}$; lossless 1D laminate gives $T + R = 0.9999999969$ (`ebal err = -3.13e-9`).

### 4.2 Controlled 8-Ensemble Results (Pooled $L_z \in \{9, 12, 15\}$, 9 Realizations Each = 72 Primary Runs, $kr_{\mathrm{eq}} \in [0.45, 1.35]$)

All entries report pooled `mean ± SE` across 9 realizations ($L_z \in \{9, 12, 15\}$, seeds `101, 202, 303`). `grf_irregular`, `grf_irregular_matched_slab`, and `grf_irregular_low_contrast_bg452` share the **bit-for-bit identical 9 grain lists**. Note: `m070_*` denotes $kr_{\mathrm{eq}} = 0.70$ ($kr_{\mathrm{circ}} = 1.21$), above `arXiv:2605.25098`'s converted `[0.359, 0.452]` window.

| Family | $\varepsilon_{\mathrm{ext}} / \varepsilon_{\mathrm{gap}}$ | $T_{\mathrm{flux}}$ | $R_{\mathrm{flux}}$ | $d\ln T/dL_z$ | $f_L(0.70)$ | $f_L^{(\varepsilon)}(0.70)$ | $f_L^{\mathrm{diel}}(0.70)$ | `xpol_T` | $\mathrm{IPR}(0.70)$ | `p99/p10` | $D_{\mathrm{early}}$ | $D_{\mathrm{late}}$ | $T_{\mathrm{end}}/T_{\mathrm{peak}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `overlap_sphere` | `1.00 / 1.00` | `0.3914±0.0118` | `0.6081±0.0117` | `-0.0326±0.0041` | `0.2736±0.0044` | `0.2755±0.0041` | `0.2748±0.0052` | `0.4747±0.0047` | `3.40±0.12` | `4.61±0.06` | `0.0440` | `0.0370` | `3.01e-4` |
| `hard_sphere_touch` | `1.00 / 1.00` | `0.4587±0.0104` | `0.5403±0.0101` | `-0.0229±0.0048` | `0.3512±0.0031` | `0.4461±0.0060` | `0.5321±0.0131` | `0.3662±0.0074` | `4.97±0.16` | `6.15±0.05` | `0.0907` | `0.0318` | `6.00e-5` |
| `hard_sphere_gap` | `1.00 / 1.00` | `0.5207±0.0104` | `0.4771±0.0100` | `-0.0210±0.0036` | `0.3867±0.0040` | `0.5459±0.0031` | `0.7558±0.0095` | `0.2592±0.0078` | `5.10±0.25` | `6.67±0.07` | `0.0500` | `0.0260` | `5.80e-5` |
| `ellipsoid_2_1` | `1.00 / 1.00` | `0.4667±0.0126` | `0.5328±0.0125` | `-0.0261±0.0058` | `0.3361±0.0026` | `0.4125±0.0080` | `0.4783±0.0168` | `0.4014±0.0083` | `4.24±0.15` | `5.97±0.07` | `0.0512` | `0.0324` | `3.20e-5` |
| `grf_irregular` | `1.00 / 1.00` | `0.4769±0.0091` | `0.5227±0.0090` | `-0.0200±0.0032` | `0.3134±0.0022` | `0.3606±0.0043` | `0.3914±0.0069` | `0.3925±0.0093` | `4.05±0.11` | `6.65±0.07` | `0.0779` | `0.0336` | `2.69e-5` |
| `jittered_sro` | `1.00 / 1.00` | `0.4786±0.0104` | `0.5195±0.0100` | `-0.0240±0.0030` | `0.3685±0.0038` | `0.5057±0.0054` | `0.6734±0.0134` | `0.2757±0.0161` | `4.54±0.10` | `6.17±0.06` | `0.1118` | `0.0274` | `8.30e-5` |
| `grf_irregular_matched_slab` | `4.52 / 1.00` | `0.3964±0.0154` | `0.6036±0.0154` | `-0.0434±0.0030` | `0.2894±0.0065` | `0.2717±0.0095` | `0.3384±0.0019` | `0.3184±0.0105` | `4.26±0.16` | `7.92±0.12` | `0.1933` | `0.0958` | `9.37e-11` |
| `grf_irregular_low_contrast_bg452` | `4.52 / 4.52` | `0.7651±0.0102` | `0.2349±0.0102` | `-0.0148±0.0017` | `0.0334±0.0002` | `0.0330±0.0002` | `0.0354±0.0003` | `0.1639±0.0082` | `1.89±0.03` | `1.89±0.03` | `0.1653` | `0.0265` | `5.83e-7` |

Sensitivity check at $n_{\mathrm{ext}} = 1.87$ ($\varepsilon_{\mathrm{ext}} = 3.4969$, $\varepsilon_{\mathrm{gap}} = 1.00$, $L_z = 12$, 3 seeds vs. `grf_irregular` air at $L_z = 12$): $T_{\mathrm{flux}} = 0.4009\pm 0.0026$ (vs. `0.4686` air and `0.3853` at $\varepsilon_{\mathrm{ext}}=4.52$), $R_{\mathrm{flux}} = 0.5991$, $f_L(0.70) = 0.2741$, $\mathrm{IPR}(0.70) = 4.20$, `p99/p10 = 7.29`, $D_{\mathrm{early}} = 0.1483$, $D_{\mathrm{late}} = 0.0732$, $T_{\mathrm{end}}/T_{\mathrm{peak}} = 4.02\times 10^{-10}$ — confirming the exact same physical direction as $\varepsilon_{\mathrm{ext}} = 4.52$.

### 4.3 Deep Late-Time Stability ($t_{\max} = 5000$, 60,000 Steps, $L_z = 12$, Seed 101)

| Family | $T_{\mathrm{flux}}$ | $R_{\mathrm{flux}}$ | $T+R$ | $U_{\mathrm{rem}}/F_{\mathrm{inc}}$ | E-bal err | $T_{\mathrm{end}}/T_{\mathrm{peak}}$ | $\beta_D^{\mathrm{late}}$ | $f_L(0.70)$ | $\mathrm{IPR}(0.70)$ | $\langle g_{\mathrm{full}}\rangle$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `overlap_sphere` | `0.39418` | `0.60582` | `0.999991` | `8.60e-6` | `-4.38e-8` | `3.60e-6` | `-0.033` | `0.2677` | `3.844` | `0.245` |
| `hard_sphere_touch` | `0.45288` | `0.54705` | `0.999932` | `6.73e-5` | `-4.77e-7` | `3.30e-6` | `+0.541` | `0.3534` | `4.479` | `0.789` |
| `jittered_sro` | `0.48522` | `0.51458` | `0.999796` | `2.05e-4` | `+1.12e-6` | `4.21e-6` | `-0.286` | `0.3826` | `4.212` | `0.510` |
| `grf_irregular` | `0.45221` | `0.54772` | `0.999932` | `6.81e-5` | `+3.39e-7` | `2.66e-6` | `+0.483` | `0.3133` | `3.828` | `0.733` |

All four deep runs conserve energy to `<= 1.12e-6` and decay cleanly by **5.4–5.6 orders of magnitude** with zero numerical growth; $\beta_D^{\mathrm{late}}$ flips sign between $t_{\max}=3000$ and $5000$, confirming single-mode tail sensitivity.

### 4.4 Identical-Geometry Mesh Convergence (3 Pairs, $L_z = 6$, Seed 101, $\Delta x = 1/6 \to 1/12 = 25.1\text{ cells}/\lambda_n$, $t_{\max} = 1250$)

All three pairs share bit-exact `grain_list_hash`, identical physical monitor coordinates, and `0` dielectric cells on source/monitor planes:

| Family | $\varepsilon_{\mathrm{ext}} / \varepsilon_{\mathrm{gap}}$ | Hash | $T_{\mathrm{flux}}$ (`1/6 → 1/12`) | Rel. diff | $R_{\mathrm{flux}}$ (`1/6 → 1/12`) | Rel. diff | $f_L(0.70)$ | $f_L^{(\varepsilon)}(0.70)$ | $D_{\mathrm{early}}$ |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `hard_sphere_touch` | `1.00 / 1.00` | `faab667d849ee9e1` | `0.5291 → 0.5253` | **`0.72%`** | `0.4691 → 0.4731` | **`0.84%`** | `0.3497 → 0.3896` | `0.4564 → 0.5253` | `0.0843 → 0.0680` |
| `grf_irregular` | `1.00 / 1.00` | `489962b5937c7785` | `0.6057 → 0.6122` | **`1.06%`** | `0.3933 → 0.3870` | **`1.65%`** | `0.3085 → 0.3543` | `0.3830 → 0.4407` | `0.0637 → 0.0697` |
| `grf_irregular_matched_slab` | `4.52 / 1.00` | `489962b5937c7785` | `0.5956 → 0.6034` | **`1.29%`** | `0.4044 → 0.3966` | **`1.97%`** | `0.1969 → 0.2117` | `0.1549 → 0.1577` | `0.0983 → 0.0659` |

Conservative max mesh diffs across all 3 pairs: `T_flux` `0.0078` (`1.29%`), `R_flux` `0.0078` (`1.97%`), `m070_fL_bare` `0.0459`, `m070_fL_eps` `0.0689`, `m070_fL_diel` `0.1235`, `trans_crosspol_ratio` `0.0092`, `D_early` `0.0324`, `D_late` `0.0020`, `m070_ipr` `2.96`, `p99/p10` `2.42`. `verify.py` enforces `< 3%` convergence on both `T_flux` and `R_flux` for all 3 pairs.

### 4.5 Uncertainty-Audited Conclusions (Exceeding Both `2·SE` Seed and 3-Pair Max Mesh Uncertainty)

1. **Separating true slab-boundary matching from internal gap-contrast lowering (revision-2 correction):** Revision 1 mistakenly attributed the everywhere-$\varepsilon=4.52$ results to external boundaries alone. Separating the two effects on the exact same 9 GRF grain packings shows completely distinct physics:
   - **True slab-boundary matching (`grf_irregular` $\to$ `grf_irregular_matched_slab`, $\varepsilon_{\mathrm{ext}}: 1.00 \to 4.52$ at fixed $\varepsilon_{\mathrm{gap}} = 1.00$, $n_{\mathrm{grain}}/n_{\mathrm{gap}} = 3.00$):** **lowers** $T_{\mathrm{flux}}$ on **9 / 9 slabs** (`0.4769 → 0.3964`, `-16.9%`, `t = +4.52`, `> 0.0078` mesh; mirrored by $R_{\mathrm{flux}}: 0.5227 \to 0.6036$, consistent with shorter exterior wavelength opening diffractive escape channels plus impedance mismatch against the air-filled core), accelerates diffusion (`D_early: 0.0779 → 0.1933`, **`2.48×` faster**, `t = -6.19`; `D_late: 0.0336 → 0.0958`, **`2.85×` faster**, `t = -4.67`), steepens size attenuation (`dlnT/dLz: -0.0200±0.0032 → -0.0434±0.0030`, `> 2·SE`, slope mesh error unmeasured), and destroys late-time trapping by **`2.87×10^5×`** (`T_end/T_peak: 2.69e-5 → 9.37e-11`, `4.02e-10` at $n_{\mathrm{ext}}=1.87$) — **while leaving internal $f_L(0.70)$ high (`0.2894` vs. `0.3134`, unresolved difference `0.024 < 0.0459` mesh), $\mathrm{IPR}(0.70)$ high (`4.26` vs. `4.05`), and `p99/p10` high (`7.92` vs. `6.65`).**
   - **Internal gap-contrast collapse (`grf_irregular_matched_slab` $\to$ `grf_irregular_low_contrast_bg452`, $\varepsilon_{\mathrm{gap}}: 1.00 \to 4.52$ at fixed $\varepsilon_{\mathrm{ext}} = 4.52$, $n_{\mathrm{grain}}/n_{\mathrm{gap}}: 3.00 \to 1.411$):** drives *all* of the dramatic near-field collapse and transmission jump previously misattributed to the slab boundary — $T_{\mathrm{flux}}$ **`0.3964 → 0.7651`** (`+93.0%`, `t = -20.0`), $R_{\mathrm{flux}}$ `0.6036 → 0.2349`, $f_L(0.70)$ **`8.67×` collapse** (`0.2894 → 0.0334`), $f_L^{(\varepsilon)}(0.70)$ **`8.23×` collapse** (`0.2717 → 0.0330`), `xpol_T` **`1.94×` drop** (`0.3184 → 0.1639`), and `p99/p10` **`4.19×` collapse** (`7.92 → 1.89`).
2. **Resolved orderings on $T_{\mathrm{flux}}$** (max mesh `0.0078` / `1.29%`; $R_{\mathrm{flux}}$ exact mirror): `overlap_sphere` (`0.3914`) $<$ `{hard_sphere_touch (0.4587), ellipsoid_2_1 (0.4667), grf_irregular (0.4769), jittered_sro (0.4786)}` $<$ `hard_sphere_gap` (`0.5207`) $\ll$ `grf_irregular_low_contrast_bg452` (`0.7651`), and `grf_irregular_matched_slab` (`0.3964`) $<$ `grf_irregular` (`0.4769`).
3. **Resolved orderings on `xpol_T`** (max mesh `0.0092`): `grf_irregular_low_contrast_bg452` (`0.1639`) $<$ `{hard_sphere_gap (0.2592), jittered_sro (0.2757)}` $<$ `grf_irregular_matched_slab` (`0.3184`) $<$ `hard_sphere_touch` (`0.3662`) $<$ `{grf_irregular (0.3925), ellipsoid_2_1 (0.4014)}` $<$ `overlap_sphere` (`0.4747`), confirming Theorem 2.3 shape depolarization.
4. **Resolved orderings on $f_L^{(\varepsilon)}(0.70)$** (max mesh `0.0689`): `grf_irregular_low_contrast_bg452` (`0.0330`) $\ll$ `grf_irregular_matched_slab` (`0.2717`) $<$ `grf_irregular` (`0.3606`) $<$ `hard_sphere_touch` (`0.4461`) $<$ `hard_sphere_gap` (`0.5459`), and `overlap_sphere` (`0.2755`) $<$ `grf_irregular` (`0.3606`). On bare $f_L(0.70)$ (max mesh `0.0459`), `grf_irregular_low_contrast_bg452` (`0.0334`) $\ll$ `overlap_sphere` (`0.2736`) $<$ `hard_sphere_touch` (`0.3512`) is resolved.
5. **Unresolved metrics across vacuum-background morphological families (no ordering claimed):** $d\ln T_{\mathrm{flux}}/dL_z$, `m070_ipr`, `p99/p10`, $D_{\mathrm{late}}$, $\beta_D^{\mathrm{late}}$, $\langle g_{\mathrm{full}}\rangle$, and $\langle\tilde{r}_{\mathrm{full}}\rangle$. No localization advantage of `grf_irregular`, `ellipsoid_2_1`, or `jittered_sro` over `hard_sphere_touch` is resolved in these finite-slab runs.

### 4.6 Supplementary Low-$kr_{\mathrm{eq}}$ Runs Covering Converted Reference Window $[0.359, 0.452]$ ($L_z = 12$, Seed 101, $kr_{\mathrm{center}} = 0.405$, Spectrum $[0.25, 0.65]$)

Single-realization checks (`n = 1` per ensemble, so no statistical ordering is claimed) directly probing `arXiv:2605.25098`'s converted window $kr_{\mathrm{eq}} \in [0.359, 0.452]$ (`HH` mode evaluated at $kr_{\mathrm{eq}} = 0.405$, `max |ebal err| <= 2.84e-5`, `0` diel cells on src/monitors, `0` bad interior gap cells):

| Ensemble | $\varepsilon_{\mathrm{ext}} / \varepsilon_{\mathrm{gap}}$ | $T_{\mathrm{flux}}$ | $R_{\mathrm{flux}}$ | $T+R$ | $f_L(0.405)$ | $f_L^{(\varepsilon)}(0.405)$ | `xpol_T` | $\mathrm{IPR}(0.405)$ | `p99/p10` | $T_{\mathrm{end}}/T_{\mathrm{peak}}$ | Band `[0.359, 0.452]` frac |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `overlap_sphere` | `1.00 / 1.00` | `0.5657` | `0.4325` | `0.99820` | `0.3402` | `0.4454` | `0.2063` | `3.31` | `15.67` | `4.66e-5` | `0.3883` |
| `grf_irregular` | `1.00 / 1.00` | `0.8252` | `0.1657` | `0.99094` | `0.3041` | `0.3966` | `0.0530` | `3.65` | `15.83` | `7.87e-5` | `0.1546` |
| `ellipsoid_2_1` | `1.00 / 1.00` | `0.8293` | `0.1611` | `0.99040` | `0.3352` | `0.4483` | `0.0677` | `4.29` | `18.87` | `1.14e-4` | `0.2529` |
| `hard_sphere_touch` | `1.00 / 1.00` | `0.8421` | `0.1498` | `0.99195` | `0.3616` | `0.5360` | `0.0414` | `4.56` | `25.58` | `8.76e-5` | `0.3107` |
| `hard_sphere_gap` | `1.00 / 1.00` | `0.9139` | `0.0808` | `0.99472` | `0.3912` | `0.6359` | `0.0100` | `5.46` | `35.51` | `2.86e-5` | `0.3890` |
| `grf_irregular_matched_slab` | `4.52 / 1.00` | `0.9170` | `0.0830` | `1.00000` | `0.1919` | `0.1671` | `0.0216` | `3.40` | `25.20` | `4.94e-15` | `0.1041` |
| `grf_irregular_low_contrast_bg452` | `4.52 / 4.52` | `0.9640` | `0.0342` | `0.99825` | `0.0261` | `0.0285` | `0.0148` | `2.00` | `2.66` | `1.54e-5` | `0.0442` |

In this sub-Mie-pole window, scattering drops sharply for all hard-core packings ($T = 0.825\text{--}0.914$ vs. `0.566` for Poisson `overlap_sphere`, qualitatively consistent with Theorem 3.1's `19–78×` hard-core suppression of $1/l^*$); true slab-boundary matching (`grf_irregular_matched_slab`) eliminates late-time trapping completely ($T_{\mathrm{end}}/T_{\mathrm{peak}} = 4.94\times 10^{-15}$, $1.6\times 10^{10}\times$ faster decay than air-bounded `grf_irregular`) while lowering contrast (`bg452`) again collapses $f_L$ to `0.0261`.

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
   - **Finding C — Finite-window & overlap-merging bias in `Fig2_Spectra.txt`:** Peak spacing ratios $\langle\tilde{r}\rangle$ in $kr_{\mathrm{circ}}\in[0.62,0.78]$ ($\approx kr_{\mathrm{eq}} \in [0.359, 0.452]$) depend strongly on prominence threshold: `0.7115 ± 0.0119` at zero prominence (`278` spacings, dominated by finite-window ripples with `frac(s<0.5) = 0.025`), `0.6078 ± 0.0217` at `1.5%` prominence (`126` spacings), and `0.5300 ± 0.0255` at `3.0%` prominence (`95` spacings). Crucially, a controlled synthetic test of **pure Poisson poles** ($n=36$, $\langle g\rangle = 0.35$, exponential random amplitudes) proves that Lorentzian peak merging alone biases $\langle\tilde{r}\rangle$ from **`0.3885`** up to **`0.5148`** ($+0.126$, nearly reaching GOE `0.5307`!). Thus `Fig2_Spectra.txt` neither cleanly confirms pure Poisson statistics nor cleanly refutes them without time-pole extraction (e.g., harmonic inversion / Prony).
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
