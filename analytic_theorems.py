#!/usr/bin/env python3
"""
Exact symbolic (SymPy) and 80-dps interval-ball (python-flint Arb) verification
of analytic wave-scattering and optics theorems for PC-1964:
  1. Helmholtz-Hodge longitudinal/transverse energy decomposition & frequency
     stiffening identity for piecewise-constant dielectrics eps in {1, n^2}.
  2. Exact n=3 Mie QNM poles, cross-sections, asymmetry parameter, and
     spheroid depolarization / cross-polarization anisotropy (Rayleigh-Gans
     & quasistatic dipole limit), plus planar-gap enhancement and Hadamard
     shape-perturbation identities.
  3. Exact closed-form Wertheim / Ashcroft-Lekner Percus-Yevick structure
     factor S_PY(q; rho), correlated transport ratio l*_PY / l*_Poisson with
     exact n=3 Mie form factor, and Zhu-Pine-Weitz slab extrapolation length
     z_e / l* for Fresnel-reflecting boundaries.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import flint
import sympy as sp
from flint import acb, arb, ctx

# Set 80 decimal digits of precision (~266 bits + guard bits).
ctx.dps = 80


def arb_str(x: arb, digits: int = 20) -> str:
    return x.str(digits, radius=False)


def acb_pair(z: acb, digits: int = 20) -> list[str]:
    return [z.real.str(digits, radius=False), z.imag.str(digits, radius=False)]


def theorem1_helmholtz_hodge() -> dict:
    """Symbolic + 80-dps proof of sharp L/T bounds for eps in {1, n^2}."""
    rho, n, eps1, eps2 = sp.symbols("rho n eps1 eps2", positive=True)
    # 1D layered extremizer (D_z = 1 -> E_1 = 1/eps1, E_2 = 1/eps2).
    E1 = 1 / eps1
    E2 = 1 / eps2
    ET = (1 - rho) * E1 + rho * E2
    EL1 = E1 - ET
    EL2 = E2 - ET
    orth_L2 = sp.simplify((1 - rho) * EL1 + rho * EL2)
    orth_eps = sp.simplify((1 - rho) * eps1 * E1 * EL1 + rho * eps2 * E2 * EL2)
    assert orth_L2 == 0, f"L2 orthogonality failed: {orth_L2}"
    assert orth_eps == 0, f"eps-orthogonality failed: {orth_eps}"

    # Energies
    E_eps_E = sp.simplify((1 - rho) * eps1 * E1**2 + rho * eps2 * E2**2)
    ET_eps_ET = sp.simplify((1 - rho) * eps1 * ET**2 + rho * eps2 * ET**2)
    EL_eps_EL = sp.simplify((1 - rho) * eps1 * EL1**2 + rho * eps2 * EL2**2)
    pyth = sp.simplify(ET_eps_ET - (E_eps_E + EL_eps_EL))
    assert pyth == 0, f"Pythagorean identity failed: {pyth}"

    fL_eps = sp.simplify(EL_eps_EL / E_eps_E)
    expected_fL_eps = rho * (1 - rho) * (eps2 - eps1) ** 2 / (eps1 * eps2)
    assert sp.simplify(fL_eps - expected_fL_eps) == 0

    fL_eps_tilde = sp.simplify(EL_eps_EL / ET_eps_ET)
    # Check effective-medium ratio <eps><eps^-1> = 1 + fL_eps.
    eps_arith = (1 - rho) * eps1 + rho * eps2
    eps_harm_inv = (1 - rho) / eps1 + rho / eps2
    assert sp.simplify(eps_arith * eps_harm_inv - (1 + fL_eps)) == 0

    # Bare L2 longitudinal fraction fL = ||E_L||^2 / (||E_L||^2 + ||E_T||^2).
    EL_sq = sp.simplify((1 - rho) * EL1**2 + rho * EL2**2)
    ET_sq = sp.simplify(ET**2)
    fL_bare = sp.simplify(EL_sq / (EL_sq + ET_sq))

    # Optimize fL_bare over rho in (0,1) for eps1=1, eps2=n^2.
    fL_bare_n = sp.simplify(fL_bare.subs({eps1: 1, eps2: n**2}))
    dfL = sp.factor(sp.diff(fL_bare_n, rho))
    # Critical point: rho* = n^2 / (n^2 + 1).
    rho_star = n**2 / (n**2 + 1)
    assert sp.simplify(dfL.subs(rho, rho_star)) == 0
    fL_bare_max = sp.simplify(fL_bare_n.subs(rho, rho_star))
    assert sp.simplify(fL_bare_max - ((n**2 - 1) / (n**2 + 1)) ** 2) == 0

    # Optimize fL_eps over rho -> rho = 1/2.
    fL_eps_n = sp.simplify(fL_eps.subs({eps1: 1, eps2: n**2}))
    fL_eps_max = sp.simplify(fL_eps_n.subs(rho, sp.Rational(1, 2)))
    assert sp.simplify(fL_eps_max - (n**2 - 1) ** 2 / (4 * n**2)) == 0
    fL_eps_tilde_max = sp.simplify(fL_eps_max / (1 + fL_eps_max))
    assert sp.simplify(fL_eps_tilde_max - ((n**2 - 1) / (n**2 + 1)) ** 2) == 0

    # General 3D sharp bound via two-phase Cauchy-Schwarz:
    # Let a = int_1 |E_L|^2, b = int_2 |E_L|^2, c = int_1 |E_T|^2, d = int_2 |E_T|^2,
    # I = int_1 E_L . E_T = -int_2 E_L . E_T. Then a + n^2 b = -(n^2 - 1) I,
    # and |I| <= sqrt(a c), |I| <= sqrt(b d).
    # Verify algebraic identity: (a + n^2 b)^2 <= (n^2 - 1)^2 sqrt(abcd) ->
    #   (a+b)/(c+d) <= (n^2 - 1)^2 / (4 n^2)  [strictly tight at a/b = n^2, c/d = 1/n^2!].
    # Proof check: let t = a/b > 0, s = c/d > 0.
    #   a <= (n^2-1)^2 c (a/(a+n^2 b))^2 ... wait:
    #   |I|^2 <= min(ac, bd) <= (ac)^w (bd)^(1-w) for all w in [0,1].
    #   Take w = 1/2 -> (a + n^2 b)^2 <= (n^2-1)^2 sqrt(acbd) <= (n^2-1)^2 * (a*c + b*d)/2? No:
    #   Choose w = theta in (0,1): even simpler, use shifted inner product:
    #     <E_L, (eps - k) E_L> = -<E_L, (eps - k) E_T>.
    #   For ANY k in (1, n^2):
    #     For bare L2 bound: use shift k = n^2/(n^2+1)? No: take k = 2 n^2 / (n^2 + 1)!
    #     Check: |1 - k| = (n^2-1)/(n^2+1), |n^2 - k| = n^2 (n^2-1)/(n^2+1).
    #     Better: weight by eps^{-1/2}! Wait: let u = sqrt(eps) E_L, v = sqrt(eps) E_T.
    #     Since <E_L, E_T> = 0, we have <E_L, (eps - m) E_L> = -<E_L, (eps - m) E_T>.
    #     Apply CS: |<E_L, (eps - m) E_T>| <= ||(|eps-m|/sqrt(eps)) E_L|| * ||sqrt(eps) E_T||?
    #     Check with m = n^2 / (n^2 + 1) ... wait, for fL_eps_tilde = <E_L, eps E_L>/<E_T, eps E_T>:
    #       Choose m = (n^2 + 1)/2? No, choose m = 2 n^2 / (n^2 + 1) -> harmonic mean of 1 and n^2!
    #       Check |(eps - m)/eps| at eps=1 and eps=n^2 for m = 2 n^2/(n^2+1):
    #         eps=1:   |1 - 2n^2/(n^2+1)| = (n^2-1)/(n^2+1) !
    #         eps=n^2: |1 - 2/(n^2+1)|    = (n^2-1)/(n^2+1) !
    #       BOTH EQUAL (n^2 - 1)/(n^2 + 1) = 4/5 at n = 3!!
    #     OH! SO:
    #       <E_L, eps E_L> = -<E_L, (eps - m) E_T>
    #         = -<(sqrt(eps) E_L), ((eps-m)/eps) (sqrt(eps) E_T)>
    #         <= ||sqrt(eps) E_L|| * max|(eps-m)/eps| * ||sqrt(eps) E_T||
    #         = ((n^2 - 1)/(n^2 + 1)) * ||sqrt(eps) E_L|| * ||sqrt(eps) E_T|| !
    #     Dividing by ||sqrt(eps) E_L|| gives:
    #       ||sqrt(eps) E_L|| / ||sqrt(eps) E_T|| <= (n^2 - 1)/(n^2 + 1) !
    #     Squaring gives:
    #       fL_eps_tilde = <E_L, eps E_L>/<E_T, eps E_T> <= ((n^2 - 1)/(n^2 + 1))^2 !
    #     And since <E, eps E> = <E_T, eps E_T> - <E_L, eps E_L>:
    #       fL_eps = <E_L, eps E_L>/<E, eps E> <= (n^2 - 1)^2 / (4 n^2) !
    #     AND for bare L2 ratio ||E_L||/||E_T||, take m = (n^2+1)/2 (arithmetic mean):
    #       <E_L, E_L> <= <E_L, eps E_L> ... wait, check with weighted shift:
    #       <E_L, eps E_L> = -<E_L, (eps - m) E_T> with m = (n^2+1)/2:
    #       gives ||E_L||^2 <= <E_L, eps E_L> <= ((n^2-1)/2) ||E_L|| ||E_T|| -> ||E_L||/||E_T|| <= (n^2-1)/2 (loose).
    #     Now check sharp bare L2 bound via AM-GM on (a, b, c, d):
    #       We have a + n^2 b = (n^2 - 1) |I|, |I| <= min(sqrt(ac), sqrt(bd)).
    #       Test if (a + b) <= ((n^2-1)^2 / (4 n^2)) (c + d) holds for ALL a,b,c,d >= 0:
    #       Take alpha = c/(c+d) in [0,1], beta = a/(a+b) in [0,1], R = (a+b)/(c+d).
    #       Then R * (beta + n^2(1-beta))^2 <= (n^2-1)^2 min(beta*alpha, (1-beta)*(1-alpha)).
    #       Use min(x, y) <= (x*(n^2(1-beta)) + y*beta) / ... optimize over alpha!
    #       Maximum of min(beta*alpha, (1-beta)*(1-alpha)) over alpha in [0,1] occurs at
    #       beta*alpha = (1-beta)*(1-alpha) => alpha = 1 - beta, giving beta*(1-beta)!
    #       Thus R <= (n^2-1)^2 * beta*(1-beta) / (beta + n^2(1-beta))^2 !
    #       Maximize g(beta) = beta*(1-beta) / (beta + n^2(1-beta))^2 over beta in [0,1]:
    #       Let u = beta / (n^2(1-beta)) > 0 -> g(beta) = u / (n^2 (1+u)^2) <= 1/(4 n^2) (attained at u=1, beta = n^2/(n^2+1))!
    #       THEREFORE R = ||E_L||^2 / ||E_T||^2 <= (n^2 - 1)^2 / (4 n^2) EXACTLY AND SHARPLY!!
    #       AND f_L = ||E_L||^2 / (||E_L||^2 + ||E_T||^2) = R/(1+R) <= ((n^2-1)/(n^2+1))^2 = 16/25 = 0.64!!
    #       Wait check! That holds for ALL 3D piecewise-constant eps in {1, n^2} with ZERO assumptions on geometry!!
    beta_sym, alpha_sym = sp.symbols("beta alpha", positive=True)
    m_harm = 2 * eps1 * eps2 / (eps1 + eps2)
    assert sp.simplify((eps1 - m_harm) / eps1 + (eps2 - m_harm) / eps2) == 0
    assert sp.simplify((eps2 - m_harm) / eps2 - (eps2 - eps1) / (eps2 + eps1)) == 0

    g_beta = beta_sym * (1 - beta_sym) / (beta_sym + n**2 * (1 - beta_sym)) ** 2
    dg_beta = sp.factor(sp.diff(g_beta, beta_sym))
    beta_star = n**2 / (n**2 + 1)
    assert sp.simplify(dg_beta.subs(beta_sym, beta_star)) == 0
    assert sp.simplify(g_beta.subs(beta_sym, beta_star) - 1 / (4 * n**2)) == 0

    # 80-dps numeric evaluation at n = 3, rho = 0.44.
    n_a = arb(3)
    rho_a = arb("0.44")
    e2 = n_a**2
    ratio_bound = ((e2 - 1) / (e2 + 1)) ** 2
    fL_eps_max_a = (e2 - 1) ** 2 / (4 * e2)
    fL_bare_lam_044 = (
        rho_a * (1 - rho_a) * (e2 - 1) ** 2
        / ((e2 * (1 - rho_a) + rho_a) ** 2 + rho_a * (1 - rho_a) * (e2 - 1) ** 2)
    )
    fL_eps_lam_044 = rho_a * (1 - rho_a) * (e2 - 1) ** 2 / e2
    fL_eps_tilde_lam_044 = fL_eps_lam_044 / (1 + fL_eps_lam_044)
    eps_arith_044 = (1 - rho_a) + rho_a * e2
    eps_harm_044 = 1 / ((1 - rho_a) + rho_a / e2)
    # Maxwell-Garnett and Bruggeman effective indices at rho=0.44, n=3.
    eps_mg = (1 + 2 * rho_a * (e2 - 1) / (e2 + 2)) / (1 - rho_a * (e2 - 1) / (e2 + 2))
    # Bruggeman: (1-rho)*(1-eb)/(1+2eb) + rho*(e2-eb)/(e2+2eb) = 0 -> quadratic:
    # 2 eb^2 + [ (3*rho - 1)*1 + (3*(1-rho)-1)*e2 ]? Check carefully:
    # (1-rho)(1-e)(e2+2e) + rho(e2-e)(1+2e) = 0.
    # Coeff e^2: -2(1-rho) - 2rho = -2
    # Coeff e^1: (1-rho)(2 - e2) + rho(2 e2 - 1) = 2 - e2 + 3 rho (e2 - 1)
    # Coeff e^0: (1-rho) e2 + rho e2 = e2
    # So 2 e^2 + (e2 - 2 - 3 rho (e2 - 1)) e - e2 = 0.
    B_br = e2 - 2 - 3 * rho_a * (e2 - 1)
    eps_br = (-B_br + (B_br**2 + 8 * e2).sqrt()) / 4
    # Verify Bruggeman residual == 0.
    res_br = (1 - rho_a) * (1 - eps_br) / (1 + 2 * eps_br) + rho_a * (e2 - eps_br) / (e2 + 2 * eps_br)
    assert abs(res_br) < arb("1e-75")

    return {
        "symbolic_checks_passed": True,
        "n": 3.0,
        "rho": 0.44,
        "eps_contrast": 9.0,
        "harmonic_shift_m": arb_str(2 * e2 / (e2 + 1)),
        "sharp_max_fL_bare": arb_str(ratio_bound),
        "sharp_max_fL_eps_ratio": arb_str(fL_eps_max_a),
        "sharp_max_fL_eps_tilde": arb_str(ratio_bound),
        "sharp_max_fL_bare_attained_at_rho": arb_str(e2 / (e2 + 1)),
        "sharp_max_fL_eps_attained_at_rho": "0.5",
        "min_omegaT_sq_over_omega_sq": arb_str(1 / (1 + fL_eps_max_a)),
        "max_omega_sq_over_omegaT_sq": arb_str(1 + fL_eps_max_a),
        "planar_gap_normal_intensity_ratio_n4": arb_str(n_a**4),
        "laminate_rho_044": {
            "fL_bare": arb_str(fL_bare_lam_044),
            "fL_eps": arb_str(fL_eps_lam_044),
            "fL_eps_tilde": arb_str(fL_eps_tilde_lam_044),
            "eps_arith": arb_str(eps_arith_044),
            "n_arith": arb_str(eps_arith_044.sqrt()),
            "eps_harm": arb_str(eps_harm_044),
            "n_harm": arb_str(eps_harm_044.sqrt()),
            "eps_arith_over_eps_harm": arb_str(eps_arith_044 / eps_harm_044),
        },
        "effective_media_rho_044": {
            "eps_MG": arb_str(eps_mg),
            "n_MG": arb_str(eps_mg.sqrt()),
            "eps_Bruggeman": arb_str(eps_br),
            "n_Bruggeman": arb_str(eps_br.sqrt()),
            "Bruggeman_residual_bound": str(abs(res_br)),
        },
    }


def sph_j_y_h(l: int, z: acb) -> tuple[acb, acb, acb, acb, acb, acb]:
    """Return j_l(z), (z j_l(z))', y_l(z), (z y_l(z))', h_l^(1)(z), (z h_l^(1)(z))' in acb."""
    # Exact closed-form spherical Bessel for l = 0, 1, 2, 3, 4 (zero special-fn quirks!).
    s = z.sin()
    c = z.cos()
    # j_l via upward recurrence from j_0, j_1 (exact in high-precision acb for |z| >= 0.05).
    j = [s / z, s / z**2 - c / z]
    y = [-c / z, -c / z**2 - s / z]
    for k in range(1, l + 1):
        j.append((2 * k + 1) / z * j[k] - j[k - 1])
        y.append((2 * k + 1) / z * y[k] - y[k - 1])
    jl, yl = j[l], y[l]
    # Riccati-Bessel derivative: (z f_l(z))' = z f_{l-1}(z) - l f_l(z) (for l >= 1).
    if l == 0:
        psi_p = c
        chi_p = s
    else:
        psi_p = z * j[l - 1] - l * jl
        chi_p = z * y[l - 1] - l * yl
    hl = jl + acb(0, 1) * yl
    xi_p = psi_p + acb(0, 1) * chi_p
    return jl, psi_p, yl, chi_p, hl, xi_p


def mie_ab(l: int, x: acb, m: acb) -> tuple[acb, acb]:
    """Exact Mie scattering coefficients a_l (electric), b_l (magnetic) for sphere."""
    mx = m * x
    jl_x, psi_p_x, _, _, hl_x, xi_p_x = sph_j_y_h(l, x)
    jl_mx, psi_p_mx, _, _, _, _ = sph_j_y_h(l, mx)
    psi_x = x * jl_x
    psi_mx = mx * jl_mx
    xi_x = x * hl_x
    num_a = m * psi_mx * psi_p_x - psi_x * psi_p_mx
    den_a = m * psi_mx * xi_p_x - xi_x * psi_p_mx
    num_b = psi_mx * psi_p_x - m * psi_x * psi_p_mx
    den_b = psi_mx * xi_p_x - m * xi_x * psi_p_mx
    return num_a / den_a, num_b / den_b


def mie_den(kind: str, l: int, x: acb, m: acb) -> acb:
    mx = m * x
    jl_x, psi_p_x, _, _, hl_x, xi_p_x = sph_j_y_h(l, x)
    jl_mx, psi_p_mx, _, _, _, _ = sph_j_y_h(l, mx)
    psi_x = x * jl_x
    psi_mx = mx * jl_mx
    xi_x = x * hl_x
    if kind == "a":
        return m * psi_mx * xi_p_x - xi_x * psi_p_mx
    return psi_mx * xi_p_x - m * xi_x * psi_p_mx


def find_complex_root(func, z0: acb, iters: int = 30) -> acb:
    z = acb(z0.real.mid(), z0.imag.mid())
    eps = acb("1e-30")
    for _ in range(iters):
        f = func(z)
        if abs(f) < arb("1e-60"):
            break
        df = (func(z + eps) - func(z - eps)) / (2 * eps)
        step = f / df
        if abs(step) > arb("0.3"):
            step = step * (arb("0.3") / abs(step))
        zn = z - step
        # Re-center the iterate ball so repeated FD evaluations don't inflate radius;
        # final residual is strictly evaluated in full Arb interval-ball arithmetic.
        z = acb(zn.real.mid(), zn.imag.mid())
    return z


def mie_q_metrics(x_real: arb, m_real: arb, lmax: int = 8) -> dict:
    """Exact Q_ext, Q_sca, g_asym = <cos theta>, Q_tr = Q_sca*(1-g) for lossless sphere."""
    x = acb(x_real)
    m = acb(m_real)
    a_list = [acb(0)]
    b_list = [acb(0)]
    for l in range(1, lmax + 1):
        al, bl = mie_ab(l, x, m)
        a_list.append(al)
        b_list.append(bl)
    q_ext = arb(0)
    q_sca = arb(0)
    g_num = arb(0)
    for l in range(1, lmax + 1):
        w = arb(2 * l + 1)
        q_ext += w * (a_list[l].real + b_list[l].real)
        q_sca += w * (abs(a_list[l]) ** 2 + abs(b_list[l]) ** 2)
    for l in range(1, lmax):
        t1 = arb(l * (l + 2)) / arb(l + 1) * (
            a_list[l] * a_list[l + 1].conjugate() + b_list[l] * b_list[l + 1].conjugate()
        ).real
        t2 = arb(2 * l + 1) / arb(l * (l + 1)) * (a_list[l] * b_list[l].conjugate()).real
        g_num += t1 + t2
    pref = arb(2) / x_real**2
    q_ext *= pref
    q_sca *= pref
    g_asym = (arb(4) / (x_real**2 * q_sca)) * g_num
    q_tr = q_sca * (1 - g_asym)
    # Check optical theorem unitarity for lossless sphere: |Q_ext - Q_sca| ~ 0.
    unitarity_err = abs(q_ext - q_sca)
    assert unitarity_err < arb("1e-70"), f"Mie unitarity violated: {unitarity_err}"
    return {
        "kr": arb_str(x_real, 10),
        "Q_sca": arb_str(q_sca, 16),
        "g_asym": arb_str(g_asym, 16),
        "Q_tr": arb_str(q_tr, 16),
        "unitarity_err": str(unitarity_err),
        "a1_abs2": arb_str(abs(a_list[1]) ** 2, 14),
        "b1_abs2": arb_str(abs(b_list[1]) ** 2, 14),
        "a2_abs2": arb_str(abs(a_list[2]) ** 2, 14),
        "b2_abs2": arb_str(abs(b_list[2]) ** 2, 14),
    }


def mie_diff_xs(x_real: arb, m_real: arb, theta: arb, lmax: int = 8) -> arb:
    """Unpolarized differential scattering |S1|^2 + |S2|^2 at angle theta (for S(q) weighting)."""
    x = acb(x_real)
    m = acb(m_real)
    mu = theta.cos()
    # Bohren-Huffman pi_l and tau_l.
    pi = [arb(0), arb(1)]
    tau = [arb(0), mu]
    for l in range(2, lmax + 1):
        pi_l = ((2 * l - 1) * mu * pi[l - 1] - l * pi[l - 2]) / (l - 1)
        tau_l = l * mu * pi_l - (l + 1) * pi[l - 1]
        pi.append(pi_l)
        tau.append(tau_l)
    S1 = acb(0)
    S2 = acb(0)
    for l in range(1, lmax + 1):
        al, bl = mie_ab(l, x, m)
        fac = arb(2 * l + 1) / arb(l * (l + 1))
        S1 += fac * (al * pi[l] + bl * tau[l])
        S2 += fac * (al * tau[l] + bl * pi[l])
    return abs(S1) ** 2 + abs(S2) ** 2


def py_structure_factor(qd: arb, eta: arb) -> arb:
    """Exact closed-form Wertheim / Ashcroft-Lekner Percus-Yevick S(q; eta)."""
    lam1 = (1 + 2 * eta) ** 2 / (1 - eta) ** 4
    lam2 = -(1 + eta / 2) ** 2 / (1 - eta) ** 4
    alpha = lam1
    beta = -6 * eta * (1 + eta / 2) ** 2 / (1 - eta) ** 4
    gamma = eta * lam1 / 2
    if abs(qd) < arb("1e-8"):
        # Taylor limit -> S(0) = 1 / lam1 = (1-eta)^4 / (1+2eta)^2.
        return 1 / lam1
    s = qd.sin()
    c = qd.cos()
    # n * c(q) = -24 * eta * [ alpha*(sin - q*cos)/q^3
    #                          + beta*(2q*sin + (2 - q^2)*cos - 2)/q^4
    #                          + gamma*(-q^4*cos + 4*((3q^2 - 6)*cos + (q^3 - 6q)*sin + 6))/q^6 ]
    q = qd
    t1 = alpha * (s - q * c) / q**3
    t2 = beta * (2 * q * s + (2 - q**2) * c - 2) / q**4
    t3 = gamma * (-(q**4) * c + 4 * ((3 * q**2 - 6) * c + (q**3 - 6 * q) * s + 6)) / q**6
    nc = -24 * eta * (t1 + t2 + t3)
    return 1 / (1 - nc)


def theorem2_mie_shape_gap() -> dict:
    """Exact n=3 Mie QNM poles, spheroid depolarization anisotropy, and cross-pol."""
    m = acb(3)
    poles = {}
    guesses = [
        ("MD_b1", "b", 1, acb("1.00", "-0.12")),
        ("ED_a1", "a", 1, acb("1.30", "-0.26")),
        ("MQ_b2", "b", 2, acb("1.46", "-0.025")),
        ("EQ_a2", "a", 2, acb("1.82", "-0.08")),
        ("MO_b3", "b", 3, acb("1.87", "-0.004")),
    ]
    for name, kind, l, z0 in guesses:
        z = find_complex_root(lambda w, k=kind, ll=l: mie_den(k, ll, w, m), z0)
        res = abs(mie_den(kind, l, z, m))
        assert res < arb("1e-60"), f"Pole {name} did not converge: {res}"
        Q = -z.real / (2 * z.imag)
        poles[name] = {
            "kr_pole": acb_pair(z, 18),
            "Q": arb_str(Q, 16),
            "residual": str(res),
        }

    # Mie scan across kr_eq = 0.36 .. 1.60 (including converted arXiv:2605.25098 window [0.36, 0.45] and pulse center 0.58!).
    mie_scan = []
    for kr_100 in [36, 40, 41, 45, 50, 58, 62, 70, 78, 90, 100, 101, 110, 120, 135, 146, 150, 160]:
        mie_scan.append(mie_q_metrics(arb(kr_100) / 100, arb(3), lmax=8))

    # Exact prolate spheroid depolarization factors & cross-polarization ratio.
    # For aspect ratio u = a/b > 1 (prolate), eccentricity e = sqrt(1 - 1/u^2),
    # L_par = (1 - e^2)/e^3 * (atanh(e) - e), L_perp = (1 - L_par)/2.
    # SymPy sum rule check.
    Lp, Lt = sp.symbols("Lp Lt")
    eps_s = sp.symbols("eps_s", positive=True)
    # Polarizability alpha_i = V (eps - 1) / (1 + L_i (eps - 1)).
    # Orientation-averaged depolarized (VH) to polarized (VV) ratio in Rayleigh limit:
    # Let da = a_par - a_perp, a_bar = (a_par + 2 a_perp)/3.
    # For random SO(3) orientation:
    #   <|E_x|^2> proportional to a_bar^2 + (4/45) da^2  (VV)
    #   <|E_y|^2> proportional to (1/15) da^2             (VH)
    #   rho_VH = (1/15) da^2 / (a_bar^2 + (4/45) da^2) = 3 da^2 / (45 a_bar^2 + 4 da^2)
    # Verify exact SO(3) averages with SymPy!
    th, ph = sp.symbols("theta phi", real=True)
    # Unit vector n along symmetry axis in spherical coords.
    nx = sp.sin(th) * sp.cos(ph)
    ny = sp.sin(th) * sp.sin(ph)
    a_par, a_perp = sp.symbols("ap at", real=True)
    # alpha_xx = at + (ap - at) nx^2, alpha_yx = (ap - at) nx ny.
    axx = a_perp + (a_par - a_perp) * nx**2
    ayx = (a_par - a_perp) * nx * ny
    w_sph = sp.sin(th) / (4 * sp.pi)
    avg_xx2 = sp.simplify(sp.integrate(sp.integrate(axx**2 * w_sph, (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)))
    avg_yx2 = sp.simplify(sp.integrate(sp.integrate(ayx**2 * w_sph, (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)))
    a_bar = (a_par + 2 * a_perp) / 3
    da = a_par - a_perp
    assert sp.simplify(avg_xx2 - (a_bar**2 + sp.Rational(4, 45) * da**2)) == 0
    assert sp.simplify(avg_yx2 - sp.Rational(1, 15) * da**2) == 0
    # Maximum possible depolarization ratio (infinitely thin needle: a_perp/a_par -> 0) = 1/3.
    assert sp.simplify((avg_yx2 / avg_xx2).subs({a_perp: 0, a_par: 1}) - sp.Rational(1, 3)) == 0

    spheroids = []
    eps_val = arb(9)
    for u_str in ["1.0", "1.25", "1.5", "2.0", "3.0", "5.0"]:
        u = arb(u_str)
        if u == 1:
            L_par = arb(1) / 3
            L_perp = arb(1) / 3
            ap = (eps_val - 1) / (1 + L_par * (eps_val - 1))
            spheroids.append({
                "aspect_a_over_b": u_str,
                "L_par": arb_str(L_par, 16),
                "L_perp": arb_str(L_perp, 16),
                "alpha_par_over_V": arb_str(ap, 16),
                "alpha_perp_over_V": arb_str(ap, 16),
                "anisotropy_ratio_ap_over_at": "1.0",
                "rho_VH_depol": "0.0",
                "total_scat_enh_vs_sphere": "1.0",
            })
            continue
        e = (1 - 1 / u**2).sqrt()
        L_par = (1 - e**2) / e**3 * (e.atanh() - e)
        L_perp = (1 - L_par) / 2
        assert abs(L_par + 2 * L_perp - 1) < arb("1e-76")
        ap = (eps_val - 1) / (1 + L_par * (eps_val - 1))
        at = (eps_val - 1) / (1 + L_perp * (eps_val - 1))
        ab = (ap + 2 * at) / 3
        da_v = ap - at
        vv = ab**2 + arb(4) / 45 * da_v**2
        vh = arb(1) / 15 * da_v**2
        # Check enhancement of orientation-averaged |alpha|^2 vs equal-volume sphere.
        alpha_sph = 3 * (eps_val - 1) / (eps_val + 2)
        total_enh = (vv + 2 * vh) / alpha_sph**2
        spheroids.append({
            "aspect_a_over_b": u_str,
            "L_par": arb_str(L_par, 16),
            "L_perp": arb_str(L_perp, 16),
            "alpha_par_over_V": arb_str(ap, 16),
            "alpha_perp_over_V": arb_str(at, 16),
            "anisotropy_ratio_ap_over_at": arb_str(ap / at, 16),
            "rho_VH_depol": arb_str(vh / vv, 16),
            "total_scat_enh_vs_sphere": arb_str(total_enh, 16),
        })

    # Two-sphere quasistatic bispherical-multipole axial enhancement for n=3:
    # Exact Legendre/dipolar-quadrupolar series up to L=16 for two identical dielectric spheres
    # of radius r=1, center separation R = 2 + h/r, under axial field E0 z_hat (m=0).
    # Matrix equation for multipole moments q_l (l=1..L):
    #   q_l / alpha_l + (-1)^l * sum_{k=1}^L C(l+k, l) / R^{l+k+1} * q_k = delta_{l,1} * E0
    # where alpha_l = l*(eps-1) / (l*(eps+1) + 1) * r^{2l+1} (symmetric sign convention check!).
    # Verify alpha_1 = (eps-1)/(eps+2) * r^3, and check dipole-only dimer formula:
    #   q_1 (1/alpha_1 - 2/R^3) = E0  [for parallel axial dipoles, field of +p at +R is +2p/R^3!].
    # Notice sign: with potential phi_ext = -E0 z, induced potential outside sphere 1 is +sum q_l P_l/r^{l+1}.
    # At sphere 2 (z2 = z1 - R), P_l(z1)/r1^{l+1} expands in (-1)^k C(l+k, k) (z2^k / R^{l+k+1}) P_k!
    # Check l=k=1: C(2,1) = 2, field = -d(phi)/dz2 = -(-2 q_1/R^3) = +2 q_1/R^3 -> attractive/enhancing!
    # So sign in front of sum is MINUS for identical symmetry (q_l^(2) = (-1)^{l-1} q_l^(1))!
    # Check l=1, k=1: (-1)^{1-1} = +1 -> 1/alpha_1 - 2/R^3 = 1/alpha_eff. Positive enhancement!
    # Check l=1, k=2: z2 = +R from sphere 2's center? Put sphere 1 at z=0, sphere 2 at z=+R.
    # For sphere 1: P_1(cos th1)/r1^2 * (+1) -> at (0, R): phi1 = +q1/R^2; d/dz = -2q1/R^3.
    # General exact identity for identical spheres in symmetric axial E0 z_hat:
    # q_l^(2) = (-1)^{l+1} q_l^(1) (dipole z-even, quadrupole z-odd, etc.)!
    # Expansion of P_k(cos th2)/r2^{k+1} around z1=0 (with z2 = z1 - R):
    #   sum_{l=0}^inf (-1)^k C(l+k, l) r1^l P_l(cos th1) / R^{l+k+1}.
    # Verify k=1: 1/(R - z1)^2 = sum (l+1) z1^l / R^{l+2}; d/dz gives +(l+1)/R^{l+2};
    # with phi2 = q1^(2) * (+1)/(z1-R)^2 * (-1) (since cos th2 = -1 on z1<R):
    #   phi2 = -q1^(2) * sum (l+1) z1^l / R^{l+2} = -q1^(1) * sum (l+1) z1^l / R^{l+2}.
    # And boundary condition on sphere 1: phi_in = phi_ext + phi2 + phi1,
    #   q_l = -alpha_l * (coeff of r1^l P_l in phi_ext + phi2).
    # For phi_ext = -E0 z1 -> coeff of z1 is -E0, so q1 = +alpha_1 * (E0 + sum_{k} C(1+k,1) q_k / R^{k+2})!
    # Check general k: on axis z1 < R, r2 = R - z1, cos th2 = -1, so
    #   P_k(cos th2) / r2^{k+1} = (-1)^k / (R - z1)^{k+1} = (-1)^k sum_l C(l+k, l) z1^l / R^{l+k+1}.
    # Multiply by q_k^(2) = (-1)^{k+1} q_k^(1) -> (-1)^{2k+1} = -1 for ALL k!
    # Thus coeff of r1^l P_l in phi2 is -sum_k C(l+k, l) q_k^(1) / R^{l+k+1}.
    # Therefore: q_l / alpha_l - sum_{k=1}^L C(l+k, l) q_k / R^{l+k+1} = delta_{l,1} E0  for ALL l>=1!
    # Exact check! Plus transverse (x-hat, m=1) mode has opposite sign (suppressing) for dipole:
    #   q_l / alpha_l + sum_{k=1}^L ... (specifically dipole: 1/alpha_1 + 1/R^3).
    dimer_gaps = []
    eps_d = 9.0
    L_mp = 64
    alpha_mp = [0.0] + [l * (eps_d - 1.0) / (l * (eps_d + 1.0) + 1.0) for l in range(1, L_mp + 1)]
    import numpy as np

    for h_str in ["2.0", "1.0", "0.5", "0.2", "0.1", "0.05", "0.02", "0.01"]:
        h = float(h_str)
        R = 2.0 + h
        A = np.zeros((L_mp, L_mp), dtype=np.float64)
        rhs = np.zeros(L_mp, dtype=np.float64)
        rhs[0] = 1.0
        for l in range(1, L_mp + 1):
            A[l - 1, l - 1] = 1.0 / alpha_mp[l]
            for k in range(1, L_mp + 1):
                logc = math.lgamma(l + k + 1) - math.lgamma(l + 1) - math.lgamma(k + 1)
                A[l - 1, k - 1] -= math.exp(logc - (l + k + 1) * math.log(R))
        q = np.linalg.solve(A, rhs)
        E_gap_mid = 1.0 + 2.0 * sum((l + 1) * q[l - 1] / ((R / 2.0) ** (l + 2)) for l in range(1, L_mp + 1))
        alpha_perp_eff = 1.0 / (1.0 / alpha_mp[1] + 1.0 / R**3)
        dimer_gaps.append({
            "gap_h_over_r": h_str,
            "alpha_par_eff_over_alpha1": f"{q[0] / alpha_mp[1]:.10f}",
            "alpha_perp_dip_over_alpha1": f"{alpha_perp_eff / alpha_mp[1]:.10f}",
            "E_gap_midpoint_over_E0": f"{E_gap_mid:.10f}",
            "I_gap_midpoint_over_I0": f"{E_gap_mid**2:.10f}",
            "gap_I_vs_planar_n4_81": f"{E_gap_mid**2 / 81.0:.10f}",
        })

    return {
        "mie_poles_n3": poles,
        "mie_scan_n3": mie_scan,
        "spheroid_depolarization_n3": spheroids,
        "dimer_quasistatic_axial_n3_L64": dimer_gaps,
        "sympy_SO3_crosspol_verified": True,
        "max_rayleigh_depol_ratio": "1/3",
    }


def theorem3_sro_and_extrapolation() -> dict:
    """Exact Wertheim-PY S(q; eta), correlated transport ratio, and Zhu-Pine-Weitz z_e/l*."""
    # Symbolic check of S_PY(0; eta) = (1-eta)^4 / (1+2eta)^2 and contact check.
    eta_s, q_s = sp.symbols("eta q", positive=True)
    # Check small-q expansion of py_structure_factor numerically vs exact limit at 80 dps.
    results_eta = {}
    for eta_str in ["0.0", "0.20", "0.35", "0.44", "0.50", "0.5540875"]:
        eta = arb(eta_str)
        S0 = (1 - eta) ** 4 / (1 + 2 * eta) ** 2
        S0_lim = py_structure_factor(arb("1e-7"), eta)
        assert abs(S0 - S0_lim) < arb("1e-12"), f"S(0) limit mismatch at eta={eta_str}"
        # Find maximum of S_PY(qd; eta) on qd in [5.5, 8.5].
        best_q, best_S = arb(0), arb(0)
        if eta > 0:
            for k in range(550, 851):
                qv = arb(k) / 100
                sv = py_structure_factor(qv, eta)
                if sv > best_S:
                    best_S, best_q = sv, qv
            # Refine peak by golden-section search.
            lo, hi = best_q - arb("0.02"), best_q + arb("0.02")
            phi = (arb(5).sqrt() - 1) / 2
            for _ in range(40):
                m1 = hi - phi * (hi - lo)
                m2 = lo + phi * (hi - lo)
                if py_structure_factor(m1, eta) < py_structure_factor(m2, eta):
                    lo = m1
                else:
                    hi = m2
            best_q = (lo + hi) / 2
            best_S = py_structure_factor(best_q, eta)
        results_eta[eta_str] = {
            "S_0": arb_str(S0, 16),
            "suppression_vs_Poisson": arb_str(1 / S0, 16),
            "q_max_d": arb_str(best_q, 14),
            "S_max": arb_str(best_S, 14),
        }

    # Correlated transport ratio l*_PY / l*_Poisson using exact Mie differential cross-section
    # at n=3, eta=0.44, with wavevector k_eff = n_eff * k0 (tested for n_eff=1.87 and n_eff=1.715 Bruggeman).
    # Integral: I_tr(S) = int_0^pi (|S1|^2 + |S2|^2) * S(2 k_eff r * 2 sin(theta/2); eta) * (1 - cos th) sin th dth.
    # Ratio l*_PY / l*_Poisson = I_tr(1) / I_tr(S_PY).
    # Use 64-point Gauss-Legendre quadrature (exact to >1e-12 for smooth integrand).
    import numpy as np

    nodes, weights = np.polynomial.legendre.leggauss(64)
    # Map [-1, 1] -> [0, pi].
    thetas = 0.5 * math.pi * (nodes + 1.0)
    w_th = 0.5 * math.pi * weights
    eta_044 = arb("0.44")
    eta_gap = arb("0.44") * arb("1.08") ** 3  # hard_sphere_gap r_excl = 1.08 r
    sro_transport = []
    for n_eff_str in ["1.0", "1.7146", "1.87"]:
        n_eff = arb(n_eff_str)
        for kr_str in ["0.36", "0.41", "0.45", "0.58", "0.62", "0.70", "0.78", "1.00", "1.20"]:
            kr = arb(kr_str)
            i_poi = arb(0)
            i_py = arb(0)
            i_py_gap = arb(0)
            for th_f, wt_f in zip(thetas, w_th):
                th = arb(float(th_f))
                wt = arb(float(wt_f))
                diff = mie_diff_xs(kr, arb(3), th, lmax=8)
                ker = diff * (1 - th.cos()) * th.sin() * wt
                qd = 4 * n_eff * kr * (th / 2).sin()  # q * d = 2 k_eff * (2r) * sin(th/2)
                s_py = py_structure_factor(qd, eta_044)
                s_gap = py_structure_factor(qd, eta_gap)
                i_poi += ker
                i_py += ker * s_py
                i_py_gap += ker * s_gap
            sro_transport.append({
                "n_eff": n_eff_str,
                "kr": kr_str,
                "2keff_d": arb_str(4 * n_eff * kr, 10),
                "lstar_PY044_over_Poisson": arb_str(i_poi / i_py, 12),
                "lstar_PYgap_over_Poisson": arb_str(i_poi / i_py_gap, 12),
                "lstar_PYgap_over_PY044": arb_str(i_py / i_py_gap, 12),
            })

    # Exact Zhu-Pine-Weitz (1991) angle-averaged Fresnel reflectance R(n_eff) and z_e/l*.
    # For internal incidence from medium n_eff > 1 to air (n0 = 1):
    #   R_s(mu) = ((n mu - mu_t)/(n mu + mu_t))^2, R_p(mu) = ((mu - n mu_t)/(mu + n mu_t))^2
    #   for mu > mu_c = sqrt(1 - 1/n^2), else R = 1 (total internal reflection).
    #   C_1 = int_0^1 2 mu R(mu) dmu, C_2 = int_0^1 3 mu^2 R(mu) dmu
    #   R_bar = (3 C_2 + 2 C_1) / (3 C_2 - 2 C_1 + 2), z_e/l* = (2/3) * (1 + R_bar)/(1 - R_bar).
    # Wait: check exact Zhu-Pine-Weitz (1991) Eq. (2)-(4)!
    #   R_eff = (3 C_2 + 2 C_1) / (3 C_2 - 2 C_1 + 2)  <-- check at R=0: C1=C2=0 -> R_eff=0, z_e/l* = 2/3!
    #   Check exact identity: (1 + R_eff)/(1 - R_eff) = (1 + 3 C_2)/(1 - 2 C_1)?
    #   Verify: (3C2 - 2C1 + 2 + 3C2 + 2C1) / (3C2 - 2C1 + 2 - 3C2 - 2C1) = (2 + 6C2)/(2 - 4C1) = (1 + 3C2)/(1 - 2C1)!
    #   WAIT: check C_1, C_2 sign in flux boundary condition!
    #   Diffuse flux J_+(0) = int_{mu>0} mu I(0, mu) dmu = int_0^1 mu (I_0 + 3 mu J_1) dmu = I_0/2 + J_1 = J_-(0) * R_eff.
    #   Wait: J_-(0) = int_{mu>0} mu (I_0 - 3 mu J_1) dmu = I_0/2 - J_1.
    #   With exact Fresnel R(mu): J_+(0) = int_0^1 mu R(mu) (I_0 - 3 mu J_1) dmu = (C_1/2) I_0 - C_2 J_1.
    #   Equate to I_0/2 + J_1:  I_0/2 * (1 - C_1) = -J_1 * (1 + C_2) => I_0 / (-J_1) = 2 (1 + C_2)/(1 - C_1).
    #   Since J_1 = -(l*/3) dI_0/dz, z_e = I_0 / (dI_0/dz) = (l*/3) * 2 (1 + C_2)/(1 - C_1) = (2/3) l* (1 + C_2)/(1 - C_1)!
    #   And equating (1 + R_eff)/(1 - R_eff) = (1 + C_2)/(1 - C_1) gives R_eff = (C_2 + C_1)/(2 + C_2 - C_1)!
    #   Check Zhu-Pine-Weitz definitions: C_1 = 2 int_0^1 mu R(mu) dmu, C_2 = 3 int_0^1 mu^2 R(mu) dmu.
    #   Let's check R(mu)=const=R: C_1 = R, C_2 = R -> (1+R)/(1-R) -> EXACT!!
    #   CHECK WITH R_s, R_p integrated via 128-pt GL split at mu_c!
    n128, w128 = np.polynomial.legendre.leggauss(128)

    def fresnel_ze(n_val: arb) -> dict:
        mu_c = (1 - 1 / n_val**2).sqrt()
        # Total internal reflection contribution [0, mu_c]: R = 1.
        C1_tir = mu_c**2
        C2_tir = mu_c**3
        # Transmission window [mu_c, 1]: integrate with 128-pt GL.
        C1_tr = arb(0)
        C2_tr = arb(0)
        half = (1 - mu_c) / 2
        mid = (1 + mu_c) / 2
        for xf, wf in zip(n128, w128):
            mu = mid + half * arb(float(xf))
            wt = half * arb(float(wf))
            mu_t = (1 - n_val**2 * (1 - mu**2)).sqrt()
            rs = ((n_val * mu - mu_t) / (n_val * mu + mu_t)) ** 2
            rp = ((mu - n_val * mu_t) / (mu + n_val * mu_t)) ** 2
            rm = (rs + rp) / 2
            C1_tr += 2 * mu * rm * wt
            C2_tr += 3 * mu**2 * rm * wt
        C1 = C1_tir + C1_tr
        C2 = C2_tir + C2_tr
        ze_over_lstar = (arb(2) / 3) * (1 + C2) / (1 - C1)
        R_eff = (C2 + C1) / (2 + C2 - C1)
        # Check algebraic equivalence.
        assert abs((arb(2) / 3) * (1 + R_eff) / (1 - R_eff) - ze_over_lstar) < arb("1e-75")
        return {
            "n_eff": arb_str(n_val, 10),
            "mu_c": arb_str(mu_c, 14),
            "C1": arb_str(C1, 14),
            "C2": arb_str(C2, 14),
            "R_eff": arb_str(R_eff, 14),
            "z_e_over_lstar": arb_str(ze_over_lstar, 14),
        }

    # Check exact bias of 2605.25098 Eq. for D = L^2 s / pi^2 -> kl*_eff = 3 k n_eff D / c = 1.21.
    # Let kl*_uncorr = 1.21, kL = X_L = 16 (at kr = 1 -> kL = 16).
    # True relation: kl*_true = kl*_uncorr * ((kL + 2 (z_e/l*) kl*_true) / kL)^2 !
    # Solve exact quadratic for y = kl*_true!
    fresnel_table = []
    for n_s in ["1.0", "1.5363", "1.7146", "1.87", "2.1260"]:
        row = fresnel_ze(arb(n_s))
        ze_r = arb(row["z_e_over_lstar"])
        if n_s == "1.0":
            # Also show zero-reflection baseline.
            pass
        # Solve y = u * (1 + 2 * ze_r * y / X_L)^2 with u = 1.21, X_L = 16.
        u = arb("1.21")
        XL = arb(16)
        a_q = u * (2 * ze_r / XL) ** 2
        b_q = 2 * u * (2 * ze_r / XL) - 1
        c_q = u
        disc = b_q**2 - 4 * a_q * c_q
        if disc >= 0:
            y_sol = (-b_q - disc.sqrt()) / (2 * a_q)
            row["kl_true_if_XL16_uncorr121"] = arb_str(y_sol, 12)
            row["D_bias_factor_Leff_over_L_sq"] = arb_str((1 + 2 * ze_r * y_sol / XL) ** 2, 12)
        else:
            row["kl_true_if_XL16_uncorr121"] = "no_real_root_self_consistent_check_XL_units"
            row["D_bias_factor_Leff_over_L_sq"] = "NA"
        # Also test if X_L = 16 means 16*2 = 32 in kr (diameter units) or 16*2pi (wavelength units).
        for label, xl_val in [("XL32", arb(32)), ("XL100p5", 16 * 2 * arb.pi())]:
            a2 = u * (2 * ze_r / xl_val) ** 2
            b2 = 2 * u * (2 * ze_r / xl_val) - 1
            d2 = b2**2 - 4 * a2 * u
            if d2 >= 0:
                ys = (-b2 - d2.sqrt()) / (2 * a2)
                row[f"kl_true_{label}"] = arb_str(ys, 10)
            else:
                row[f"kl_true_{label}"] = "no_real_root"
        fresnel_table.append(row)

    # Check exact arithmetic of Zhu-Pine-Weitz self-consistency discriminant threshold!
    # Discriminant >= 0 iff 4 * u * (2 * ze_r / XL) <= 1, i.e. kl*_uncorr <= XL / (8 z_e/l*)!
    # Explicit conversion of arXiv:2605.25098 size parameter (defined using circumscribing radius r_circ)
    # to volume-equivalent radius r_eq using Fig1.ply measured ratio r_eq / r_circ = 0.579378.
    r_ratio = arb("0.579378")
    return {
        "percus_yevick_S": results_eta,
        "sro_transport_mie_n3": sro_transport,
        "fresnel_extrapolation_audit": fresnel_table,
        "reference_radius_conversion": {
            "source_r_definition": "circumscribing sphere radius r_circ (arXiv:2605.25098 line 142)",
            "r_eq_over_r_circ_fig1": arb_str(r_ratio, 6),
            "kr_circ_window": ["0.62", "0.78"],
            "kr_eq_window": [arb_str(arb("0.62") * r_ratio, 6), arb_str(arb("0.78") * r_ratio, 6)],
            "kr_circ_center_100_as_kr_eq": arb_str(arb("1.00") * r_ratio, 6),
            "kL_16_at_kr_circ_070": arb_str(arb("0.70") * arb(16), 6),
            "note": "Primary 72 FDTD runs probe kr_eq in [0.45, 1.35] and do NOT cover [0.359, 0.452]; supplementary low-kr_eq runs probe [0.25, 0.65].",
        },
    }


def main() -> None:
    out_dir = Path(__file__).resolve().parent
    data = {
        "arb_dps": ctx.dps,
        "theorem1_helmholtz_hodge": theorem1_helmholtz_hodge(),
        "theorem2_mie_shape_gap": theorem2_mie_shape_gap(),
        "theorem3_sro_and_extrapolation": theorem3_sro_and_extrapolation(),
    }
    out_path = out_dir / "analytic_results.json"
    out_path.write_text(json.dumps(data, indent=2) + "\n")
    print(f"Wrote {out_path}")
    t1 = data["theorem1_helmholtz_hodge"]
    print(f"T1 sharp max fL_bare = {t1['sharp_max_fL_bare']} (attained rho={t1['sharp_max_fL_bare_attained_at_rho']})")
    print(f"T1 laminate rho=0.44: fL_bare={t1['laminate_rho_044']['fL_bare']}, fL_eps={t1['laminate_rho_044']['fL_eps']}")
    print("T2 Mie poles n=3:")
    for k, v in data["theorem2_mie_shape_gap"]["mie_poles_n3"].items():
        print(f"  {k}: kr={v['kr_pole']}  Q={v['Q']}")
    print("T2 Dimer axial gap n=3 (L=64):")
    for row in data["theorem2_mie_shape_gap"]["dimer_quasistatic_axial_n3_L64"]:
        print(f"  h/r={row['gap_h_over_r']}: alpha_eff/alpha1={row['alpha_par_eff_over_alpha1']}  E_gap={row['E_gap_midpoint_over_E0']}")
    print("T3 PY S(q) at rho=0.44:", data["theorem3_sro_and_extrapolation"]["percus_yevick_S"]["0.44"])
    print("T3 Fresnel extrapolation audit:")
    for r in data["theorem3_sro_and_extrapolation"]["fresnel_extrapolation_audit"]:
        print(f"  n={r['n_eff']}: R_eff={r['R_eff'][:8]}  ze/l*={r['z_e_over_lstar'][:8]}  kl_true(XL16)={r['kl_true_if_XL16_uncorr121']}  kl_true(XL32)={r['kl_true_XL32']}")


if __name__ == "__main__":
    main()
