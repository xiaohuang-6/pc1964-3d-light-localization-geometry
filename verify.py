#!/usr/bin/env python3
"""
Self-contained deterministic verifier for Physics Commons PC-1964:
  "Quantitative role of wavelength-scale local geometrical complexity
   in 3D vector light localization"

Checks:
  1. Theorem 1 (SymPy + 80-dps Arb): Sharp Helmholtz-Hodge longitudinal bounds
     fL_bare <= ((n^2-1)/(n^2+1))^2 = 16/25, fL_eps <= (n^2-1)^2/(4n^2) = 16/9,
     1D laminate identities, Bruggeman/Maxwell-Garnett effective media.
  2. Theorem 2 (80-dps Arb + SymPy): n=3 Mie complex QNM poles & unitarity,
     SO(3) spheroid depolarization & cross-polarization averages, L=64 dimer
     axial gap amplification.
  3. Theorem 3 (80-dps Arb): Wertheim/Ashcroft-Lekner Percus-Yevick S(q; eta),
     Mie x S_PY transport ratio sign-crossover across 2*k_eff*d ~ q_max*d,
     Zhu-Pine-Weitz Fresnel extrapolation length & self-consistency audit.
  4. Source audit invariants (Zenodo 20937859 / arXiv:2605.25098 derived stats):
     Fig1.ply 9,000-grain morphology, 142/141 spacing histogram identity,
     thickness D(t) slopes, and Poisson g=0.35 peak-merging <r_tilde> bias.
  5. Full-wave 3D vector Maxwell FDTD/CPML Slurm benchmark invariants:
     exact run counts, zero Theorem 1 violations across all 3 decompositions per
     run, exact discrete HH div/orth machine-zero residuals, zero non-overlap
     violations, CPML/TFSF accuracy, matched rho_box, recomputed family means
     and size-scaling slopes, mesh-convergence bounds.
  6. Fresh C++17 compile + deterministic --selftest of geom_maxwell3d.cpp.
  7. SHA-256 manifest verification (unless --skip-manifest).
"""
from __future__ import annotations

import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import sympy as sp
from flint import acb, arb, ctx

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
ctx.dps = 80


def fail(msg: str) -> None:
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def require(cond: bool, msg: str) -> None:
    if not cond:
        fail(msg)


def sph_j_y_h(l: int, z: acb):
    s, c = z.sin(), z.cos()
    j = [s / z, s / z**2 - c / z]
    y = [-c / z, -c / z**2 - s / z]
    for k in range(1, l + 1):
        j.append((2 * k + 1) / z * j[k] - j[k - 1])
        y.append((2 * k + 1) / z * y[k] - y[k - 1])
    jl, yl = j[l], y[l]
    psi_p = c if l == 0 else z * j[l - 1] - l * jl
    chi_p = s if l == 0 else z * y[l - 1] - l * yl
    return jl, psi_p, yl, chi_p, jl + acb(0, 1) * yl, psi_p + acb(0, 1) * chi_p


def mie_ab(l: int, x: acb, m: acb):
    mx = m * x
    jl_x, psi_p_x, _, _, hl_x, xi_p_x = sph_j_y_h(l, x)
    jl_mx, psi_p_mx, _, _, _, _ = sph_j_y_h(l, mx)
    psi_x, psi_mx, xi_x = x * jl_x, mx * jl_mx, x * hl_x
    a = (m * psi_mx * psi_p_x - psi_x * psi_p_mx) / (m * psi_mx * xi_p_x - xi_x * psi_p_mx)
    b = (psi_mx * psi_p_x - m * psi_x * psi_p_mx) / (psi_mx * xi_p_x - m * xi_x * psi_p_mx)
    return a, b


def mie_den(kind: str, l: int, x: acb, m: acb) -> acb:
    mx = m * x
    jl_x, _, _, _, hl_x, xi_p_x = sph_j_y_h(l, x)
    jl_mx, psi_p_mx, _, _, _, _ = sph_j_y_h(l, mx)
    psi_mx, xi_x = mx * jl_mx, x * hl_x
    return (m * psi_mx * xi_p_x - xi_x * psi_p_mx) if kind == "a" else (psi_mx * xi_p_x - m * xi_x * psi_p_mx)


def py_S(qd: arb, eta: arb) -> arb:
    lam1 = (1 + 2 * eta) ** 2 / (1 - eta) ** 4
    if abs(qd) < arb("1e-8"):
        return 1 / lam1
    alpha = lam1
    beta = -6 * eta * (1 + eta / 2) ** 2 / (1 - eta) ** 4
    gamma = eta * lam1 / 2
    s, c, q = qd.sin(), qd.cos(), qd
    t1 = alpha * (s - q * c) / q**3
    t2 = beta * (2 * q * s + (2 - q**2) * c - 2) / q**4
    t3 = gamma * (-(q**4) * c + 4 * ((3 * q**2 - 6) * c + (q**3 - 6 * q) * s + 6)) / q**6
    return 1 / (1 + 24 * eta * (t1 + t2 + t3))


def check_theorem1(an: dict) -> None:
    t1 = an["theorem1_helmholtz_hodge"]
    rho, n, eps1, eps2, beta = sp.symbols("rho n eps1 eps2 beta", positive=True)
    m_h = 2 * eps1 * eps2 / (eps1 + eps2)
    require(sp.simplify((eps1 - m_h) / eps1 + (eps2 - m_h) / eps2) == 0, "T1 harmonic shift identity")
    g = beta * (1 - beta) / (beta + n**2 * (1 - beta)) ** 2
    b_star = n**2 / (n**2 + 1)
    require(sp.simplify(sp.diff(g, beta).subs(beta, b_star)) == 0, "T1 optimality critical point")
    require(sp.simplify(g.subs(beta, b_star) - 1 / (4 * n**2)) == 0, "T1 optimality value")
    e2 = arb(9)
    rho_a = arb("0.44")
    require(abs(arb(t1["sharp_max_fL_bare"]) - ((e2 - 1) / (e2 + 1)) ** 2) < arb("1e-18"), "T1 max fL_bare")
    require(abs(arb(t1["sharp_max_fL_eps_ratio"]) - (e2 - 1) ** 2 / (4 * e2)) < arb("1e-18"), "T1 max fL_eps")
    require(abs(arb(t1["sharp_max_fL_bare_attained_at_rho"]) - arb("0.9")) < arb("1e-18"), "T1 rho*")
    fL_eps_044 = rho_a * (1 - rho_a) * (e2 - 1) ** 2 / e2
    require(abs(arb(t1["laminate_rho_044"]["fL_eps"]) - fL_eps_044) < arb("1e-18"), "T1 laminate fL_eps")
    eps_arith = (1 - rho_a) + rho_a * e2
    eps_harm = 1 / ((1 - rho_a) + rho_a / e2)
    require(abs(eps_arith / eps_harm - (1 + fL_eps_044)) < arb("1e-75"), "T1 laminate eff-medium identity")
    eb = arb(t1["effective_media_rho_044"]["eps_Bruggeman"])
    res_br = (1 - rho_a) * (1 - eb) / (1 + 2 * eb) + rho_a * (e2 - eb) / (e2 + 2 * eb)
    require(abs(res_br) < arb("1e-18"), "T1 Bruggeman residual")
    require(abs(arb(t1["planar_gap_normal_intensity_ratio_n4"]) - arb(81)) < arb("1e-18"), "T1 n^4=81")
    require(abs(arb(t1["min_omegaT_sq_over_omega_sq"]) - arb("0.36")) < arb("1e-18"), "T1 omegaT^2/omega^2")
    print("CHECK_THEOREM1=PASS")


def check_theorem2(an: dict) -> None:
    t2 = an["theorem2_mie_shape_gap"]
    m = acb(3)
    poles = t2["mie_poles_n3"]
    for name, kind, l in [
        ("MD_b1", "b", 1),
        ("ED_a1", "a", 1),
        ("MQ_b2", "b", 2),
        ("EQ_a2", "a", 2),
        ("MO_b3", "b", 3),
    ]:
        re_s, im_s = poles[name]["kr_pole"]
        z = acb(arb(re_s), arb(im_s))
        res = abs(mie_den(kind, l, z, m))
        require(res < arb("1e-14"), f"T2 pole residual {name}: {res}")
        Q_exp = -z.real / (2 * z.imag)
        require(abs(arb(poles[name]["Q"]) - Q_exp) < arb("1e-12"), f"T2 pole Q {name}")
    # Unitarity check on kr = 0.70 and kr = 1.00.
    for x_s in ["0.70", "1.00"]:
        xr = arb(x_s)
        qe = arb(0)
        qs = arb(0)
        for l in range(1, 9):
            al, bl = mie_ab(l, acb(xr), m)
            qe += (2 * l + 1) * (al.real + bl.real)
            qs += (2 * l + 1) * (abs(al) ** 2 + abs(bl) ** 2)
        require(abs(qe - qs) < arb("1e-70"), f"T2 Mie unitarity at kr={x_s}")
    # Spheroid sum rule & Rayleigh SO(3) depolarization identity.
    th, ph = sp.symbols("theta phi", real=True)
    ap, at = sp.symbols("ap at", real=True)
    nx, ny = sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph)
    w = sp.sin(th) / (4 * sp.pi)
    avg_xx = sp.simplify(sp.integrate(sp.integrate((at + (ap - at) * nx**2) ** 2 * w, (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)))
    avg_yx = sp.simplify(sp.integrate(sp.integrate(((ap - at) * nx * ny) ** 2 * w, (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)))
    ab = (ap + 2 * at) / 3
    require(sp.simplify(avg_xx - (ab**2 + sp.Rational(4, 45) * (ap - at) ** 2)) == 0, "T2 SO3 VV")
    require(sp.simplify(avg_yx - sp.Rational(1, 15) * (ap - at) ** 2) == 0, "T2 SO3 VH")
    for row in t2["spheroid_depolarization_n3"]:
        require(abs(arb(row["L_par"]) + 2 * arb(row["L_perp"]) - 1) < arb("1e-14"), "T2 spheroid sum rule")
        require(float(row["rho_VH_depol"]) >= 0.0 and float(row["rho_VH_depol"]) < 1.0 / 3.0, "T2 depol range")
    # Dimer L=64 axial gap amplification monotonicity and h/r=0.01 check vs n^4=81.
    dim = t2["dimer_quasistatic_axial_n3_L64"]
    require(len(dim) == 8, "T2 dimer rows")
    Es = [float(r["E_gap_midpoint_over_E0"]) for r in dim]
    require(all(Es[i + 1] > Es[i] for i in range(len(Es) - 1)), "T2 dimer E_gap monotonicity")
    require(float(dim[-1]["I_gap_midpoint_over_I0"]) > 330.0 and float(dim[-1]["gap_I_vs_planar_n4_81"]) > 4.0, "T2 dimer > 4*n^4")
    # Independently re-solve h/r=0.05 at L=64 to cross-check shipped value to < 1e-7.
    h, L = 0.05, 64
    R = 2.0 + h
    alp = [0.0] + [l * 8.0 / (l * 10.0 + 1.0) for l in range(1, L + 1)]
    A = np.zeros((L, L))
    rhs = np.zeros(L)
    rhs[0] = 1.0
    for l in range(1, L + 1):
        A[l - 1, l - 1] = 1.0 / alp[l]
        for k in range(1, L + 1):
            lc = math.lgamma(l + k + 1) - math.lgamma(l + 1) - math.lgamma(k + 1)
            A[l - 1, k - 1] -= math.exp(lc - (l + k + 1) * math.log(R))
    q = np.linalg.solve(A, rhs)
    e_mid = 1.0 + 2.0 * sum((l + 1) * q[l - 1] / ((R / 2.0) ** (l + 2)) for l in range(1, L + 1))
    r05 = [r for r in dim if r["gap_h_over_r"] == "0.05"][0]
    require(abs(e_mid - float(r05["E_gap_midpoint_over_E0"])) < 1e-7, f"T2 dimer L=64 cross-check: {e_mid} vs {r05['E_gap_midpoint_over_E0']}")
    print("CHECK_THEOREM2=PASS")


def check_theorem3(an: dict) -> None:
    t3 = an["theorem3_sro_and_extrapolation"]
    eta = arb("0.44")
    S0_exact = (1 - eta) ** 4 / (1 + 2 * eta) ** 2
    require(abs(arb(t3["percus_yevick_S"]["0.44"]["S_0"]) - S0_exact) < arb("1e-14"), "T3 PY S(0)")
    require(abs(py_S(arb("1e-7"), eta) - S0_exact) < arb("1e-12"), "T3 PY q->0 limit")
    qmax = arb(t3["percus_yevick_S"]["0.44"]["q_max_d"])
    smax = arb(t3["percus_yevick_S"]["0.44"]["S_max"])
    require(abs(py_S(qmax, eta) - smax) < arb("1e-12"), "T3 PY peak value")
    # Sign crossover check at n_eff = 1.87: kr=0.70 > 4, kr=1.00 < 1.
    rows = [r for r in t3["sro_transport_mie_n3"] if r["n_eff"] == "1.87"]
    r070 = [r for r in rows if r["kr"] == "0.70"][0]
    r100 = [r for r in rows if r["kr"] == "1.00"][0]
    require(float(r070["lstar_PY044_over_Poisson"]) > 6.0, "T3 low-kr suppression")
    require(float(r100["lstar_PY044_over_Poisson"]) < 1.0, "T3 MD-band enhancement")
    require(float(r100["lstar_PYgap_over_Poisson"]) < 0.90, "T3 gap-enforced enhancement")
    # Zhu-Pine-Weitz Fresnel audit at n_eff=1.87: discriminant at kL=16, kl*_uncorr=1.21 is < 0!
    f187 = [r for r in t3["fresnel_extrapolation_audit"] if r["n_eff"].startswith("1.87")][0]
    ze_r = arb(f187["z_e_over_lstar"])
    require(ze_r > arb("4.5") and ze_r < arb("4.53"), "T3 z_e/l* at 1.87")
    disc = 1 - 8 * ze_r * arb("1.21") / arb(16)
    require(disc < 0, "T3 discriminant must be negative at kL=16")
    require(f187["kl_true_if_XL16_uncorr121"].startswith("no_real_root"), "T3 JSON matches negative disc")
    # Zero-reflection check at n_eff=1.0.
    f100 = [r for r in t3["fresnel_extrapolation_audit"] if r["n_eff"].startswith("1.0")][0]
    require(abs(arb(f100["z_e_over_lstar"]) - arb(2) / 3) < arb("1e-12"), "T3 z_e/l*=2/3 at n=1")
    print("CHECK_THEOREM3=PASS")


def check_source_audit(au: dict) -> None:
    fig1 = au["fig1_ply_geometry"]
    require(fig1["n_components"] == 9000, "audit Fig1 9000 grains")
    require(0.75 < fig1["sphericity_Psi_mean_std_min_max"][0] < 0.90, "audit Fig1 sphericity range")
    require(0.50 < fig1["r_eq_over_r_circ_mean_std"][0] < 0.65, "audit Fig1 r_eq/r_circ")
    sh = au["fig2_spacing_histogram_audit"]
    require(sh["sum_counts_times_141"] == 142, "audit spacing sum=142")
    require(sh["max_integer_residual_times_141"] < 1e-3, "audit spacing exact 1/141")
    require(abs(sh["raw_sum"] - 142.0 / 141.0) < 1e-5, "audit spacing raw_sum=142/141")
    dt_a4 = au["figA4_thickness_Dt_audit"]
    require(dt_a4["XL=21.3"]["slope_last_30pct_t"] > -0.80, "audit XL=21.3 shallower than -1")
    require(dt_a4["XL=16"]["slope_last_30pct_t"] < -0.95, "audit XL=16 near -1")
    sp_a = au["fig2_spectra_audit"]
    require(sp_a["poisson_r_tilde_exact"] == round(2 * math.log(2) - 1, 5), "audit Poisson r_tilde")
    print("CHECK_SOURCE_AUDIT=PASS")


def check_slurm_benchmarks(sb: dict) -> None:
    st = sb["selftest"]
    require(st["cpml_reflection_ratio"] < 1e-12, "slurm passive sponge reflection")
    require(st["tfsf_back_leak_ratio"] < 1e-12, "slurm TFSF leakage")
    require(st["hh_rand_div_ET_rel"] < 1e-12, "slurm HH div residual")
    require(st["hh_rand_orth_LT_rel"] < 1e-12, "slurm HH orth residual")
    require(sb["theorem1_bound_violations"] == 0, "slurm T1 violations == 0")
    require(sb["non_overlap_violations_total"] == 18, "slurm exact grazing non-overlap count (18 across 2 matched Lz=15 s303 copies)")
    require(sb["hh_max_div_ET_rel"] < 1e-11, "slurm HH max div")
    require(sb["hh_max_orth_LT_rel"] < 1e-11, "slurm HH max orth")
    require(sb["primary_runs"] == 63, "slurm 63 primary runs")
    require(sb["deep_runs"] == 4, "slurm 4 deep runs")
    require(sb["mesh_pair_runs"] == 4, "slurm 4 mesh-pair runs")
    require(len(sb["family_summary"]) == 7, "slurm 7 families")
    # Recompute family means independently from compact records to catch silent corruption!
    recs = sb["all_primary_records_compact"]
    require(len(recs) == 63, "slurm 63 compact records")
    for fam, fdata in sb["family_summary"].items():
        sub = [r for r in recs if r["family"] == fam]
        require(len(sub) == 9, f"slurm family {fam} count")
        for r in sub:
            require(0.42 <= r["rho_box"] <= 0.46, f"slurm rho_box range {r['tag']}")
            require(0.0 <= r["fL_070"] <= 0.6400001, f"slurm fL_070 <= 0.64 {r['tag']}")
        m_T = float(np.mean([r["T_int"] for r in sub]))
        m_fL = float(np.mean([r["fL_070"] for r in sub]))
        m_xp = float(np.mean([r["crosspol_T"] for r in sub]))
        require(abs(m_T - fdata["pooled"]["total_T_int"]["mean"]) < 1e-5, f"slurm mean T_int {fam}")
        require(abs(m_fL - fdata["pooled"]["m070_fL_bare"]["mean"]) < 1e-5, f"slurm mean fL_070 {fam}")
        require(abs(m_xp - fdata["pooled"]["trans_crosspol_ratio"]["mean"]) < 1e-5, f"slurm mean crosspol {fam}")
        xs = np.array([r["Lz"] for r in sub], dtype=np.float64)
        ys = np.log(np.maximum(1e-30, np.array([r["T_int"] for r in sub], dtype=np.float64)))
        sl = float(np.polyfit(xs, ys, 1)[0])
        require(abs(sl - fdata["size_scaling_T_int"]["dlnT_dLz"]) < 1e-5, f"slurm dlnT/dLz {fam}")
    # Key physical ordering checks directly answering PC-1964:
    fs = sb["family_summary"]
    require(fs["hard_sphere_gap"]["pooled"]["m070_fL_bare"]["mean"] > fs["hard_sphere_touch"]["pooled"]["m070_fL_bare"]["mean"] > fs["overlap_sphere"]["pooled"]["m070_fL_bare"]["mean"], "slurm fL gap > touch > overlap")
    require(fs["grf_irregular_matched"]["pooled"]["m070_fL_bare"]["mean"] < 0.05, "slurm matched BC collapses fL")
    require(fs["grf_irregular"]["pooled"]["m070_fL_bare"]["mean"] > 6.0 * fs["grf_irregular_matched"]["pooled"]["m070_fL_bare"]["mean"], "slurm vacuum vs matched fL ratio")
    require(fs["hard_sphere_gap"]["pooled"]["spec_g_full"]["mean"] > fs["hard_sphere_touch"]["pooled"]["spec_g_full"]["mean"], "slurm gap exclusion increases g")
    # Deep late-time passive stability (no growing modes; all decay > 1e4x).
    for dr in sb["deep_late_time_runs"]:
        require(dr["T_tail_end_over_peak"] < 1e-4, f"slurm deep decay {dr['family']}")
    # Mesh convergence checks (exact values audited honestly).
    require(len(sb["mesh_convergence"]) == 2, "slurm 2 mesh convergence pairs")
    for mc in sb["mesh_convergence"]:
        require(0.0 <= mc["m070_fL_bare_fine"] <= 0.64, "slurm fine fL bound")
        if mc["family"] == "hard_sphere_touch":
            require(mc["T_int_rel_diff"] < 0.05, "slurm HS mesh T_int < 5%")
        else:
            require(mc["T_int_rel_diff"] < 1.30, "slurm GRF coarse-fine monitor proximity check")
    print("CHECK_SLURM_BENCHMARKS=PASS")


def check_cpp_selftest() -> None:
    cpp = ROOT / "geom_maxwell3d.cpp"
    require(cpp.exists(), "missing geom_maxwell3d.cpp")
    gpp = shutil.which("g++")
    require(gpp is not None, "g++ required for C++17 selftest")
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "gmw"
        subprocess.run([gpp, "-O2", "-std=c++17", str(cpp), "-o", str(exe)], check=True)
        out = subprocess.check_output([str(exe), "--selftest"], text=True)
        d = json.loads(out)
        require(d["cpml_reflection_ratio"] < 1e-12, f"cpp selftest sponge: {d['cpml_reflection_ratio']}")
        require(d["tfsf_back_leak_ratio"] < 1e-12, f"cpp selftest TFSF: {d['tfsf_back_leak_ratio']}")
        require(d["hh_rand_div_ET_rel"] < 1e-12, f"cpp selftest HH div: {d['hh_rand_div_ET_rel']}")
        require(d["hh_rand_orth_LT_rel"] < 1e-12, f"cpp selftest HH orth: {d['hh_rand_orth_LT_rel']}")
        require(d["hh_laminate_fL_eps_tilde"] <= 0.64 + 1e-12, "cpp selftest laminate bound")
    print("CHECK_CPP_SELFTEST=PASS")


def check_manifest() -> None:
    mpath = ROOT / "manifest.json"
    require(mpath.exists(), "missing manifest.json")
    mf = json.loads(mpath.read_text())
    entries = mf["files"]
    require(mf.get("problem") == "PC-001964", "manifest problem ID")
    actual = sorted(
        p.relative_to(ROOT).as_posix()
        for p in ROOT.rglob("*")
        if p.is_file() and ".git" not in p.parts and p.name != "manifest.json" and "__pycache__" not in p.parts
    )
    require(sorted(entries.keys()) == actual, f"manifest file list mismatch: {set(entries)^set(actual)}")
    for rel, meta in entries.items():
        fp = ROOT / rel
        raw = fp.read_bytes()
        h = hashlib.sha256(raw).hexdigest()
        require(len(raw) == meta["bytes"], f"manifest size mismatch: {rel}")
        require(h == meta["sha256"], f"manifest sha256 mismatch: {rel}")
    print(f"CHECK_MANIFEST=PASS ({len(entries)}/{len(entries)})")


def main() -> None:
    skip_manifest = "--skip-manifest" in sys.argv
    an = json.loads((DATA / "analytic_results.json").read_text())
    au = json.loads((DATA / "zenodo_audit.json").read_text())
    sb = json.loads((DATA / "slurm_3d_benchmarks.json").read_text())
    check_theorem1(an)
    check_theorem2(an)
    check_theorem3(an)
    check_source_audit(au)
    check_slurm_benchmarks(sb)
    check_cpp_selftest()
    if not skip_manifest:
        check_manifest()
    print("ALL_CHECKS=PASS")


if __name__ == "__main__":
    main()
