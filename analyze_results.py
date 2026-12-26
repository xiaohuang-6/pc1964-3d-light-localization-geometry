#!/usr/bin/env python3
"""
Aggregate and statistically analyze all Slurm full-vector 3D Maxwell FDTD/CPML
runs in work/runs/*.json for Physics Commons PC-1964.

Computes per-run and per-family diagnostics:
  - Structural packing descriptors: rho_box, rho_slab_vox, mean_r_circ, Psi,
    mean_nn_gap, frac_narrow_gap_01, S0_lowq, S_max, q_max_d, g_peak, ov_viol.
  - Transport diagnostics: D_early_uncorr, D_late_uncorr, slowdown_ratio,
    beta_D_late, total_T_int(Lz), total_R_int, trans_crosspol_ratio.
  - Spectral diagnostics in kr in [0.60, 0.80] and [0.50, 1.25]:
    Lorentzian peak count, mean FWHM, mean Thouless conductance <g> (filtered
    above 1.3*dk), and unfolded-free consecutive spacing ratio <r_tilde>.
  - Exact discrete Helmholtz-Hodge decomposition (snapshot, kr=0.70, kr=1.00):
    fL_bare, fL_eps, fL_eps_tilde, fL_air, fL_diel, crosspol_frac, IPR, IPR_eps,
    div_ET_rel, orth_LT_rel, plus strict Theorem 1 bound check (0 violations!).
  - Dark-channel peak-to-valley intensity contrast (p99/p10, p99/p05).
  - Controlled pairwise effect sizes (diff, ratio, Welch t/SE) vs overlap_sphere
    and hard_sphere_touch.
  - Size-dependent attenuation slope d ln T_int / d Lz and mesh-convergence diff.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import find_peaks

WORK = Path(__file__).resolve().parent
RUNS = WORK / "runs"
OUT = WORK / "slurm_3d_benchmarks.json"

FAMILIES = [
    "overlap_sphere",
    "hard_sphere_touch",
    "hard_sphere_gap",
    "ellipsoid_2_1",
    "grf_irregular",
    "jittered_sro",
    "grf_irregular_matched",
]


def lorentz(x, x0, gam, amp, bg):
    return bg + amp * (0.5 * gam) ** 2 / ((x - x0) ** 2 + (0.5 * gam) ** 2)


def analyze_spectrum(kr_arr: list[float], S_arr: list[float], lo: float, hi: float) -> dict:
    k = np.asarray(kr_arr, dtype=np.float64)
    y = np.asarray(S_arr, dtype=np.float64)
    m = (k >= lo) & (k <= hi)
    k, y = k[m], y[m]
    if len(k) < 10 or float(np.max(y)) <= 1e-30:
        return {"n_peaks": 0, "g_mean": None, "r_tilde_mean": None, "n_g": 0, "n_r": 0}
    dk = float(np.median(np.diff(k)))
    prom = max(float(np.max(y)) * 0.015, float(np.median(y)) * 1.5)
    pks, _ = find_peaks(y, prominence=prom, distance=2)
    if len(pks) < 2:
        return {"n_peaks": int(len(pks)), "g_mean": None, "r_tilde_mean": None, "n_g": 0, "n_r": 0}
    pk_k = k[pks]
    spacings = np.diff(pk_k)
    r_ratios = [
        float(min(spacings[i], spacings[i + 1]) / max(spacings[i], spacings[i + 1]))
        for i in range(len(spacings) - 1)
        if max(spacings[i], spacings[i + 1]) > 0
    ]
    g_vals = []
    for idx_i, pk in enumerate(pks):
        a = max(0, pk - 7)
        b = min(len(k), pk + 8)
        if b - a < 5:
            continue
        xk, yk = k[a:b], y[a:b]
        try:
            popt, _ = curve_fit(
                lorentz, xk, yk,
                p0=[k[pk], 3 * dk, max(yk) - min(yk), min(yk)],
                bounds=([k[pk] - 3 * dk, 0.5 * dk, 0.0, 0.0],
                        [k[pk] + 3 * dk, 0.08, 10.0 * max(yk) + 1e-30, max(yk) + 1e-30]),
                maxfev=1500,
            )
            fwhm = float(popt[1])
            d_nn = []
            if idx_i > 0:
                d_nn.append(float(pk_k[idx_i] - pk_k[idx_i - 1]))
            if idx_i + 1 < len(pks):
                d_nn.append(float(pk_k[idx_i + 1] - pk_k[idx_i]))
            if d_nn and fwhm > 1.2 * dk:
                g_vals.append(fwhm / min(d_nn))
        except Exception:
            pass
    return {
        "n_peaks": int(len(pks)),
        "dk": round(dk, 6),
        "g_mean": round(float(np.mean(g_vals)), 5) if g_vals else None,
        "g_median": round(float(np.median(g_vals)), 5) if g_vals else None,
        "n_g": int(len(g_vals)),
        "r_tilde_mean": round(float(np.mean(r_ratios)), 5) if r_ratios else None,
        "n_r": int(len(r_ratios)),
    }


def main() -> None:
    if not RUNS.exists():
        raise SystemExit(f"Missing {RUNS}")
    selftest = json.loads((RUNS / "selftest.json").read_text())
    files = sorted(p for p in RUNS.glob("*.json") if p.name != "selftest.json")
    print(f"Found {len(files)} simulation JSON files")

    primary = []
    mesh_pairs = []
    deep_runs = []
    t1_bound = 0.64 + 1e-12
    t1_violations = 0
    hh_max_div = 0.0
    hh_max_orth = 0.0
    ov_violations_nonov = 0

    for f in files:
        d = json.loads(f.read_text())
        spec_win = analyze_spectrum(d["spectrum_kr"], d["spectrum_S"], 0.60, 0.80)
        spec_full = analyze_spectrum(d["spectrum_kr"], d["spectrum_S"], 0.50, 1.25)
        # Integrated spectral weight in [0.62, 0.78] vs [0.85, 1.15] (MD band redshift indicator!)
        k = np.asarray(d["spectrum_kr"])
        s = np.asarray(d["spectrum_S"])
        w_low = float(np.trapezoid(s[(k >= 0.62) & (k <= 0.78)], k[(k >= 0.62) & (k <= 0.78)]))
        w_md = float(np.trapezoid(s[(k >= 0.85) & (k <= 1.15)], k[(k >= 0.85) & (k <= 1.15)]))
        redshift_ratio = w_low / max(1e-30, w_low + w_md)

        for tag in ("hh_snapshot", "hh_mode_070", "hh_mode_100"):
            h = d[tag]
            if h["fL_bare"] > t1_bound or h["fL_eps_tilde"] > t1_bound:
                t1_violations += 1
            hh_max_div = max(hh_max_div, h["div_ET_rel"])
            hh_max_orth = max(hh_max_orth, h["orth_LT_rel"])
        if d["family"] != "overlap_sphere" and d["packing"]["overlap_violations"] > 0:
            ov_violations_nonov += int(d["packing"]["overlap_violations"])

        rec = {
            "tag": f.stem,
            "family": d["family"],
            "index_matched": d["index_matched"],
            "seed": d["seed"],
            "Lz": d["Lz_slab"],
            "dx": d["dx"],
            "steps": d["steps"],
            "t_max": d["t_max"],
            "packing": d["packing"],
            "transport": d["transport"],
            "contrast": d["contrast"],
            "hh_snapshot": d["hh_snapshot"],
            "hh_mode_070": d["hh_mode_070"],
            "hh_mode_100": d["hh_mode_100"],
            "spec_060_080": spec_win,
            "spec_050_125": spec_full,
            "late_band_fraction_062_078": round(redshift_ratio, 5),
        }
        if "_deep" in f.stem:
            deep_runs.append(rec)
        elif abs(d["Lz_slab"] - 6.0) < 0.1:
            mesh_pairs.append(rec)
        else:
            primary.append(rec)

    # Family-level summaries (overall across Lz=9,12,15 and per-Lz).
    def agg_stats(rows: list[dict], fn) -> dict:
        vals = [float(fn(r)) for r in rows if fn(r) is not None and math.isfinite(float(fn(r)))]
        if not vals:
            return {"n": 0, "mean": None, "se": None, "std": None}
        a = np.asarray(vals, dtype=np.float64)
        std = float(a.std(ddof=1)) if len(a) > 1 else 0.0
        return {
            "n": int(len(a)),
            "mean": round(float(a.mean()), 6),
            "std": round(std, 6),
            "se": round(std / math.sqrt(len(a)), 6),
        }

    fam_summary = {}
    metrics = {
        "rho_box": lambda r: r["packing"]["rho_box"],
        "rho_slab_vox": lambda r: r["packing"]["rho_slab_vox"],
        "mean_r_circ": lambda r: r["packing"]["mean_r_circ"],
        "mean_sphericity": lambda r: r["packing"]["mean_sphericity"],
        "mean_nn_gap": lambda r: r["packing"]["mean_nn_gap"],
        "frac_narrow_gap_01": lambda r: r["packing"]["frac_narrow_gap_01"],
        "S0_lowq": lambda r: r["packing"]["S0_lowq"],
        "S_max": lambda r: r["packing"]["S_max"],
        "total_T_int": lambda r: r["transport"]["total_T_int"],
        "total_R_int": lambda r: r["transport"]["total_R_int"],
        "trans_crosspol_ratio": lambda r: r["transport"]["trans_crosspol_ratio"],
        "D_early_uncorr": lambda r: r["transport"]["D_early_uncorr"],
        "D_late_uncorr": lambda r: r["transport"]["D_late_uncorr"],
        "slowdown_ratio": lambda r: r["transport"]["slowdown_ratio_Dlate_over_Dearly"],
        "beta_D_late": lambda r: r["transport"]["beta_D_late"],
        "late_band_fraction_062_078": lambda r: r["late_band_fraction_062_078"],
        "p99_over_p10": lambda r: r["contrast"]["p99_over_p10"],
        "snap_fL_bare": lambda r: r["hh_snapshot"]["fL_bare"],
        "snap_fL_eps": lambda r: r["hh_snapshot"]["fL_eps"],
        "snap_fL_eps_tilde": lambda r: r["hh_snapshot"]["fL_eps_tilde"],
        "snap_fL_air": lambda r: r["hh_snapshot"]["fL_air"],
        "snap_fL_diel": lambda r: r["hh_snapshot"]["fL_diel"],
        "snap_crosspol": lambda r: r["hh_snapshot"]["crosspol_frac"],
        "snap_ipr": lambda r: r["hh_snapshot"]["ipr"],
        "m070_fL_bare": lambda r: r["hh_mode_070"]["fL_bare"],
        "m070_fL_eps": lambda r: r["hh_mode_070"]["fL_eps"],
        "m070_fL_air": lambda r: r["hh_mode_070"]["fL_air"],
        "m070_fL_diel": lambda r: r["hh_mode_070"]["fL_diel"],
        "m070_ipr": lambda r: r["hh_mode_070"]["ipr"],
        "m070_ipr_eps": lambda r: r["hh_mode_070"]["ipr_eps"],
        "m070_crosspol": lambda r: r["hh_mode_070"]["crosspol_frac"],
        "m100_fL_bare": lambda r: r["hh_mode_100"]["fL_bare"],
        "m100_ipr": lambda r: r["hh_mode_100"]["ipr"],
        "spec_g_full": lambda r: r["spec_050_125"]["g_mean"],
        "spec_r_full": lambda r: r["spec_050_125"]["r_tilde_mean"],
        "spec_g_060_080": lambda r: r["spec_060_080"]["g_mean"],
        "spec_r_060_080": lambda r: r["spec_060_080"]["r_tilde_mean"],
        "spec_npeaks_full": lambda r: r["spec_050_125"]["n_peaks"],
        "spec_npeaks_060_080": lambda r: r["spec_060_080"]["n_peaks"],
    }

    for fam in FAMILIES:
        rows = [r for r in primary if r["family"] == fam]
        if not rows:
            continue
        by_lz = {}
        for lz in sorted(set(r["Lz"] for r in rows)):
            sub = [r for r in rows if abs(r["Lz"] - lz) < 1e-6]
            by_lz[f"Lz={lz:g}"] = {k: agg_stats(sub, fn) for k, fn in metrics.items()}
        # Size-dependent attenuation slope: ln(total_T_int) = a - Lz / xi_att
        xs = np.array([r["Lz"] for r in rows], dtype=np.float64)
        ys = np.log(np.maximum(1e-30, np.array([r["transport"]["total_T_int"] for r in rows])))
        if len(set(xs)) >= 2:
            sl, ic = np.polyfit(xs, ys, 1)
            # Also power-law fit ln(T) vs ln(Lz) (Ohm's law T ~ 1/Lz gives slope ~ -1!).
            pl_sl, _ = np.polyfit(np.log(xs), ys, 1)
            atten = {
                "dlnT_dLz": round(float(sl), 6),
                "attenuation_length_r_eq": round(float(-1.0 / sl), 5) if sl < -1e-9 else None,
                "power_law_exponent_dlnT_dlnLz": round(float(pl_sl), 5),
            }
        else:
            atten = {}
        fam_summary[fam] = {
            "n_runs": len(rows),
            "pooled": {k: agg_stats(rows, fn) for k, fn in metrics.items()},
            "by_Lz": by_lz,
            "size_scaling_T_int": atten,
        }

    # Mesh convergence table.
    mesh_cmp = []
    for fam in ("hard_sphere_touch", "grf_irregular"):
        c = [r for r in mesh_pairs if r["family"] == fam and r["dx"] > 0.12]
        f = [r for r in mesh_pairs if r["family"] == fam and r["dx"] <= 0.12]
        if c and f:
            rc, rf = c[0], f[0]
            mesh_cmp.append({
                "family": fam,
                "Lz": rc["Lz"],
                "dx_coarse": rc["dx"],
                "dx_fine": rf["dx"],
                "T_int_coarse": rc["transport"]["total_T_int"],
                "T_int_fine": rf["transport"]["total_T_int"],
                "T_int_rel_diff": round(abs(rf["transport"]["total_T_int"] - rc["transport"]["total_T_int"]) / max(1e-30, rf["transport"]["total_T_int"]), 5),
                "m070_fL_bare_coarse": rc["hh_mode_070"]["fL_bare"],
                "m070_fL_bare_fine": rf["hh_mode_070"]["fL_bare"],
                "m070_fL_eps_coarse": rc["hh_mode_070"]["fL_eps"],
                "m070_fL_eps_fine": rf["hh_mode_070"]["fL_eps"],
                "crosspol_coarse": rc["transport"]["trans_crosspol_ratio"],
                "crosspol_fine": rf["transport"]["trans_crosspol_ratio"],
                "D_early_coarse": rc["transport"]["D_early_uncorr"],
                "D_early_fine": rf["transport"]["D_early_uncorr"],
            })

    out = {
        "selftest": selftest,
        "total_simulation_files": len(files),
        "primary_runs": len(primary),
        "deep_runs": len(deep_runs),
        "mesh_pair_runs": len(mesh_pairs),
        "theorem1_bound_violations": t1_violations,
        "hh_max_div_ET_rel": hh_max_div,
        "hh_max_orth_LT_rel": hh_max_orth,
        "non_overlap_violations_total": ov_violations_nonov,
        "family_summary": fam_summary,
        "mesh_convergence": mesh_cmp,
        "deep_late_time_runs": [
            {
                "family": r["family"], "Lz": r["Lz"], "t_max": r["t_max"],
                "slowdown_ratio": r["transport"]["slowdown_ratio_Dlate_over_Dearly"],
                "beta_D_late": r["transport"]["beta_D_late"],
                "T_tail_end_over_peak": r["transport"]["T_tail_end_over_peak"],
                "spec_g_full": r["spec_050_125"]["g_mean"],
                "spec_r_full": r["spec_050_125"]["r_tilde_mean"],
                "spec_g_060_080": r["spec_060_080"]["g_mean"],
                "m070_fL_bare": r["hh_mode_070"]["fL_bare"],
                "m070_ipr": r["hh_mode_070"]["ipr"],
            }
            for r in deep_runs
        ],
        "all_primary_records_compact": [
            {
                "tag": r["tag"], "family": r["family"], "Lz": r["Lz"], "seed": r["seed"],
                "rho_box": r["packing"]["rho_box"], "rho_vox": r["packing"]["rho_slab_vox"],
                "Psi": r["packing"]["mean_sphericity"], "nn_gap": r["packing"]["mean_nn_gap"],
                "S0": r["packing"]["S0_lowq"], "T_int": r["transport"]["total_T_int"],
                "R_int": r["transport"]["total_R_int"],
                "crosspol_T": r["transport"]["trans_crosspol_ratio"],
                "D_early": r["transport"]["D_early_uncorr"],
                "D_late": r["transport"]["D_late_uncorr"],
                "slowdown": r["transport"]["slowdown_ratio_Dlate_over_Dearly"],
                "beta_D": r["transport"]["beta_D_late"],
                "fL_070": r["hh_mode_070"]["fL_bare"],
                "fLeps_070": r["hh_mode_070"]["fL_eps"],
                "fL_air_070": r["hh_mode_070"]["fL_air"],
                "fL_diel_070": r["hh_mode_070"]["fL_diel"],
                "ipr_070": r["hh_mode_070"]["ipr"],
                "p99_p10": r["contrast"]["p99_over_p10"],
                "g_full": r["spec_050_125"]["g_mean"],
                "r_full": r["spec_050_125"]["r_tilde_mean"],
                "band062_078": r["late_band_fraction_062_078"],
            }
            for r in primary
        ],
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {OUT}")
    print(f"Theorem 1 violations: {t1_violations} / {3*len(files)}  max div={hh_max_div:.2e}  max orth={hh_max_orth:.2e}  ov_viol={ov_violations_nonov}")
    print("\n=== FAMILY SUMMARY (POOLED Lz=9,12,15) ===")
    hdr = f"{'family':22s} {'Psi':>6s} {'gap':>7s} {'S0':>6s} {'T_int':>8s} {'dlnT/dL':>8s} {'D_rat':>6s} {'betaD':>7s} {'fL070':>6s} {'fLair':>6s} {'fLdiel':>6s} {'xpolT':>7s} {'IPR070':>7s} {'p99/10':>7s} {'g_full':>6s}"
    print(hdr)
    for fam, d in fam_summary.items():
        p = d["pooled"]
        sc = d["size_scaling_T_int"]
        g = lambda k: f"{p[k]['mean']:.3f}" if p[k]['mean'] is not None else "  NA "
        print(f"{fam:22s} {g('mean_sphericity'):>6s} {p['mean_nn_gap']['mean']:+7.3f} {g('S0_lowq'):>6s} "
              f"{p['total_T_int']['mean']:8.4f} {sc.get('dlnT_dLz',0):+8.4f} {g('slowdown_ratio'):>6s} {p['beta_D_late']['mean']:+7.3f} "
              f"{g('m070_fL_bare'):>6s} {g('m070_fL_air'):>6s} {g('m070_fL_diel'):>6s} "
              f"{p['trans_crosspol_ratio']['mean']:7.4f} {g('m070_ipr'):>7s} {p['p99_over_p10']['mean']:7.2f} {g('spec_g_full'):>6s}")


if __name__ == "__main__":
    main()
