#!/usr/bin/env python3
"""
Aggregate and statistically analyze all Slurm full-vector 3D Maxwell FDTD
runs for Physics Commons PC-1964 (revision 2):
  - 71 passive-sponge v3 runs in work/runs_v3/*.json (with the everywhere-4.52
    run explicitly relabeled as `grf_irregular_low_contrast_bg452`), PLUS
  - 21 revision-2 supplement runs in work/runs_r2/*.json:
      * 9 true slab-boundary-matched runs (`grf_irregular_matched_slab`:
        eps_gap = 1.0 strictly inside [z_slab0, z_slab1), eps_ext = 4.52 outside)
      * 3 sensitivity runs at n_ext = 1.87 (`eps_ext = 3.4969, eps_gap = 1.0`, Lz=12)
      * 2 mesh-convergence runs for `grf_irregular_matched_slab` (Lz=6, dx=1/6 & 1/12)
      * 7 low-kr_eq runs (kr_center=0.405, spectrum [0.25, 0.65], covering the
        converted arXiv:2605.25098 window kr_eq in [0.359, 0.452] and center 0.579).

Total: 92 full-vector 3D Maxwell runs (276 exact discrete HH decompositions).
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import find_peaks

WORK = Path(__file__).resolve().parent
RUNS_V3 = WORK / "runs_v3"
RUNS_R2 = WORK / "runs_r2"
OUT = WORK / "slurm_3d_benchmarks.json"

FAMILIES = [
    "overlap_sphere",
    "hard_sphere_touch",
    "hard_sphere_gap",
    "ellipsoid_2_1",
    "grf_irregular",
    "jittered_sro",
    "grf_irregular_matched_slab",
    "grf_irregular_low_contrast_bg452",
]

SPECIAL_FILES = {
    "selftest.json",
    "selftest_matched.json",
    "selftest_dx12.json",
    "selftest_v4.json",
    "laminate_Lz6_dx6.json",
}

PAIRWISE_CONTRASTS = [
    ("hard_sphere_touch", "overlap_sphere", "non_overlapping_boundaries"),
    ("hard_sphere_gap", "hard_sphere_touch", "widened_min_gap_016r"),
    ("ellipsoid_2_1", "hard_sphere_touch", "prolate_2_1_1_shape"),
    ("grf_irregular", "hard_sphere_touch", "grf_irregular_shape"),
    ("jittered_sro", "hard_sphere_touch", "lattice_jittered_sro"),
    ("grf_irregular", "grf_irregular_matched_slab", "true_slab_boundary_matched_bc"),
    ("grf_irregular_matched_slab", "grf_irregular_low_contrast_bg452", "internal_gap_contrast_collapse"),
    ("grf_irregular", "grf_irregular_low_contrast_bg452", "combined_boundary_and_low_contrast"),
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


def ols_slope_with_se(xs: np.ndarray, ys: np.ndarray) -> dict:
    n = len(xs)
    sl, ic = np.polyfit(xs, ys, 1)
    resid = ys - (sl * xs + ic)
    sxx = float(np.sum((xs - np.mean(xs)) ** 2))
    s2 = float(np.sum(resid ** 2)) / max(1, n - 2)
    sl_se = math.sqrt(s2 / sxx) if sxx > 0 else 0.0
    pl_sl, _ = np.polyfit(np.log(xs), ys, 1)
    return {
        "dlnT_dLz": round(float(sl), 6),
        "dlnT_dLz_se": round(float(sl_se), 6),
        "attenuation_length_r_eq": round(float(-1.0 / sl), 5) if sl < -1e-9 else None,
        "power_law_exponent_dlnT_dlnLz": round(float(pl_sl), 5),
    }


def relabel_family(path: Path, d: dict) -> str:
    stem = path.stem
    if stem.startswith("grf_irregular_matched_slab_n187"):
        return "grf_irregular_matched_slab_n187"
    if stem.startswith("grf_irregular_matched_slab"):
        return "grf_irregular_matched_slab"
    if stem.startswith("grf_irregular_low_contrast_bg452"):
        return "grf_irregular_low_contrast_bg452"
    if d["family"] == "grf_irregular_matched":
        # v3 run filled eps=4.52 in ALL non-grain cells including inter-grain gaps -> low-contrast control!
        return "grf_irregular_low_contrast_bg452"
    return d["family"]


def main() -> None:
    if not RUNS_V3.exists() or not RUNS_R2.exists():
        raise SystemExit(f"Missing {RUNS_V3} or {RUNS_R2}")
    selftest = json.loads((RUNS_V3 / "selftest.json").read_text())
    selftest_matched = json.loads((RUNS_V3 / "selftest_matched.json").read_text())
    selftest_dx12 = json.loads((RUNS_V3 / "selftest_dx12.json").read_text())
    selftest_v4 = json.loads((RUNS_R2 / "selftest_v4.json").read_text())
    laminate_raw = json.loads((RUNS_V3 / "laminate_Lz6_dx6.json").read_text())
    laminate_ctrl = {
        "Lz": laminate_raw["Lz_slab"],
        "dx": laminate_raw["dx"],
        "rho_slab_vox": laminate_raw["packing"]["rho_slab_vox"],
        "geometry": laminate_raw["geometry"],
        "transport": {
            k: laminate_raw["transport"][k]
            for k in ("F_inc", "T_flux", "R_flux", "T_plus_R", "U_rem_frac", "energy_balance_err")
        },
    }

    files_v3 = sorted(p for p in RUNS_V3.glob("*.json") if p.name not in SPECIAL_FILES)
    files_r2 = sorted(p for p in RUNS_R2.glob("*.json") if p.name not in SPECIAL_FILES)
    all_files = files_v3 + files_r2
    print(f"Found {len(files_v3)} v3 files + {len(files_r2)} r2 files = {len(all_files)} total simulation JSONs")

    primary = []
    mesh_pairs = []
    deep_runs = []
    n187_runs = []
    lowkr_runs = []

    t1_bound = 0.64 + 1e-12
    t1_violations = 0
    hh_max_div = 0.0
    hh_max_orth = 0.0
    ov_violations_nonov = 0
    diel_src_mon_total = 0
    interior_gap_bad_total = 0
    bmatched_checked = 0
    bmatched_gap_eps_min = 999.0
    bmatched_gap_eps_max = -999.0
    min_gap_src = 999.0
    min_gap_mon_t = 999.0
    min_gap_mon_r = 999.0
    max_abs_ebal_err = 0.0
    max_u_rem = 0.0
    min_tpr = 999.0
    max_tpr = -999.0
    min_tpr_vacbg = 999.0
    max_tpr_vacbg = -999.0

    for f in all_files:
        d = json.loads(f.read_text())
        fam = relabel_family(f, d)
        is_lowkr = "_lowkr_" in f.stem
        is_n187 = fam == "grf_irregular_matched_slab_n187"
        is_bmatched = bool(d.get("boundary_matched_only", False))
        eps_ext = float(d.get("eps_ext", d["eps_bg"]))
        eps_gap = float(d.get("eps_gap", d["eps_bg"]))

        k = np.asarray(d["spectrum_kr"])
        s = np.asarray(d["spectrum_S"])
        if is_lowkr:
            spec_win = analyze_spectrum(d["spectrum_kr"], d["spectrum_S"], 0.359, 0.452)
            spec_full = analyze_spectrum(d["spectrum_kr"], d["spectrum_S"], 0.25, 0.65)
            w_ref = float(np.trapezoid(s[(k >= 0.359) & (k <= 0.452)], k[(k >= 0.359) & (k <= 0.452)]))
            w_ctr = float(np.trapezoid(s[(k >= 0.50) & (k <= 0.65)], k[(k >= 0.50) & (k <= 0.65)]))
            redshift_ratio = w_ref / max(1e-30, w_ref + w_ctr)
        else:
            spec_win = analyze_spectrum(d["spectrum_kr"], d["spectrum_S"], 0.60, 0.80)
            spec_full = analyze_spectrum(d["spectrum_kr"], d["spectrum_S"], 0.50, 1.25)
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

        g = d["geometry"]
        diel_src_mon_total += int(g["n_diel_mon_r"] + g["n_diel_src"] + g["n_diel_mon_t"])
        if is_bmatched:
            bmatched_checked += 1
            interior_gap_bad_total += int(g["n_interior_gap_bad_cells"])
            bmatched_gap_eps_min = min(bmatched_gap_eps_min, float(g["interior_gap_eps_min"]))
            bmatched_gap_eps_max = max(bmatched_gap_eps_max, float(g["interior_gap_eps_max"]))
        min_gap_src = min(min_gap_src, float(g["min_gap_to_src"]))
        min_gap_mon_t = min(min_gap_mon_t, float(g["min_gap_to_mon_t"]))
        min_gap_mon_r = min(min_gap_mon_r, float(g["min_gap_to_mon_r"]))

        tr = d["transport"]
        max_abs_ebal_err = max(max_abs_ebal_err, abs(float(tr["energy_balance_err"])))
        max_u_rem = max(max_u_rem, float(tr["U_rem_frac"]))
        tpr = float(tr["T_plus_R"])
        min_tpr = min(min_tpr, tpr)
        max_tpr = max(max_tpr, tpr)
        if abs(eps_ext - 1.0) < 1e-9 and abs(eps_gap - 1.0) < 1e-9:
            min_tpr_vacbg = min(min_tpr_vacbg, tpr)
            max_tpr_vacbg = max(max_tpr_vacbg, tpr)

        rec = {
            "tag": f.stem,
            "family": fam,
            "raw_family": d["family"],
            "index_matched": d["index_matched"],
            "boundary_matched_only": is_bmatched,
            "eps_ext": eps_ext,
            "eps_gap": eps_gap,
            "kr_center": float(d.get("kr_center", 1.0)),
            "kr_min": float(k.min()),
            "kr_max": float(k.max()),
            "hh_kr1": float(d.get("hh_kr1", 0.70)),
            "hh_kr2": float(d.get("hh_kr2", 1.00)),
            "seed": d["seed"],
            "Lz": d["Lz_slab"],
            "dx": d["dx"],
            "steps": d["steps"],
            "t_max": d["t_max"],
            "geometry": g,
            "packing": d["packing"],
            "transport": tr,
            "contrast": d["contrast"],
            "hh_snapshot": d["hh_snapshot"],
            "hh_mode_070": d["hh_mode_070"],
            "hh_mode_100": d["hh_mode_100"],
            "spec_win": spec_win,
            "spec_full": spec_full,
            "late_band_fraction_kreq": round(redshift_ratio, 5),
        }
        if is_lowkr:
            lowkr_runs.append(rec)
        elif is_n187:
            n187_runs.append(rec)
        elif "_deep" in f.stem:
            deep_runs.append(rec)
        elif abs(d["Lz_slab"] - 6.0) < 0.1:
            mesh_pairs.append(rec)
        else:
            primary.append(rec)

    def agg_stats(rows: list[dict], fn) -> dict:
        vals = [float(fn(r)) for r in rows if fn(r) is not None and math.isfinite(float(fn(r)))]
        if not vals:
            return {"n": 0, "mean": None, "se": None, "std": None, "min": None, "max": None}
        a = np.asarray(vals, dtype=np.float64)
        std = float(a.std(ddof=1)) if len(a) > 1 else 0.0
        return {
            "n": int(len(a)),
            "mean": round(float(a.mean()), 6),
            "std": round(std, 6),
            "se": round(std / math.sqrt(len(a)), 6),
            "min": round(float(a.min()), 6),
            "max": round(float(a.max()), 6),
        }

    metrics = {
        "rho_box": lambda r: r["packing"]["rho_box"],
        "rho_slab_vox": lambda r: r["packing"]["rho_slab_vox"],
        "rho_slab_total_equiv": lambda r: r["geometry"]["rho_slab_total_equiv"],
        "mean_r_circ": lambda r: r["packing"]["mean_r_circ"],
        "mean_sphericity": lambda r: r["packing"]["mean_sphericity"],
        "mean_nn_gap": lambda r: r["packing"]["mean_nn_gap"],
        "frac_narrow_gap_01": lambda r: r["packing"]["frac_narrow_gap_01"],
        "S0_lowq": lambda r: r["packing"]["S0_lowq"],
        "S_max": lambda r: r["packing"]["S_max"],
        "T_flux": lambda r: r["transport"]["T_flux"],
        "R_flux": lambda r: r["transport"]["R_flux"],
        "T_plus_R": lambda r: r["transport"]["T_plus_R"],
        "U_rem_frac": lambda r: r["transport"]["U_rem_frac"],
        "energy_balance_err": lambda r: r["transport"]["energy_balance_err"],
        "trans_crosspol_ratio": lambda r: r["transport"]["trans_crosspol_ratio"],
        "D_early_uncorr": lambda r: r["transport"]["D_early_uncorr"],
        "D_late_uncorr": lambda r: r["transport"]["D_late_uncorr"],
        "slowdown_ratio": lambda r: r["transport"]["slowdown_ratio_Dlate_over_Dearly"],
        "beta_D_late": lambda r: r["transport"]["beta_D_late"],
        "T_tail_end_over_peak": lambda r: r["transport"]["T_tail_end_over_peak"],
        "late_band_fraction_kreq_062_078": lambda r: r["late_band_fraction_kreq"],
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
        "spec_g_full": lambda r: r["spec_full"]["g_mean"],
        "spec_r_full": lambda r: r["spec_full"]["r_tilde_mean"],
        "spec_g_060_080": lambda r: r["spec_win"]["g_mean"],
        "spec_r_060_080": lambda r: r["spec_win"]["r_tilde_mean"],
        "spec_npeaks_full": lambda r: r["spec_full"]["n_peaks"],
        "spec_npeaks_060_080": lambda r: r["spec_win"]["n_peaks"],
    }

    fam_summary = {}
    for fam in FAMILIES:
        rows = [r for r in primary if r["family"] == fam]
        if not rows:
            continue
        by_lz = {}
        for lz in sorted(set(r["Lz"] for r in rows)):
            sub = [r for r in rows if abs(r["Lz"] - lz) < 1e-6]
            by_lz[f"Lz={lz:g}"] = {k: agg_stats(sub, fn) for k, fn in metrics.items()}
        xs = np.array([r["Lz"] for r in rows], dtype=np.float64)
        ys = np.log(np.maximum(1e-30, np.array([r["transport"]["T_flux"] for r in rows])))
        atten = ols_slope_with_se(xs, ys) if len(set(xs)) >= 2 else {}
        fam_summary[fam] = {
            "n_runs": len(rows),
            "eps_ext": rows[0]["eps_ext"],
            "eps_gap": rows[0]["eps_gap"],
            "boundary_matched_only": rows[0]["boundary_matched_only"],
            "pooled": {k: agg_stats(rows, fn) for k, fn in metrics.items()},
            "by_Lz": by_lz,
            "size_scaling_T_flux": atten,
        }

    # Mesh convergence table across all 3 pairs (including grf_irregular_matched_slab!).
    mesh_cmp = []
    mesh_metrics = [
        "T_flux", "R_flux", "T_plus_R", "U_rem_frac", "energy_balance_err",
        "m070_fL_bare", "m070_fL_eps", "m070_fL_air", "m070_fL_diel",
        "m070_ipr", "m100_fL_bare", "m100_ipr",
        "trans_crosspol_ratio", "D_early_uncorr", "D_late_uncorr",
        "slowdown_ratio", "beta_D_late", "p99_over_p10",
        "spec_g_full", "spec_r_full", "spec_g_060_080",
        "rho_slab_vox", "rho_slab_total_equiv",
    ]
    mesh_max_abs: dict[str, float] = {}
    mesh_max_rel: dict[str, float] = {}
    for fam in ("hard_sphere_touch", "grf_irregular", "grf_irregular_matched_slab"):
        c = [r for r in mesh_pairs if r["family"] == fam and r["dx"] > 0.12]
        f = [r for r in mesh_pairs if r["family"] == fam and r["dx"] <= 0.12]
        if c and f:
            rc, rf = c[0], f[0]
            gc, gf = rc["geometry"], rf["geometry"]
            diffs = {}
            for mk in mesh_metrics:
                vc, vf = metrics[mk](rc), metrics[mk](rf)
                if vc is None or vf is None:
                    diffs[mk] = {"coarse": vc, "fine": vf, "abs_diff": None, "rel_diff": None}
                    continue
                vc, vf = float(vc), float(vf)
                ad = abs(vf - vc)
                rd = ad / max(1e-30, abs(vf))
                diffs[mk] = {
                    "coarse": round(vc, 6),
                    "fine": round(vf, 6),
                    "signed_diff_fine_minus_coarse": round(vf - vc, 6),
                    "abs_diff": round(ad, 6),
                    "rel_diff": round(rd, 5),
                }
                mesh_max_abs[mk] = max(mesh_max_abs.get(mk, 0.0), ad)
                mesh_max_rel[mk] = max(mesh_max_rel.get(mk, 0.0), rd)
            mesh_cmp.append({
                "family": fam,
                "Lz": rc["Lz"],
                "dx_coarse": rc["dx"],
                "dx_fine": rf["dx"],
                "eps_ext": rc["eps_ext"],
                "eps_gap": rc["eps_gap"],
                "grain_list_hash_coarse": gc["grain_list_hash"],
                "grain_list_hash_fine": gf["grain_list_hash"],
                "grain_list_hash_match": gc["grain_list_hash"] == gf["grain_list_hash"],
                "n_grains_slab_coarse": rc["packing"]["n_grains_slab"],
                "n_grains_slab_fine": rf["packing"]["n_grains_slab"],
                "diel_z_min_rel_coarse": gc["diel_z_min_rel"],
                "diel_z_min_rel_fine": gf["diel_z_min_rel"],
                "diel_z_max_rel_coarse": gc["diel_z_max_rel"],
                "diel_z_max_rel_fine": gf["diel_z_max_rel"],
                "z_mon_r_rel_match": abs(gc["z_mon_r_rel"] - gf["z_mon_r_rel"]) < 1e-12,
                "z_src_rel_match": abs(gc["z_src_rel"] - gf["z_src_rel"]) < 1e-12,
                "z_mon_t_rel_match": abs(gc["z_mon_t_rel"] - gf["z_mon_t_rel"]) < 1e-12,
                "n_diel_src_mon_coarse": gc["n_diel_mon_r"] + gc["n_diel_src"] + gc["n_diel_mon_t"],
                "n_diel_src_mon_fine": gf["n_diel_mon_r"] + gf["n_diel_src"] + gf["n_diel_mon_t"],
                "T_flux_coarse": rc["transport"]["T_flux"],
                "T_flux_fine": rf["transport"]["T_flux"],
                "T_flux_rel_diff": diffs["T_flux"]["rel_diff"],
                "R_flux_coarse": rc["transport"]["R_flux"],
                "R_flux_fine": rf["transport"]["R_flux"],
                "R_flux_rel_diff": diffs["R_flux"]["rel_diff"],
                "m070_fL_bare_coarse": rc["hh_mode_070"]["fL_bare"],
                "m070_fL_bare_fine": rf["hh_mode_070"]["fL_bare"],
                "m070_fL_eps_coarse": rc["hh_mode_070"]["fL_eps"],
                "m070_fL_eps_fine": rf["hh_mode_070"]["fL_eps"],
                "crosspol_coarse": rc["transport"]["trans_crosspol_ratio"],
                "crosspol_fine": rf["transport"]["trans_crosspol_ratio"],
                "D_early_coarse": rc["transport"]["D_early_uncorr"],
                "D_early_fine": rf["transport"]["D_early_uncorr"],
                "metrics": diffs,
            })

    key_order_metrics = [
        "T_flux", "R_flux", "m070_fL_bare", "m070_fL_eps", "m070_fL_air", "m070_fL_diel",
        "m070_ipr", "m100_fL_bare", "m100_ipr", "trans_crosspol_ratio", "p99_over_p10",
        "D_early_uncorr", "D_late_uncorr", "slowdown_ratio", "beta_D_late",
        "spec_g_full", "spec_r_full", "spec_g_060_080", "T_tail_end_over_peak",
    ]
    pairwise_audit = {}
    for famA, famB, label in PAIRWISE_CONTRASTS:
        rowsA = {(r["Lz"], r["seed"]): r for r in primary if r["family"] == famA}
        rowsB = {(r["Lz"], r["seed"]): r for r in primary if r["family"] == famB}
        entry = {"fam_A": famA, "fam_B": famB, "metrics": {}}
        for mk in key_order_metrics:
            sA = fam_summary[famA]["pooled"][mk]
            sB = fam_summary[famB]["pooled"][mk]
            if sA["mean"] is None or sB["mean"] is None:
                continue
            diff = sA["mean"] - sB["mean"]
            se_diff = math.sqrt(sA["se"] ** 2 + sB["se"] ** 2)
            p_diffs = []
            for key in sorted(set(rowsA) & set(rowsB)):
                va, vb = metrics[mk](rowsA[key]), metrics[mk](rowsB[key])
                if va is not None and vb is not None and math.isfinite(float(va)) and math.isfinite(float(vb)):
                    p_diffs.append(float(va) - float(vb))
            if len(p_diffs) > 1:
                pa = np.asarray(p_diffs, dtype=np.float64)
                p_se = float(pa.std(ddof=1)) / math.sqrt(len(pa))
                p_mean = float(pa.mean())
            else:
                p_se, p_mean = se_diff, diff
            m_abs = mesh_max_abs.get(mk, 0.0)
            m_rel = mesh_max_rel.get(mk, 0.0)
            ex_seed = abs(diff) > 2.0 * se_diff
            ex_mesh_abs = abs(diff) > m_abs
            ex_mesh_rel = (abs(diff) / max(1e-30, abs(sB["mean"]))) > m_rel
            entry["metrics"][mk] = {
                "mean_A": sA["mean"],
                "se_A": sA["se"],
                "mean_B": sB["mean"],
                "se_B": sB["se"],
                "diff_A_minus_B": round(diff, 6),
                "ratio_A_over_B": round(sA["mean"] / sB["mean"], 5) if abs(sB["mean"]) > 1e-30 else None,
                "se_diff_unpaired": round(se_diff, 6),
                "welch_t": round(diff / se_diff, 3) if se_diff > 1e-30 else None,
                "paired_diff_mean": round(p_mean, 6),
                "paired_diff_se": round(p_se, 6),
                "max_mesh_abs_diff": round(m_abs, 6),
                "max_mesh_rel_diff": round(m_rel, 5),
                "exceeds_2se": bool(ex_seed),
                "exceeds_mesh_abs": bool(ex_mesh_abs),
                "exceeds_mesh_rel": bool(ex_mesh_rel),
                "resolved_ordering": bool(ex_seed and ex_mesh_abs),
            }
        sa = fam_summary[famA]["size_scaling_T_flux"]
        sb = fam_summary[famB]["size_scaling_T_flux"]
        if sa and sb:
            sd = sa["dlnT_dLz"] - sb["dlnT_dLz"]
            ss = math.sqrt(sa["dlnT_dLz_se"] ** 2 + sb["dlnT_dLz_se"] ** 2)
            entry["size_slope_dlnT_dLz"] = {
                "slope_A": sa["dlnT_dLz"], "se_A": sa["dlnT_dLz_se"],
                "slope_B": sb["dlnT_dLz"], "se_B": sb["dlnT_dLz_se"],
                "diff": round(sd, 6), "se_diff": round(ss, 6),
                "exceeds_2se": bool(abs(sd) > 2.0 * ss),
                "note": "mesh uncertainty on dlnT/dLz not directly measured (mesh pairs are Lz=6 only)",
            }
        pairwise_audit[label] = entry

    out = {
        "solver_version": "v4_true_boundary_matched_and_lowkr_r2",
        "selftest": selftest,
        "selftest_matched": selftest_matched,
        "selftest_dx12": selftest_dx12,
        "selftest_v4": selftest_v4,
        "laminate_control": laminate_ctrl,
        "total_simulation_files": len(all_files),
        "primary_runs": len(primary),
        "deep_runs": len(deep_runs),
        "mesh_pair_runs": len(mesh_pairs),
        "n187_sensitivity_runs": len(n187_runs),
        "lowkr_supplement_runs": len(lowkr_runs),
        "reference_radius_conversion": {
            "source_r_definition": "circumscribing sphere radius r_circ (arXiv:2605.25098 line 142)",
            "r_eq_over_r_circ": 0.579378,
            "kr_circ_window": [0.62, 0.78],
            "kr_eq_window": [0.359214, 0.451915],
            "kr_circ_center_100_to_kr_eq": 0.579378,
            "primary_72_runs_kr_range": [0.45, 1.35],
            "primary_72_covers_reference_window": False,
            "lowkr_7_runs_kr_range": [0.25, 0.65],
            "lowkr_7_covers_reference_window": True,
        },
        "theorem1_bound_violations": t1_violations,
        "hh_max_div_ET_rel": hh_max_div,
        "hh_max_orth_LT_rel": hh_max_orth,
        "non_overlap_violations_total": ov_violations_nonov,
        "geometry_audit": {
            "diel_cells_on_src_or_monitors_total": diel_src_mon_total,
            "min_gap_to_mon_r": round(min_gap_mon_r, 6),
            "min_gap_to_src": round(min_gap_src, 6),
            "min_gap_to_mon_t": round(min_gap_mon_t, 6),
            "boundary_matched_runs_checked": bmatched_checked,
            "boundary_matched_interior_gap_bad_cells": interior_gap_bad_total,
            "boundary_matched_interior_gap_eps_min": bmatched_gap_eps_min,
            "boundary_matched_interior_gap_eps_max": bmatched_gap_eps_max,
        },
        "energy_conservation_audit": {
            "max_abs_energy_balance_err": max_abs_ebal_err,
            "max_U_rem_frac": max_u_rem,
            "T_plus_R_min_all": round(min_tpr, 6),
            "T_plus_R_max_all": round(max_tpr, 6),
            "T_plus_R_min_vacuum_bg": round(min_tpr_vacbg, 6),
            "T_plus_R_max_vacuum_bg": round(max_tpr_vacbg, 6),
        },
        "family_summary": fam_summary,
        "mesh_convergence": mesh_cmp,
        "mesh_max_abs_diff": {k: round(v, 6) for k, v in mesh_max_abs.items()},
        "mesh_max_rel_diff": {k: round(v, 5) for k, v in mesh_max_rel.items()},
        "pairwise_uncertainty_audit": pairwise_audit,
        "deep_late_time_runs": [
            {
                "family": r["family"], "Lz": r["Lz"], "t_max": r["t_max"],
                "T_flux": r["transport"]["T_flux"],
                "R_flux": r["transport"]["R_flux"],
                "T_plus_R": r["transport"]["T_plus_R"],
                "U_rem_frac": r["transport"]["U_rem_frac"],
                "energy_balance_err": r["transport"]["energy_balance_err"],
                "slowdown_ratio": r["transport"]["slowdown_ratio_Dlate_over_Dearly"],
                "beta_D_late": r["transport"]["beta_D_late"],
                "T_tail_end_over_peak": r["transport"]["T_tail_end_over_peak"],
                "spec_g_full": r["spec_full"]["g_mean"],
                "spec_r_full": r["spec_full"]["r_tilde_mean"],
                "spec_g_060_080": r["spec_win"]["g_mean"],
                "m070_fL_bare": r["hh_mode_070"]["fL_bare"],
                "m070_ipr": r["hh_mode_070"]["ipr"],
            }
            for r in deep_runs
        ],
        "n187_sensitivity_summary": {
            "n_runs": len(n187_runs),
            "eps_ext": 3.4969,
            "eps_gap": 1.0,
            "Lz": 12.0,
            "pooled": {k: agg_stats(n187_runs, fn) for k, fn in (
                ("T_flux", metrics["T_flux"]),
                ("R_flux", metrics["R_flux"]),
                ("T_plus_R", metrics["T_plus_R"]),
                ("m070_fL_bare", metrics["m070_fL_bare"]),
                ("m070_fL_eps", metrics["m070_fL_eps"]),
                ("m070_fL_diel", metrics["m070_fL_diel"]),
                ("m070_ipr", metrics["m070_ipr"]),
                ("trans_crosspol_ratio", metrics["trans_crosspol_ratio"]),
                ("p99_over_p10", metrics["p99_over_p10"]),
                ("D_early_uncorr", metrics["D_early_uncorr"]),
                ("D_late_uncorr", metrics["D_late_uncorr"]),
                ("T_tail_end_over_peak", metrics["T_tail_end_over_peak"]),
            )},
        },
        "lowkr_supplement_records": [
            {
                "tag": r["tag"], "family": r["family"], "Lz": r["Lz"], "seed": r["seed"],
                "eps_ext": r["eps_ext"], "eps_gap": r["eps_gap"],
                "kr_center": r["kr_center"], "kr_range": [r["kr_min"], r["kr_max"]],
                "hh_kr1": r["hh_kr1"], "hh_kr2": r["hh_kr2"],
                "T_flux": r["transport"]["T_flux"],
                "R_flux": r["transport"]["R_flux"],
                "T_plus_R": r["transport"]["T_plus_R"],
                "U_rem_frac": r["transport"]["U_rem_frac"],
                "energy_balance_err": r["transport"]["energy_balance_err"],
                "crosspol_T": r["transport"]["trans_crosspol_ratio"],
                "fL_0405": r["hh_mode_070"]["fL_bare"],
                "fLeps_0405": r["hh_mode_070"]["fL_eps"],
                "ipr_0405": r["hh_mode_070"]["ipr"],
                "p99_p10": r["contrast"]["p99_over_p10"],
                "T_tail_end_over_peak": r["transport"]["T_tail_end_over_peak"],
                "band_kreq_036_045": r["late_band_fraction_kreq"],
            }
            for r in lowkr_runs
        ],
        "all_primary_records_compact": [
            {
                "tag": r["tag"], "family": r["family"], "Lz": r["Lz"], "seed": r["seed"],
                "eps_ext": r["eps_ext"], "eps_gap": r["eps_gap"],
                "boundary_matched_only": r["boundary_matched_only"],
                "rho_box": r["packing"]["rho_box"], "rho_vox": r["packing"]["rho_slab_vox"],
                "rho_total_equiv": r["geometry"]["rho_slab_total_equiv"],
                "n_diel_mon_r": r["geometry"]["n_diel_mon_r"],
                "n_diel_src": r["geometry"]["n_diel_src"],
                "n_diel_mon_t": r["geometry"]["n_diel_mon_t"],
                "n_interior_gap_bad": r["geometry"].get("n_interior_gap_bad_cells", 0),
                "min_gap_src": r["geometry"]["min_gap_to_src"],
                "min_gap_mon_t": r["geometry"]["min_gap_to_mon_t"],
                "grain_list_hash": r["geometry"]["grain_list_hash"],
                "ov_viol": r["packing"]["overlap_violations"],
                "Psi": r["packing"]["mean_sphericity"], "nn_gap": r["packing"]["mean_nn_gap"],
                "S0": r["packing"]["S0_lowq"],
                "F_inc": r["transport"]["F_inc"],
                "T_flux": r["transport"]["T_flux"],
                "R_flux": r["transport"]["R_flux"],
                "T_plus_R": r["transport"]["T_plus_R"],
                "U_rem_frac": r["transport"]["U_rem_frac"],
                "energy_balance_err": r["transport"]["energy_balance_err"],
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
                "g_full": r["spec_full"]["g_mean"],
                "r_full": r["spec_full"]["r_tilde_mean"],
                "band_kreq_062_078": r["late_band_fraction_kreq"],
            }
            for r in primary
        ],
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {OUT}")
    print(
        f"Total={len(all_files)} (primary={len(primary)}, deep={len(deep_runs)}, mesh={len(mesh_pairs)}, n187={len(n187_runs)}, lowkr={len(lowkr_runs)})  "
        f"T1 viol={t1_violations}/{3*len(all_files)}  ov_viol={ov_violations_nonov}  diel_sm={diel_src_mon_total}  "
        f"bmatch={bmatched_checked} gap_bad={interior_gap_bad_total} gap_eps=[{bmatched_gap_eps_min},{bmatched_gap_eps_max}]  "
        f"max|ebal|={max_abs_ebal_err:.2e}  T+R=[{min_tpr:.5f},{max_tpr:.5f}]"
    )
    print("\n=== FAMILY SUMMARY (8 ENSEMBLES, POOLED Lz=9,12,15) ===")
    for fam, d in fam_summary.items():
        p = d["pooled"]
        sc = d["size_scaling_T_flux"]
        print(
            f"{fam:34s} ext={d['eps_ext']:4.2f} gap={d['eps_gap']:4.2f} "
            f"T={p['T_flux']['mean']:.4f}+-{p['T_flux']['se']:.4f} "
            f"R={p['R_flux']['mean']:.4f} dlnT/dL={sc['dlnT_dLz']:+.4f}+-{sc['dlnT_dLz_se']:.4f} "
            f"fL={p['m070_fL_bare']['mean']:.4f} fLe={p['m070_fL_eps']['mean']:.4f} "
            f"xpol={p['trans_crosspol_ratio']['mean']:.4f} IPR={p['m070_ipr']['mean']:.2f} "
            f"p99/10={p['p99_over_p10']['mean']:.2f} De={p['D_early_uncorr']['mean']:.4f}"
        )


if __name__ == "__main__":
    main()
