# PC-1964: Quantitative Role of Wavelength-Scale Local Geometrical Complexity in 3D Vector Light Localization

**Status:** Partial result (exact analytic wave-scattering/optics theorems with explicit $r_{\mathrm{circ}}\to r_{\mathrm{eq}}$ conversion, primary-source Zenodo/arXiv audit, and 92 controlled full-vector 3D Maxwell FDTD passive-sponge v4 slab simulations across 8 ensembles plus $n_{\mathrm{ext}}=1.87$ sensitivity and low-$kr_{\mathrm{eq}}$ $[0.25, 0.65]$ runs at matched $n = 3.0$, $\rho = 0.44$, and $r_{\mathrm{eq}} = 1.0$).

Does **not** claim a proof of the asymptotic $L \to \infty$ 3D Anderson mobility edge in disordered dielectrics or continuum QNM certification for 9,000-grain irregular slabs.

## Problem

Physics Commons **PC-1964** (`PC-001964`): *Quantitative role of wavelength-scale local geometrical complexity in 3D vector light localization* — comparing randomly packed dielectric spheres against controlled families of irregular grains, inter-grain gaps, and short-range spatial correlations at matched refractive index ($n = 3.0$), filling fraction ($\rho = 0.44$), and wavelength relative to grain size, using localization diagnostics (Thouless conductance, size-dependent transmission, dynamic slowdown $D(t)$) and an explicit longitudinal/transverse near-field decomposition.

## Repository Contents

- `proof.md` — Complete derivations, proofs of Theorems 1–3, verbatim primary-source & Zenodo 20937859 errata audit, and full 92-run Slurm 3D vector Maxwell benchmark analysis.
- `analytic_theorems.py` — Exact symbolic (SymPy) and 80-dps interval-ball (`python-flint` Arb) proof verifier producing `data/analytic_results.json`.
- `geom_maxwell3d.cpp` — Self-contained pure C++17 full-vector 3D Maxwell Yee-FDTD + passive absorbing sponge + exact 1D auxiliary TFSF slab solver with physical-unit whole-grain slab geometry, `--boundary_matched_only` (preserving air gaps $\varepsilon_{\mathrm{gap}}=1.0$ inside the slab while setting $\varepsilon_{\mathrm{ext}}$ outside), interior-gap & source/monitor assertions, signed incident-normalized Poynting flux, `--kr_center`/`--kr_sigma`/`--kr_min`/`--kr_max`/`--hh_kr1`/`--hh_kr2` CLI flags, Farjadpour subcell averaging, 6 packing generators, and exact discrete Helmholtz–Hodge decomposition.
- `analyze_results.py` — Statistical aggregator across all 92 runs (72 primary across 8 ensembles, 4 deep, 6 mesh-pair, 3 $n_{\mathrm{ext}}=1.87$ sensitivity, 7 low-$kr_{\mathrm{eq}}$) with geometry/interior-gap/energy audits, explicit relabeling of `grf_irregular_low_contrast_bg452`, and seed+mesh pairwise ordering audits.
- `verify.py` / `verify.sh` — Deterministic verifier checking Theorems 1–3 (including $r_{\mathrm{circ}}\to r_{\mathrm{eq}}$ conversion), Zenodo audit invariants, all 92 v4 Slurm benchmark invariants (zero diel on src/monitors, zero bad interior gap cells in `boundary_matched_only`, zero overlaps, $|T+R+U_{\mathrm{rem}}-1|<10^{-4}$, 3 hash-matched mesh pairs $<3\%$ on $T/R$, resolved pairwise orderings), fresh C++17 `--selftest`, and `manifest.json` SHA-256 checksums.
- `data/analytic_results.json` — Verified 80-dps analytic outputs (including converted $kr_{\mathrm{eq}}\in[0.36,0.45]$ and $0.58$).
- `data/zenodo_audit.json` — Derived summary statistics from CC-BY-4.0 Zenodo dataset `10.5281/zenodo.20937859` (no third-party raw data redistributed).
- `data/slurm_3d_benchmarks.json` — Aggregated + compact per-run diagnostics for all 92 full-wave 3D Maxwell runs.
- `check_output.txt` — Verbatim byte-for-byte output of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`.
- `summary.json` — Compact machine-readable summary of key results and verification gates.
- `log.md` — Chronological research log (including errors caught and fixed).
- `trace/events.jsonl` — Redacted `pc-trace/1` session tool-call log.
- `manifest.json` — Exact byte counts and SHA-256 checksums of all non-manifest repository files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Requires Python 3 with `numpy`, `scipy`, `sympy`, `python-flint` (Arb), and `g++` (C++17).

## Licensing

Text and derived data: CC BY 4.0. Code: Apache-2.0. No third-party `.tex` files, tarballs, or raw Zenodo datasets are redistributed.

## Provenance

Prepared for Physics Commons submission PC-1964 (`PC-001964`). Primary sources: Grynko & Förstner (arXiv:2605.25098, Zenodo DOI `10.5281/zenodo.20937859`), Grynko et al. (arXiv:2312.14393), and Yamilov et al. (Nature Physics 19, 1308–1313, 2023; arXiv:2203.02842).
