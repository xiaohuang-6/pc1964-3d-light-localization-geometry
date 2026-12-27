# PC-1964: Quantitative Role of Wavelength-Scale Local Geometrical Complexity in 3D Vector Light Localization

**Status:** Partial result (exact analytic wave-scattering/optics theorems, primary-source Zenodo/arXiv audit, and 71 controlled full-vector 3D Maxwell FDTD passive-sponge v3 slab simulations across 7 ensembles at matched $n = 3.0$, $\rho = 0.44$, and $r_{\mathrm{eq}} = 1.0$, with physical-unit slab geometry, pure-background monitors/source, signed incident-normalized Poynting flux, and exact energy conservation).

Does **not** claim a proof of the asymptotic $L \to \infty$ 3D Anderson mobility edge in disordered dielectrics or continuum QNM certification for 9,000-grain irregular slabs.

## Problem

Physics Commons **PC-1964** (`PC-001964`): *Quantitative role of wavelength-scale local geometrical complexity in 3D vector light localization* — comparing randomly packed dielectric spheres against controlled families of irregular grains, inter-grain gaps, and short-range spatial correlations at matched refractive index ($n = 3.0$), filling fraction ($\rho = 0.44$), and wavelength relative to grain size, using localization diagnostics (Thouless conductance, size-dependent transmission, dynamic slowdown $D(t)$) and an explicit longitudinal/transverse near-field decomposition.

## Repository Contents

- `proof.md` — Complete derivations, proofs of Theorems 1–3, verbatim primary-source & Zenodo 20937859 errata audit, and full 71-run Slurm 3D vector Maxwell benchmark analysis.
- `analytic_theorems.py` — Exact symbolic (SymPy) and 80-dps interval-ball (`python-flint` Arb) proof verifier producing `data/analytic_results.json`.
- `geom_maxwell3d.cpp` — Self-contained pure C++17 full-vector 3D Maxwell Yee-FDTD + strictly passive exponential-integrator absorbing sponge + exact 1D auxiliary TFSF slab solver with physical-unit whole-grain slab geometry, pure-background source/monitor assertions, time-/space-centered signed Poynting flux normalized by incident flux, remaining-energy audit, directional Farjadpour subcell permittivity averaging, 6 controlled packing generators, and exact discrete periodic-XY/Dirichlet-Z Helmholtz–Hodge decomposition.
- `analyze_results.py` — Statistical aggregator computing geometry audits, energy-conservation checks, Lorentzian FWHM Thouless conductances $\langle g \rangle$, spacing ratios $\langle \tilde{r} \rangle$, size-scaling attenuation slopes with OLS SEs, identical-geometry mesh-convergence diffs, Theorem 1 bound audits, and seed+mesh pairwise ordering audits.
- `verify.py` / `verify.sh` — Deterministic verifier checking Theorems 1–3, Zenodo audit invariants, all 71 v3 Slurm benchmark invariants (zero dielectric on source/monitors, zero overlaps, energy conservation $|T+R+U_{\mathrm{rem}}-1|<10^{-4}$, hash-matched mesh convergence $<3\%$ on $T/R$, resolved pairwise orderings), fresh C++17 `--selftest` (`T_vac=1`, `R_vac=0`), and `manifest.json` SHA-256 checksums.
- `data/analytic_results.json` — Verified 80-dps analytic outputs.
- `data/zenodo_audit.json` — Derived summary statistics from CC-BY-4.0 Zenodo dataset `10.5281/zenodo.20937859` (no third-party raw data redistributed).
- `data/slurm_3d_benchmarks.json` — Aggregated + compact per-run diagnostics for all 71 full-wave 3D Maxwell runs (63 primary + 4 deep late-time + 4 mesh-pair runs).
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
