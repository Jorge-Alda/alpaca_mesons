---
title: Gauss-Legendre quadrature for photon pseudoscalar-pair widths
status: numerical
created: 2026-10-22
updated: 2026-12-21
bibtex_keys: []
provenance: numerical-computation
---

# Implemented Gauss-Legendre quadrature for $a\to\gamma PP$

## Scope and assumptions

The Gauss-Legendre method is the official implementation of the odd WZW plus vector-exchange width, exposed as `photon_two_pseudoscalar_width`. The former nested-adaptive routine has been removed from the production module; the benchmark script retains a standalone adaptive reference for numerical comparisons. The official method preserves the same coherent amplitude (including the canonical orientation $-1$ WZW contact and the corrected $s$-channel vector sign), finite constant pole widths, Dalitz boundaries, normalization, and identical-particle factor. No literature source or physical input was changed in the quadrature algorithm.

## Inputs and provenance

- The amplitude, WZW contact, physical Dalitz domain, and width normalization are those of [alp-photon-pp-amplitude.md](alp-photon-pp-amplitude.md), [wzw-alp-photon-pp-amplitude.md](wzw-alp-photon-pp-amplitude.md), [alp-photon-pp-width.md](alp-photon-pp-width.md), and the implementation in `alpaca_chiral/photon_two_pseudoscalar.py`.
- The benchmark uses deterministic diagonal and Hermitian $ds$ source matrices from `scripts/benchmark_photon_pp_scalar.py` and fitted hadronic inputs read through the existing amplitude constructor.
- No external references were consulted for this numerical comparison.

## Method

For equal-mass daughters, the routine evaluates both Dalitz variables with vectorized Gauss-Legendre rules. A sine-squared map in $s$ smooths the kinematic endpoints. For unequal-mass daughters, it retains adaptive outer integration and applies converged Gauss-Legendre quadrature to the inner variable. The $t$ and crossed $u$ integrations are subdivided at real pole centers and at offsets of $\pm2m_V\Gamma_V$ and $\pm8m_V\Gamma_V$. The quadrature order starts at 16 and doubles through 32, 64, and 128; successive results are compared at relative tolerance `epsrel/4`. Unresolved inner integrations fall back to adaptive quadrature. For amplitudes with only an $s$-channel term, the inner integral is a quadratic polynomial and is evaluated exactly with a two-node Gauss-Legendre rule.

The public routine accepts the same five positional inputs as the former width and the keyword-only controls `order` (default 16) and `epsrel` (default $10^{-5}$). Exact-zero/closed channels return before quadrature construction.

## Verification

Command: `/Users/dantooine/miniforge3/envs/alpfil/bin/python -m unittest scripts.benchmark_photon_pp_quadrature`

On 2026-12-21, after the $s$-channel sign fix, the canonical WZW orientation $-1$ fix, and exact-zero roundoff canonicalization in `_wzw_scalar_coefficient`, all four tests pass (`test_width_agreement_and_order_convergence`, `test_exact_zeros`, `test_adaptive_fallback`, and `test_meson_exchange`). All nine nonzero cases agree with both the standalone nested-adaptive reference and the tightened ($2\times10^{-7}$ in each variable) adaptive reference, as well as order 16 versus order 32; the largest relative difference between the production Gauss-Legendre width and the adaptive reference across the nine benchmark cases is $3.19\times10^{-9}$. Exact-zero checks pass for `(0.2, pi+, pi-)`, `(1.5, pi+, pi0)`, `(1.5, KS, KS)`, and `(1.5, pi0, eta)`.

## Benchmark

Command: `/Users/dantooine/miniforge3/envs/alpfil/bin/python -m scripts.benchmark_photon_pp_quadrature --repeats 7`

Widths include amplitude preparation; timings are seven-run medians on 2026-12-21 in the `alpfil` environment. The measured widths, relative differences (Gauss-Legendre versus adaptive reference), times, and speedups were:

| $m_a$ (GeV) | Final state | Width (GeV) | Rel. diff. | Adaptive (ms) | Gauss-Legendre (ms) | Speedup |
|---:|:---|---:|---:|---:|---:|---:|
| 0.28 | $\pi^+\pi^-$ | $9.1897\times10^{-29}$ | $3.19\times10^{-9}$ | 9.36 | 5.86 | 1.60 |
| 0.60 | $\pi^+\pi^-$ | $2.1156\times10^{-15}$ | $3.06\times10^{-9}$ | 7.99 | 5.67 | 1.41 |
| 1.05 | $\pi^+\pi^-$ | $3.7447\times10^{-11}$ | $3.45\times10^{-10}$ | 9.98 | 8.94 | 1.12 |
| 1.50 | $\pi^+\pi^-$ | $4.7006\times10^{-12}$ | $1.56\times10^{-9}$ | 19.51 | 9.24 | 2.11 |
| 1.05 | $K^+K^-$ | $9.0253\times10^{-14}$ | $7.89\times10^{-10}$ | 11.74 | 9.81 | 1.20 |
| 1.50 | $K^+K^-$ | $1.1922\times10^{-10}$ | $6.13\times10^{-12}$ | 43.43 | 9.73 | 4.47 |
| 1.50 | $K_LK_S$ | $9.4921\times10^{-11}$ | $3.56\times10^{-12}$ | 38.94 | 11.53 | 3.38 |
| 1.50 | $K^+\pi^-$ | $1.2655\times10^{-13}$ | $2.76\times10^{-12}$ | 27.60 | 23.85 | 1.16 |
| 2.00 | $K^+\pi^-$ | $7.9458\times10^{-13}$ | $1.00\times10^{-12}$ | 54.59 | 33.23 | 1.64 |

All nine cases were faster in this repeated run (speedups $1.12$--$4.47$), with largest gains where narrow poles lie inside the physical Dalitz domain ($K^+K^-$ and $K_LK_S$ at $1.50$ GeV). These environment-specific timings do not support a universal speedup claim. Reproduce them with the benchmark script; the machine-readable run is generated on standard output.
