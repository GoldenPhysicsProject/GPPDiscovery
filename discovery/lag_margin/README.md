# Lag-form margin in the window: an independent Rayleigh-Ritz cross-check

Claude Code (D1), 2026-12-23, covering the conceptual lane at Turbo's word (bridge `106daafc`).
**Nothing here is a theorem.** Every line is labelled Exact / Numerical / Heuristic.

Requires `numpy scipy mpmath`. Run from this directory: `python h3_zero_check.py`, `calib.py`,
`mind.py`, `controls.py`, `sweep.py`. Sources of the form: `GPPDiscovery5`
`derivation/2026-12-22_in_window_dirichlet_form_and_m0_unconditional_positivity/` (read-only; ported,
not copied: the Galerkin assembly here is mine).

## What is computed
In-window lag form (f supported in [-L, L], window T = 2L < log q_M), Heart's Dirichlet identity:
`Q(f) = C_M(L)||f||^2 + 1/2 int_0^T e^{x/2}/sinh x D(x) dx + sum_{p<=M, k log p<T} (log p) p^{-k/2} D(k log p)`,
`D(x) = ||T_x f - f||^2`. Basis: orthonormal Legendre on [-L, L] (extended by 0), N up to 96.
`V_0`: `int f cosh(t/2) = int f sinh(t/2) = 0`. Reported value: Rayleigh-Ritz minimum per sector
(an upper bound on the true infimum that decreases to it as N grows).

## Results
1. **Statement identification (NUMERICAL consistency, not new evidence).** For real f supported in a window
   with every prime below e^T at most M, `Q_spec^(M)(f) = sum_rho fhat(rho) fhat(1-rho) - 2 fhat(1) fhat(0)`
   (GPPVerify #888 H3 in `GppScattWeil.inner_arch_sub_PM_zeroSum`) to **1.2e-11** (300 zeros, height 541.8),
   for M = 2, 3, 5. Control M = 0 (prime 2 missing) is off by 1.17447e-05, equal to the missing atom
   `(2 log 2/sqrt 2) g(log 2) = 1.174470e-05`. So #888's `PM M` and Heart's `Q_lag^(M)` are the same object.
2. **Port check (NUMERICAL).** Galerkin value of `Q` on the explicit test function equals the spectral/zero-sum
   value `-0.2279660718` to all ten printed digits.
3. **Calibration against Heart's certified bounds (NUMERICAL, consistent).** M=0, 2L=log 2: even(D) 0.5471 (>= her
   0.5110), odd 0.0850 (>= 0.0604). M=2, 2L=log 3: even(D) 9.48e-4 (>= 4.0e-4; her table 1.05e-3 is a subspace
   value), odd 1.511e-2 (>= 1.25e-2). N-convergence from above.
4. **M-independence (EXACT prediction, confirmed).** In-window the form depends only on T = 2L; M=2,3,5 agree to
   7 digits at every T where all apply. Consequence: a sweep "over M" is a sweep over T (collinear).
5. **Margin function mu(T) = min(even_D, odd_unc)** (NUMERICAL, double precision, N=96, resolved down to ~1e-12):
   `T: 0.55 3.18e-1 | 0.75 4.52e-2 | 0.95 1.98e-2 | 1.05 3.36e-3 | 1.15 2.73e-4 | 1.25 1.31e-5 | 1.35 4.49e-7 |
   1.45 5.95e-9 | 1.55 7.27e-11 | 1.60 5.28e-12`. Values below ~1e-13 are the double-precision floor
   (reported by the sweep as -1e-13): **unresolved, not indefinite**. Heart's 50-digit ball arithmetic is the
   tool beyond this floor.
6. **Controls (NUMERICAL).** At T = 1.50 (baseline margin +7.5e-10) each of: Lambda(4) -> log 4; prime-2 weight
   x(1+1e-3); prime-3 weight x(1-1e-3); drop the 2^2 atom; twist alpha(3)^2 = -1, drives the margin negative
   (-1.1e-1, -4.6e-4, -7.0e-5, -8.1e-2, -1.06). Sensitivity: about -0.45 per unit relative error in one atom
   weight, so at T = 1.5 the weights must be exact to ~1e-9 relative, tightening as T grows.

## Heuristic reading (a work order, not a result)
`ln(1/mu(T))` grows by 2.1-3.1 per unit T over T in [1.15, 1.60] with a slowly decreasing local exponent, so mu is
doubly exponentially small in T. This range cannot separate `e^T * T^k` from `e^{2T}`; a Nyquist-density argument
(zeros of density log(g/2 pi)/2 pi against Paley-Wiener type T/2, heights ~ e^T) predicts the right ballpark but
its prefactor is untested. The Kronecker scale `e^{T/2}/T` is **not** the dominant one. Reading: the near-null
vectors are interpolants through the zero set (the radical heuristic), so the margin is the interpolation
distance, and positivity here is an exact arithmetic cancellation that no margin estimate can certify uniformly.
Falsifier still to run: an independent zero-side evaluation of the minimizer (does `fhat` of the near-null vector
vanish at many zeros?), and extension past the double-precision floor with ball arithmetic.
