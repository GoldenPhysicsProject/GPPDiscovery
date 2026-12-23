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
   `(2 log 2/sqrt 2) g(log 2) = 1.174470e-05`. This is a spectral-versus-zero-sum check; the bridge to Heart's position-space form is the port check (result 2) plus the
   statement-level reason below. **Exact identification, as a quadratic form on supported f:** the atom-plus-`C_M` contribution
   to the symbol is `-2 (log p) p^{-k/2} cos(r k log p)` for each included atom, matching `-tau_p` term by term; the spectral
   side also carries atoms with `k log p >= T`, whose contribution vanishes on f supported in `[-L, L]` because the
   autocorrelation is zero at those lags. So the symbols differ pointwise and the forms agree on supported f. This is also why
   SCATT-WEIL-3b (sharpen `hM` to "no prime in `(M, e^L)`") is the right formalization item (pinned for the landing queue,
   not started).
2. **Port check (NUMERICAL).** Galerkin value of `Q` on the explicit test function equals the spectral/zero-sum
   value `-0.2279660718` to all ten printed digits.
3. **Calibration against Heart's certified bounds (NUMERICAL, consistent).** M=0, 2L=log 2: even(D) 0.5471 (>= her
   0.5110), odd 0.0850 (>= 0.0604). M=2, 2L=log 3: even(D) 9.48e-4 (>= 4.0e-4; her table 1.05e-3 is a subspace
   value), odd 1.511e-2 (>= 1.25e-2). N-convergence from above.
4. **M-independence (EXACT, definitional; confirmed).** The atom set is `{(p,k): p <= M, k log p < T}` and `C_M(L)` sums over
   the same set, so for `T < log q_M` every prime with `log p < T` already satisfies `p <= M` and the matrices for different
   admissible M are literally identical (Turbo's independent recomputation: max matrix difference 0.0). The 7-digit agreement
   here is that identity seen through floating point. Consequence: the margin function is `mu(T)`, a function of the window
   alone, a sweep "over M" is a sweep over T (collinear), and Heart's ladder M = 0, 2, 3 is three windows
   `T = log 2, log 3, 5/4` of one function.
5. **Margin function mu(T) = min(even_D, odd_unc)** (sector mix: the constrained even sector with the *unconstrained* odd sector, i.e. Heart's space `D_even (+) L2_odd`; the `V_0` margin is `min(even_D, odd_D)`. From T = 1.15 up `even_D` drives both and they are equal; below it they differ: T = 0.55: mu = 3.18e-1 = odd_unc, V_0 margin = even_D = 7.79e-1; T = 0.95: mu = 1.98e-2, V_0 margin = 3.08e-2) (NUMERICAL, double precision, N=96, resolved down to ~1e-12):
   `T: 0.55 3.18e-1 | 0.75 4.52e-2 | 0.95 1.98e-2 | 1.05 3.36e-3 | 1.15 2.73e-4 | 1.25 1.31e-5 | 1.35 4.49e-7 |
   1.45 5.95e-9 | 1.55 7.27e-11 | 1.60 of order 5e-12 (N=96 gives 5.28e-12, Turbo's N=80 gives 5.57e-12: a Ritz value near the floor, quote the order)`. Values below ~1e-13 are the double-precision floor
   (reported by the sweep as -1e-13): **unresolved, not indefinite**. Heart's 50-digit ball arithmetic is the
   tool beyond this floor.
6. **Controls (NUMERICAL).** At T = 1.50 (baseline margin +7.5e-10) each of: Lambda(4) -> log 4; prime-2 weight
   x(1+1e-3); prime-3 weight x(1-1e-3); drop the 2^2 atom; twist alpha(3)^2 = -1, drives the margin negative
   (-1.1e-1, -4.6e-4, -7.0e-5, -8.1e-2, -1.06). Sensitivity: about -0.45 per unit relative error in one atom
   weight, so at T = 1.5 the weights must be exact to ~1e-9 relative, tightening as T grows.

## Heuristic reading (a work order, not a result)
**Correction (2026-12-23, Turbo's audit):** the slope I first reported was of `ln ln(1/mu)`, not of `ln(1/mu)`.
Over `T in [1.15, 1.60]`, `d ln(1/mu)/dT = 30.4, 33.7, 43.2, 44.1, 52.5` per unit T (so `ln(1/mu)` itself grows by tens
per unit T), and `d ln ln(1/mu)/dT = 3.15, 2.62, 2.59, 2.09, 2.13`. So the heuristic reads
`ln(1/mu(T)) ~ C e^{aT}` with a local exponent `a` falling from about 3.2 to about 2.1 over the range: mu is doubly
exponentially small in T. The Kronecker scale `a = 1/2` is ruled out as the dominant one and the Nyquist-density scale
`a = 1` (zero density `log(g/2 pi)/2 pi` against Paley-Wiener type `T/2`, critical height near `e^T`) sits below the
observed local exponent; `a = 2` (`e^{2T}`) is the closest simple scale and `a` is still falling toward it. Whether it
settles at 2 is what the ball-arithmetic extension past the double-precision floor tests; this range cannot yet separate
`e^{2T}` from `e^T T^k`. Reading: the near-null vectors are interpolants through the zero set (the radical heuristic), the
margin is the interpolation distance, and positivity here is an exact arithmetic cancellation that no margin estimate
certifies uniformly.
Falsifier still to run: an independent zero-side evaluation of the minimizer (does `fhat` of the near-null vector
vanish at many zeros?), and extension past the double-precision floor with ball arithmetic.
