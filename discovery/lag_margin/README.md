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

## Zero-side evaluation of the near-null minimizer (2026-12-23; NUMERICAL, Ritz vector at N=96, double precision)
Scripts: `nullvec.py 1.45` (writes `zeros.npy`), `null_control.py`, `edge_scan.py`, helper `zero_side_common.py`.
f* = the even-sector minimizer on `V_0` at window T. Ratio = `|fhat(gamma_n)|^2` over the maximum of `|fhat|^2` within half a
spacing of gamma_n (1 = no vanishing, ~0 = a node).
1. **Identity check.** At T = 1.45 (mu = 5.95e-9): `Q(f*) = mu` vs `2 sum_{gamma<=542} |fhat(gamma)|^2 = 5.64e-9` (94.8%). The
   partial sums carry 0.42 of mu by gamma 50, 0.71 by 100, 0.86 by 200: most of the energy sits in zeros 10-80, well above the nodal region.
2. **Nodes at low zeros (interpolant reading, supported at low height).** Ratios 9.5e-16 (gamma 14), 1.2e-12 (21), 1.7e-9 (25), 3.7e-7 (30),
   8.7e-5 (33), 4.7e-4 (38); about 0.03-0.7 for zeros 7-10; median 0.57 for zeros 81-300 (generic). Mean `|fhat(gamma_n)|^2` over the
   first 60 zeros is 4.1e-11 for f* vs 1.4e-2 for generic unit vectors of the same space: suppression x3.4e8.
3. **Teeth.** The same ratio at points shifted off the zeros by 0.25 / 0.5 / 0.75 of the local spacing has median 0.67 / 0.85 / 0.37; among 200 random
   8-point sets in the same range none reaches the zeros' median (8.8e-5; fraction 0.000, so p < 0.005). The vanishing is specific to the zeros.
4. **Edge scaling (weak; NOT a result).** The height where the ratio first exceeds a threshold sits near `2 pi e^T`
   (ratio 1.1-1.7 across T = 1.10-1.55) but the fitted slope of `ln(edge)` against T is 1.52 / 1.36 / 1.06 for thresholds 1e-2 / 1e-1 / 5e-1
   (Nyquist predicts 1): threshold-dependent. A tempting relation `ln(1/mu) = kappa * N_smooth(edge)` has kappa nearly constant (2.5, spread 9%)
   at threshold 0.1 but drifts 17-39% at the others (3.5 to 2.2 across thresholds). With six T values and an integer count of zeros below the edge
   (2 to 7) this does not support a constant kappa. Treat the node-count law as unestablished.
Scope: Ritz vector at N = 96 near the double floor for T >= 1.5; f* is a numerical minimizer, not a proved extremal.

### Addendum (Turbo's midpoint control; supersedes the strength of items 2-3 above)
`midpoint_table.py`: median `|fhat|` at the zero ordinates vs at the midpoints between consecutive zeros, same height range; even sector, `V_0`,
N = 96, `||f*||_2 = 1` (orthonormal Legendre coefficient vector), double precision. Median ratio (zero/midpoint) and the fraction of zeros with
`|fhat(gamma)| < |fhat(midpoint)|`:

| zeros (gamma) | T = 1.15 | T = 1.30 | T = 1.45 |
|---|---|---|---|
| 1-5 (14-33) | 0.14 (0.60) | 9.4e-3 (1.00) | 1.1e-4 (1.00) |
| 6-10 (38-50) | 0.90 (0.60) | 0.74 (0.60) | 0.51 (0.60) |
| 11-20 (53-77) | 0.88 (0.50) | 1.13 (0.40) | 0.49 (0.70) |
| 21-40 (79-123) | 0.82 (0.55) | 1.01 (0.50) | 1.14 (0.40) |
| 41-299 (124-541) | 1.0-1.14 (0.42-0.50) | 1.02-1.07 (0.45-0.47) | 0.98-1.06 (0.45-0.51) |

**Reading, corrected.** The interpolant reading survives only for the lowest ~5 zeros and only from T about 1.3 up; at T = 1.15 it is weak (0.14, 60% of
zeros below their midpoints). For zeros 6-20 the preference is mild (ratio 0.5-0.9); beyond zero 20 there is none (ratio 1.0, fraction 0.5). The margin energy
sits in zeros 10-80 (item 1), exactly where this control shows no preference. So `mu` is small because `fhat*` is small over the whole sampled height range
(1e-4 to 1e-6, a smooth bump), not because it is specifically pinned at the zeros. **Retracted:** the "x3.4e8 below generic vectors" figure in item 2 is
confounded by smoothness (generic vectors of the space are rough at height) and is not evidence of zero-specific vanishing; the random-8-set test in item 3
(p < 0.005) is valid but covers only the first 8 zeros, which is the nodal region.

## High-precision margin function, T = 1.15 ... 2.40 (2026-12-23; falsifier (b); `hp_margin.py`, `hp_table.py`, raw output `hp_results.txt`)
Ball arithmetic, python-flint 0.9.0, working precision 393-626 bits (stated per line in `hp_results.txt`), even sector, `V_0` (cosh constraint via an exact Householder
reduction), Legendre basis N = 192 for T <= 1.80 and N = 256 for T >= 1.90, outer quadrature Nx = 300 (400 for T >= 2.30).
**What is rigorous:** the Ritz matrix entries for the quadrature as implemented (inner Gauss-Legendre is exact for the polynomial integrands) and the arithmetic; the
printed `mu_N` is a rigorous *upper* bound on the Ritz value `lambda_N` (Rayleigh quotient of an approximate eigenvector evaluated in balls); the Cholesky certificate gives a
lower bound within 1e-12 to 1e-6 relative of the printed value where it succeeded (6 of the 14 + convergence lines say NOT CERTIFIED, where ball growth defeated it; the upper bound
still holds). **What is not rigorous:** the truncation of the outer x-integral (Nx = 250 vs 400 agree to 11 digits at T = 2.2, and Nx = 200 vs 300 to 20 digits at T = 1.45, but
that is a check, not an enclosure) and N -> infinity (Ritz values decrease in N: `mu_N >= mu_infinity`, so `y = ln(1/mu_N)` is a lower bound on the true `y` only if the Ritz value
is the infimum for the exact quadratic form; N-convergence below is evidence).
**Validation against the double-precision code:** T = 1.45 N = 48: 6.08968e-9 (hp) vs 6.0897e-9 (double); T = 1.60 N = 64: 5.4222e-12 (hp) vs 5.487e-12 (double, 1.2% off: the noise floor
the first table flagged). The earlier double table is good to about 1% through T = 1.6.
**N-convergence (Ritz values decrease):** T = 1.9: N = 48 / 64 / 80 / 96 / 128 / 160 / 256 give 4.0103e-18 / 5.2198e-20 / 3.8177e-20 / 3.6519e-20 / 3.5139e-20 / 3.4728e-20 / 3.4306e-20
(last step -1.2%). T = 2.2: N = 128 / 192 / 256 give 1.0215e-31 / 9.341e-32 / 9.189e-32 (-8.6%, -1.6%). T = 2.4: N = 128 / 192 / 256 give 6.60e-41 / 8.512e-42 / 8.239e-42:
**N = 128 is badly under-resolved at T = 2.4** (factor 8), the last step is -3.2%. T = 2.3 was run at N = 128 and 256 only (2.409e-36 and 1.837e-36). Remaining N-error at the largest T is probably
1-3% in `mu` (about 0.03 in `y`), but that is an extrapolation of three points per T.
Sector check: `odd_unc` is 1.6e-17 at T = 1.9 and 9.3e-29 at T = 2.2 (N = 128), three orders above the even/V_0 value, so even/V_0 is the margin in this range.

**Table** (`y = ln(1/mu_N)`; both slopes named: `dy/dT = d ln(1/mu)/dT`, `a_loc = d ln y/dT = d ln ln(1/mu)/dT`):

| T | mu_N | y | y/e^{2T} | y/(T e^T) |
|---|---|---|---|---|
| 1.15 | 2.7258e-4 | 8.208 | 0.823 | 2.260 |
| 1.25 | 1.3017e-5 | 11.249 | 0.923 | 2.578 |
| 1.35 | 4.4712e-7 | 14.620 | 0.983 | 2.808 |
| 1.45 | 5.9142e-9 | 18.946 | 1.043 | 3.065 |
| 1.55 | 7.2051e-11 | 23.354 | 1.052 | 3.198 |
| 1.60 | 5.3251e-12 | 25.959 | 1.058 | 3.276 |
| 1.70 | 1.9649e-14 | 31.561 | 1.053 | 3.392 |
| 1.80 | 4.5588e-17 | 37.627 | 1.028 | 3.455 |
| 1.90 | 3.4306e-20 | 44.819 | 1.003 | 3.528 |
| 2.00 | 1.3448e-23 | 52.663 | 0.965 | 3.564 |
| 2.10 | 1.8404e-27 | 61.560 | 0.923 | 3.590 |
| 2.20 | 9.1885e-32 | 71.465 | 0.877 | 3.599 |
| 2.30 | 1.8372e-36 | 82.285 | 0.827 | 3.587 |
| 2.40 | 8.2389e-42 | 94.600 | 0.779 | 3.576 |

`a_loc` over successive intervals: 3.15, 2.62, 2.59, 2.09, 2.12, 1.95, 1.76, 1.75, 1.61, 1.56, 1.49, 1.41, 1.40 (T = 1.15 ... 2.40); `dy/dT` runs from 30 to 123.
**Reading (HEURISTIC, descriptive, chosen after seeing the data):** `a` does **not** settle at 2: it falls through 2 near T = 1.6 and reaches about 1.40 at T = 2.35, still falling slowly.
`y/e^{2T}` peaks at 1.06 (T = 1.6) and declines to 0.78, so `ln(1/mu) ~ c e^{2T}` is refuted over this range (this reverses my "closest simple scale" remark in the previous heuristic
paragraph). Laws tried on T >= 1.45: `c e^{2T}` (ln c spread 0.31), `c e^{1.5T}` (0.20), `c e^{2T} T^k` for k = 1, 2, 3 (spreads 0.80, 1.3, 1.8), free `c e^{aT}` (a = 1.68, max residual 0.063).
The ratio `y/(T e^T)` rises from 2.26 and flattens at 3.58 to 3.60 over T = 2.1 to 2.4, which is the shape `y ~ kappa T e^T`, the smooth zero count up to a height proportional to `e^T`
(a = 1 + 1/T: 1.43 at T = 2.35, against the observed 1.40). This is a fit to 14 points after trying five laws; 'plateau over 4 points' is not a test. A held-out check at T = 2.5 or 2.6 would not
separate it from a steady local exponent (both predict y = 109 +/- 1 at T = 2.5); separating them needs T >= 3, which is out of reach here (N of order 1000, working precision of 400+ digits).
**It does not show:** that `mu(T) > 0` for all T, any bound on `Q_lag`, or anything about `T -> infinity`. It shows that, in this range, the margin shrinks at a rate set by the zero-counting
scale `T e^T` and not by `e^{2T}`.

## Falsifier (c): arithmetic controls at ball-arithmetic precision (2026-12-23; `controls_hp.py`, raw output `hp_controls.txt`)
Design (per Turbo's catch, applied to my own control): window T, basis N, symbol, outer quadrature and constraint are held fixed; **only the atoms move**.
`Q = C_arch I + E0 + sum_a w_a (D(x_a) - 2 I)` with `(x_a, w_a) = (log p^k, (log p) p^{-k/2})`; `E0` and `C_arch` are computed once and shared by every control.
Even sector, V_0, N = 128 (N = 192 at T = 2.4), working precision 393-626 bits. A negative rigorous Rayleigh upper bound certifies the Ritz form indefinite on the N-dimensional subspace.
1. **Controls (all negative, all rigorous):** moving the n = 2 atom to the non-prime-power n = 6 keeping its weight: Ritz value -0.665 (T = 1.9), -0.702 (2.2), -0.703 (2.4). Moving the n = 3 atom to n = 6: -0.696, -0.906, -0.955.
   All positions jittered by +-0.05: -0.209 (T = 1.9), -0.594 (T = 2.4) (skipped at T = 2.2: an atom would leave the window). All weights times (1 + noise of size 1e-3): -1.9e-4, -2.6e-4, -3.9e-4. 14 of 14 negative, none close.
2. **Hellmann-Feynman sensitivity** `d lambda/d ln w_a = w_a v^T (D_a - 2I) v` at the minimizer, and the relative weight tolerance `lambda/|d lambda/d ln w_a|` (first-order change that takes the Ritz value to zero):
   | T (N) | lambda_N | atom (3,1) | atom (2,1) | atom (5,1) | atom (7,1) | atom (11,1) |
   |---|---|---|---|---|---|---|
   | 1.9 (128) | 3.514e-20 | 8.5e-19 | 1.5e-17 | 2.2e-13 | - | - |
   | 2.2 (128) | 1.022e-31 | 2.0e-30 | 3.6e-30 | 5.5e-26 | 1.3e-18 | - |
   | 2.4 (192) | 8.512e-42 | 1.5e-40 | 2.0e-40 | 1.9e-36 | 3.1e-30 | 0.95 |
   `d lambda/d ln w` for atom (3,1) is -0.041, -0.052, -0.057 and for (2,1) is +0.0023, +0.029, +0.042. The first-order law is verified directly: perturbing the (3,1) weight by 0.5 x tolerance halves
   the Ritz value (3.514e-20 -> 1.757e-20; 1.022e-31 -> 5.108e-32; 8.512e-42 -> 4.256e-42) and by 2 x tolerance sends it to minus itself (-3.5146e-20; -1.0216e-31; -8.5118e-42).
3. **Reading (HEURISTIC, numerical).** (i) The weights of the lowest atoms must be right to about `lambda / 0.05` relative: 18 digits at T = 1.9, 30 at T = 2.2, 40 at T = 2.4; so the number of digits of `log 2/sqrt 2`, `log 3/sqrt 3`
   that positivity in the window encodes is `y(T)/ln 10 - 1.3` with `y = ln(1/mu)` (19.5, 31.0, 41.1 minus 1.3), and since `y ~ kappa T e^T` over this range, it grows like the number of zeros below height `e^T`.
   (ii) The atom nearest the window edge is invisible: at T = 2.4, `(11,1)` has tolerance 0.95 because `x = log 11 = 2.398` lies within 0.002 of T, `D(x) - 2I = -2 S(x)` is built from an overlap of length `T - x`, and so the atom drops out of the
   form. This is geometry of the window, not arithmetic: at T = 2.4, `(5,1)` and `(7,1)` are already 4 and 10 orders less constrained than `(3,1)`. So "the weights must be exact" applies to the primes well below `e^T`, not to the largest primes in the window.
   (iii) It does not show that an arithmetic substitute with a *different* analytic continuation fails (the controls break the explicit-formula identity by design); what it shows is that the positivity test at hp precision has teeth
   proportional to the margin, and that a positive margin cannot be inherited by any perturbation of the low atoms larger than `lambda/0.05`.
