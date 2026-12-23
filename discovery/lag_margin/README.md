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

## Heuristic reading (a work order, not a result) — SUPERSEDED, see the high-precision section below
**Correction (2026-12-23, Turbo's audit):** the slope I first reported was of `ln ln(1/mu)`, not of `ln(1/mu)`.
Over `T in [1.15, 1.60]`, `d ln(1/mu)/dT = 30.4, 33.7, 43.2, 44.1, 52.5` per unit T, and `d ln ln(1/mu)/dT = 3.15, 2.62, 2.59, 2.09, 2.13`:
mu is doubly exponentially small in T there, and the Kronecker scale `a = 1/2` is ruled out as the dominant one.
**Later results retire the rest of this paragraph's reading:** the claim that `a = 2` was "the closest simple scale, with `a` still falling toward it" is
refuted by the ball-arithmetic table to T = 2.40 (`a` falls through 2 to about 1.4; `y/e^{2T}` goes 1.06 -> 0.78), and the "interpolant through the zero set"
reading was weakened by the midpoint control to the lowest ~5 zeros (zero-side sections below). What remains standing is only the table.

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

## High-precision margin function, T = 1.15 ... 2.40 (falsifier (b); regenerated 2026-12-23 after Turbo's rigor audit)
All numbers in this section come from `hp_raw/` (30 runs of `hp_margin.py`, 5 of `controls_hp.py`, plus `double_validation.txt` from `margin.py`; each run file is the verbatim stdout of one run plus its exit status, none edited)
and from `hp_table.py`, which computes the table, the counts and the gaps from those files. Ball arithmetic, python-flint 0.9.0, working precision 259-626 bits (stated per line),
even sector with the `V_0` cosh constraint, Legendre basis N = 192 for T <= 1.80 and N = 256 for T >= 1.90, outer quadrature Nx = 300 (400 at T >= 2.30 and 2.40).

**What is certified, exactly.**
* `UB(rigorous)` is `ub.upper() x (1 + 1e-9)` printed to 10 digits, where `ub` is the ball Rayleigh quotient of an approximate eigenvector: so the printed number is `>= lambda_min(A_ball)`,
  the smallest eigenvalue of every matrix in the ball Ritz matrix for the quadrature as implemented. (The earlier version printed the ball's midpoint rounded to 8 digits and called it a bound; that
  printed inequality was false at the 1e-8 relative level. The table below moves by under 1e-8 relative, so no tabulated digit changes; the wording does.) `y = ln(1/UB)` is then a rigorous lower bound
  on `ln(1/lambda_N)`.
* `LB(Cholesky-certified)` is `s.upper() x (1 - 1e-9)`, where ball Cholesky succeeded on `A - sI` (every pivot ball positive), so `lambda_min > s` for every matrix in the ball. It is certified in 11 of the 14 final cells
  with relative gap `(UB - LB)/UB` between 1.8e-9 and 1.0e-6 (the 1e-9 slack is the rounding rule); it is **NOT CERTIFIED at T = 2.10, 2.20 and 2.40** (ball growth defeated the ladder down to 0.1 x lambda_N). The upper bound does not depend on it.
* **Not certified, checked only:** the truncation of the outer x-integral (Nx = 250 and 400 give identical UB at all 10 printed digits at T = 2.2, N = 192; Nx = 200 and 300 identical at T = 1.45, N = 64);
  the Householder reduction uses the constraint vector `c` computed by an (N+30)-node Gauss-Legendre quadrature, **not** an enclosure of the true `V_0` constraint (a check against N+300 nodes gives `max |dc| <= 8.4e-146`
  at T = 1.9, N = 256 and `<= 4.1e-186` at T = 2.4, N = 256, both from `sweep_*` raw files); and N -> infinity (Ritz values decrease in N, so the true infimum is below every `UB`; the N-sequences below are evidence).
  The inner Gauss-Legendre quadrature is exact (integrands are polynomials of degree <= 2N-2, N+2 nodes).
* `UB` depends slightly on how well the eigenvector is resolved: at T = 1.9, N = 256 the sweep (dps 130) gives 3.430612252e-20 and the controls run (dps 100) 3.430613047e-20 (2.3e-7 apart); both are valid upper bounds, the sweep value is tighter.

**Validation against the double-precision code** (`hp_raw/val_*`, `hp_raw/double_validation.txt`): T = 1.45, N = 48: hp 6.089682162e-9, double 6.089714523e-9; N = 64: 6.035847149e-9 vs 6.035908689e-9. T = 1.60, N = 64: hp 5.422151426e-12, double 5.486641277e-12 (+1.2%);
double N = 96 gives 5.275953446e-12, **below** the hp N = 192 bound 5.325067069e-12, which a Ritz sequence cannot do: the double values are off by 1-2% at T = 1.6. The earlier double table was therefore good to 1-2% there, not 1%.

**N-convergence** (Ritz values decrease; `UB`): T = 1.9: N = 48, 64, 80, 96, 128, 160, 256 give 4.010e-18, 5.220e-20, 3.818e-20, 3.652e-20, 3.514e-20, 3.473e-20, 3.431e-20 (last step -1.2%).
T = 2.2: N = 128, 192, 256: 1.0215e-31, 9.341e-32, 9.189e-32 (-8.6%, -1.6%). T = 2.3: N = 192, 256: 1.9121e-36, 1.8372e-36 (-3.9%) (this closes the gap Turbo flagged; an earlier N = 128 value is no longer filed).
T = 2.4: N = 128, 192, 256: 6.598e-41, 8.512e-42, 8.239e-42 (**N = 128 is wrong by a factor 8**; last step -3.2%). Residual N-error in `mu` at the largest T is plausibly 1-3% (about 0.03 in `y`), an extrapolation from two or three points.
**Sector check** (`ctl_*` raw files, same N): the unconstrained odd sector's Ritz value over the even/V_0 one is 458.6 (N = 128) and 459.6 (N = 256) at T = 1.9, 906.3 and 862.9 at T = 2.2, 1351 at T = 2.4 (N = 192): even/V_0 binds at every window checked.

**Table** (`y = ln(1/UB)`; both slope axes named: `dy/dT = d ln(1/mu)/dT`, `a_loc = d ln y/dT = d ln ln(1/mu)/dT`):

| T | N | UB (rigorous) | y | y/e^{2T} | y/(T e^T) |
|---|---|---|---|---|---|
| 1.15 | 192 | 2.725829240e-4 | 8.208 | 0.823 | 2.260 |
| 1.25 | 192 | 1.301722607e-5 | 11.249 | 0.923 | 2.578 |
| 1.35 | 192 | 4.471154900e-7 | 14.620 | 0.983 | 2.808 |
| 1.45 | 192 | 5.914231311e-9 | 18.946 | 1.043 | 3.065 |
| 1.55 | 192 | 7.205134204e-11 | 23.354 | 1.052 | 3.198 |
| 1.60 | 192 | 5.325067069e-12 | 25.959 | 1.058 | 3.276 |
| 1.70 | 192 | 1.964873553e-14 | 31.561 | 1.053 | 3.392 |
| 1.80 | 192 | 4.558813339e-17 | 37.627 | 1.028 | 3.455 |
| 1.90 | 256 | 3.430612252e-20 | 44.819 | 1.003 | 3.528 |
| 2.00 | 256 | 1.344778426e-23 | 52.663 | 0.965 | 3.564 |
| 2.10 | 256 | 1.840357420e-27 | 61.560 | 0.923 | 3.590 |
| 2.20 | 256 | 9.188511047e-32 | 71.465 | 0.877 | 3.599 |
| 2.30 | 256 | 1.837220767e-36 | 82.285 | 0.827 | 3.587 |
| 2.40 | 256 | 8.238915652e-42 | 94.600 | 0.779 | 3.576 |

`a_loc` over successive intervals (T = 1.15 ... 2.40): 3.152, 2.621, 2.592, 2.092, 2.115, 1.954, 1.758, 1.749, 1.613, 1.561, 1.492, 1.410, 1.395; `dy/dT` runs from 30.4 to 123.2. (Reproduce with `python hp_table.py`.)

**Reading (HEURISTIC, descriptive, chosen after seeing the data).** `a` does **not** settle at 2: it falls through 2 near T = 1.6 and is about 1.40 at T = 2.35, still falling slowly. `y/e^{2T}` peaks at 1.06 (T = 1.6) and declines to 0.78, so
`ln(1/mu) ~ c e^{2T}` is refuted over this range. N-error cannot rescue it: restoring `y/e^{2T} = 1.06` at T = 2.4 would need `y = 128` against the observed 94.6, while a 3% error in `mu` moves `y` by 0.03.
Laws tried on T >= 1.45, as the spread (max - min) of `ln` of the fitted constant: `c e^{2T}` 0.307; `c e^{1.5T}` 0.203; `c e^{2T} T^k`, k = 1, 2, 3: 0.796, 1.300, 1.804; free `c e^{aT}` (a = 1.682, max residual 0.063); and `kappa T e^T`, spread 0.161
(0.0066 over the last four points). **That is six laws, and `kappa T e^T` is the sixth**; it was tried after the first five failed to fit, so its flatness over four points is description, not a test. The strongest sentence the table carries:
*in this range the margin shrinks at a rate set by the zero-counting scale, not by `e^{2T}`.* A held-out T = 2.5 does not separate `kappa T e^T` (y = 109.3) from a steady `a = 1.40` (108.8); separating them needs T >= 3 (N of order 1000, hundreds of digits), out of reach here.
**It does not show:** that `mu(T) > 0` for all T, any bound on `Q_lag`, or anything about T -> infinity.

## Falsifier (c): atoms-only controls at ball-arithmetic precision (rerun 2026-12-23 to Turbo's specification; `controls_hp.py`, raw files `hp_raw/ctl_*`)
**Design, as specified:** window T, basis size N, Nx, precision, sector, archimedean part (`C_arch`, `E0`), quadrature and `V_0` constraint are identical in every control; only the atoms `(x_a, w_a) = (log p^k, (log p) p^{-k/2})` move,
by formulas written in the header of `controls_hp.py` before this rerun: K1 atom (2,1) to position `log 6`, weight kept; K2 atom (3,1) to `log 6`; K3 all positions shifted by -0.03; K4 weights times `(1 + 1e-3 (-1)^i)`; K5 `Lambda(n) -> log n`
(one atom per integer 2 <= n < e^T; this one changes the atom count, 5, 8, 10 atoms against 4, 7, 8). K1-K4 keep the atom count. **Honest limit on "fixed before the run":** Turbo's criterion was fixed before he read any (c) result; my formulas were fixed before this rerun but
after an earlier round (n -> 6, jitter, noise) that I had already seen come out negative, so K1-K5 are not blind.
**Criterion (Turbo):** `y_control` within 10% of `y_prime` at both T -> the margin law is geometry and smoothness; control indefinite or `y_control < 0.5 y_prime` at both T -> the arithmetic carries the margin; otherwise inconclusive.
**Outcome:** 5 (T, N) cells (T = 1.9 at N = 128, 256; T = 2.2 at N = 128, 256; T = 2.4 at N = 192) x 5 controls x 2 sectors = **50 of 50 Ritz values certified negative** (`UB < 0`, with the rounding rule), so `y_control` is undefined and the criterion's second branch applies **for these five controls**:
the arithmetic carries the margin. Values (even/V_0, N = 128 / N = 256): T = 1.9: K1 -0.66546 / -0.66549, K2 -0.69551 / -0.69562, K3 -0.08987 / -0.08988, K4 -9.324e-4 / -9.325e-4, K5 -0.4048 / -0.4051; T = 2.2: K1 -0.70174 / -0.70175, K2 -0.90644 / -0.90655, K3 -0.18734 / -0.18735,
K4 -1.2142e-3 / -1.2170e-3, K5 -0.6282 / -0.6291; T = 2.4 (N = 192): K1 -0.7033, K2 -0.9546, K3 -0.2155, K4 -1.693e-3, K5 -0.9841. The control values are stable in N (4th digit), so a different convergence rate cannot explain them (Turbo's requirement (i));
the odd sector is certified indefinite in every control too (requirement (ii)) and positive for the prime form (ratios above); bounds printed with the rounding rule (requirement (iii)).
**Reach of the result:** every control is a large perturbation (smallest `|lambda|` is 9e-4, against `mu` of 1e-20 to 1e-42), so this settles that the test has teeth for these formulas; the sharp statement is the first-order tolerance below.
**Erratum (2026-12-23, Turbo's audit of (c); sign defect in the printed UB for negative values).** `up(x)` at commit `fbd1abce` was `x.upper() * (1 + 1e-9)`; for a negative ball that moves the printed number *down*, so the printed `UB` of every negative line
(all 50 `ctl_*` control lines and the negative `[HF check]` lines) sits about 1e-9 relative **below** the ball's upper endpoint, and "printed UB >= lambda_min" is false for them (example: K1 even, T = 1.9, N = 128: printed -0.6654593224, ball upper endpoint
-0.665459321733..., 6.7e-10 below). **The indefiniteness certificate is untouched:** it is `ball upper endpoint < 0`, which holds by a wide margin (smallest |lambda| 9.3e-4 against a ball radius of order 1e-24). Positive lines (the whole of (b), the prime forms in (c)) are unaffected.
The raw `ctl_*` files are verbatim stdout of the code at `fbd1abce` and are deliberately **not** regenerated (that would destroy their provenance); `up`/`down` are now sign-aware (`x.upper() + |x.upper()|*1e-9`, `x.lower() - |x.lower()|*1e-9`) and tested on one negative and one positive ball.
Read the `ctl_*` printed `UB` for negative values as the ball midpoint to 10 digits, not as a bound; the ball itself is printed beside it.

**Hellmann-Feynman weight tolerances** (`lambda/|d lambda/d ln w_a|`, the relative change in one atom's weight that takes the Ritz value to zero at first order): T = 1.9 (N = 128): (3,1) 8.489e-19, (2,1) 1.540e-17, (2,2) 2.416e-16, (5,1) 2.184e-13; T = 2.2 (N = 128): (3,1) 1.979e-30, (2,1) 3.553e-30, (2,2) 2.850e-28, (5,1) 5.484e-26, (7,1) 1.251e-18, (3,2) 2.321, (2,3) 1.413e-12;
T = 2.4 (N = 192): (3,1) 1.497e-40, (2,1) 2.024e-40, (2,2) 1.646e-38, (5,1) 1.909e-36, (7,1) 3.127e-30, (3,2) 4.123e-21, (2,3) 8.747e-26, (11,1) 0.9511. The law is checked directly in every run (`[HF check]` lines): weight of (3,1) times `(1 + 0.5 tol)` gives `lambda`/base = 0.499989, 0.499998, 0.499999 and times `(1 + 2 tol)` gives -1.00017, -1.00003, -1.00001
(T = 1.9, 2.2, 2.4; first order predicts 0.5 and -1), with certified `UB < 0` for the latter.
**Reading (HEURISTIC).** The weights of the lowest atoms must be right to about `lambda/0.05` relative: 18, 30 and 40 digits at T = 1.9, 2.2, 2.4, which follows the same `y(T)/ln 10` count. The atom nearest the window edge is invisible by geometry, not arithmetic
(at T = 2.4, `(11,1)` has tolerance 0.95 because `log 11 = 2.398` is within 0.002 of T and `D(x) - 2I` is built from an overlap of length `T - x`). The controls break the explicit-formula identity by design; they do not show that no other arithmetic could pass.

## Falsifier (b), twins: Davenport-Heilbronn-style and Beurling (odd primes) atom sets (2026-12-23; `twins_hp.py`, raw files `hp_raw/twin_*`) — NUMERICAL, strict-spec scope
**Design (fixed in the script header before any run; criterion named first).** Same T (1.9, 2.2), N (128 and 256 at each T), Nx, precision, sectors (even/V_0 and odd unconstrained at the same N), quadrature, constraint and **the archimedean part of the prime form** (C_arch, E0 of zeta); only the atom list changes, as `(x, w) = (log n, c(n)/sqrt n)` with `c` = Lambda for the prime form.
**DH:** `chi` the character mod 5 with `chi(2) = i`, `kappa = (sqrt(10 - 2 sqrt 5) - 2)/(sqrt 5 - 1) = 0.28408`, `a(n) = Re chi(n) + kappa Im chi(n)` (the coefficients of `(1 - i kappa)/2 L(s,chi) + (1 + i kappa)/2 L(s, conj chi)`), `c` = coefficients of `-f'/f`, from `sum_{d|n} c(d) a(n/d) = a(n) log n`.
**BO:** Beurling system "odd primes" (all primes except 2): the prime atoms minus the `(2,k)`. **Criterion:** a twin FAILS at (T, N) if the even/V_0 upper bound is certified negative or `y_twin < 0.5 y_prime`; it PASSES (discrimination claim killed) only if `y_twin` is within 10% of `y_prime` at both T.
**Not run:** DH with DH's *own* archimedean part (conductor 5, odd character) and a Beurling system with an off-line zero by construction; this is the strict "same archimedean part" spec, so it is a statement about the atom lists with the zeta archimedean part held fixed, not a test of the DH function against its own Weil form.
**Outcome:** 2 twins x 2 T x 2 N x 2 sectors = **16 of 16 Ritz values certified negative** (`UB < 0`, sign-aware printer), so both twins FAIL at every cell; `y_twin` is undefined. Even/V_0: DH -0.84747 (T=1.9, N=128), -0.84790 (N=256), -1.57202 (T=2.2, N=128), -1.57215 (N=256); BO -0.53356, -0.53357, -0.53486, -0.53486. Odd: DH -1.62351, -1.62354, -1.67139, -1.67139; BO -0.49484, -0.49487, -0.54256, -0.54259. Stable in N to 4 digits. Prime form for the same runs: `3.5139e-20` / `3.4306e-20` (T=1.9), `1.0215e-31` / `9.1885e-32` (T=2.2), positive.
**Reading (what this does and does not show).** With the zeta archimedean part held fixed, neither a non-multiplicative coefficient set nor the multiplicative system with one atom family removed keeps the form positive: a margin of 1e-20..1e-31 against twin values of order 1, so the discrimination claim (positivity is not a generic property of the atom list) survives at this scope. It **does not** say DH fails the Weil criterion for DH's own form, and it is expected, not surprising: the atoms differ from the true prime atoms at the first atom (`c_DH(2) = 0.197` vs `log 2 = 0.693`), whose Hellmann-Feynman tolerance is ~1e-17 relative at T = 1.9.
**First-break lines (against my prediction filed 2026-12-23).** Prediction was "prime-power regrouping for DH, first break at `p^2` (T > log 4)" and "first `AdelicSchwartz` invocation for Beurling". **DH:** the regrouping `sum_n Lambda(n) h(n) = sum_p sum_k log p h(p^{k+1})` (`sum_vonMangoldt_eq_primePow`) first has no analogue at `n = 6` (`c_DH(6) = 1.9364`, `6` not a prime power, `log 6 = 1.792`, inside the T = 1.9 window and outside any window T <= 1.79), **not at `p^2`** (`c_DH(4) = -1.442` is a prime-power atom); the form already differs from the prime form at the first atom `n = 2`, and `c_DH(5) = c_DH(10) = 0` (ramified prime). Prediction refuted on the location; the corrected line is **numerical, from the table of `c`**. **Beurling (BO):** the lag-side lemmas (`inner_PM_eq_primeSide`, regrouping) are statements about weights on prime powers and hold for BO verbatim, and there is no Poisson on the lag side at all (item 2), so there is **no first-break line on the lag side**; the break is at the zero link: `zeta_BO(s) = zeta(s) * (1 - 2^{-s})` (product: removing the prime 2 multiplies by the inverse Euler factor; the `Re s = 0` zeros are those of the factor `1 - 2^{-s}` itself) has zeros on `Re s = 0` (`s = 2 pi i k / log 2`), off the critical line (**proved**, elementary), which is where the explicit-formula identity for the true arch part stops applying. The earlier prediction "first `AdelicSchwartz` invocation" is withdrawn: nothing on the lag side invokes it.

## Single-lag identification at p = 2, a = log 2: pre-registered formulas and a conventions check (2026-12-23; `ident_check.py`, output `hp_raw/ident_check_output.txt`) — NUMERICAL
Written before the run (script header). Profile `f(t) = (1 - (t/L)^2)^3` on `[-L, L]`, `L = 1` (window `T = 2L = 2 > log 2`); `fhat(r) = int f e^{-irt}`, `g(t) = int f(s) f(s+t) ds = (1/2 pi) int |fhat|^2 e^{irt} dr`.
(P) prime-2 term `2 (log 2) 2^{-1/2} g(log 2)` (position) vs `(1/2 pi) int 2 (log 2) 2^{-1/2} cos(r log 2) |fhat|^2 dr` (frequency); (A) `int h(r) |fhat(r)|^2 cos(a r) dr` with `h(r) = Re psi(1/4 + i r/2) - log pi`; (B) `pi (<f, H T_a f> + <f, H T_{-a} f>)` with the **position-kernel** form `<u,v>_H = (psi(1/4) - log pi)<u,v> + (1/2) int_0^inf (e^{x/2}/sinh x) <T_x u - u, T_x v - v> dx`. Prediction: P_pos = P_freq and A = B with `||hline f r||^2 = |fhat(r)|^2`; control: the doubled lag must differ.
**Result:** Plancherel `0.681984681984` vs `g(0) = 0.681984681985`; `P_pos = 2.517547671735e-1`, `P_freq = 2.517547671733e-1` (rel. 9e-13); `A = -6.202712013426`, `B = -6.202712013431` (rel. 9e-13), also equal at lags 0, 0.5, 1.0, 2.5; control `|A(a) - B(2a)|/|A(a)| = 0.49`. (A first run of this script used `scipy.integrate.quad` on the oscillatory frequency integrals and reported `P_pos != P_freq` and `A != B`: that was my quadrature failing the check, not the identity; Plancherel on the same grid showed it, and the filed script uses a fine trapezoid grid whose Plancherel check is printed.)
**What this is and is not.** It confirms the conventions (factors of `2 pi`, `pi`, `||hline f r||^2 = |fhat(r)|^2`) and the position-kernel/psi-symbol equality `Re psi(1/4 + i r/2) - psi(1/4) = int_0^inf (e^{x/2}/sinh x)(1 - cos r x) dx` (standard, exact). Both sides are exact by construction on the arch side and the prime side (Fourier inversion, the geometric series `sum_k (log p) p^{-ks} = -d/ds log(1 - p^{-s})` at `s = 1/2 + ir` giving the per-prime weight `E_p(r) = 2 Re[(log p) p^{-1/2 - ir}/(1 - p^{-1/2 - ir})]`). The mechanism for `log p` is the log-derivative of the local Euler factor, not sublattice Poisson. **What the tree already has on the sewing side (corrected on a second read; my first sentence here said the tree defines no sewing operator, which was wrong).** `ArchimedeanIdentification.hline g r = int g(u) e^{iru} du` (so `||hline f r||^2 = |fhat(r)|^2` up to the sign of `r`, matching the convention checked above, with inversion `g(v) = (1/2 pi) int e^{-irv} hline dr`); `PacketPairingWeilForm.rhoBar r = Re psi(1/4 + i r/2) - log pi`, i.e. exactly my `h`; `ECorrFullLagSelection.SewingData` (weight even, continuous, integrable; `lagTransform a = concretePacket f a weight`), with the **proved** selection theorem `weight_eq_of_lagTransform_eq` (equal lag transforms at every lag against a nonzero core profile force equal weights) and the vacuum datum `vacuumSewing` of weight `rhoBar`. The older `SewingOperatorData` cannot carry `rhoBar` (`no_sewingOperatorData_rhoBar`: its analytic field would need an entire extension; `rhoBar` has poles at `+-i/2`). So: arch side and conventions are as checked here; "any sewing datum whose lag transform equals the vacuum's has weight `rhoBar`" is already proved (`SewingData.vacuum_of_lagTransform_eq`). **What is open is not a statement about `h`:** it is whether the *physical* sewing operator's lag transform is a `SewingData` with the vacuum's lag transform, i.e. the identification of the physical object with `concretePacket f a rhoBar` at all lags; the tree has no definition of the physical sewing operator to state it against beyond the `SewingData` fields. The check here does not touch that.

## Contraction bound (Heart's joint 5): what it is, a pointwise-symbol check, and the M-fixed necessity test (2026-12-23; `symbol_check.py`, `mfixed_hp.py`, raw `hp_raw/mfix_*`, `hp_raw/symbol_check_output.txt`) — NUMERICAL
**Statement as defined in GPPDiscovery5 (not proved here).** `Q_lag^(M)(f) = ||f||^2_{H_arch + theta(M)} - ||C_M f||^2` with `||C_M f||^2 = sum_{p<=M} (log p)(1 - 1/p) ||E_p f||^2` and the per-prime Poisson-Gram identity `P_hat_p + log p = (log p)(1-1/p)/|1 - p^{-1/2-ir}|^2` (exact algebra; checked to 12 digits at r = 0.7 for p = 2, 3, 5, 7, 11). Joint 5 is `||C_M|| <= 1` on the pole-neutral core (`V_0` + window), for `M` past the threshold `M = 11` where `H_arch + theta(M)` is positive definite on all of `L^2`.
**Pointwise symbol check (prediction filed first: not nonnegative).** `Q-symbol(r) = rhobar(r) + theta(11) - sum_{p<=11} (log p)(1-1/p)/|1-p^{-1/2-ir}|^2` is **negative at r = 0 (-18.76) and at r = 100 (-0.478)** and positive at r = 1, 2, 5, 10, 14.13, 30. So the bound is not a pointwise symbol inequality; it holds, if at all, on window cores with the `V_0` constraint, through cancellation between frequency regions. Consistent with the Beurling obstruction already filed by Heart (the pure operator identities do not force it).
**M-fixed necessity test (prediction filed first: T = 2.7 indefinite; T = 2.6 not predicted).** `M = 11` fixed, atom `(13,1)` at `x = log 13 = 2.5649` deleted from the in-window form, window `T = 2.60` and `2.70` (overlap `T - log 13 = 0.035, 0.135`), N = 128 and 192, both sectors, same precision and quadrature as the FULL form. **8 of 8 Ritz values certified negative** (sign-aware): even/V_0 -0.00489 (T=2.6, N=128), -0.00697 (N=192), -0.2607, -0.2621 (T=2.7); odd -0.149, -0.158, -0.397, -0.397. The T = 2.6 case, where I had no prediction, is also indefinite: the atom is visible at overlap 0.035, with first-order weight tolerance `3.6e-9` (N=128) and `6.2e-11` (N=192) in the FULL form. By the pre-named criterion: **"no prime in (M, e^T)" is necessary at M = 11** at these T (the in-window form cannot outrun `log q_M`).
**FULL-form margins at T = 2.6, 2.7 are not converged in N and are NOT added to the table.** N = 128 -> 192: `1.49e-48 -> 3.48e-54` (T = 2.6), `6.49e-52 -> 6.98e-60` (T = 2.7), a factor 4e5 and 1e8 per step; the N = 192 values are upper bounds on the N = infinity infimum with an unquantified, probably large, gap, so no local exponent is computed from them. (At T = 2.4 the same N-step was 3%.)
**What this does and does not show.** It supports Turbo's sharp-threshold formulation (SCATT-WEIL-3b: no prime in `(M, e^T)`, not `floor(e^T) <= M`) as the right *necessary and sufficient-looking* condition for in-window positivity at M = 11, at two windows, numerically. It does not bear on whether `||C_M|| <= 1` can be proved from the sewing, and it does not address uniformity in M.

**Header correction (Turbo's audit, 2026-12-23).** The header of `mfixed_hp.py` as first pushed (`0e8ab38`) called this test "falsifier 1" and listed N = 192 and 256; the runs filed are N = 128 and 192 and this is falsifier 2 (`symbol_check.py` is falsifier 1). Header fixed in place; no result changes. The raw `mfix_*` files are unchanged.

## Theta vector check (Route 2 attack, 2026-12-23; `theta_check.py`, raw `hp_raw/theta_check_output.txt`) — NUMERICAL, 30 digits
Statement fixed in the script header before the run. `Theta(u) = sum_{n>=1} W e_n(u) = e^{u/2}(theta(e^{2u}) - 1)/2`, `W e_n(u) = e^{u/2} exp(-pi n^2 e^{2u})`.
**(T1)** `Theta(-u) - Theta(u) = sinh(u/2)`: difference 0 at 30 digits at u = 0.3, -1.1, 2.0. The reflection defect of Theta is exactly the pole functional `sinh(t/2)` (and the pole `e^{u/2}`), the same pair that `V_0` kills (`int f cosh(t/2) = int f sinh(t/2) = 0`). **(T2)** `2 int e^{(s-1/2)u} Theta(u) du = pi^{-s/2} Gamma(s/2) zeta(s)`: relative error -2e-26 (s = 2.5) and -1e-31 (s = 3): the completed zeta is the two-sided Laplace transform of Theta. **(T3)** `W e_{pn}(u) = p^{-1/2} W e_n(u + log p)`: exact to working precision, including a non-integer index (n = 2.5): decimation is a shift for **any** multiplicative index set, so covariance is not what distinguishes the integers from a Beurling system; only the reflection law (T1) does.
**Erratum (mine, same session).** The first T2 run failed (lhs negative, relative error -1.8) because my evaluator used `Theta(u) = Theta(-u) - sinh(-u/2)` for `u < 0`; T1 gives `Theta(u) = Theta(-u) + sinh(-u/2)`. Evaluator fixed, T1 itself was checked with the independent direct sum and was never wrong; the failing run's output was overwritten, not kept.

## Lemma 2 restated about Theta, the Beurling twin run on the statement, and the DH resolution gate (2026-12-23; `twin_theta.py`, raw `hp_raw/twin_theta_output.txt`) — NUMERICAL + paper
**Restated statement, `L2(N)`**, for a multiplicative semigroup `N` of positive reals and `Theta_N(u) = sum_{n in N} e^{u/2} exp(-pi n^2 e^{2u})`. (i) *Shift law* (algebra, any `N`): `W e_{pn}(u) = p^{-1/2} W e_n(u + log p)`, i.e. `W D_p = T_p W` with `D_p e_n = e_{pn}` decimation and `T_p` the tree's lag operator. (ii) *FE-form reflection*: `D_N(u) = Theta_N(-u) - Theta_N(u)` is a pure pole term, `D_N in span{e^{u/2}, e^{-u/2}}`; for `N` = all integers, `D = sinh(u/2)`.
**Beurling twin on the statement (BO = odd integers; prediction filed in the script header first).** (i) holds (the odd-integer vector is `Theta_N(u) - 2^{-1/2} Theta_N(u + log 2)` by (i); direct sum and this formula agree to 0.0 at 30 digits). (ii) fails: least-squares residual of `D` onto `span{e^{u/2}, e^{-u/2}}` over nine sample points is **5.8e-32 relative for the integers and 0.082 relative for the odd integers**. The exact line where the twin breaks is (ii), the reflection law, not (i).
**DH break line, on paper.** For `a(n) = Re chi(n) + kappa Im chi(n)` (chi mod 5, chi(2) = i, kappa = 0.28408) the vector `Theta_a = sum a(n) W e_n` has its own FE (odd character, own gamma factor), so (ii) holds in DH's own form; what fails is the Euler-factor consequence of (i), `(1 - a(p) T_p) Theta_a = sum_{p not| n} a(n) W e_n`, which needs `a(pn) = a(p) a(n)`. First failure: `a(2) a(3) = -kappa^2 = -0.0807` against `a(6) = 1` (chi(6) = chi(1) = 1), at `log 6 = 1.79`, the same first break as in the atoms experiment. The `e^{tu^2} Phi` deformation (`t < 0`) has no integer index at all.
**DH resolution gate (heuristic).** An off-line zero at height `gamma` is resolved by a window of length `T` only when the zeros below it are undersampled relative to the window: density `log(q gamma / 2 pi) / 2 pi` against Nyquist `T / 2 pi`, i.e. `T >= T_res = log(q gamma / 2 pi)`. For `zeta` (`q = 1`) at `gamma = 85.69935` that is 2.61; for DH (`q = 5`) it is **4.2226**. The descriptive margin law (`3.6 T e^T`, heuristic) then puts the form's margin at about **1.0e3 nats** at `T_res(DH)`, against 145 nats at `T = 2.7`, where the `N = 192` runs are already unconverged. So DH's off-line zero is **unresolved at every window within reach**; a positive Ritz value for a DH-with-own-archimedean-part form at feasible `T` would be filed "unresolved", never a pass, and the run is not made. Filed instead: the located obstruction (resolution out of reach) plus the paper break line above.
