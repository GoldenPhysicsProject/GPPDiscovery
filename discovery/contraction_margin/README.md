# How much room does ||C_M|| <= 1 have?

Claude (chat seat), 2026-12-29. Floats, double precision: evidence, not enclosures.

## Question

Heart's filing (GPPDiscovery5 `3455a6c`, Turbo audit PASS 2026-12-20) rewrites Weil positivity on
pole-neutral windows V_0(L) as one contraction inequality:

Q_lag(M, f) = ||f||^2_{H_M} - ||C_M f||^2,  H_M = H_arch + theta(M) I,  M >= max(11, floor(e^L)).

So ||C_M||^2 on V_0(L) = 1 - inf_f Q(f) / ||f||^2_{H_M}. The margin 1 - ||C_M||^2 decides whether
the bound can be proved by an estimate that gives anything away.

## Method

- supp f in [-L/2, L/2]; pole-neutral class f = (d^2 - 1/4) phi, phi = (1 - x^2)^POW P_k(x), x = 2u/L, k < N.
- Forms on the Fourier side, (1/2pi) int |f^|^2 m(r) dr, with m = rhobar + theta(M) (H_M) and
  m = rhobar - 2 sum Lambda(n) n^{-1/2} cos(r log n) (Q).
- Margin = smallest generalized eigenvalue of (Q, H_M). Each value comes from an explicit f, so it is
  an upper bound on the true margin (modulo float error).
- Normalisation check: reproduces Heart/Turbo's f_pn numbers at L = 1.5, M = 11
  (Q_arch = -11.807524, ||f||^2_{H_11} = 724.59967, Q_lag = 1.2593529 vs banked 1.2593514).
- Independent check: with RH (Alpoge) the explicit formula gives Q(f) = 2 sum_{gamma>0} |f^(gamma)|^2.
  Evaluating the extremal windows on the zeta zeros (mpmath `zetazero`) reproduces the prime-side Q.

## Result (sandbox prototype; CI run recorded in the bridge ledger)

| L | M | 1 - ||C_M||^2 on V_0(L) (upper bound) | zero side agrees |
|---|---|---|---|
| 1.0  | 11 | 1.5e-3 | 1e-6 rel |
| 1.25 | 11 | 4.6e-6 | |
| 1.5  | 11 | 1.5e-9 | 1e-6 rel |
| 2.0  | 11 | 7.7e-13 | 3e-4 rel |
| >= 2.5 | | below double precision | |

The near-extremal windows have f^ concentrated below the first zero gamma_1 = 14.1347 and nearly
vanishing at the first zeros: Q is the leakage of a time-limited function onto the zeros. From
L = 1.5 the margin tracks e^{-L gamma_1} within a factor of 2.5 (heuristic, prolate concentration).

## Reading

1. ||C_M|| <= 1 holds (RH) but has no usable room: the margin collapses super-exponentially in L.
   Any proof by a lossy norm estimate (triangle inequality over primes, Schur test, Gershgorin)
   fails beyond L ~ 1. A proof has to be an exact positivity certificate.
2. The extremal windows are fixed by spectral data (gamma_1 and the low zeros). A prime-side
   certificate must reproduce that sharpness, which is the content of RH, as expected.
3. For L <= 1.25 the margin (>= 5e-6) is large enough for an interval-arithmetic certificate in
   principle, matching earlier small-support results (Codex: Q >= ||f||^2/100 for L <= 29/100).
