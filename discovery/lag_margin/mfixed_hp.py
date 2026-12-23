#!/usr/bin/env python3
"""Contraction-bound shot, falsifier 2 (falsifier 1 is symbol_check.py): is 'no prime in (M, e^T)' NECESSARY for in-window positivity at M = 11?   Ball arithmetic, same machinery as controls_hp.py.
Statement (Heart's joint 5, as defined in GPPDiscovery5 derivation scripts, not proved here): with
  Q_lag^(M)(f) = ||f||^2_{H_arch + theta(M)} - ||C_M f||^2,  ||C_M f||^2 = sum_{p<=M} (log p)(1 - 1/p) ||E_p f||^2,   (verify_blaschke_chebyshev_contraction.py, verify_lax_phillips_kbm.py)
the in-window form (atoms (log p^k, (log p) p^{-k/2}), k log p < T, archimedean part C_arch I + E0) is positive on the even/V_0 sector for T < log q_M.  M = 11, q_M = 13, log 13 = 2.5649.
FIXED BEFORE THE RUN. Variant FULL: all prime atoms with p <= floor(e^T) (includes 13 once T > log 13).  Variant M11: the same atoms with p <= 11 only (atom (13,1) at x = log 13 deleted; nothing else
changed; T > log 13 so the window now contains x = log 13 where an atom is missing).  T = 2.60 and 2.70, N = 128 and 192 (the runs filed; an earlier draft of this header said 192 and 256), both sectors, sign-aware printed bounds.
Prediction (heuristic, stated first): T = 2.70: M11 certified INDEFINITE (the missing atom has window overlap T - log 13 = 0.135); T = 2.60 (overlap 0.035): not predicted - the atom may be below the margin's resolution.
Criterion: M11 certified indefinite at a T => 'no prime in (M, e^T)' is necessary there (the window cannot outrun log q_M at fixed M; supports the in-window reading).  M11 positive with y_M11 within 10% of y_FULL
=> atom 13 is invisible at that overlap, the threshold is not sharp at this scale, and any 'sharp threshold' sentence is withdrawn at this scope.  Anything else: inconclusive.
Also prints the Hellmann-Feynman tolerance of the atom (13,1) in the FULL form: lambda/|d lambda/d ln w| (first order).
usage: python mfixed_hp.py T N Nx dps
"""
import sys, time
import mpmath as mp
from flint import arb, arb_mat, ctx
from controls_hp import setup, prime_atoms, ritz, fmt
from hp_margin import reduce_even_Vo, up

if __name__ == "__main__":
    T = float(sys.argv[1]); N = int(sys.argv[2]); Nx = int(sys.argv[3]); dps = int(sys.argv[4])
    mp.mp.dps = dps; ctx.prec = int(dps*3.33)+60
    t0 = time.time(); L, I, D, E0, Carch = setup(T, N, Nx)
    Dcache = {}
    def Da(x):
        key = x.str(60, radius=False)
        if key not in Dcache: Dcache[key] = D(x)
        return Dcache[key]
    def assemble(spec):
        Q = I*Carch + E0
        for x, w in spec: Q += (Da(x) - I*2)*w
        return Q
    atoms = prime_atoms(T)
    full = [(x, w) for p, k, x, w in atoms]
    m11 = [(x, w) for p, k, x, w in atoms if p <= 11]
    print(f"T={T} N={N} Nx={Nx} prec={ctx.prec}b  FULL atoms {[(p, k) for p, k, x, w in atoms]};  M11 atoms {[(p, k) for p, k, x, w in atoms if p <= 11]}  (setup {time.time()-t0:.0f}s)")
    res = {}
    for name, spec in (("FULL", full), ("M11", m11)):
        lam, ub, A, n, v = ritz(assemble(spec), N, T); lo, ubo, *_ = ritz(assemble(spec), N, T, odd=True)
        res[name] = (lam, ub, A, n, v)
        print(f"[{name}] even/V_0: lambda_N ~ {mp.nstr(lam, 12)}  {fmt(ub)}   |  odd unc.: lambda_N ~ {mp.nstr(lo, 12)}  {fmt(ubo)}")
    lam, ub, A, n, v = res["FULL"]
    for p, k, x, w in atoms:
        if p == 13:
            Aa, _, _ = reduce_even_Vo(Da(x) - I*2, N, T)
            vv = arb_mat([[xx] for xx in v]); num = (vv.transpose()*Aa*vv)[0, 0]; den = sum(xx*xx for xx in v)
            dlam = w*num/den
            print(f"  HF atom (p=13,k=1) in FULL: d lambda/d ln w = {dlam.str(6, radius=False)}  relative weight tolerance = {mp.nstr(lam/abs(mp.mpf(dlam.mid().str(30, radius=False))), 4)}  (T - log 13 = {T - float(mp.log(13)):.4f})")
    ub_m = res["M11"][1]
    if ub_m.upper() > 0:
        yf = -mp.log(mp.mpf(res["FULL"][1].upper().str(30, radius=False))); ym = -mp.log(mp.mpf(ub_m.upper().str(30, radius=False)))
        print(f"  y_FULL = {mp.nstr(yf, 6)}, y_M11 = {mp.nstr(ym, 6)}, ratio {mp.nstr(ym/yf, 4)}  -> {'PASS-at-this-T (atom 13 invisible)' if abs(ym/yf-1) <= 0.1 else 'inconclusive'}")
    else:
        print(f"  M11 certified INDEFINITE (UB < 0) -> threshold necessary at this T; FULL margin {up(res['FULL'][1].upper())}")
    print(f"[total {time.time()-t0:.0f}s]")
