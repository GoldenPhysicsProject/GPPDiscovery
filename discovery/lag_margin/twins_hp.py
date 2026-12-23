#!/usr/bin/env python3
"""Falsifier (b) twins at ball-arithmetic precision: Davenport-Heilbronn-style and Beurling (odd-primes) atom sets on the in-window lag form.
Written to Turbo's specification (bridge, 2026-12-23 audit entry 'item 2 banked ... (b) yes next'); atoms and criterion FIXED BEFORE ANY RUN, below.

Held fixed vs the prime form (controls_hp.py): window T, basis size N, Nx, precision, sectors (even/V_0 and odd unconstrained, same N), quadrature,
V_0 constraint, and the ARCHIMEDEAN PART of the prime form (C_arch, E0 of zeta). Only the atom list changes: Q = C_arch I + E0 + sum_a w_a (D(x_a) - 2I).
This is the strict spec ('same archimedean part'). It is NOT the DH form with DH's own archimedean part (conductor 5, odd character); that variant is not run.

Atom sets (every atom is (x, w) = (log n, c(n)/sqrt(n)) for integers 2 <= n < e^T with c(n) != 0, exactly as the prime form has c = Lambda):
  DH  chi = Dirichlet character mod 5 with chi(2) = i  (chi(1)=1, chi(2)=i, chi(3)=-i, chi(4)=-1, chi(5k)=0).
      kappa = (sqrt(10 - 2 sqrt 5) - 2)/(sqrt 5 - 1) = 0.28408...   a(n) = Re chi(n) + kappa Im chi(n)   (so f(s) = sum a(n) n^-s is the Davenport-Heilbronn function
      (1 - i kappa)/2 L(s,chi) + (1 + i kappa)/2 L(s,conj chi)).   c = -f'/f coefficients:  sum_{d|n} c(d) a(n/d) = a(n) log n,  c(1) = 0.
  BO  Beurling system 'odd primes': generalized primes = all primes except 2.  Atoms (p,k) for odd primes p with k log p < T; weight (log p) p^{-k/2}. (Exactly the prime atoms minus the three (2,k).)
Criterion (named before running). A twin FAILS (the arithmetic carries the margin, discrimination holds) at a (T, N) if its even/V_0 Ritz upper bound is certified
negative (UB < 0 with the sign-aware printer) or y_twin = ln(1/mu_twin) < 0.5 y_prime. A twin PASSES (discrimination claim killed, to be filed as such) if
y_twin is within 10% of y_prime at BOTH T = 1.9 and 2.2. Anything else: inconclusive. Same criterion on the odd sector reported separately.
usage: python twins_hp.py T N Nx dps
"""
import sys, time
import mpmath as mp
from flint import arb, ctx
from controls_hp import setup, prime_atoms, ritz, fmt
from hp_margin import up

def dh_coeffs(nmax):
    s5 = mp.sqrt(5); kap = (mp.sqrt(10 - 2*s5) - 2)/(s5 - 1)
    chi = {1: (1, 0), 2: (0, 1), 3: (0, -1), 4: (-1, 0), 0: (0, 0)}      # (Re, Im) of chi(n mod 5)
    a = {n: chi[n % 5][0] + kap*chi[n % 5][1] for n in range(1, nmax+1)}
    c = {}
    for n in range(1, nmax+1):                    # sum_{d | n} c(d) a(n/d) = a(n) log n, a(1) = 1
        c[n] = a[n]*mp.log(n) - sum(c[d]*a[n//d] for d in range(1, n) if n % d == 0)
    return a, c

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
    atoms = prime_atoms(T); base = [(x, w) for p, k, x, w in atoms]
    nmax = int(mp.floor(mp.e**mp.mpf(T)))
    a, c = dh_coeffs(nmax)
    dh = [(arb(n).log(), arb(str(mp.nstr(c[n], dps+5)))/arb(n).sqrt()) for n in range(2, nmax+1) if mp.log(n) < T and abs(c[n]) > mp.mpf(10)**(-dps//2)]
    bo = [(x, w) for p, k, x, w in atoms if p != 2]
    print(f"T={T} N={N} Nx={Nx} prec={ctx.prec}b  (setup {time.time()-t0:.0f}s)")
    print("DH a(n):", {n: mp.nstr(a[n], 6) for n in range(1, nmax+1)})
    print("DH c(n) = -f'/f coeff:", {n: mp.nstr(c[n], 8) for n in range(1, nmax+1)}, "(Lambda(n) for comparison:", {n: mp.nstr(mp.log(n) if n in (2,3,4,5,7,8,9) else 0, 6) for n in range(2, nmax+1)}, ")")
    print(f"DH atoms: n = {[n for n in range(2, nmax+1) if mp.log(n) < T and abs(c[n]) > mp.mpf(10)**(-dps//2)]}   BO atoms: {[(p, k) for p, k, x, w in atoms if p != 2]}")
    lam, ub, *_ = ritz(assemble(base), N, T); mp_ = ub.upper()
    lo, ubo, *_ = ritz(assemble(base), N, T, odd=True)
    print(f"[prime, even/V_0] lambda_N ~ {mp.nstr(lam, 12)} (approx)  {fmt(ub)}")
    print(f"[prime, odd unc.] lambda_N ~ {mp.nstr(lo, 12)} (approx)  {fmt(ubo)}")
    for name, spec in (("DH", dh), ("BO", bo)):
        lc, ubc, *_ = ritz(assemble(spec), N, T); lco, ubco, *_ = ritz(assemble(spec), N, T, odd=True)
        print(f"[{name}] even/V_0: lambda_N ~ {mp.nstr(lc, 8)}  {fmt(ubc)}   |  odd unc.: lambda_N ~ {mp.nstr(lco, 8)}  {fmt(ubco)}")
        if ubc.upper() > 0:
            yc = -mp.log(mp.mpf(ubc.upper().str(30, radius=False))); yp = -mp.log(mp.mpf(mp_.str(30, radius=False)))
            print(f"    y_twin = {mp.nstr(yc, 6)}, y_prime = {mp.nstr(yp, 6)}, y_twin/y_prime = {mp.nstr(yc/yp, 4)}  ->  {'FAIL' if yc < 0.5*yp else ('PASS-at-this-T' if abs(yc/yp-1) <= 0.1 else 'inconclusive')}")
        else:
            print(f"    twin indefinite on this subspace (UB < 0 certified) -> FAIL (arithmetic carries the margin); mu_prime = {up(mp_)}")
    print(f"[total {time.time()-t0:.0f}s]")
