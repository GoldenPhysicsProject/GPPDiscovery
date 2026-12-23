#!/usr/bin/env python3
"""Falsifier (c) at ball-arithmetic precision, to Turbo's specification (bridge, 2026-12-23 audit of (b)).

FIXED BEFORE THE RUN (formulas and criterion; nothing below is tuned after seeing a number):
  Held fixed in every control: window T, basis size N, Nx, working precision, sector, archimedean part (C_arch, E0), quadrature, V_0 constraint.
  Moved: only the atoms (x_a, w_a) = (log p^k, (log p) p^{-k/2}); Q = C_arch I + E0 + sum_a w_a (D(x_a) - 2I).
  K1  atom (2,1) moved to position log 6, weight kept (same atom count).
  K2  atom (3,1) moved to position log 6, weight kept.
  K3  every position shifted by -0.03, weights kept (same count; off the integer-log lattice).
  K4  every weight multiplied by (1 + 1e-3 (-1)^i) in atom order (same count, same positions).
  K5  Lambda(n) -> log n: one atom per integer 2 <= n < e^T at (log n, (log n)/sqrt n)  [count differs; the 'all integers' analogue].
Criterion (Turbo): if y_control = ln(1/mu_control) is within 10% of y_prime at both T, the margin law at this scale is geometry and
smoothness; if the control is indefinite or y_control < 0.5 y_prime at both T, the arithmetic carries the margin; otherwise inconclusive.
Sectors: even/V_0 and odd (unconstrained), same N. N-convergence: run each T at two N.
Printed bounds: UB = ub.upper() + |ub.upper()|*1e-9 to 10 digits (>= lambda_min of the ball matrix; the version at fbd1abce multiplied by 1+1e-9, wrong for negative values, see README erratum); a negative UB certifies the Ritz form indefinite
on the N-dimensional subspace. Also reports Hellmann-Feynman weight tolerances lambda/|d lambda / d ln w_a| (first order).
usage: python controls_hp.py T N Nx dps
"""
import sys, time
import mpmath as mp
from flint import arb, arb_mat, ctx
from hp_margin import legendre_basis, reduce_even_Vo, primes_upto, up, down

def setup(T, N, Nx):
    L = arb(T)/2; Qn = N+2
    gin = [arb.legendre_p_root(Qn, k, weight=True) for k in range(Qn)]
    gx = [arb.legendre_p_root(Nx, k, weight=True) for k in range(Nx)]
    I = arb_mat(N, N, [1 if i == j else 0 for i in range(N) for j in range(N)])
    def D(x):
        al = L - x/2; be = -x/2
        ts = [al*s + be for s, w in gin]; ws = [al*w for s, w in gin]
        A = legendre_basis(N, [(t+x)/L for t in ts], L); B = legendre_basis(N, [t/L for t in ts], L)
        Aw = arb_mat([[A[i, j]*ws[j] for j in range(Qn)] for i in range(N)])
        S = Aw*B.transpose(); return 2*I - S - S.transpose()
    E0 = arb_mat(N, N); T_ = arb(T)
    for s, w in gx:
        x = T_*(s+1)/2; wx = T_*w/2; E0 += D(x)*(wx*arb(0.5)*(x/2).exp()/x.sinh())
    Carch = arb(1)/4; Carch = Carch.digamma() - arb.pi().log() + 2*(-L).exp().atanh() + 2*(-L).exp().atan()
    return L, I, D, E0, Carch

def prime_atoms(T):
    out = []
    for p in primes_upto(int(mp.floor(mp.e**mp.mpf(T)))):
        k = 1
        while k*mp.log(p) < T:
            lp = arb(p).log(); out.append((p, k, k*lp, lp/arb(p).sqrt()**k)); k += 1
    return out

def ritz(Qfull, N, T, odd=False):
    A, n, c = reduce_even_Vo(Qfull, N, T, odd=odd)
    mat = mp.matrix(n, n)
    for i in range(n):
        for j in range(n): mat[i, j] = mp.mpf(A[i, j].mid().str(mp.mp.dps+10, radius=False))
    mat = (mat+mat.T)/2
    E, V = mp.eigsy(mat); k = min(range(n), key=lambda i: E[i])
    v = [arb(str(V[i, k])) for i in range(n)]
    Av = A*arb_mat([[x] for x in v]); ub = sum(v[i]*Av[i, 0] for i in range(n))/sum(x*x for x in v)
    return mp.mpf(E[k]), ub, A, n, v

def fmt(ub):
    return f"UB = {up(ub)}  [ball {ub.str(20)}]  -> " + ("INDEFINITE (certified: UB < 0)" if ub.upper() < 0 else "positive")

if __name__ == "__main__":
    T = float(sys.argv[1]); N = int(sys.argv[2]); Nx = int(sys.argv[3]); dps = int(sys.argv[4])
    mp.mp.dps = dps; ctx.prec = int(dps*3.33)+60
    t0 = time.time(); L, I, D, E0, Carch = setup(T, N, Nx)
    atoms = prime_atoms(T)
    Dcache = {}
    def Da(x):
        key = x.str(60, radius=False)
        if key not in Dcache: Dcache[key] = D(x)
        return Dcache[key]
    def assemble(spec):
        Q = I*Carch + E0
        for x, w in spec: Q += (Da(x) - I*2)*w
        return Q
    base = [(x, w) for p, k, x, w in atoms]
    print(f"T={T} N={N} Nx={Nx} prec={ctx.prec}b atoms={[(p, k) for p, k, x, w in atoms]}  (setup {time.time()-t0:.0f}s)")
    lam, ub, A, n, v = ritz(assemble(base), N, T)
    print(f"[prime, even/V_0] lambda_N ~ {mp.nstr(lam, 12)} (approx)  {fmt(ub)}")
    mu_prime = ub.upper()
    lo, ubo, *_ = ritz(assemble(base), N, T, odd=True)
    print(f"[prime, odd unc.] lambda_N ~ {mp.nstr(lo, 12)} (approx)  {fmt(ubo)}   ratio odd/even = {mp.nstr(lo/lam, 4)}")
    # Hellmann-Feynman tolerances (even sector)
    for p, k, x, w in atoms:
        Aa, _, _ = reduce_even_Vo(Da(x) - I*2, N, T)
        vv = arb_mat([[xx] for xx in v]); num = (vv.transpose()*Aa*vv)[0, 0]; den = sum(xx*xx for xx in v)
        dlam = w*num/den; tol = lam/abs(mp.mpf(dlam.mid().str(30, radius=False)))
        print(f"  HF atom (p={p},k={k}): d lambda/d ln w = {dlam.str(6, radius=False)}  relative weight tolerance = {mp.nstr(tol, 4)}")
    # first-order check of the Hellmann-Feynman tolerance on the most sensitive atom: x(1 + 0.5 tol) should halve lambda, x(1 + 2 tol) should give about -lambda
    tols = {}
    for p, k, x, w in atoms:
        Aa, _, _ = reduce_even_Vo(Da(x) - I*2, N, T)
        vv = arb_mat([[xx] for xx in v]); num = (vv.transpose()*Aa*vv)[0, 0]; den = sum(xx*xx for xx in v)
        dlam = w*num/den; tols[(p, k)] = lam/abs(mp.mpf(dlam.mid().str(30, radius=False)))
    pk = min(tols, key=lambda q: tols[q])
    for fac in (0.5, 2.0):
        spec = [(x, w*(1+arb(str(fac*tols[pk])))) if (p, k) == pk else (x, w) for p, k, x, w in atoms]
        l2, ub2, *_ = ritz(assemble(spec), N, T)
        print(f"[HF check] weight of atom {pk} x (1 + {fac} x tolerance): lambda_N ~ {mp.nstr(l2, 8)} (base {mp.nstr(lam, 8)}; ratio {mp.nstr(l2/lam, 6)}; first order predicts {1-fac})  {fmt(ub2)}")
    ints = [n_ for n_ in range(2, int(mp.floor(mp.e**mp.mpf(T)))+1) if mp.log(n_) < T]
    controls = [
        ("K1 atom (2,1) -> position log 6", [(arb(6).log(), w) if (p, k) == (2, 1) else (x, w) for p, k, x, w in atoms]),
        ("K2 atom (3,1) -> position log 6", [(arb(6).log(), w) if (p, k) == (3, 1) else (x, w) for p, k, x, w in atoms]),
        ("K3 all positions shifted by -0.03", [(x - arb('0.03'), w) for p, k, x, w in atoms]),
        ("K4 weights x (1 + 1e-3 (-1)^i)", [(x, w*(1 + (arb('0.001') if i % 2 == 0 else arb('-0.001')))) for i, (p, k, x, w) in enumerate(atoms)]),
        (f"K5 Lambda(n)->log n, {len(ints)} atoms (count differs from {len(atoms)})", [(arb(n_).log(), arb(n_).log()/arb(n_).sqrt()) for n_ in ints]),
    ]
    for name, spec in controls:
        lc, ubc, *_ = ritz(assemble(spec), N, T)
        lco, ubco, *_ = ritz(assemble(spec), N, T, odd=True)
        print(f"[{name}] even/V_0: lambda_N ~ {mp.nstr(lc, 8)}  {fmt(ubc)}   |  odd unc.: lambda_N ~ {mp.nstr(lco, 8)}  {fmt(ubco)}")
        if ubc.upper() > 0:
            yc = -mp.log(mp.mpf(ubc.upper().str(30, radius=False))); yp = -mp.log(mp.mpf(mu_prime.str(30, radius=False)))
            print(f"    y_control = {mp.nstr(yc, 6)}, y_prime = {mp.nstr(yp, 6)}, mu_control/mu_prime = {mp.nstr(mp.mpf(ubc.upper().str(30, radius=False))/mp.mpf(mu_prime.str(30, radius=False)), 4)}")
        else:
            print(f"    control indefinite on this subspace: y_control undefined; mu_control = -|..| vs mu_prime = {up(mu_prime)}")
    print(f"[total {time.time()-t0:.0f}s]")
