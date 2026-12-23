#!/usr/bin/env python3
"""Falsifier (c) at ball-arithmetic precision. Window T, basis N, symbol, quadrature, constraint: all held fixed; ONLY the arithmetic (atom positions / weights) moves.
Q = C_arch I + E0 + sum_a w_a (D(x_a) - 2 I), where atoms are (x_a, w_a) = (log p^k, (log p) p^{-k/2}) for the true lag form. E0 and C_arch (everything but the atoms) are computed once.
1. Hellmann-Feynman sensitivity of the Ritz value to each atom weight: d lambda / d ln w_a = w_a v^T (D_a - 2I) v at the minimizer v (reduced coordinates), and the
   relative weight tolerance delta_a = lambda / |d lambda / d ln w_a|; verified by perturbing one weight by 0.5 delta_a (should stay >= 0 to first order) and 2 delta_a (should flip).
2. Controls: move one atom to the non-prime-power integer 6 keeping its weight; jitter all positions off the integer-log lattice; replace weights by +-1e-3 relative noise.
A negative rigorous Rayleigh-quotient upper bound certifies that the Ritz form is indefinite (hence the exact form is not >= 0 on the same subspace).
usage: python controls_hp.py T N Nx dps
"""
import sys, time, random
import mpmath as mp
from flint import arb, arb_mat, ctx
from hp_margin import legendre_basis, reduce_even_Vo, primes_upto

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

def ritz(Qfull, N, T):
    A, n, c = reduce_even_Vo(Qfull, N, T)
    mat = mp.matrix(n, n)
    for i in range(n):
        for j in range(n): mat[i, j] = mp.mpf(A[i, j].mid().str(mp.mp.dps+10, radius=False))
    mat = (mat+mat.T)/2
    E, V = mp.eigsy(mat); k = min(range(n), key=lambda i: E[i])
    v = [arb(str(V[i, k])) for i in range(n)]
    Av = A*arb_mat([[x] for x in v]); ub = sum(v[i]*Av[i, 0] for i in range(n))/sum(x*x for x in v)
    return mp.mpf(E[k]), ub, A, n, v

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
    def assemble(spec):          # spec: list of (x, w); constant -2 sum w absorbed so that Q = Carch I + E0 + sum w (D - 2I)
        Q = I*Carch + E0
        for x, w in spec: Q += (Da(x) - I*2)*w
        return Q
    base = [(x, w) for p, k, x, w in atoms]
    print(f"T={T} N={N} Nx={Nx} prec={ctx.prec}b atoms={[(p, k) for p, k, x, w in atoms]}  (setup {time.time()-t0:.0f}s)")
    lam, ub, A, n, v = ritz(assemble(base), N, T)
    print(f"base (true lag form): lambda_N = {mp.nstr(lam, 12)}   rigorous Rayleigh upper bound {ub.str(10, radius=False)}")
    # Hellmann-Feynman sensitivities in reduced coordinates
    L_ = arb(T)/2
    Ared = {}
    for p, k, x, w in atoms:
        Aa, _, _ = reduce_even_Vo(Da(x) - I*2, N, T)      # same Householder (depends only on constraint); reduce returns the reduced block of the passed matrix
        vv = arb_mat([[xx] for xx in v]); num = (vv.transpose()*Aa*vv)[0, 0]; den = sum(xx*xx for xx in v)
        dlam = w*num/den                                   # d lambda / d ln w_a
        tol = lam/abs(mp.mpf(dlam.mid().str(30, radius=False)))
        Ared[(p, k)] = (Aa, dlam, tol)
        print(f"  atom (p={p},k={k}) w={w.str(8, radius=False)}: d lambda/d ln w = {dlam.str(8, radius=False)};  relative weight tolerance lambda/|dlambda| = {mp.nstr(tol, 4)}")
    # verify first-order threshold on the most sensitive atom
    pk = max(Ared, key=lambda q: abs(mp.mpf(Ared[q][1].mid().str(30, radius=False))))
    d = Ared[pk][2]
    for fac in (0.5, 2.0):
        spec = [(x, w*(1+arb(str(fac*d)))) if (p, k) == pk else (x, w) for p, k, x, w in atoms]
        l2, ub2, *_ = ritz(assemble(spec), N, T)
        print(f"  weight of atom {pk} x(1 + {fac} * tolerance): lambda_N = {mp.nstr(l2, 8)}  (rigorous upper bound {ub2.str(8, radius=False)})  -> {'NEGATIVE' if l2 < 0 else 'positive'}")
    # controls
    for name, spec in (
        ("n=2 atom moved to n=6 (same weight)", [(arb(6).log(), w) if (p, k) == (2, 1) else (x, w) for p, k, x, w in atoms]),
        ("n=3 atom moved to n=6 (same weight)", [(arb(6).log(), w) if (p, k) == (3, 1) else (x, w) for p, k, x, w in atoms]),
        ("all atom positions jittered by +-0.05 (weights kept)", [(x + (arb('0.05') if i % 2 == 0 else arb('-0.05')), w) for i, (p, k, x, w) in enumerate(atoms)]),
        ("all weights x(1 + 1e-3 * random sign/size)", [(x, w*(1 + arb(str(round(random.Random(7+i).uniform(-1, 1)*1e-3, 8))))) for i, (p, k, x, w) in enumerate(atoms)]),
    ):
        if any(x >= arb(T) for x, w in spec): print(f"  {name}: skipped (an atom would leave the window)"); continue
        l2, ub2, *_ = ritz(assemble(spec), N, T)
        print(f"  {name}: lambda_N = {mp.nstr(l2, 8)}  (rigorous upper bound {ub2.str(8, radius=False)}) -> {'NEGATIVE: form indefinite on this subspace' if ub2 < 0 else 'positive'}")
    print(f"[total {time.time()-t0:.0f}s]")
