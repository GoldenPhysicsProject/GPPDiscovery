#!/usr/bin/env python3
"""High-precision (ball arithmetic, python-flint) Ritz value of the in-window lag form on the even sector with the V_0 cosh constraint.
Same form as margin.py. What is rigorous and what is not:
  * RIGOROUS (ball arithmetic): the Ritz matrix entries for the *quadrature as implemented* (inner Gauss-Legendre with N+2 nodes is exact for the
    polynomial integrands; digamma, atan, atanh, exp, sinh are arb), the Householder reduction FOR THE COMPUTED constraint vector c, the Cholesky
    certificate of a lower bound s <= lambda_min(A_N) and the Rayleigh-quotient upper bound lambda_min(A_N) <= r.
  * NOT rigorous: the constraint vector c itself (computed by an (N+30)-node Gauss-Legendre quadrature, not an enclosure of the true V_0 constraint;
    checked against N+300 nodes with the `check` argument, a check and not an enclosure); the truncation error of the outer x-integral (Nx-node
    Gauss-Legendre; checked only by changing Nx); and the passage N -> infinity (Ritz values decrease in N; the true infimum is below every printed
    value; N-convergence is evidence, not a bound).
  * Printed bounds: UB = ub.upper() + |ub.upper()|*1e-9, LB = lb.lower() - |lb.lower()|*1e-9 (sign-aware; runs before the fix at commit fbd1abce used
    multiplication by 1 +- 1e-9, which is wrong for negative values: see README erratum).
usage: python hp_margin.py T N Nx dps [M|-] [sector] [check]    sector: even (default, V_0-constrained even) | odd_unc (unconstrained odd)
"""
import sys, time
import mpmath as mp
from flint import arb, arb_mat, ctx

def primes_upto(M): return [p for p in range(2, M+1) if all(p % q for q in range(2, int(p**.5)+1))]

def legendre_basis(N, us, L):
    """N x len(us) arb_mat of phi_k(t) = sqrt(2k+1) P_k(u)/sqrt(2L), u = t/L given directly as list of arb."""
    c = [arb(2*k+1).sqrt()/arb(2*L).sqrt() for k in range(N)]
    rows = [[None]*len(us) for _ in range(N)]
    for j, u in enumerate(us):
        pm, p = arb(1), u
        rows[0][j] = c[0]*pm
        if N > 1: rows[1][j] = c[1]*p
        for k in range(1, N-1):
            pn = ((2*k+1)*u*p - k*pm)/(k+1); rows[k+1][j] = c[k+1]*pn; pm, p = p, pn
    return arb_mat(rows)

def build_Q(T, N, Nx, M=None, odd=False):
    L = arb(T)/2
    if M is None: M = int(mp.floor(mp.e**mp.mpf(T)))
    pr = primes_upto(M)
    Qn = N+2
    gin = [arb.legendre_p_root(Qn, k, weight=True) for k in range(Qn)]
    gx = [arb.legendre_p_root(Nx, k, weight=True) for k in range(Nx)]
    I = arb_mat(N, N, [1 if i == j else 0 for i in range(N) for j in range(N)])
    def D(x):
        al = L - x/2; be = -x/2
        ts = [al*s + be for s, w in gin]; ws = [al*w for s, w in gin]
        A = legendre_basis(N, [(t+x)/L for t in ts], L); B = legendre_basis(N, [t/L for t in ts], L)
        Aw = arb_mat([[A[i, j]*ws[j] for j in range(Qn)] for i in range(N)])
        S = Aw*B.transpose()
        return 2*I - S - S.transpose()
    E0 = arb_mat(N, N)
    T_ = arb(T)
    for s, w in gx:
        x = T_*(s+1)/2; wx = T_*w/2
        E0 += D(x)*(wx*arb(0.5)*(x/2).exp()/x.sinh())
    C = arb(1)/4; C = C.digamma() - arb.pi().log() + 2*(-L).exp().atanh() + 2*(-L).exp().atan()
    Ep = arb_mat(N, N)
    atoms = []
    for p in pr:
        k = 1
        while k*mp.log(p) < T: atoms.append((p, k)); k += 1
    for p, k in atoms:
        lp = arb(p).log(); C -= 2*lp/arb(p).sqrt()**k
        Ep += D(k*lp)*(lp/arb(p).sqrt()**k)
    return C*I + E0 + Ep, atoms, M

def constraint_vector(N, T, extra=30):
    """c_k = int phi_k(t) cosh(t/2) dt over [-L, L] for even k, by Gauss-Legendre with N+extra nodes. A quadrature, NOT an enclosure of the true constraint."""
    L = arb(T)/2
    idx = [i for i in range(N) if i % 2 == 0]
    gq = [arb.legendre_p_root(N+extra, k, weight=True) for k in range(N+extra)]
    ts = [L*s for s, w in gq]; ws = [L*w for s, w in gq]
    B = legendre_basis(N, [t/L for t in ts], L)
    return [sum(B[i, j]*ws[j]*(ts[j]/2).cosh() for j in range(len(ts))) for i in idx]

def reduce_even_Vo(Q, N, T, odd=False, extra=30):
    """Even-even block restricted to int f cosh(t/2) = 0 via a Householder reflection; returns the (n-1)x(n-1) arb_mat A."""
    L = arb(T)/2
    idx = [i for i in range(N) if (i % 2 == 0) != odd]; n = len(idx)
    Qe = arb_mat([[Q[i, j] for j in idx] for i in idx])
    if odd: return Qe, n, None
    c = constraint_vector(N, T, extra)
    nc = sum(ci*ci for ci in c).sqrt()
    v = [ci for ci in c]; v[0] = v[0] + nc            # reflection sending c -> -|c| e_0 (c0 > 0)
    vv = sum(x*x for x in v)
    H = arb_mat([[(1 if i == j else 0) - 2*v[i]*v[j]/vv for j in range(n)] for i in range(n)])
    A = H.transpose()*Qe*H
    return arb_mat([[A[i, j] for j in range(1, n)] for i in range(1, n)]), n-1, c

def chol_pd(A, n):
    """Ball-arithmetic Cholesky: True iff every pivot ball is strictly positive (then A is positive definite for every matrix in the ball)."""
    a = [[A[i, j] for j in range(n)] for i in range(n)]
    for k in range(n):
        piv = a[k][k]
        if not piv > 0: return False
        d = piv.sqrt()
        for i in range(k+1, n): a[i][k] = a[i][k]/d
        for j in range(k+1, n):
            for i in range(j, n): a[i][j] = a[i][j] - a[i][k]*a[j][k]
        for i in range(k+1, n):
            for j in range(k+1, i+1): pass
    return True

def up(x, d=10):
    """Print x (an arb) rounded UP at d significant digits: x.upper() + |x.upper()| * 10^(1-d), which exceeds the half-unit rounding error for either sign.
    (Multiplying by 1+eps moves a NEGATIVE number down; the 2026-12-23 version did that, see README erratum.)"""
    u = x.upper()
    return (u + abs(u)*arb(10)**(1-d)).str(d, radius=False)

def down(x, d=10):
    """Print x (an arb) rounded DOWN at d significant digits: x.lower() - |x.lower()| * 10^(1-d), for either sign."""
    l = x.lower()
    return (l - abs(l)*arb(10)**(1-d)).str(d, radius=False)

def certify(A, n, dps):
    mp.mp.dps = dps
    mat = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            mat[i, j] = mp.mpf(A[i, j].mid().str(dps+10, radius=False))
    mat = (mat+mat.T)/2
    E, V = mp.eigsy(mat)
    k = min(range(n), key=lambda i: E[i]); lam = E[k]
    v = [arb(str(V[i, k])) for i in range(n)]
    Av = A*arb_mat([[x] for x in v])
    num = sum(v[i]*Av[i, 0] for i in range(n)); den = sum(x*x for x in v)
    ub = num/den
    # lower bound: largest s from a geometric ladder with chol_pd(A - s I) true
    lo = None; frac = None
    for frac in ('0.999999999999', '0.999999', '0.999', '0.99', '0.9', '0.5', '0.1'):
        s = arb(str(lam))*arb(frac)
        As = A - arb_mat(n, n, [s if i == j else 0 for i in range(n) for j in range(n)])
        if chol_pd(As, n): lo = s; break
    return lam, ub, (lo.upper() if lo is not None else None), (frac if lo is not None else None)

if __name__ == "__main__":
    T = float(sys.argv[1]); N = int(sys.argv[2]); Nx = int(sys.argv[3]); dps = int(sys.argv[4]); M = int(sys.argv[5]) if len(sys.argv) > 5 and sys.argv[5] != '-' else None; sector = sys.argv[6] if len(sys.argv) > 6 else 'even'
    ctx.prec = int(dps*3.33)+60
    t0 = time.time(); Q, atoms, Mused = build_Q(T, N, Nx, M)
    A, n, c = reduce_even_Vo(Q, N, T, odd=(sector == 'odd_unc'))
    t1 = time.time()
    lam, ub, lo, frac = certify(A, n, dps)
    rad = max(Q[i, i].rad() for i in range(N))
    print(f"T={T} N={N} Nx={Nx} prec={ctx.prec}b M={Mused} atoms={atoms} max entry radius(Q diag)={float(rad):.1e}")
    print(f"  {sector} Ritz value lambda_N ~ {mp.nstr(lam, 12)} (approximate: mpmath eigsy of the midpoint matrix)")
    print(f"  UB(rigorous) = {up(ub)}   [Rayleigh-quotient ball {ub.str(25)}; printed = ub.upper() x (1+1e-9), rounded to 10 digits, so printed >= lambda_min(A_ball)]")
    if lo is not None:
        print(f"  LB(Cholesky-certified) = {down(lo)}   [A - sI positive definite for every matrix in the ball at s = {frac} x lambda_N approx; printed = s.upper() x (1-1e-9)]   [assemble {t1-t0:.0f}s, eig+cert {time.time()-t1:.0f}s]")
    else:
        print(f"  LB NOT CERTIFIED (ball growth defeated the Cholesky ladder down to 0.1 x lambda_N)   [assemble {t1-t0:.0f}s, eig+cert {time.time()-t1:.0f}s]")
    if len(sys.argv) > 7 and sys.argv[7] == 'check':
        c1 = constraint_vector(N, T, 30); c2 = constraint_vector(N, T, 300)
        print(f"  constraint check (quadrature N+30 vs N+300 nodes): max |dc| = {max(abs(x-y) for x, y in zip(c1, c2)).str(5)}   (a check, not an enclosure)")
