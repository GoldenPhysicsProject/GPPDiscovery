#!/usr/bin/env python3
"""Independent Rayleigh-Ritz margin of the in-window lag form Q_lag^(M) (conventions of the
GPPDiscovery5 in-window Dirichlet identity, ported and re-verified against the spectral form).

  Q(f) = C_M(L)||f||^2 + 1/2 int_0^{2L} e^{x/2}/sinh(x) D(x) dx + sum_{p<=M,k log p<2L} (log p) p^{-k/2} D(k log p),
  D(x) = ||T_x f - f||^2 = 2||f||^2 - 2 int f(t+x) f(t) dt   (f supported in [-L,L], extended by 0)
  C_M(L) = psi(1/4)-log(pi) + 2 artanh(e^-L) + 2 arctan(e^-L) - sum_{p<=M,k log p<2L} 2 log p / p^{k/2}
Basis: orthonormal Legendre on [-L,L]. Constraint V_0: int f cosh(t/2) = int f sinh(t/2) = 0.
Returns Rayleigh-Ritz minima (upper bounds on the true infima that decrease to them as N grows).
"""
import numpy as np
from numpy.polynomial import legendre as Lg
from scipy.special import digamma, eval_legendre
from scipy.linalg import eigh, null_space

def primes_upto(M): return [p for p in range(2, M+1) if all(p % q for q in range(2, int(p**.5)+1))]

def basis(n, u): return np.array([np.sqrt((2*k+1)) * eval_legendre(k, u) for k in range(n)])  # /sqrt(2L) applied outside

def Qmatrix(M, T, N, Nx=240, scale=None):
    L = T/2.0
    pr = primes_upto(M)
    xq, wq = Lg.leggauss(N+2)
    def S(x):                       # S_mn(x)= int phi_m(t+x) phi_n(t) dt, t in [-L, L-x]
        a, b = -L, L-x
        t = 0.5*(b-a)*xq+0.5*(b+a); w = 0.5*(b-a)*wq
        A = basis(N, (t+x)/L)/np.sqrt(2*L); B = basis(N, t/L)/np.sqrt(2*L)
        return (A*w) @ B.T
    I = np.eye(N)                   # orthonormal basis -> ||f||^2 = identity
    def D(x): s = S(x); return 2*I - (s+s.T)          # symmetrised
    # archimedean part: composite GL on (0, T)
    xn, wn = Lg.leggauss(Nx)
    x0 = 0.5*T*xn+0.5*T; w0 = 0.5*T*wn
    E0 = np.zeros((N, N))
    for x, w in zip(x0, w0):
        E0 += w*0.5*(np.exp(x/2)/np.sinh(x))*D(x)
    C = float(digamma(0.25)) - np.log(np.pi) + 2*np.arctanh(np.exp(-L)) + 2*np.arctan(np.exp(-L))
    Ep = np.zeros((N, N))
    for p in pr:
        k = 1
        while k*np.log(p) < T:
            sc = 1.0 if scale is None else scale.get((p, k), 1.0)
            C -= sc*2*np.log(p)/p**(0.5*k)
            Ep += sc*(np.log(p)/p**(0.5*k))*D(k*np.log(p)); k += 1
    return C*I + E0 + Ep, L

def constraints(N, L):
    xq, wq = Lg.leggauss(N+30)
    t = L*xq; w = L*wq
    B = basis(N, t/L)/np.sqrt(2*L)
    return np.array([B@(w*np.cosh(t/2)), B@(w*np.sinh(t/2))])

def margins(M, T, N, scale=None):
    Q, L = Qmatrix(M, T, N, scale=scale)
    Q = 0.5*(Q+Q.T)
    ev = np.arange(N) % 2 == 0; od = ~ev
    C = constraints(N, L)
    out = {}
    # even sector: cosh constraint only (sinh vanishes on even functions)
    Qe = Q[np.ix_(ev, ev)]; ce = C[0, ev]
    Ne = null_space(ce[None, :]); out['even_D'] = eigh(Ne.T@Qe@Ne, eigvals_only=True)[0]
    out['even_unc'] = eigh(Qe, eigvals_only=True)[0]
    Qo = Q[np.ix_(od, od)]; co = C[1, od]
    out['odd_unc'] = eigh(Qo, eigvals_only=True)[0]
    No = null_space(co[None, :]); out['odd_D'] = eigh(No.T@Qo@No, eigvals_only=True)[0]
    return out

if __name__ == "__main__":
    import sys
    # (a) port check against the spectral form on the explicit test function used in the zero check
    L0 = 0.45; N = 70
    Q, L = Qmatrix(2, 2*L0, N)
    xg, wg = Lg.leggauss(600); t = L0*xg; wt = L0*wg; u = t/L0
    f = (1-u**2)**4*(np.cos(2.7*t)+0.4*np.sin(4.1*t))
    Bm = basis(N, t/L0)/np.sqrt(2*L0); c = Bm@(wt*f)
    print(f"[port check] Q(f) via Galerkin = {c@Q@c:+.10f}   (spectral/zero-sum value -0.2279660718)")
