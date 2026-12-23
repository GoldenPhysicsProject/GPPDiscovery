#!/usr/bin/env python3
"""Independent numeric check (consistency, not proof) that Heart's symbol form Q_lag^(M)
equals the explicit-formula zero sum minus the pole term, with conventions of GPPVerify #888.
  Q^(M)(f) = (1/pi) int_0^inf [tau0 - sum_{p<=M} tau_p](r) |fhat(r)|^2 dr
  zero sum = sum_rho fhat(rho) fhat(1-rho),  fhat(s)=int f(u) e^{(s-1/2)u} du
  claim: Q^(M)(f) = zero sum - 2 fhat(1) fhat(0)   whenever every prime p < e^{2L} has p <= M.
"""
import numpy as np, mpmath as mp
from scipy.special import digamma

L = 0.45                     # f supported in [-L, L]; autocorr support 2L = 0.90 < log 3
def f_eval(t):
    u = t / L
    out = np.zeros_like(t, dtype=np.float64)
    m = np.abs(u) < 1
    out[m] = (1 - u[m]**2)**4 * (np.cos(2.7*t[m]) + 0.4*np.sin(4.1*t[m]))
    return out

xg, wg = np.polynomial.legendre.leggauss(600)
t = L*xg; wt = L*wg; ft = f_eval(t)

def fhat_real(r):            # int f e^{-i r t}
    return np.exp(-1j*np.outer(r, t)) @ (wt*ft)

def tau0(r): return np.real(digamma(0.25+0.5j*r)) - np.log(np.pi)
def taup(r, p):
    z = p**(-0.5-1j*r); return 2*np.log(p)*np.real(z/(1-z))

def Q(M):
    primes = [p for p in range(2, M+1) if all(p % q for q in range(2, int(p**.5)+1))]
    R = 90.0
    edges = np.linspace(0, R, 91); rs=[]; ws=[]
    xr, wr = np.polynomial.legendre.leggauss(40)
    for a, b in zip(edges[:-1], edges[1:]):
        rs.append(0.5*(b-a)*xr+0.5*(b+a)); ws.append(0.5*(b-a)*wr)
    r = np.concatenate(rs); w = np.concatenate(ws)
    tau = tau0(r)
    for p in primes: tau = tau - taup(r, p)
    return np.sum(w*tau*np.abs(fhat_real(r))**2)/np.pi

def fh(s):                   # int f(u) e^{(s-1/2)u} du, complex s
    return complex(np.sum(wt*ft*np.exp((s-0.5)*t)))

N = 300
mp.mp.dps = 20
zsum = 0.0
for n in range(1, N+1):
    g = float(mp.zetazero(n).imag)
    zsum += 2*(fh(0.5+1j*g)*fh(0.5-1j*g)).real      # rho and conj(rho)
pole = 2*(fh(1.0)*fh(0.0)).real
print(f"zeros used: {N} (height {g:.1f});  zero sum = {zsum:+.10f}, pole term = {pole:+.10f}")
print(f"RHS = zero sum - pole = {zsum-pole:+.10f}")
for M in (2, 3, 5, 0):
    q = Q(M)
    tag = "window covered" if M >= 2 else "CONTROL: prime 2 missing"
    print(f"M={M} ({tag}):  Q = {q:+.10f}   Q - RHS = {q-(zsum-pole):+.3e}")
