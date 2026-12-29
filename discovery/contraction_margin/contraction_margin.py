#!/usr/bin/env python3
"""Margin of the contraction bound ||C_M|| <= 1 on pole-neutral windows V_0(L).

Setting (Heart, GPPDiscovery5 3455a6c; Turbo audit 2026-12-20):
  H_M  = H_arch + theta(M) I,   H_arch multiplier rhobar(r) = Re psi(1/4 + i r/2) - log pi
  C_M^* C_M = sum_{p<=M} (log p)(1 - 1/p) E_p^* E_p,  E_p multiplier 1/(1 - p^{-1/2 + i r})
  Q_lag(M, f) = <f, H_M f> - ||C_M f||^2   on V_0(L), M >= max(11, floor(e^L)).
So ||C_M||^2 on V_0(L) = 1 - inf_f Q(f) / ||f||_{H_M}^2.

Windows: supp f in [-L/2, L/2].  Pole-neutral class parametrised as f = (d^2/du^2 - 1/4) phi,
phi = (1 - x^2)^POW * P_k(x), x = 2u/L, k < N (f^(+-i/2) = 0 automatically).
Fourier convention f^(r) = int f(u) e^{-iru} du;  forms are (1/2pi) int |f^|^2 m(r) dr.
Floats (double precision). Evidence, not enclosures.
"""
import sys, json, math
import numpy as np
from numpy.polynomial import polynomial as P
from numpy.polynomial import legendre as Lg
from scipy.special import psi
from scipy.linalg import eigh

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0]

def vonmangoldt_upto(n):
    lam = np.zeros(n + 1)
    for p in primes_upto(n):
        q = p
        while q <= n:
            lam[q] = math.log(p); q *= p
    return lam

def rhobar(r):
    return psi(0.25 + 0.5j * r).real - math.log(math.pi)

def r_grid(R, panels, order=48):
    xg, wg = np.polynomial.legendre.leggauss(order)
    edges = np.linspace(0, R, panels + 1)
    rs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        rs.append(0.5 * (b - a) * xg + 0.5 * (a + b)); ws.append(0.5 * (b - a) * wg)
    return np.concatenate(rs), np.concatenate(ws)

def fhat_poly(coef_x, L, r, nodes=2000):
    """Fourier transform of f(u) = p(2u/L) on [-L/2, L/2]; p given by power coefficients in x."""
    xg, wg = np.polynomial.legendre.leggauss(nodes)
    vals = P.polyval(xg, coef_x)
    ph = np.exp(-1j * np.outer(r, xg) * L / 2)
    return (L / 2) * ph @ (wg * vals)

def f_from_phi(phi_x, L):
    """f = phi'' - phi/4 in u, with x = 2u/L: d/du = (2/L) d/dx."""
    return P.polysub(P.polymul([4.0 / L**2], P.polyder(phi_x, 2)), P.polymul([0.25], phi_x))

def basis_values(L, N, POW, xg):
    """Values of f_k = phi_k'' - phi_k/4 at nodes xg (x-variable), phi_k = (1-x^2)^POW P_k(x).
    Stable: Legendre series + closed-form derivatives of w, no power-basis expansion."""
    t = 1 - xg**2
    w = t**POW
    w1 = -2 * POW * xg * t**(POW - 1)
    w2 = -2 * POW * t**(POW - 1) + 4 * POW * (POW - 1) * xg**2 * t**(POW - 2)
    out = []
    for k in range(N):
        c = np.eye(N)[k]
        p0 = Lg.legval(xg, c); p1 = Lg.legval(xg, Lg.legder(c, 1)); p2 = Lg.legval(xg, Lg.legder(c, 2))
        phi2 = w2 * p0 + 2 * w1 * p1 + w * p2
        out.append((4.0 / L**2) * phi2 - 0.25 * w * p0)
    return np.array(out)

def fhat_values(vals, L, r, xg, wg):
    ph = np.exp(-1j * np.outer(r, xg) * L / 2)
    return (L / 2) * (vals * wg[None, :]) @ ph.T

def forms(fhats, rs, ws, mult):
    # (1/2pi) int_R f_j^ conj(f_k^) m dr = (1/pi) int_0^inf Re(...) m dr for real f, even m
    A = fhats * np.sqrt(ws * mult / math.pi)[None, :]
    return (A @ fhats.conj().T).real if np.all(mult >= 0) else None

def gram(fhats, rs, ws, mult):
    W = ws * mult / math.pi
    return ((fhats * W[None, :]) @ fhats.conj().T).real

def run(L, N, POW=6, R=None, panels=None):
    M = max(11, int(math.floor(math.exp(L))))
    lam = vonmangoldt_upto(M)
    theta = float(sum(math.log(p) for p in primes_upto(M)))
    R = R or max(400.0, 60.0 * N / L)
    panels = panels or int(R / 2)
    rs, ws = r_grid(R, panels)
    rb = rhobar(rs)
    ns = np.nonzero(lam)[0]
    primesum = 2 * (lam[ns] / np.sqrt(ns)) @ np.cos(np.outer(np.log(ns), rs))
    xg, wg = np.polynomial.legendre.leggauss(2000)
    fh = fhat_values(basis_values(L, N, POW, xg), L, rs, xg, wg)
    G2 = gram(fh, rs, ws, np.ones_like(rs))           # L^2 Gram
    H = gram(fh, rs, ws, rb + theta)                   # <f, H_M f>
    Q = gram(fh, rs, ws, rb - primesum)                # Weil form Q_lag(M, .)
    Harch = gram(fh, rs, ws, rb)
    mu_H, vH = eigh(Q, H)                              # Q / ||.||_H^2
    mu_2 = eigh(Q, G2, eigvals_only=True)              # Q / ||.||^2
    run.last = dict(vec=vH[:, 0], L=L, N=N, POW=POW, M=M)
    return dict(L=L, M=M, theta=theta, N=N, POW=POW,
                Cnorm2=1 - mu_H[0], margin=mu_H[0],
                qmin_L2=mu_2[0], qmin_L2_second=mu_2[1],
                margin_times_theta=mu_H[0] * theta,
                harch_min_L2=eigh(Harch, G2, eigvals_only=True)[0])

def check_fpn():
    """Reproduce Heart/Turbo: L=1.5, M=11, f_pn = (d^2 - 1/4)(1-(u/0.75)^2)^4."""
    L = 1.5; M = 11
    phi = P.polypow([1.0, 0.0, -1.0], 4)
    f = f_from_phi(phi, L)
    rs, ws = r_grid(600.0, 300)
    fh = fhat_poly(f, L, rs)[None, :]
    lam = vonmangoldt_upto(M); ns = np.nonzero(lam)[0]
    theta = float(sum(math.log(p) for p in primes_upto(M)))
    rb = rhobar(rs)
    ps = 2 * (lam[ns] / np.sqrt(ns)) @ np.cos(np.outer(np.log(ns), rs))
    Qa = gram(fh, rs, ws, rb)[0, 0]; Hn = gram(fh, rs, ws, rb + theta)[0, 0]
    Ql = gram(fh, rs, ws, rb - ps)[0, 0]
    return dict(Q_arch=Qa, H11=Hn, C11sq=Hn - Ql, Q_lag=Ql, ratio=(Hn - Ql) / Hn,
                expected=dict(Q_arch=-11.807526, H11=724.599661813, C11sq=723.340310444,
                              Q_lag=1.259351368902, ratio=0.998262004))

if __name__ == "__main__":
    import os
    os.makedirs("results", exist_ok=True)
    POW = 3; R = 1500.0; PAN = 1000
    out = {"check_fpn": check_fpn(), "settings": dict(POW=POW, R=R, panels=PAN), "sweep": []}
    print(json.dumps(out["check_fpn"]), flush=True)
    for L in (0.75, 1.0, 1.25, 1.5, 1.75, 2.0):
        for N in (12, 16, 20, 24):
            d = run(L, N, POW=POW, R=R, panels=PAN)
            out["sweep"].append({k: float(v) if hasattr(v, "dtype") else v for k, v in d.items()})
            print(json.dumps(out["sweep"][-1]), flush=True)
    with open("results/contraction_margin.json", "w") as fh:
        json.dump(out, fh, indent=1)
