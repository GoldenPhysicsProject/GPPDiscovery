#!/usr/bin/env python3
"""Independent check of the near-extremal windows: zero side vs prime side.
With RH (Alpoge, Nov 2026) and pole-neutral f, the explicit formula gives
Q(f) = sum over all nontrivial zeros of |f^(gamma)|^2 = 2 sum_{gamma>0} |f^(gamma)|^2.
The prime-side value comes from the truncated Weil form. Agreement validates the margins."""
import json, sys, numpy as np, mpmath as mp
from numpy.polynomial import polynomial as P
import contraction_margin as c
mp.mp.dps = 20
NZ = int(sys.argv[1]) if len(sys.argv) > 1 else 300
gam = np.array([float(mp.zetazero(n).imag) for n in range(1, NZ + 1)])
xg, wg = np.polynomial.legendre.leggauss(2000)
out = {"n_zeros": NZ, "gamma_last": float(gam[-1])}
L = 1.5; f = c.f_from_phi(P.polypow([1.0, 0.0, -1.0], 4), L)
fh = c.fhat_values(P.polyval(xg, f)[None, :], L, gam, xg, wg)[0]
out["fpn_L1.5"] = dict(zero_side=float(2 * np.sum(np.abs(fh) ** 2)), prime_side_banked=1.259351368902)
for (L, N, POW) in [(1.0, 24, 3), (1.25, 24, 3), (1.5, 16, 6), (1.5, 20, 3), (2.0, 16, 6)]:
    R = 1500.0; pan = 1000
    d = c.run(L, N, POW=POW, R=R, panels=pan); v = c.run.last["vec"]
    vals = (v[:, None] * c.basis_values(L, N, POW, xg)).sum(0)
    fz = c.fhat_values(vals[None, :], L, gam, xg, wg)[0]
    rs, ws = c.r_grid(R, pan)
    fr = c.fhat_values(vals[None, :], L, rs, xg, wg)
    lam = c.vonmangoldt_upto(d["M"]); ns = np.nonzero(lam)[0]
    rb = c.rhobar(rs); ps = 2 * (lam[ns] / np.sqrt(ns)) @ np.cos(np.outer(np.log(ns), rs))
    Qp = c.gram(fr, rs, ws, rb - ps)[0, 0]; H = c.gram(fr, rs, ws, rb + d["theta"])[0, 0]
    Qz = 2 * np.sum(np.abs(fz) ** 2)
    rec = dict(L=L, N=N, POW=POW, M=d["M"], margin_prime=float(Qp / H), margin_zero=float(Qz / H),
               rel_diff=float(abs(Qp - Qz) / Qp), last_zero_term=float(2 * abs(fz[-1]) ** 2))
    out[f"L{L}_N{N}_P{POW}"] = rec; print(json.dumps(rec), flush=True)
json.dump(out, open("results/zeros_check.json", "w"), indent=1)
