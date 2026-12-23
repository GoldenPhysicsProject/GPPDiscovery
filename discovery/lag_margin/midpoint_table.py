"""Turbo's control: |fhat| at the zero ordinates vs |fhat| at midpoints between consecutive zeros, same height range.
Normalization: f* is a unit vector in the orthonormal Legendre coefficient space, i.e. ||f*||_{L2[-L,L]} = 1 (so fhat(r)=int f cos(rt)dt has
||fhat||_{L2(R)}^2/(2pi) = 1). Sector: even, constrained to V_0 (int f cosh(t/2)=0), N=96, M=5, double precision Ritz vector."""
import numpy as np
from zero_side_common import setup, g
bins = [(0, 5), (5, 10), (10, 20), (20, 40), (40, 80), (80, 160), (160, 299)]
for T in (1.15, 1.30, 1.45):
    mu, fh = setup(T)
    mid = 0.5*(g[:-1]+g[1:]); az = np.abs(fh(g[:-1])); am = np.abs(fh(mid))
    print(f"\nT={T}  mu={mu:.3e}  (even sector, V_0, N=96, ||f*||_2=1)")
    print("  zeros     gamma range     median|fhat(gamma_n)|  median|fhat(midpoint)|  median ratio  frac(zero<mid)")
    for a, b in bins:
        r = az[a:b]/am[a:b]
        print(f"  {a+1:3d}-{b:3d}  {g[a]:6.1f}-{g[b-1]:6.1f}      {np.median(az[a:b]):.3e}            {np.median(am[a:b]):.3e}        {np.median(r):.2e}      {np.mean(az[a:b] < am[a:b]):.2f}")
    if T == 1.45:
        print("  first 12 zeros:  n  gamma   |fhat(gamma_n)|   |fhat(midpoint_n)|")
        for n in range(12): print(f"                  {n+1:2d} {g[n]:7.2f}   {az[n]:.3e}      {am[n]:.3e}")
