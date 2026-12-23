"""Teeth for the zero-side test: ratio |fhat(x)|^2 / local max at the first 8 zeros vs shifted points vs 200 random 8-point sets."""
import numpy as np
from zero_side_common import setup, g
mu, fh = setup(1.45)
def ratios(pts):
    return np.array([float(fh(x)[0]**2/(fh(np.linspace(x-1.0, x+1.0, 81))**2).max()) for x in pts])
K = 8; z = g[:K]; sp = np.diff(g[:K+1]); rz = ratios(z)
print(f"mu={mu:.3e}; first {K} zeros: median ratio at zeros = {np.median(rz):.2e}")
for frac in (0.25, 0.5, 0.75):
    rs = ratios(z+frac*sp); print(f"  shifted by {frac:.2f} of local spacing: median {np.median(rs):.2e}, min {rs.min():.2e}")
rng = np.random.default_rng(1)
rr = np.array([np.median(ratios(np.sort(rng.uniform(g[0]-1, g[K-1]+1, K)))) for _ in range(200)])
print(f"  200 random {K}-point sets: median-of-medians {np.median(rr):.2e}; fraction <= zeros' median: {np.mean(rr <= np.median(rz)):.3f}")
