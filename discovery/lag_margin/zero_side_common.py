"""Shared setup for the zero-side tests: Ritz near-null even vector f* at window T, its Fourier transform, the zeros."""
import numpy as np
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh, null_space
from margin import Qmatrix, constraints, basis
g = np.load('zeros.npy'); M, N = 5, 96      # zeros.npy: first 300 zeta zeros (mpmath.zetazero), written by nullvec.py
def setup(T):
    Q, L = Qmatrix(M, T, N); Q = 0.5*(Q+Q.T); ev = np.arange(N) % 2 == 0
    C = constraints(N, L); Ne = null_space(C[0, ev][None, :])
    w, V = eigh(Ne.T@Q[np.ix_(ev, ev)]@Ne); c = np.zeros(N); c[ev] = Ne@V[:, 0]
    xq, wq = Lg.leggauss(1500); t = L*xq; wt = L*wq; f = (basis(N, t/L)/np.sqrt(2*L)).T@c
    return w[0], (lambda r: np.cos(np.outer(np.atleast_1d(r), t))@(wt*f))
def ratio_at_zeros(fh, K):
    rat = []
    for n in range(K):
        lo = g[n]-0.5*(g[n]-g[n-1]) if n else g[n]-3; hi = g[n]+0.5*(g[n+1]-g[n])
        rat.append(fh(g[n])[0]**2/(fh(np.linspace(lo, hi, 61))**2).max())
    return np.array(rat)
