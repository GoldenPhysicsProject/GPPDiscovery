import numpy as np, mpmath as mp, os, sys
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh, null_space
from margin import Qmatrix, constraints, basis

T = float(sys.argv[1]) if len(sys.argv) > 1 else 1.45
M, N = 3, 96
Q, L = Qmatrix(M, T, N); Q = 0.5*(Q+Q.T)
ev = np.arange(N) % 2 == 0
C = constraints(N, L)
Qe = Q[np.ix_(ev, ev)]; Ne = null_space(C[0, ev][None, :])
w, V = eigh(Ne.T@Qe@Ne)
mu = w[0]; c = np.zeros(N); c[ev] = Ne@V[:, 0]
print(f"T={T}: even_D margin mu = {mu:.4e};  second even_D eigenvalue = {w[1]:.4e};  ||c||^2 = {c@c:.6f}")

# f*(t) = sum c_n phi_n(t); its Fourier transform at real r (f* even => real)
xq, wq = Lg.leggauss(1500); t = L*xq; wt = L*wq
f = (basis(N, t/L)/np.sqrt(2*L)).T @ c
def fhat(r): return np.cos(np.outer(np.atleast_1d(r), t)) @ (wt*f)

zf = 'zeros.npy'
if os.path.exists(zf): g = np.load(zf)
else:
    mp.mp.dps = 20; g = np.array([float(mp.zetazero(n).imag) for n in range(1, 301)]); np.save(zf, g)

A = fhat(g)**2                                   # |fhat(gamma_n)|^2
print(f"identity check: Q(f*) = mu = {mu:.4e}   vs   2*sum_(gamma<={g[-1]:.0f}) |fhat|^2 = {2*A.sum():.4e}")
print("partial sums S(G)=2*sum_{gamma<=G}|fhat|^2 / mu :", {G: round(2*A[g<=G].sum()/mu, 4) for G in (20, 30, 50, 100, 200, 540)})

# node test: ratio of |fhat(gamma_n)|^2 to the local envelope (max of |fhat(r)|^2 over the zero's neighbourhood)
print("\n n   gamma     |fhat(g)|^2    local-env     ratio   (generic unit f would have ratio ~ O(1))")
rows = []
for n in range(len(g)):
    lo = g[n]-0.5*(g[n]-g[n-1]) if n else g[n]-3
    hi = g[n]+0.5*(g[n+1]-g[n]) if n+1 < len(g) else g[n]+3
    rr = np.linspace(lo, hi, 61); env = (fhat(rr)**2).max()
    rows.append((n+1, g[n], A[n], env, A[n]/env if env > 0 else np.nan))
for r in rows[:12] + rows[19:21] + rows[29:31] + rows[49:51] + rows[99:101] + rows[199:201]:
    print(f"{r[0]:3d} {r[1]:8.2f}   {r[2]:.3e}   {r[3]:.3e}   {r[4]:.2e}")
rat = np.array([r[4] for r in rows])
for a, b in ((0, 5), (5, 10), (10, 20), (20, 40), (40, 80), (80, 160), (160, 300)):
    print(f"zeros {a+1:3d}-{b:3d} (gamma {g[a]:.0f}-{g[b-1]:.0f}): median ratio {np.median(rat[a:b]):.2e}, max {rat[a:b].max():.2e}")
# generic comparison: random unit vectors in the same constrained even space
rng = np.random.default_rng(0); gen = []
for _ in range(200):
    z = Ne@rng.standard_normal(Ne.shape[1]); z /= np.linalg.norm(z); cc = np.zeros(N); cc[ev] = z
    ff = (basis(N, t/L)/np.sqrt(2*L)).T @ cc; gen.append((np.cos(np.outer(g[:60], t))@(wt*ff))**2)
print(f"\ngeneric unit f (200 draws): mean |fhat(gamma_n)|^2 over first 60 zeros = {np.mean(gen):.3e};   f*: {A[:60].mean():.3e}   (suppression x{np.mean(gen)/A[:60].mean():.1e})")
np.save(f'nullvec_T{T}.npy', np.array(rows))
