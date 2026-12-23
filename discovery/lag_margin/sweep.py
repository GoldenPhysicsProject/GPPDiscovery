import numpy as np, time, sys
from margin import margins
def nextprime(M):
    q = M+1
    while any(q % d == 0 for d in range(2, int(q**.5)+1)): q += 1
    return q
print("margin = min( even_D , odd_unc )  on  D_even (+) L2_odd   [Rayleigh-Ritz upper bound; N column = convergence]")
rows = []
for M in (2, 3, 5, 7, 11, 13):
    q = nextprime(M)
    for frac in (0.5, 0.8, 0.9999):
        T = frac*np.log(q); res = []
        for N in (48, 96):
            t0 = time.time(); m = margins(M, T, N)
            res.append((N, m['even_D'], m['odd_unc'], m['odd_D'], time.time()-t0))
        (N1,e1,o1,d1,_),(N2,e2,o2,d2,tt) = res
        mg1, mg2 = min(e1,o1), min(e2,o2)
        print(f"M={M:2d} q={q:2d} frac={frac:.4f} 2L={T:.4f} | N=48: {mg1:+.3e}  N=96: {mg2:+.3e} (even_D {e2:+.2e}, odd_unc {o2:+.2e}, odd_D {d2:+.2e}) [{tt:.0f}s]", flush=True)
        rows.append((M,q,frac,T,mg2))
np.save('sweep_rows.npy', np.array(rows))
