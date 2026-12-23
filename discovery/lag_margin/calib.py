import numpy as np, time
from margin import margins
print("Rayleigh-Ritz minima (upper bounds on true infima), per basis size N")
for M, T, label, ref in [(0, np.log(2), "M=0, 2L=log2", "her certified LB: even(D) 0.5110, odd 0.0604"),
                         (2, np.log(3), "M=2, 2L=log3", "her table: Q(De)=1.05e-3, Qo0=1.60e-2; certified LB 4.0e-4 / 1.25e-2")]:
    print(f"\n{label}   [{ref}]")
    for N in (16, 32, 48, 64):
        t0 = time.time(); m = margins(M, T*0.9999, N)
        print(f"  N={N:3d}  even_D={m['even_D']:+.6e}  odd_unc={m['odd_unc']:+.6e}  odd_D={m['odd_D']:+.6e}  ({time.time()-t0:.0f}s)")
