"""Node edge (first zero whose ratio exceeds a threshold) vs T, and kappa(T) = ln(1/mu)/N_smooth(edge) across thresholds."""
import numpy as np
from zero_side_common import setup, ratio_at_zeros, g
Nsm = lambda x: (x/(2*np.pi))*(np.log(x/(2*np.pi))-1)+7/8
def edge(rat, thr):
    lr = np.log(rat)
    for n in range(1, len(rat)):
        if rat[n] > thr:
            a, b = n-1, n; return g[a]+(np.log(thr)-lr[a])*(g[b]-g[a])/(lr[b]-lr[a])
    return np.nan
Ts = (1.10, 1.20, 1.30, 1.40, 1.50, 1.55); runs = []
for T in Ts:
    mu, fh = setup(T); runs.append((mu, ratio_at_zeros(fh, 60)))
print("thr      "+"  ".join(f"T={T:.2f}" for T in Ts)+"   mean   rel.spread of kappa=ln(1/mu)/N_smooth(edge)")
for thr in (3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 5e-1):
    ks = np.array([np.log(1/mu)/Nsm(edge(rat, thr)) for mu, rat in runs])
    print(f"{thr:6.0e}   "+"  ".join(f"{k:6.3f}" for k in ks)+f"   {ks.mean():.3f}   {100*(ks.max()-ks.min())/ks.mean():.0f}%")
print("slope of ln(edge) vs T (Nyquist predicts 1):")
for thr in (1e-2, 1e-1, 5e-1):
    e = np.array([edge(rat, thr) for mu, rat in runs]); print(f"  thr {thr:.0e}: slope {np.polyfit(Ts, np.log(e), 1)[0]:.3f}  edges {np.round(e, 1)}")
