"""Symbol check for the contraction bound (Heart's joint 5), NUMERICAL, 20 digits. Fixed before running:
Per-prime Poisson-Gram identity  P_hat_p(r) + log p = (log p)(1 - 1/p) / |1 - p^{-1/2 - i r}|^2,  P_hat_p(r) = 2 log p Re[z/(1-z)], z = p^{-1/2 - i r}   (exact algebra: 2Re z/(1-z) = (1-|z|^2)/|1-z|^2 - 1, |z|^2 = 1/p).
Q-symbol(M) = rhobar(r) + theta(M) - sum_{p<=M} (log p)(1-1/p)/|1-p^{-1/2-ir}|^2   (= rhobar - sum_p P_hat_p), M = 11.
Prediction (stated first): the identity holds to 20 digits; the Q-symbol is NOT pointwise nonnegative (it is negative at r = 0), so 'norm of C_M <= 1' is not a pointwise symbol inequality."""
import mpmath as mp
mp.mp.dps = 20
rb = lambda r: -mp.log(mp.pi) + mp.re(mp.digamma(mp.mpf('0.25') + 1j*r/2))
ps = [2, 3, 5, 7, 11]; theta = sum(mp.log(p) for p in ps)
Pp = lambda p, r: 2*mp.log(p)*mp.re((p**(mp.mpf(-0.5)+1j*r))/(1-p**(mp.mpf(-0.5)+1j*r)))
Gs = lambda p, r: mp.log(p)*(1-mp.mpf(1)/p)/abs(1-p**(mp.mpf(-0.5)+1j*r))**2
for p in ps: print(p, mp.nstr(Pp(p, 0.7)+mp.log(p), 12), mp.nstr(Gs(p, 0.7), 12))
for r in (0, 1, 2, 5, 10, 14.13, 30, 100):
    c = sum(Gs(p, r) for p in ps)
    print(f"r={r}: rhobar+theta={mp.nstr(rb(r)+theta, 6)}  ||C||^2 symbol={mp.nstr(c, 6)}  Q-symbol={mp.nstr(rb(r)+theta-c, 6)}")
