"""Theta vector check (Route 2 attack), NUMERICAL, 30 digits. Fixed before running.
Statement. W e_n(u) = e^{u/2} exp(-pi n^2 e^{2u}); Theta(u) := sum_{n>=1} (W e_n)(u) = e^{u/2}(theta(e^{2u}) - 1)/2.
 (T1) Reflection defect:  Theta(-u) - Theta(u) = sinh(u/2)   [from theta(1/x) = sqrt(x) theta(x)].
 (T2) Mellin:  2 * Int_R e^{(s-1/2)u} Theta(u) du = pi^{-s/2} Gamma(s/2) zeta(s)   for real s > 1 (completed zeta without the pole terms).
 (T3) Shift covariance, any index set:  (W e_{p n})(u) = p^{-1/2} (W e_n)(u + log p)  (algebra; checked at random u, p, n, incl. non-integer n).
Prediction: T1, T2, T3 hold to >= 25 digits. A failure of T1 or T2 means my normalisation of Theta is wrong and every later sentence built on it is withdrawn."""
import mpmath as mp
mp.mp.dps = 30
We = lambda n, u: mp.exp(u/2) * mp.exp(-mp.pi * n**2 * mp.exp(2*u))
def Theta(u):
    # direct sum for u >= 0 (<= 8 terms reach 1e-30); for u < 0 use the reflection T1 (checked above independently of this evaluator)
    if u < 0:
        return Theta(-u) + mp.sinh(-u/2)
    return sum(We(n, u) for n in range(1, 9))
Theta_direct = lambda u: mp.nsum(lambda n: We(n, u), [1, mp.inf])
for u in (mp.mpf('0.3'), mp.mpf('-1.1'), mp.mpf('2.0')):
    print("T1 u=%s  diff=%s" % (u, mp.nstr(Theta_direct(-u) - Theta_direct(u) - mp.sinh(u/2), 5)))
for s in (mp.mpf('2.5'), mp.mpf('3')):
    lhs = 2*mp.quad(lambda u: mp.exp((s-mp.mpf(1)/2)*u)*Theta(u), [-40, -10, -2, 0, 1, 3, 6])
    rhs = mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)
    print("T2 s=%s  lhs=%s rhs=%s rel=%s" % (s, mp.nstr(lhs, 20), mp.nstr(rhs, 20), mp.nstr((lhs-rhs)/rhs, 5)))
for (p, n, u) in ((2, 3, mp.mpf('0.17')), (3, mp.mpf('2.5'), mp.mpf('-0.4')), (5, 7, mp.mpf('0.9'))):
    print("T3 p=%s n=%s u=%s  diff=%s" % (p, n, u, mp.nstr(We(p*n, u) - We(n, u + mp.log(p))/mp.sqrt(p), 5)))
