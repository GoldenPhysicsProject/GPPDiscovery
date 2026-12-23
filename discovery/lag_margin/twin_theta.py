"""Beurling twin run against the restated lemma-2 statement, on the vector Theta (NUMERICAL, 30 digits). Fixed before running.
Statement L2(N), index semigroup N in R_{>0}:  Theta_N(u) = sum_{n in N} e^{u/2} exp(-pi n^2 e^{2u}).
 (i)  shift law  W e_{pn}(u) = p^{-1/2} W e_n(u + log p): algebra, any multiplicative N  (checked in theta_check.py, T3).
 (ii) FE-form reflection:  D_N(u) := Theta_N(-u) - Theta_N(u) lies in span{e^{u/2}, e^{-u/2}} (pure pole terms).  [N = all integers: D = sinh(u/2).]
Twin: N = odd integers (BO).  By (i), Theta_odd(u) = Theta_N(u) - 2^{-1/2} Theta_N(u + log 2).
Prediction: for N = integers the least-squares residual of D onto span{e^{u/2}, e^{-u/2}} over 9 sample points is < 1e-25;
for N = odd integers it is > 1e-3 (relative to max|D|), i.e. (ii) fails for the twin and (i) does not.  If the twin residual is < 1e-12 the 'only Theta distinguishes' sentence is withdrawn."""
import mpmath as mp
mp.mp.dps = 30
We = lambda n, u: mp.exp(u/2) * mp.exp(-mp.pi * n**2 * mp.exp(2*u))
def ThetaN(u):                      # all integers; direct sum for u >= 0, T1 for u < 0 (T1 verified independently in theta_check.py)
    if u < 0: return ThetaN(-u) + mp.sinh(-u/2)
    return sum(We(n, u) for n in range(1, 9))
Theta_direct = lambda u: mp.nsum(lambda n: We(n, u), [1, mp.inf])
Theta_odd = lambda u: Theta_direct(u) - Theta_direct(u + mp.log(2)) / mp.sqrt(2)
Theta_odd_direct = lambda u: mp.nsum(lambda k: We(2*k - 1, u), [1, mp.inf])
us = [mp.mpf(x) for x in ('0.2', '0.5', '0.8', '1.1', '1.4', '1.7', '2.0', '2.3', '2.6')]
print("shift-law check (odd = all - evens):", mp.nstr(max(abs(Theta_odd(u) - Theta_odd_direct(u)) for u in us), 5))
def resid(D):
    A = mp.matrix([[mp.exp(u/2), mp.exp(-u/2)] for u in us]); b = mp.matrix([D(u) for u in us])
    x = mp.lu_solve(A, b)           # least squares via normal equations
    r = b - A*x
    return max(abs(r[i]) for i in range(len(us))), max(abs(b[i]) for i in range(len(us)))
D_all = lambda u: Theta_direct(-u) - Theta_direct(u)
D_odd = lambda u: Theta_odd_direct(-u) - Theta_odd_direct(u)
for name, D in (("integers", D_all), ("odd integers (BO twin)", D_odd)):
    r, m = resid(D); print("%-24s max|D| = %s  residual = %s  relative = %s" % (name, mp.nstr(m, 6), mp.nstr(r, 6), mp.nstr(r/m, 6)))
