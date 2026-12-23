"""Conventions check for the single-lag identification at a = log 2, p = 2, one profile; each side from an independent definition. NUMERICAL (double precision).
FIXED BEFORE RUNNING (pre-registered): profile f(t) = (1-(t/L)^2)^3 on [-L, L], L = 1 (window T = 2L = 2 > log 2). fhat(r) = int f(t) e^{-irt} dt. g(t) = <f, tau_t f> = int f(s) f(s+t) ds.
 (P)   prime-2 term: position side 2 (log 2)/sqrt 2 * g(log 2);  frequency side (1/2pi) int 2 (log 2)/sqrt 2 cos(r log 2) |fhat|^2 dr.   Prediction: equal.
 (A)   frequency-space arch lag transform  int h(r) |fhat(r)|^2 cos(a r) dr,  h(r) = Re psi(1/4 + i r/2) - log pi.
 (B)   position-space arch lag transform   pi (<f, H T_a f> + <f, H T_{-a} f>)  with the bilinear form of H defined by the position kernel
       <u,v>_H = (psi(1/4) - log pi) <u,v> + (1/2) int_0^inf (e^{x/2}/sinh x) <T_x u - u, T_x v - v> dx,  (T_s u)(t) = u(t - s);
       for u = f, v = T_{+-a} f:  <T_x u - u, T_x v - v> = 2 g(a) - g(x - a) - g(x + a)  (translation invariance of <,>), exact, used in place of re-integration.
       Prediction: A = B (with ||hline f r||^2 = |fhat(r)|^2).  Control: B with the lag doubled (2a) must differ from A.
"""
import numpy as np
from scipy import special
L = 1.0; a = float(np.log(2.0))
f = lambda t: np.where(abs(t) < L, (1 - (t/L)**2)**3, 0.0)
xs, ws = np.polynomial.legendre.leggauss(200); xs, ws = L*xs, L*ws
def g(t):
    t = abs(float(t)); lo, hi = -L, L - t
    if hi <= lo: return 0.0
    x, w = np.polynomial.legendre.leggauss(200); s = 0.5*(hi-lo)*x + 0.5*(hi+lo); w = 0.5*(hi-lo)*w
    return float(np.sum(w*f(s)*f(s+t)))
# frequency side on a fine grid (|fhat|^2 ~ r^-8, trapezoid is spectrally accurate for this smooth integrand)
rr = np.linspace(-300, 300, 120001); dr = rr[1]-rr[0]
Fh = np.concatenate([np.exp(-1j*np.outer(rr[i:i+2000], xs)) @ (ws*f(xs)) for i in range(0, len(rr), 2000)])
P2 = abs(Fh)**2
Ppos = 2*np.log(2)/np.sqrt(2)*g(a)
Pfreq = np.sum((np.log(2)/np.sqrt(2)/np.pi)*np.cos(rr*a)*P2)*dr
h = special.digamma(0.25 + 0.5j*rr).real - np.log(np.pi)
def A_of(lag): return np.sum(h*P2*np.cos(lag*rr))*dr
def B_of(lag):
    c0 = float(special.digamma(0.25)) - np.log(np.pi); Xc = 2*L + abs(lag) + 0.5
    x, w = np.polynomial.legendre.leggauss(1500); xx = 0.5*Xc*(x+1); wx = 0.5*Xc*w
    k = np.exp(xx/2)/np.sinh(xx); d = np.array([2*g(lag) - g(t - lag) - g(t + lag) for t in xx])
    val = 0.5*np.sum(wx*k*d); tail = g(lag)*(2*np.arctanh(np.exp(-Xc/2)) + 2*np.arctan(np.exp(-Xc/2)))
    return np.pi*2*(c0*g(lag) + val + tail)      # <f,H T_a f> = <f,H T_-a f> since g is even
print(f"Plancherel: (1/2pi) int |fhat|^2 = {np.sum(P2)*dr/(2*np.pi):.12f}  g(0) = {g(0):.12f}")
print(f"P_pos  = {Ppos:.12e}\nP_freq = {Pfreq:.12e}   rel diff {abs(Ppos-Pfreq)/abs(Ppos):.2e}")
A = A_of(a); B = B_of(a)
print(f"A = {A:.12e}\nB = {B:.12e}   B/A = {B/A:.9f}  rel diff {abs(A-B)/abs(A):.2e}")
print(f"control lag 2a: A(2a) = {A_of(2*a):.8e}, B(2a) = {B_of(2*a):.8e};  |A(a) - B(2a)|/|A(a)| = {abs(A-B_of(2*a))/abs(A):.3f}")
for lag in (0.0, 0.5, 1.0, 2.5):
    print(f"  lag {lag}: A = {A_of(lag):.10e}  B = {B_of(lag):.10e}")
