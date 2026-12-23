"""Exponent table from hp_results.txt (final sweep). y = ln(1/mu_N); both slopes named: dy/dT = d ln(1/mu)/dT ; a_loc = d ln y/dT = d ln ln(1/mu)/dT."""
import re, numpy as np
rows = []
sec = False
for line in open('hp_results.txt'):
    if line.startswith('## final sweep'): sec = True; continue
    if line.startswith('## N-convergence'): break
    m = re.match(r'T=([\d.]+) N=(\d+)', line)
    if sec and m: T, N = float(m.group(1)), int(m.group(2))
    m = re.search(r'lambda_N ~ ([\d.e+-]+)', line)
    if sec and m: rows.append((T, N, float(m.group(1))))
T = np.array([r[0] for r in rows]); mu = np.array([r[2] for r in rows]); y = -np.log(mu)
print(" T     N    mu_N(upper bd of Ritz value)  y=ln(1/mu)  y/e^{2T}  y/(T e^T)")
for (t, n, m), yy in zip(rows, y): print(f"{t:.2f} {n:4d}   {m:.5e}   {yy:8.3f}   {yy/np.exp(2*t):.4f}   {yy/(t*np.exp(t)):.3f}")
print("\ninterval      dy/dT=d ln(1/mu)/dT    a_loc=d ln ln(1/mu)/dT    1+1/T_mid")
for i in range(len(T)-1):
    dT = T[i+1]-T[i]; Tm = 0.5*(T[i]+T[i+1])
    print(f"{T[i]:.2f}-{T[i+1]:.2f}   {(y[i+1]-y[i])/dT:8.2f}              {(np.log(y[i+1])-np.log(y[i]))/dT:6.3f}               {1+1/Tm:.3f}")
