"""Tables from hp_raw/ (verbatim stdout of hp_margin.py / controls_hp.py runs; nothing edited).
y = ln(1/UB) with UB the rigorous upper bound printed by the run (rounded up, >= lambda_min of the ball matrix), so y is a rigorous LOWER bound on ln(1/lambda_N).
Both slope axes named: dy/dT = d ln(1/mu)/dT ; a_loc = d ln y/dT = d ln ln(1/mu)/dT.  Counts and gaps are computed here, not typed."""
import re, sys, glob, os
import numpy as np
RAW = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'hp_raw')

def parse(path):
    txt = open(path).read(); out = None
    m = re.search(r'T=([\d.]+) N=(\d+) Nx=(\d+) prec=(\d+)b', txt)
    if not m or 'UB(rigorous)' not in txt: return None
    ub = float(re.search(r'UB\(rigorous\) = ([\d.e+-]+)', txt).group(1))
    lbm = re.search(r'LB\(Cholesky-certified\) = ([\d.e+-]+)', txt)
    lb = float(lbm.group(1)) if lbm else None
    return dict(T=float(m.group(1)), N=int(m.group(2)), Nx=int(m.group(3)), prec=int(m.group(4)), ub=ub, lb=lb,
                sector=re.search(r'^\s+(even|odd_unc) Ritz', txt, re.M).group(1), file=os.path.basename(path))

sweep = sorted((r for r in (parse(f) for f in glob.glob(RAW+'/sweep_*.txt')) if r), key=lambda r: r['T'])
conv = sorted((r for r in (parse(f) for f in glob.glob(RAW+'/conv_*.txt')+glob.glob(RAW+'/val_*.txt')) if r), key=lambda r: (r['T'], r['N'], r['Nx']))
T = np.array([r['T'] for r in sweep]); ub = np.array([r['ub'] for r in sweep]); y = -np.log(ub)
print(f"final sweep: {len(sweep)} cells; Cholesky lower bound NOT CERTIFIED at {sum(r['lb'] is None for r in sweep)}: {[r['T'] for r in sweep if r['lb'] is None]}")
gaps = [(r['ub']-r['lb'])/r['ub'] for r in sweep if r['lb'] is not None]
print(f"certified cells: relative gap (UB-LB)/UB min {min(gaps):.2e}, max {max(gaps):.2e}")
print("\n T     N    UB (rigorous, rounded up)   y=ln(1/UB)  y/e^{2T}  y/(T e^T)   LB gap")
for r, yy in zip(sweep, y):
    g = f"{(r['ub']-r['lb'])/r['ub']:.1e}" if r['lb'] is not None else "n/c"
    print(f"{r['T']:.2f} {r['N']:4d}   {r['ub']:.9e}      {yy:8.3f}   {yy/np.exp(2*r['T']):.4f}   {yy/(r['T']*np.exp(r['T'])):.3f}     {g}")
print("\ninterval      dy/dT=d ln(1/mu)/dT    a_loc=d ln ln(1/mu)/dT")
for i in range(len(T)-1):
    dT = T[i+1]-T[i]; print(f"{T[i]:.2f}-{T[i+1]:.2f}   {(y[i+1]-y[i])/dT:8.2f}              {(np.log(y[i+1])-np.log(y[i]))/dT:6.3f}")
print("\nconvergence / validation runs (every one is a raw file in hp_raw/):")
for r in conv: print(f"  T={r['T']:.2f} N={r['N']:3d} Nx={r['Nx']:3d} prec={r['prec']}b  UB={r['ub']:.9e}   ({r['file']})")
