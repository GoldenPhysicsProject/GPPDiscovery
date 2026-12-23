import numpy as np
from margin import margins
print("M-independence in-window (exact prediction) and fine T grid; margin = min(even_D, odd_unc), N=96")
print("   T      | M=2 (T<log3)     M=3              M=5              | log(1/mu) (M=3)  e^{2T}")
for T in [0.55,0.65,0.75,0.85,0.95,1.05,1.09,1.15,1.25,1.35,1.45,1.55,1.60]:
    out=[]
    for M in (2,3,5):
        # M=2 valid only for T<log3; M=3 for T<log5; M=5 for T<log7
        ok = (M==2 and T<np.log(3)) or (M==3 and T<np.log(5)) or (M==5)
        if ok:
            m=margins(M,T,96); out.append(min(m['even_D'],m['odd_unc']))
        else: out.append(None)
    s=lambda v: "      --        " if v is None else f"{v:+.6e}   "
    ref = out[1] if out[1] is not None else out[0]
    ly = np.log(1/ref) if ref and ref>1e-13 else float('nan')
    print(f" {T:.3f}  | {s(out[0])}{s(out[1])}{s(out[2])}| {ly:7.3f}  {np.exp(2*T):7.2f}", flush=True)
