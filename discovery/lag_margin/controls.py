import numpy as np
from margin import margins
T=1.50; M=3; N=96
base=margins(M,T,N); b=min(base['even_D'],base['odd_unc'])
print(f"T={T} (2L), N={N}: baseline margin = {b:+.3e}   (log 4 = 1.386 < T, so atoms: 2^1,2^2,3^1)")
def run(label, sc):
    m=margins(M,T,N,scale=sc); v=min(m['even_D'],m['odd_unc']); print(f"  {label:58s} margin = {v:+.3e}   {'NEGATIVE' if v<0 else 'positive'}")
print("controls (each breaks the explicit-formula arithmetic; margin must die if the test sees arithmetic):")
run("Lambda(4)=log2 -> log4  (generic log n at the prime square)", {(2,2):2.0})
run("prime 2 weight x(1+1e-3)", {(2,1):1.001,(2,2):1.001})
run("prime 3 weight x(1-1e-3)", {(3,1):0.999})
run("drop the prime-square atom 2^2 entirely", {(2,2):0.0})
run("twist alpha(3)^2=-1: atom at log3 sign-flipped (Heart's twisted-reflection shape)", {(3,1):-1.0})
