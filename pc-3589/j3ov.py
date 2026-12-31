import numpy as np
from edlib import *
o="results/24I/vbs/"
A=loadvec(o+"G_j3cut_l0_s0.bin"); B=loadvec(o+"G_path2_l2_s0.bin")
print("reference A = GS(-0.04,0), B = GS(-0.04,-0.145)")
for tag in ["m0.08","m0.10","m0.12"]:
    for q in (0,1):
        v=loadvec(f"{o}G_pt_{tag}_l0_s{q}.bin")
        print(f"J3h=-{tag[1:]} state{q}: |<A|v>|={abs(np.vdot(A,v)):.3f} |<B|v>|={abs(np.vdot(B,v)):.3f}")
