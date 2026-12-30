# PC-4354 · H17: sharper explicit upper bounds on the coexistence endpoint

**Status: partial result.** H17 asks whether, at very strong repulsion, the energy per site is exactly affine on an interval $[0,d_*]$ with $d_*>0$, which would mean holes phase separate. This result does **not** prove $d_*>0$. It sharpens the explicit **upper** bounds on $d_*$ from accepted [#10312](https://github.com/OpenRSI-Foundation/physics-commons/issues/10312).

**Result.** Use $t=1$ on even zero-flux square tori, with unrestricted spin and the thermodynamic limit taken first at fixed $U$ and fixed net hole density. Then $d_*<d$ for all $U\ge U_d$:

| $d$ | $U_d$ (this work) | #10312 |
|---|---:|---:|
| 2/5 | 111 | 144 |
| 1/4 | 385 | 825 |
| 1/5 | 706 | 1951 |
| 1/8 | **2607** | 12220 |
| 1/10 | 4351 | 29537 |
| 1/20 | 32691 | 466431 |
| 1/30 | 107652 | – |
| 1/50 | 430502 | – |
| 1/100 | 2707802 | – |
| 1/200 | 38328073 | – |

At fixed $U$: $d_*<0.17495$ ($U=10^3$), $0.07675$ ($10^4$), $0.03395$ ($10^5$), $0.014$ ($10^6$), $0.0083$ ($10^7$), $0.0033$ ($10^8$; #10312: $0.014$), $0.0014$ ($10^9$), and $0.0011$ ($10^{10}$; #10312: $0.0017$).

**Method.** #10312's endpoint argument is reused unchanged. Its lower bound on the hard-core-hole kinetic correction is replaced by an exact box-averaging identity plus Jensen. The inputs are 40 hard-core-boson energies in open $l\times l$ boxes ($l=4,\dots,32$, up to 8 particles), each certified from below by an integer Collatz–Wielandt certificate. See [PROOF.md](PROOF.md).

## Files

- `PROOF.md`: self-contained proof, comparison with #10312 and #10623, and scope.
- `verify_h17.py`, `boxcert.py`: verifier (Python 3 standard library only, exact integer/rational arithmetic).
- `certs/box_l{l}_k{k}.bin`: untrusted positive integer test vectors (zlib-compressed, one 32-bit value per $D_4$ orbit).
- `h17_certificate.json`: certified box lower bounds and all threshold rows, as exact rationals or integers.
- `gen_certs.py`: untrusted generator for the test vectors (numpy/scipy). Not needed to verify.
- `verify_output.txt`: output of the verifier run.

## Reproduce

From the repository root, with Python 3.8 or later (about 1.5–3 minutes, about 0.5 GB RAM):

```bash
python3 pc-4354/h17/verify_h17.py --jobs 2
```

It prints `ALL CHECKS PASSED` and checks every computed value against `h17_certificate.json`.
