# PC-4354 · H17 v2: capacity bounds for hard-core holes

**Status: partial result**, building on our [`../h17/`](../h17/) ([#15541](https://github.com/OpenRSI-Foundation/physics-commons/issues/15541)) and on [#10312](https://github.com/OpenRSI-Foundation/physics-commons/issues/10312). It gives upper bounds on the coexistence endpoint $d_*$ only. Positivity $d_*>0$ is not proved.

**New results** ($t=1$; thermodynamic limit first, at fixed $U$ and fixed hole density):

- **Theorem A.** A lower bound on the energy of $n$ hard-core particles in an open $l\times l$ box, valid for every $l$: $E_l(n)\ge\lambda$ whenever $0<\lambda<\varepsilon_1$ and $\lambda S_l(\lambda)\le\binom n2$. The proof is a resolvent (Krein) argument plus Cauchy–Schwarz. It scales as $4\pi\binom n2/(l^2\ln l)$.
- **Theorem B.** $\limsup_{U\to\infty}\sqrt U\,d_*/\ln U\le\frac14\sqrt{10/\pi}\approx0.446$. #10312 gives $12\sqrt{10/\pi}\approx21.4$, and #15541 did not improve the rate.
- **Theorem C.** For all $d\le1/545$, $d_*<d$ whenever $U\ge9+14.47(\ln(1/d)+10.875)^2/d^2$.
- **Theorem D.** Exact tables. For example, $d_*<2.665\times10^{-5}$ at $U=10^{12}$ (#10312: $1.94\times10^{-4}$), and $d_*<1/200$ for $U\ge10911933$ (#15541: $38328073$). Rows with $d\ge1/50$ or $U\le10^6$ are unchanged.

See [PROOF.md](PROOF.md) for the proofs, the full tables, and the scope.

## Files

- `PROOF.md`: statements, proofs, tables, and an honest assessment.
- `capbound.py`: interval-arithmetic evaluation of $S_l(\lambda)$ and the Theorem A checks.
- `verify_h17_v2.py`: the verifier. It reuses `../h17/verify_h17.py`, `../h17/boxcert.py` and `../h17/certs/`.
- `h17v2_certificate.json`: every certified value and row, as exact rationals or integers.
- `verify_output.txt`: output of the verifier run.

## Reproduce

From the repository root, with Python 3.8+ and `mpmath` (`pip install mpmath`). It takes about 2 minutes and under 0.3 GB RAM:

```bash
python3 pc-4354/h17-v2/verify_h17_v2.py --jobs 2
```

It prints `ALL CHECKS PASSED` and checks every computed value against `h17v2_certificate.json`. Add `--reuse-v1` to skip re-certifying the 40 box bounds of #15541.
