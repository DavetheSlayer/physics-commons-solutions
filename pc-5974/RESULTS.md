# PC-5974 results

Partial result on polynomial amplification of classical Prange interpolation for explicit scalar Optimal Polynomial Intersection. The fixed-gap question stays open.

## Proved

For odd primes \(p\), length \(m = p - 1\), degree bound \(n = \lfloor m/10 \rfloor\) and lists of size \((p - 1)/2\):

- Two independent randomized Prange draws, on an information set that may depend on every list, have expected satisfaction strictly above \(11/20\) for every input, once \(p \ge 2^{21}\). The margin over the Prange center is \(\Omega(p^{-1/2})\) and tends to \(0\).
- The best of \(T \le p^{10}\) independent draws has expected satisfaction less than the Prange center plus \(1/s + 2^{-s}\), where \(2^s \le p < 2^{s+1}\) and \(s \ge 22\). The excess tends to \(0\). This class does not guarantee \(0.55 + \delta\) for any fixed \(\delta > 0\), and it does not reach the DQI value \(1/2 + \sqrt{19}/20\).
- A membership-oracle query lower bound of size \(\omega(p^2)\) is impossible in this regime: the truth table has size \((p - 1)p\). The Sun--Wootters separation (arXiv:2610.12357, Theorem 1.14) uses rate \(1/\mathrm{polylog}(n)\) and quasipolynomial fields, which is a different ensemble.

The certificate `verify_certificate.py` checks the integer inequalities in the proofs, an exhaustive phase-vanishing count in \(\mathbb{F}_{11}\) (378000 cases), and 8 negative controls. `python3 -O` exits 2.

## Evidence only

The square-root order of the two-draw margin is the information-theoretic width of one Prange score. The constant \(1/352\) is an artifact of Paley--Zygmund and is not claimed to be sharp. Jordan et al. (arXiv:2408.08292, Section 11.3) already describe the \(o(1)\) effect of polynomially many repetitions heuristically; the proofs here make that worst-case and two-sided.

## Open

Whether some other polynomial-time classical algorithm guarantees a fixed gap \(\delta > 0\) over \(0.55\) on every explicit scalar instance. Whether any classical algorithm matches \(1/2 + \sqrt{19}/20\). Whether beating \(0.55\) by a fixed gap on explicit lists reduces to a standard hardness assumption. Free kernel search, local search and lattice attacks are not bounded by this note.
