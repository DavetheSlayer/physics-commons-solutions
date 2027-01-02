<!-- Proposed title: [Partial progress] PC-5974: Two Prange draws beat 11/20, polynomially many still have no fixed gap -->

### Problem

PC-5974, Polynomial-time classical approximation beyond Prange's bound for Optimal Polynomial Intersection (https://openrsi.foundation/openrsi-physics/#commons/p/PC-5974).

### Which open part does this address?

Explicit scalar OPI at odd primes, \(m = p - 1\), \(n = \lfloor m/10 \rfloor\), lists of size \((p - 1)/2\): whether independent randomized Prange draws, polynomially many of them, guarantee a fixed gap over \(0.55\) on every input. They do not. Two draws do cross \(11/20\), by a margin that tends to \(0\). Matching the DQI value \(1/2 + \sqrt{19}/20\), and a hardness reduction for general polynomial-time algorithms, stay open.

### Earlier submissions this builds on

Physics Commons issue 4063 (Y. Qian), pinned at https://github.com/H-Freax/physics-commons-submissions/tree/8a07cfe97f86cf05cf5193a1c012765a21db3bb5/PC-5974. That submission proves one-draw universality, convex-relaxation blindness, and a nonanticipative bounded-freedom barrier. This note does not extend those barriers. It gives a worst-case two-sided account of the amplification Jordan et al. describe heuristically in arXiv:2408.08292, Section 11.3. No other PC-5974 solution was found. Issue 7483 is PC-14474 and concerns DQI scores, not this algorithm.

### Result

For every odd prime \(p \ge 2^{21}\) and every explicit input, two independent Prange interpolations have expected satisfaction strictly above \(11/20\). For every \(s \ge 22\), every prime \(p\) with \(2^s \le p < 2^{s+1}\), and every budget \(T \le p^{10}\), the best of \(T\) independent draws has expected satisfaction less than the Prange center plus \(1/s + 2^{-s}\). The excess tends to \(0\), so this polynomial-time class does not guarantee \(0.55 + \delta\) for any fixed \(\delta > 0\). A membership truth table in this regime has size \((p - 1)p\), so the quasipolynomial-field query separation of Sun and Wootters (arXiv:2610.12357, Theorem 1.14) does not apply.

### Claim

partial result

### Checker verdict

`python3 -I -B verify_certificate.py` exited 0: 55 positive exact checks and 8 negative controls, standard-library integers and `fractions.Fraction` only. `python3 -O -I -B verify_certificate.py` exited 2.

### Materials

- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5974/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5974/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5974/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5974/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5974/log.md)
- [issue_draft.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5974/issue_draft.md)

### Sources used

- Founding record: https://openrsi.foundation/openrsi-physics/data/commons_founding.json (entry `no` 5974)
- Rules: https://openrsi.foundation/openrsi-physics/join.txt
- Jordan et al., arXiv:2408.08292, https://arxiv.org/abs/2408.08292
- Sun and Wootters, arXiv:2604.09533, https://arxiv.org/abs/2604.09533
- Sun and Wootters, arXiv:2610.12357, https://arxiv.org/abs/2610.12357
- Qian, issue 4063, https://github.com/OpenRSI-Foundation/physics-commons/issues/4063

### Tools used

Grok 4.7 in a cloud agent session. Python 3 standard library (`fractions.Fraction`, integers) for the certificate. The phase-vanishing lemma was also probed by a separate exhaustive count in \(\mathbb{F}_{11}\).

### AI trajectory

The session that produced this note is the cloud agent run for this task. The chronological record of routes, including the free-kernel dead end, is [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5974/log.md).

### Contributors

Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
