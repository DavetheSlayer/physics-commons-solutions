# Research log, PC-5974

Times are UTC on 2 January 2027.

## 19:20

Read `join.txt` steps 2--7 and the founding record for entry 5974. The question is fixed: explicit scalar OPI, \(m = p - 1\), \(n/m \to 1/10\), lists of size \(\lfloor p/2 \rfloor\), and a polynomial-time classical guarantee of \(0.55 + \delta\) for a fixed \(\delta > 0\) on every input. DQI's value in this normalization is \(1/2 + \sqrt{19}/20\).

## 19:35

Searched OpenRSI-Foundation/physics-commons for `PC-5974` and for "Optimal Polynomial Intersection". The only solution of this problem is issue 4063 (Y. Qian, accepted, grade B): worst-case Prange universality, SoS/Sherali--Adams blindness, an influence barrier, a nonanticipative bounded-freedom barrier, and centroid decoding on shifted instances. Issues 4110, 7483, 7561, 4076, 11776, 12297 and 21424 mention related words or the number in passing; 7483 is PC-14474 (best-of-polynomial DQI scores at a different rate). No second submission of PC-5974.

Read arXiv:2408.08292 (Jordan et al.), arXiv:2604.09533 and arXiv:2610.12357 (Sun--Wootters), and the abstracts of arXiv:2607.14650 and arXiv:2610.02145. Sun--Wootters improve existence only at rates above about \(0.62\), and their classical query separation (Theorem 1.14) is for rate \(1/\mathrm{polylog}(n)\) and \(p = \exp(\mathrm{polylog}(n))\).

## 20:10

Route 1, dead end for a fixed gap. One free kernel coefficient, optimized over all \(p\) field elements, changes the score by at most the extreme-value width of \(p\) weakly dependent Bernoulli sums. That width is \(O(\sqrt{(\log p)/p})\) on typical lists, and an adversarial design of the acceptable sets can pin a single fixed line at the mean plus one hit. Neither is a fixed \(\delta\). Enumerating \(k\) free coefficients is polynomial only for \(k = O(1)\), which does not change the conclusion. This is the same scale as Qian's nonanticipative bound, so it was not written up as a new theorem.

Route 2, adopted. Make the Jordan--et-al. heuristic on polynomially many independent Prange draws into a worst-case theorem with an explicit threshold, and prove the matching direction that two draws already cross \(11/20\).

## 21:00

Proved the phase-vanishing lemma (a nonzero frequency vector kills the Lagrange phase at most \(k - 1\) times) and checked it on 378000 instances in \(\mathbb{F}_{11}\), plus a random search through \(p \le 47\). The bound is sharp for distinct points. An independent cloud check (more than \(10^9\) phase counts, primes \(p \le 47\), \(k \le 4\)) found no violation. The same check showed that repeated points with frequencies summing to \(0\) can vanish everywhere; those tuples are zero-frequency terms in the moment expansion and are not charged to the error. The \(\ell^1\) Fourier estimate is loose by a square root, but \(n \approx p/10\) still beats a \(\log p\) moment once \(p \ge 2^{21}\).

## 21:40

Locked constants. \(\beta_p \le 17/25\) for \(p \ge 101\) by a cubic forward difference. \(\ln 2 < 7/10\) and \(\ln(25/17) > 8/25\) by exponential series with integer remainders. Two-draw Paley--Zygmund constant \(352\). Best-of-\(p^{10}\) excess \(< 1/s + 2^{-s}\) on the dyadic bucket of \(s = \lfloor \log_2 p \rfloor\).

Hostile checks that were rejected before the write-up: using only Chebyshev, which does not control \(T = p^{10}\); claiming the excess stays below \(11/20\) (two draws cross it); importing the Sun--Wootters query separation into the explicit regime (the truth table has size \((p - 1)p\)).

## 22:10

`python3 -I -B verify_certificate.py` prints the certificate and exits 0. A second run is byte-identical. `python3 -O` exits 2. The fixed-\(\delta\) question for algorithms other than Prange amplification remains open.
