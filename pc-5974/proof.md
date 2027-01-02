# Polynomial Prange amplification for scalar Optimal Polynomial Intersection

## 1. The question, fixed

The authoritative statement is the entry `no: 5974` in
[commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json),
read on 2 January 2027 UTC. It is reproduced here so the target cannot drift.

Let \(p\) tend to infinity through odd primes, set \(m = p - 1\) and \(n/m \to 1/10\).
At every nonzero point \(y \in \mathbb{F}_p\), an explicit list \(F_y\) contains
\(\lfloor p/2 \rfloor\) acceptable values. The goal is a polynomial \(P\) of degree
below \(n\) that maximizes the fraction of points with \(P(y) \in F_y\). A single
Prange interpolation has expected satisfaction \(0.55 + o(1)\) for independent
uniformly random lists, while the Decoded Quantum Interferometry (DQI) guarantee
tends to \(1/2 + \sqrt{19}/20\). The question is whether a randomized classical
algorithm, in time polynomial in the explicit input length, guarantees expected
satisfaction at least \(0.55 + \delta\) for some fixed \(\delta > 0\) on every
allowed input. The same paragraph asks whether classical algorithms can match the
DQI value, or whether a hardness reduction can limit classical approximation in
this scalar regime.

The hypotheses used below are exactly those parameters, specialized to the finite
statement that the limit requires:

- \(p \ge 5\) is an odd prime, \(m = p - 1\), \(r = (p - 1)/2\), so \(|F_y| = r\).
- \(n = \lfloor m/10 \rfloor\), so the rate \(R = n/m\) satisfies \(R \le 1/10\) and
  \(R \ge 1/10 - 1/m\).
- The information set may be any \(n\)-element subset of \(\mathbb{F}_p^\times\),
  chosen as an arbitrary function of all the lists. The values placed on that set
  are still drawn uniformly and independently from the lists.

DQI's semicircle at rate \(1/10\) is the number in the problem statement. With the
normalization \(\mu = n/(2m) \to 1/20\) of Sun and Wootters,
\(\mathrm{SCL}_{1/2}(\mu) = 1/2 + \sqrt{\mu(1 - \mu)} = 1/2 + \sqrt{19}/20\).
Nothing below changes that target. This note does not claim a fixed gap over
\(0.55\), and it does not match the semicircle.

## 2. What is proved

Write \(C(p, n)\) for the Prange center
\[
C(p, n) = R + (1 - R)\frac{p - 1}{2p}
= \frac{11}{20} - \frac{9}{20p} + \Bigl(R - \frac{1}{10}\Bigr)\frac{p + 1}{2p}.
\]
The identity is algebraic and is checked exactly in the certificate. Because
\(R \le 1/10\), one has \(C(p, n) \le 11/20\).

**Algorithm.** `PrangeBest(T)` draws \(T\) independent uniform list-values on a
fixed information set of size \(n\), interpolates each draw by the unique
polynomial of degree less than \(n\), and returns the draw with the largest
satisfaction. The information set may depend on every list. For \(T \le p^{10}\)
the running time is polynomial in the explicit input length, which is
\(\Theta(p^2 \log p)\) bits.

**Theorem A (two draws beat \(11/20\)).** For every odd prime \(p \ge 2^{21}\) and
every allowed input, the expected satisfaction of `PrangeBest(2)` is strictly
greater than \(11/20\). The margin over the center is at least
\(\sqrt{N/(5)}/(352\, m)\), where \(N = m - n\) is the number of unchecked points.
That margin is \(\Omega(p^{-1/2})\) and tends to \(0\).

**Theorem B (polynomially many draws do not give a fixed gap).** Let \(s \ge 22\)
and let \(p\) be an odd prime with \(2^s \le p < 2^{s+1}\). For every allowed input
and every integer \(T\) with \(1 \le T \le p^{10}\),
\[
\mathbb{E}[\mathrm{satisfaction}] < C(p, n) + \frac{1}{s} + 2^{-s}.
\]
The right-hand side tends to the center as \(p \to \infty\). Consequently there is
no fixed \(\delta > 0\) such that `PrangeBest(p^{10})`, or any smaller polynomial
budget of independent Prange draws, guarantees expected satisfaction at least
\(0.55 + \delta\) for every large prime and every input.

**Theorem C (the oracle separation does not live in this regime).** A membership
oracle for the lists has truth table of size \(m p = (p - 1)p\). Any classical
algorithm, with unlimited time between queries, learns the entire instance after
at most that many queries. Sun and Wootters, Theorem 1.14 (formal statement
Theorem 7.7), prove a query separation only for a different ensemble: balanced
lists, rate \(1/\mathrm{polylog}(n)\), and quasipolynomial fields
\(p = \exp(\mathrm{polylog}(n))\). That hypothesis is not the scalar regime
\(m = p - 1\), \(n = \lfloor m/10 \rfloor\).

The fixed-\(\delta\) question for algorithms outside Prange amplification, and the
question of matching \(1/2 + \sqrt{19}/20\), stay open. So does a computational
hardness reduction for explicit lists.

## 3. Prior work this builds on

Jordan, Shutty, Wootters, Zalcman, Schmidhuber, King, Isakov, Khattar and Babbush,
arXiv:2408.08292, Section 11.3, describe Prange's algorithm and say that
polynomially many repetitions reach a logarithmic number of standard deviations
of a binomial tail, which is an \(o(1)\) fraction. That discussion is heuristic
("one expects") and is stated for the average-case analysis in which unchecked
constraints are independent fair bits. Theorems A and B are a worst-case,
explicit-constant form of the same amplification, with a matching direction:
two draws already cross \(11/20\), and \(p^{10}\) draws still cannot hold a fixed
gap.

Yaoyao Qian, Physics Commons issue 4063, proves that one randomized Prange draw
has expectation within an exponentially small Fourier error of \(C(p, n)\) on
every input, and that nonanticipative bounded-freedom search on a random ensemble
stays within \(O(\sqrt{(k \log p)/p})\) of \((1 + R)/2\). The present note does not
reuse that manuscript's variance formula. It proves the two-draw and best-of-\(T\)
statements directly. The information set here may depend on every list; Qian's
bounded-freedom barrier assumes the unchecked lists stay independent of the
choice, which is the nonanticipative restriction.

Issue 7483 (PC-14474) bounds best-of-polynomial DQI scores, not classical Prange
scores, and at rate near \(1/2\). It is a different problem.

## 4. Lemmas

### Lemma 1 (arc bound)

For every odd prime \(p \ge 3\) and every \(F \subset \mathbb{F}_p\) with \(|F| = r\),
and every nonzero frequency \(a\),
\[
\Bigl|\sum_{v \in F} \omega^{a v}\Bigr| \le \frac{1}{2\sin(\pi/(2p))},
\]
where \(\omega = \exp(2\pi i / p)\). Equality holds exactly for a contiguous arc.
Consequently the normalized bias satisfies
\[
\beta_p := \frac{1}{(p - 1)\sin(\pi/(2p))} \le \frac{16 p^3}{3(p - 1)(8p^2 - 3)}.
\]
For every integer \(p \ge 101\) the right-hand side is at most \(17/25\).

The geometric-sum evaluation is the standard one: after rotation, a sum of \(r\)
unit vectors is maximized by \(r\) consecutive \(p\)-th roots of unity, and
\[
\Bigl|\sum_{j = 0}^{r - 1} e^{2\pi i j/p}\Bigr|
= \frac{\sin(\pi r/p)}{\sin(\pi/p)}
= \frac{1}{2\sin(\pi/(2p))}.
\]
The rational upper bound on \(\beta_p\) comes from \(\sin x > x(1 - x^2/6)\) at
\(x = \pi/(2p)\), using only \(\pi > 3\) and \(\pi^2 < 10\), which produces
\[
\beta_p < \frac{16 p^3}{3(p - 1)(8p^2 - 3)}.
\]
The certificate expands the difference
\(51(p - 1)(8p^2 - 3) - 400 p^3 = 8p^3 - 408p^2 - 153p + 153\) and shows that its
forward difference \(24p^2 - 792p - 553\) is positive and increasing for every
integer \(p \ge 101\). Thus \(\beta_p \le 17/25\) for all primes \(p \ge 101\).
The same difference is negative at \(p = 5\), which is the negative control for
this bound.

### Lemma 2 (phase vanishing)

Let \(S \subset \mathbb{F}_p^\times\) with \(|S| = n \ge 1\), and let
\(L(t) = \prod_{x \in S}(t - x)\). The Lagrange weight is
\[
\lambda_{y, x} = \frac{L(y)}{(y - x)\, L'(x)}, \qquad y \notin S,\ x \in S.
\]
For any \(k \ge 1\), any distinct \(y_1, \ldots, y_k \notin S\), and any
frequency vector \((a_1, \ldots, a_k) \ne 0\), the number of \(x \in S\) with
\(\sum_{i = 1}^k a_i \lambda_{y_i, x} = 0\) is at most \(k - 1\).

Proof. \(\lambda_{y, x} = L(y)/((y - x) L'(x))\), so the phase vanishes if and
only if \(\sum_i b_i/(y_i - x) = 0\) with \(b_i = a_i L(y_i)\). Not every \(b_i\)
is zero, because \(L(y_i) \ne 0\) and not every \(a_i\) is zero. The numerator
\[
N(t) = \sum_{i = 1}^k b_i \prod_{j \ne i}(y_j - t)
\]
has degree at most \(k - 1\). It is not the zero polynomial: otherwise
\(\sum b_i/(y_i - t)\) would vanish as a rational function, but its residue at
\(t = y_i\) is \(b_i\). A nonzero polynomial of degree at most \(k - 1\) has at
most \(k - 1\) roots. For \(k = 1\) the bound says there are no roots, which is
right because a single Lagrange weight is nonzero.

The certificate enumerates every information set of size \(4\), every outside
pair, and every nonzero frequency pair in \(\mathbb{F}_{11}\). That is \(378000\)
instances, and none has more than one phase zero. On one explicit set the count
equals \(1\), so the bound \(k - 1\) is sharp. For \(k = 1\) on
\(S = \{1, 2, 3, 4\}\) the phase is never zero.

Distinctness of the \(y_i\) is necessary for the statement as written. If the
same point is repeated and the frequencies sum to \(0\) in \(\mathbb{F}_p\),
the phase vanishes at every \(x \in S\). A separate check produced this at
\(p = 5\), \(S = \{1, 2\}\), \(y = (3, 3)\), \(a = (1, 4)\). In the moment
expansion those tuples are zero-frequency terms. They are part of the product
measure, not part of the error charged to \(\beta_p\). After frequencies at a
repeated point are added, every error term has a nonzero combined frequency on
each of its distinct points, and Lemma 2 applies to that combined vector.

### Lemma 3 (joint bias)

Let \(P\) be the Prange interpolant of independent uniform draws on \(S\), and let
\(y_1, \ldots, y_k\) be distinct points outside \(S\). Then
\[
\Bigl|\mathbb{E}\Bigl[\prod_{i = 1}^k \mathbf{1}_{P(y_i) \in F_{y_i}}\Bigr]
- \rho^k\Bigr|
\le \beta_p^{\, n - k + 1}\, B(p)^k,
\]
where \(\rho = r/p\) and
\[
B(p) = \frac{r}{p} + \frac{\sqrt{(p - 1)\, r\, (p - r)}}{p}
\le \sqrt{p + 1}.
\]
The same bound holds for the difference between a centered joint moment and the
product of its marginals, up to a factor \(2^k\), because expanding the product
of centered indicators produces at most \(2^k\) uncentered joints.

Proof. Fourier inversion on each list gives
\[
\mathbf{1}_{z \in F} = \frac{1}{p}\sum_{a \in \mathbb{F}_p}
\widehat{\mathbf{1}_F}(-a)\, \omega^{a z},
\qquad
\widehat{\mathbf{1}_F}(a) = \sum_{v \in F}\omega^{-a v}.
\]
The expectation over the independent draws factors through the Lagrange formula
\(P(y) = \sum_{x \in S} \lambda_{y, x} v_x\). The zero-frequency term is \(\rho^k\).
Every other frequency vector has a phase that, by Lemma 2, vanishes at at most
\(k - 1\) points of \(S\). At every other point Lemma 1 contributes a factor at
most \(\beta_p\). Cauchy--Schwarz and Parseval,
\(\sum_{a \ne 0} |\widehat{\mathbf{1}_F}(a)|^2 = r(p - r)\), bound the remaining
\(\ell^1\) sum by \(\sqrt{(p - 1)\, r\, (p - r)}\). The closed form of \(B(p)\) is
\((p - 1)(1 + \sqrt{p + 1})/(2p) \le \sqrt{p + 1}\).

### Lemma 4 (moments of one Prange score)

Let \(W\) be the centered number of hits outside \(S\), so the satisfaction is
\[
s = \frac{n}{m} + \frac{1}{m}\Bigl(W + \sum_{y \notin S} p_y\Bigr),
\]
where \(p_y = \mathbb{P}(P(y) \in F_y)\). Let \(q\) be even and at most the budget
in Theorem B. Then, for every prime \(p \ge 2^{21}\),
\[
\bigl|\mathbb{E}[W^q] - \mathbb{E}_\pi[W^q]\bigr|
\le \Bigl(\frac{q N}{4}\Bigr)^{q/2},
\]
where \(\pi\) is the product of the true marginals, and the independent moment
obeys
\[
\mathbb{E}_\pi[W^q] \le 2\Bigl(\frac{q N}{4}\Bigr)^{q/2}.
\]
In particular \(\mathbb{E}[W^4] \le 3 N^2\) and, for the variance,
\[
\frac{N}{5} \le \mathrm{Var}(W) \le \frac{N}{3}.
\]

The independent bound is Hoeffding's lemma. Each centered indicator lies in an
interval of length \(1\), so
\[
\mathbb{P}_\pi(W \ge u) \le \exp(-2u^2/N).
\]
Integrating the tail,
\[
\mathbb{E}_\pi[W_+^q]
\le \int_0^\infty q u^{q - 1} e^{-2u^2/N}\, du
= \Bigl(\frac{q}{2}\Bigr)! \Bigl(\frac{N}{2}\Bigr)^{q/2}
\le \Bigl(\frac{q N}{4}\Bigr)^{q/2}
\]
for even \(q = 2\ell\), because \(\ell! \le \ell^\ell\). The lower tail is
identical, so the factor \(2\) appears for \(\mathbb{E}_\pi[W^q]\).

The error between \(\mathbb{E}[W^q]\) and \(\mathbb{E}_\pi[W^q]\) is at most
\(N^q\) times the largest centered-moment error from Lemma 3. That error is at
most
\[
p^q \cdot 2^q \cdot \Bigl(\frac{17}{25}\Bigr)^{n - q + 1} (p + 1)^{q/2}
\]
after inserting \(\beta_p \le 17/25\), \(B(p) \le \sqrt{p + 1}\) and \(N \le p\).
For the concrete even degree \(q = 14(s + 1) + 10\) attached to the dyadic scale
\(s = \lfloor \log_2 p \rfloor\), the certificate proves this quantity is at most
\((q p/4)^{q/2}\). Dropping the helpful \(-\ell \ln \ell\) term, it is enough that
\[
(n - q + 1)\ln\frac{25}{17}
> 3\ell \ln 2 + \ell \ln\bigl(p(p + 1)\bigr).
\]
The certificate gives \(\ln(25/17) > 8/25\) from \(\exp(8) < (25/17)^{25}\),
and \(\ln 2 < 7/10\). On the bucket \(2^s \le p < 2^{s + 1}\) one has
\(\ln(p(p + 1)) < (2s + 2)\ln 2\), so the right side is at most
\(\ell \cdot (7/10) \cdot (2s + 5)\). The surviving degree is at least
\(\mathrm{nbound}(s)\), and
\[
\mathrm{nbound}(s) \cdot \frac{8}{25}
> \ell(s) \cdot \frac{7}{10} \cdot (2s + 5)
\]
is exactly the integer inequality
\[
\mathrm{nbound}(s) \cdot 16 > \ell(s) \cdot 35 \cdot (2s + 5).
\]
It holds at \(s = 21\). It propagates because the
last decimal digit of \(2^s\) cycles through \(6, 2, 4, 8\), multiplication by
\(16\) preserves those digits, and the resulting floor gap makes
\(\mathrm{nbound}\) at least double at every larger \(s\), while the right side
grows by a factor strictly less than \(2\). The growth comparison is the
quadratic \(14s^2 + 31s - 13\), whose derivative \(28s + 31\) is positive and
whose value at \(s = 1\) is positive.

The fourth-moment case \(q = 4\) is smaller than this budget. A direct comparison,
also checked at \(s = 22\), is \(2^s > 210s + 350\), which is exactly the
condition
\[
16\, p^4 (p + 1)^2 \Bigl(\frac{17}{25}\Bigr)^{2^{s - 4}} < 1
\]
under \(p < 2^{s + 1}\). The inductive step is \(2(210s + 350) > 210(s + 1) + 350\).
Thus the \(q = 4\) error is less than \(1\), and \(\mathbb{E}[W^4] \le 2N^2 + 1
\le 3N^2\) for \(N \ge 1\).

For the variance, Lemma 3 at \(k = 1\) puts every marginal within
\(\eta \le (17/25)^{n - 1}\) of \(\rho\). The same exponential comparison with
\(2s\) in place of \(6s\) gives \(\eta < 2^{-2s}\). Therefore
\[
\mathrm{Var}(\mathbf{1}_y) \ge \rho(1 - \rho) - \eta
\ge \frac{1}{4} - \frac{1}{4p^2} - 2^{-2s} \ge \frac{1}{5}
\]
for every prime \(p \ge 2^{21}\). Pairwise covariances are bounded by the \(k = 2\)
case of Lemma 3 and contribute less than \(N/10\) in total, again by the same
exponential, so \(\mathrm{Var}(W) \ge N/5\). The matching upper bound
\(\mathrm{Var}(W) \le N/4 + N/10 \le N/3\) is the sum of the Bernoulli variances
plus that covariance budget.

## 5. Proof of Theorem A

Let \(X_1, X_2\) be the satisfactions of two independent Prange draws, with common
mean \(\mu\), and let \(Z = W_1 - W_2\) be the difference of their centered hit
counts. Then \(\mathbb{E}[Z] = 0\), \(\mathbb{E}[Z^2] = 2\mathrm{Var}(W)\) and,
because odd moments of one copy are multiplied by the mean-zero other copy,
\[
\mathbb{E}[Z^4] = 2\mathbb{E}[W^4] + 6\, \mathrm{Var}(W)^2.
\]
Lemma 4 supplies \(\mathbb{E}[W^4] \le 3N^2\) and \(\mathrm{Var}(W) \le N/3\), so
\(\mathbb{E}[Z^4] \le 7N^2\). Combined with \(\mathbb{E}[Z^2] \ge 2N/5\),
\[
K := \frac{\mathbb{E}[Z^4]}{(\mathbb{E}[Z^2])^2} \le \frac{7N^2}{4N^2/25} = \frac{175}{4} = 43.75 \le 44.
\]
Paley--Zygmund at level \(1/2\) gives
\[
\mathbb{P}\bigl(Z^2 \ge \tfrac12 \mathbb{E}[Z^2]\bigr)
\ge \frac{(1/2)^2}{K} \ge \frac{1}{176}.
\]
Hence
\[
\mathbb{E}[|Z|] \ge \sqrt{N/5}\,/\, 176.
\]
The satisfaction gap of the better draw is \(|X_1 - X_2|/2 = |Z|/(2m)\), so
\[
\mathbb{E}[\max(X_1, X_2)]
\ge \mu + \frac{\sqrt{N/5}}{352\, m}.
\]
The center lies at most
\[
\frac{9}{20p} + \frac{p + 1}{2p(p - 1)}
\]
below \(11/20\), because \(R \ge 1/10 - 1/m\). The certificate checks that this
deficit is strictly less than \(3/(2(p - 1))\), by the numerator identity
\(11p - 1 > 0\). It also checks
\[
\frac{9}{50 \cdot 352^2 \cdot (p - 1)} > \Bigl(\frac{3}{2(p - 1)}\Bigr)^2
\]
as soon as \(4(p - 1) > 50 \cdot 352^2\), which holds for every integer
\(p \ge 2^{21}\), and that \(N \ge 9(p - 1)/10\). Therefore the gain exceeds the
deficit and the expectation is strictly above \(11/20\).

The same square-root lower bound is \(O(p^{-1/2})\), so the amount by which the
expectation exceeds \(11/20\) tends to \(0\).

## 6. Proof of Theorem B

Keep \(q = 14(s + 1) + 10\), which is even and at least \(100\) for \(s \ge 21\).
For \(T \le p^{10}\) and \(p < 2^{s + 1}\),
\[
\ln T \le 10 \ln p < 10(s + 1)\ln 2 < 7(s + 1),
\]
using \(\ln 2 < 7/10\). The certificate proves \(\ln 2 < 7/10\) by the partial sum
of \(\exp(7)\) through degree \(29\), which already exceeds \(1024 = 2^{10}\).
Thus \(q > 2\ln T\), so \(T^{1/q} < \exp(1/2)\). The same partial-sum argument
with a geometric remainder shows \(\exp(1) < 25/9\), hence
\(\exp(1/2) < 5/3\). The integer comparison \(21^{100} > 3 \cdot 20^{100}\) shows
\(3^{1/q} \le 21/20\) for every \(q \ge 100\). Therefore
\[
(3T)^{1/q} \le \frac{5}{3}\cdot\frac{21}{20} = \frac{7}{4}.
\]

Let \(M = \max_{1 \le t \le T} W_t\). Markov's inequality on the \(q\)-th moment,
together with Lemma 4, yields
\[
\mathbb{P}(W_1 \ge u) \le 3\Bigl(\frac{q N}{4}\Bigr)^{q/2} u^{-q}.
\]
A union bound and integration of the tail from the threshold
\[
\varepsilon = (3T)^{1/q}\sqrt{q N/4}
\]
up to infinity give \(\mathbb{E}[M] \le \varepsilon \cdot q/(q - 1)\). For
\(q \ge 8\) one has \(q/(q - 1) \cdot 7/8 \le 1\), so
\[
\mathbb{E}[M] \le \sqrt{q N}.
\]
Dividing by \(m\) produces a fraction at most \(\sqrt{q p}/(p - 1)\). On the
dyadic bucket \(2^s \le p < 2^{s + 1}\) this quantity is largest at \(p = 2^s\),
because \(p/(p - 1)^2\) is decreasing for \(p > 1\). There
\[
\frac{\sqrt{q \cdot 2^s}}{2^s - 1}
< \frac{\sqrt{56s + 96}}{2^{s/2}},
\]
and the certificate proves \((56s + 96)\, s^2 < 2^s\) for every integer
\(s \ge 22\), by the base cases \(s = 22\) and \(s = 23\) and the ratio bound
\(90 \cdot 144 < 4 \cdot 83 \cdot 121\), which is the worst ratio of the quartic
and is strictly less than \(4\). Each step \(s \mapsto s + 2\) therefore preserves
the inequality, since the right side multiplies by \(4\). Hence the fluctuation
is strictly less than \(1/s\).

The bias of the mean away from the center is at most \(\eta \le (17/25)^{n - 1}\).
For \(s \ge 22\) the degree available is at least \(2^{s - 4}\), and
\(2^s > 70s\) implies \((17/25)^{2^{s - 4}} < 2^{-2s} < 2^{-s}\). Adding the two
contributions gives Theorem B.

Since \(1/s + 2^{-s} \to 0\), no fixed \(\delta > 0\) survives for all large
primes. In particular the algorithm does not guarantee the DQI value
\(1/2 + \sqrt{19}/20 > 0.71\).

## 7. Proof of Theorem C

Reading one membership bit for each pair \((y, v) \in \mathbb{F}_p^\times \times
\mathbb{F}_p\) uses exactly \((p - 1)p\) queries and determines every list. The
certificate checks this count. After that, further membership queries are
redundant even if the algorithm is allowed unlimited computation. A classical
query lower bound of size \(\omega(p^2)\) is therefore impossible in the scalar
regime.

Sun and Wootters, arXiv:2610.12357, Theorem 1.14, state their separation for
length-\(n\) instances of rate \(1/\mathrm{polylog}(n)\) over fields of size
\(\exp(\mathrm{polylog}(n))\), relative to a membership oracle. In that regime
the truth table is superpolynomial in \(n\), so a polynomial query bound is a
genuine restriction. The parameter mismatch is the whole content of Theorem C.
It does not assert that explicit scalar OPI is easy.

## 8. Proof debt and hostile review

The following points were checked against the argument and are not claimed.

- The information set may depend on the lists, but the \(T\) value-tuples are
  still uniform draws. An algorithm that enumerates every acceptable tuple on a
  positive fraction of the information set is a different algorithm. For a fixed
  information set that enumeration costs \(r^n = \exp(\Theta(p \log p))\) trials.
- Free kernel coordinates, local search, lattices, and sum-of-squares are not
  bounded here. Qian's issue 4063 already bars several of those classes under
  extra hypotheses; those hypotheses are not weakened here.
- The constant \(1/352\) in Theorem A is an artifact of Paley--Zygmund at level
  \(1/2\) and of the kurtosis ceiling \(44\). The square-root order is the
  statement that matters.
- Lemma 3 uses the \(\ell^1\) Fourier bound \(B(p) \le \sqrt{p + 1}\), which is
  loose by a square root. It is still strong enough for every \(T \le p^{10}\)
  once \(p \ge 2^{21}\), because the degree \(n \approx p/10\) beats
  \(q \log p\) with \(q = O(\log p)\). A sharper Cauchy--Schwarz iteration would
  only improve the prime threshold.
- The negative controls in the certificate reject: the center identity with the
  \(9/(20p)\) term deleted; the arc bound at \(p = 5\); a phase count for the
  zero frequency; an excess constant \(10^9\) in place of \(2500\); the two-trial
  threshold at length \(1000\); and a truth table smaller than \(p\). Each of
  those false claims makes the corresponding predicate false.
- `python3 -O` exits with status \(2\) before any check runs.

## 9. References

All of these were opened.

1. Physics Commons founding record for PC-5974, entry `no: 5974` of
   https://openrsi.foundation/openrsi-physics/data/commons_founding.json
2. Submission rules, steps 2 through 7 of
   https://openrsi.foundation/openrsi-physics/join.txt
3. S. P. Jordan, N. Shutty, M. Wootters, A. Zalcman, A. Schmidhuber, R. King,
   S. V. Isakov, T. Khattar and R. Babbush, *Optimization by Decoded Quantum
   Interferometry*, Nature 646, 831--837 (2025),
   https://arxiv.org/abs/2408.08292
   (HTML version used for Section 11.3 and the semicircle formula (6)).
4. Y. Sun and M. Wootters, *On Worst-Case Optimal Polynomial Intersection*,
   https://arxiv.org/abs/2604.09533
   (the semicircle normalization \(\mu = n/(2m)\) and the Prange comparison
   \(1/2 + \mu\)).
5. Y. Sun and M. Wootters, *Improved Local Leakage Resilience of Shamir Secret
   Sharing and Worst-Case Optimal Polynomial Intersection*,
   https://arxiv.org/abs/2610.12357
   (Theorem 1.14 / Theorem 7.7, the quasipolynomial membership-oracle separation).
6. Y. Qian, Physics Commons issue 4063,
   https://github.com/OpenRSI-Foundation/physics-commons/issues/4063
   and the pinned manuscript
   https://github.com/H-Freax/physics-commons-submissions/blob/8a07cfe97f86cf05cf5193a1c012765a21db3bb5/PC-5974/submission/solution.md
7. Y. Chen, Physics Commons issue 7483 (PC-14474, a different problem),
   https://github.com/OpenRSI-Foundation/physics-commons/issues/7483
