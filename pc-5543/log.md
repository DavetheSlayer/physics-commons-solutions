# Research log, PC-5543

Times are UTC on 2027-01-02.

## 19:18

Read join.txt steps 2-7. The founding JSON URL returned HTTP 500 through one
fetcher; curl retrieved the file. Entry no 5543 is open in status
partially_resolved, verification lean, checker scope the weak-noise band
gamma * n * ceil(c n) in a fixed positive interval.

## 19:25

Accepted submissions in commons_contributions.json:

- Issue 1262, Ren Asagiri, grade B. Recorded claim: at strong noise the mean
  is m ~ n t (2t/5)^{d-1}/5, while C/m is exponentially small except on an
  exponentially small set. The GitHub issue page and the recorded materials
  URL both returned HTTP 404 on this date.
- Issue 4449, Bo Chen, grade B. Accepted scope in the record PCR-4449 is
  bounded positive gamma n L concentration, the k-shot threshold when
  n gamma -> 0, and the small-noise mean limit D(a). The record says the
  right-deviation rate at fixed noise is open, and that one claim of a
  complete classification was refuted.
- Issue 9986, Tianyu Chen, grade C. Lean proof of the registered weak-noise
  target. Checker accepted 1/1. Not a new tail.
- Review 4504 of 4449: minor issues on the weak-noise core.

Read the bochencs tree at 6ec005b0. CONFIDENCE.md and deviations/confidence.tex
state that a matching upper-tail rate at fixed positive layer noise was not
obtained. That is the target that was not duplicated.

## 19:40

Derived the occupation transfer for the second-moment masses. Independent
check: a Haar pure state on C^4 has E[<psi|R|psi>^2] = 1/5 for each traceless
Pauli, and 15 of them sum to 3, matching d Tr(rho^2) - 1. Depth-one mean on
one pair is (2t+t^2)/5. Product structure gives m = [1 + t(2+t)/5]^{n/2} - 1,
checked against the transfer for n = 2, 4, 6.

## 20:05

Exact polynomial evolution for small rings. Coefficient of t^L is
n 2^{L-1}/5^L for every tested (n, L), including paths that start as a
same-bond double and become a single site. Higher supports cannot reach one
site in one layer. Active-bond mass multiplies by lambda_0 = t(2+3t)/5 <= 1,
hence S_L <= (2^n - 1) lambda_0^L. This upper bound is exponentially loose
against the leading term when L is linear in n. It does not prove the
linear-depth tail.

## 20:30

Pathwise Fourier bound: after one noise layer, C <= (1+t)^n - 1. Sharp at
depth 1 for the identity circuit. At linear depth the ceiling sits
exponentially above the leading term, so Markov on it does not give a
fixed-relative tail.

## 20:50

Depth-one right tail. Pairs are i.i.d. Second moment E[W^2] integrated on the
simplex. Taylor gap gamma_1 = Var(W)/(2 M^2) = 4/1215 at t = 1/2. Bernstein
bound with e^x <= 3 on [0, 1] gives rate v/(96 M^4) = 4/295245 per pair, and
the deviation budget forces N >= 608 at delta = 1/2. Paley-Zygmund supplies
the lower bound (1-theta)^2 (mu^2/E[W^2])^N. A 12-term series with a Lagrange
remainder encloses a larger gap at t = 1/2; it is not used in the theorem.

Dead end: Hoeffding with range log M gives a still smaller rate, because the
deviation is a few thousandths and the range is order 1. Not used.

Dead end: pushing the same product structure to alternating layers. The shifted
matching couples neighboring pairs. Stopped rather than claim it.

## 21:20

Wrote the six files. Verifier: 148 PASS lines, 4 negative controls, exit 0.
Under python -O the same file exits 2.
