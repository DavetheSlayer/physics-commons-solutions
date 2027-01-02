# PC-5543 results

Partial result only. The linear-depth fixed-relative right tail asked by the
problem stays open.

## Proved

For every even n >= 2, every depth L >= 1, and t = (1-gamma)^2:

- The mean collision excess m is the Z-label evaluation of an explicit
  nonnegative occupation polynomial. The coefficient of t^L is exactly
  n * 2^{L-1} / 5^L, so m >= n * 2^{L-1} * t^L / 5^L.
- The occupied mass, and therefore m, is at most
  (2^n - 1) [t(2+3t)/5]^L.
- Every circuit of depth at least 1 obeys C <= (1+t)^n - 1.

At depth L = 1 the n/2 pairs are independent. With u = t(2+t) and
mu = 1 + u/5,

- m = mu^{n/2} - 1, and C <= (1+u)^{n/2} - 1, with equality for the identity gates.
- For every fixed delta in (0, 1), once the pair count N = n/2 is at least
  2 (delta/(1-delta)) / gamma_1, with gamma_1 = Var(W)/(2 (1+u)^2),
  Pr(C+1 >= (1-delta) mu^N) <= exp(-N v / (96 (1+u)^4)).
- Paley-Zygmund gives the matching direction
  Pr(prod W_j >= theta mu^N) >= (1-theta)^2 (mu^2 / E[W^2])^N.
- At t = 1/2 and delta = 1/2 the constants are gamma_1 = 4/1215,
  rate per pair = 4/295245, and N >= 608. Then
  Pr(C >= m/2) <= exp(-(n/2) * 4/295245)
  and
  Pr(C >= m/2) >= (1/16) (375/383)^{n/2}.

## Evidence only

The series enclosure of log(mu) - E[log W] at t = 1/2, recorded by the
certificate between the two printed rationals and inside (9/1000, 11/1000),
is a sharper gap than 4/1215. It is not used in the stated rate.

## Open

- The matching right-tail rate at fixed positive layer noise and linear depth.
- The k-shot self-score count at linear depth.
- Any extension of the depth-one product structure to alternating layers.

## Checker

`python3 -I -B verify_certificate.py` exits 0 and prints 148 PASS lines,
including 4 negative controls. `python3 -O -I -B verify_certificate.py`
exits 2.
