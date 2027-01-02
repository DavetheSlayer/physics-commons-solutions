# PC-1610 results

## Proved

For the uniform density of mass 2 on a ball of any radius, and for every amplitude \(\varepsilon\in(0,2]\),

\[
Q\bigl(\rho(1+\varepsilon P_2(\cos\theta))\bigr)<Q(\rho).
\]

Here \(Q=(D/2-\mathcal W_2)/\int\rho^{4/3}\) is the two-particle Lieb-Oxford quotient in the normalization of PC-1610, and \(P_2(u)=(3u^2-1)/2\). Inside this family the maximum is attained only at \(\varepsilon=0\).

The same ball is a strict local maximum, at second order, against every even spherical harmonic \(P_{2\ell}\) with \(\ell\geq 1\). The optimal pairing remains the antipodal countermonotonic plan, so the pair cost does not change, while the Hartree term rises less than the \(L^{4/3}\) penalty.

Both statements are proved in `proof.md`. The arithmetic reductions, the bound \(W<27/40\) on the ball pair integral, the Taylor comparison on \((0,2/5]\), and the 32 midpoint steps from \(2/5\) to \(2\) are checked by `verify_certificate.py` in exact rational arithmetic.

## Evidence only

A numerical solution of the radial Euler-Lagrange profile reaches \(Q/A_3\approx 1.701365\), consistent with the accepted radial-shell ceiling, and its even product variations have a negative second variation in floating point (about 46 percent margin for \(P_2\)). That profile is not part of the certificate.

Volume-preserving linear images multiply the pushed antipodal trial by a spherical factor strictly less than 1. That shows one explicit trial plan gets worse. It does not bound the true optimal cost of the image density.

## Open

The value of \(\Lambda_2\) is unchanged. This note does not improve the accepted lower bound \(\Lambda_2/A_3\geq 1.701362708213535\) from issue #6131, the 65,536-shell figure in the open issue #531, or Yang's upper bound \(C_2<1.430145\). Perturbations that correlate radius with angle, and odd harmonics, are not controlled. Whether the global maximizer is radial remains open; issue #201 already rules out a spherically nonincreasing maximizer.

## Verifier

`python3 -I -B verify_certificate.py` exits 0 and prints `SUMMARY passed=81 negative_controls=5 failed=0`. `python3 -I -B -O verify_certificate.py` exits 2.
