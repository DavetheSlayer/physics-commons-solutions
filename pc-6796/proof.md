# A conditional disk criterion for a fixed Bunimovich stadium

## 0. Target statement

The problem PC-6796, as recorded in the founding list, asks the following. Fix a compact two-dimensional Riemannian piece W and glue it to the ends x = +/- t pi/2 of the flat rectangle

R_t = [-t pi/2, t pi/2] x [-pi/2, pi/2],

so that W meets R_t only along those ends. The horizontal sides of the rectangle lie in the boundary, or they are identified to a flat cylinder. Let X_t be the resulting surface or compact manifold with piecewise smooth boundary, and assume the geodesic or specular billiard flow is ergodic for every t in [1, 2]. For the Dirichlet or Neumann Laplacian, Hassell and Hillairet prove that quantum unique ergodicity fails for Lebesgue-almost every t in [1, 2]. The open question is whether it fails for every fixed t, including each fixed standard Dirichlet Bunimovich stadium. Failure means that some sequence of L^2-normalized eigenfunctions, with eigenvalues tending to infinity, has a semiclassical measure different from normalized Liouville measure.

This note does not answer that question. It proves a conditional criterion, with explicit constants, for the standard Dirichlet stadium: a uniform bound of 1 on the number of eigenvalues in the windows [n^2 - 6, n^2 + 6], for infinitely many n, implies non-equidistribution of eigenfunction mass on one explicit interior disk. Every numerical inequality used in the criterion is an identity of rational numbers, or a rational enclosure of pi coming from the Machin series, and is checked by `verify_certificate.py`.

The same criterion applies at every t in [1, 2]. The aspect ratio is not averaged.

## 1. Geometry and notation

For t in [1, 2] let S_t be the open Bunimovich stadium in Hassell's normalization: the rectangle

R_t = (-t pi/2, t pi/2) x (-pi/2, pi/2)

with open half-disks of radius pi/2 attached along the vertical ends. The boundary is C^{1,1} and the domain is convex. Let Delta_t be the positive Dirichlet Laplacian on S_t, with eigenvalues E_j(t) counted with multiplicity and L^2-normalized real eigenfunctions. Write

C_t(n, a) = # { j : |E_j(t) - n^2| <= a }.

The area is |S_t| = t pi^2 + pi (pi/2)^2 = pi^2 (t + pi/4). In particular |S_t| is minimized at t = 1.

Let L = pi/2 and let chi_raw(x) = (L^2 - x^2)^2 for |x| <= L, and chi_raw(x) = 0 otherwise. Then chi_raw and chi_raw' vanish at x = +/- L. Let

e_n(y) = sqrt(2/pi) sin( n (y + pi/2) ), n = 1, 2, 3, ...

on [-pi/2, pi/2]. This is the L^2-normalized Dirichlet eigenfunction of -d^2/dy^2 with eigenvalue n^2. Define

v_n = c chi_raw(x) e_n(y)

on the rectangle, extended by 0 into both caps, where c > 0 is chosen so that ||v_n||_{L^2(S_t)} = 1. For every t in [1, 2] the support in x is contained in [-L, L], which is contained in the closed rectangle of S_t.

Let D be the open disk of radius rho = 31/20 centered at the origin. Since rho < pi/2, the closed disk is at positive distance pi/2 - rho from the horizontal boundary, and the vertical ends of the rectangle lie at |x| = t pi/2 >= pi/2 > rho. Thus the closed disk is a compact subset of S_t for every t in [1, 2].

## 2. The quasimode identity

**Theorem 1.** Let chi = c chi_raw, with c chosen so that int chi(x)^2 dx = 1. Then v_n lies in the domain of Delta_t, and

|| (Delta_t - n^2) v_n ||_{L^2(S_t)} = K, K^2 = 504 / pi^4,

for every integer n >= 1 and every t in [1, 2]. The certificate proves the rational enclosure 5 < K^2 < 53/10.

**Proof.** On the caps, v_n is identically 0. On the rectangle,

- partial_yy v_n = n^2 v_n, - partial_xx v_n = - c chi_raw''(x) e_n(y).

The interface x = +/- L is interior to S_t. Both v_n and its x-derivative vanish on each side of the interface, so the piecewise H^2 function has no interface delta in the distributional gradient or Laplacian. It vanishes on the boundary: e_n vanishes on the horizontal sides, and v_n vanishes on the caps. The stadium is convex, so this H^2 function with zero boundary trace is in the domain of the Dirichlet Laplacian, and the L^2 norm of the residual is the L^2 norm of c chi_raw''. Since e_n is normalized in y,

K = || c chi_raw'' ||_{L^2(dx)}.

A direct expansion gives chi_raw'' = 12 x^2 - 4 L^2, and

int_{-L}^{L} (chi_raw'')^2 dx = 128/5 L^5,

int_{-L}^{L} chi_raw(x)^2 dx = 256/315 L^9.

Hence, with L = pi/2,

K^2 = (128/5 L^5) / (256/315 L^9) = 63 / (2 L^4) = 504 / pi^4.

The binomial evaluation int_0^1 (1 - u^2)^4 du = 128/315, which produces the fraction 256/315 after the substitution x = L u, is an identity of rational numbers and is checked by the certificate. QED.

## 3. Spectral mass in a window of half-width 6

**Theorem 2.** Let P_{n,t} be the spectral projection of Delta_t onto the interval [n^2 - 6, n^2 + 6]. Then

|| P_{n,t} v_n ||^2 >= 1 - K^2 / 36 = 1 - 14 / pi^4 > 4/5

for every n >= 1 and every t in [1, 2]. In particular the interval contains at least one eigenvalue.

**Proof.** By the spectral theorem,

|| (Delta_t - n^2) v_n ||^2 = int (lambda - n^2)^2 d mu_{v_n}(lambda) >= 36 ( 1 - || P_{n,t} v_n ||^2 ),

because |lambda - n^2| >= 6 on the complement of the window. Theorem 1 gives the value K^2, so the displayed bound is 1 - 504/(36 pi^4) = 1 - 14/pi^4. The certificate proves that this quantity is greater than 4/5 by comparing 504 / pi^4 with 36/5, using a lower bound for pi. QED.

## 4. From one eigenfunction in the window to the disk

**Theorem 3.** Fix t in [1, 2] and an integer n >= 40. Suppose C_t(n, 6) <= 1. Then the window contains exactly one eigenvalue, that eigenvalue is simple, and its L^2-normalized real eigenfunction u satisfies

int_D u^2 dx dy >= |D| / |S_t| + 1/50.

**Proof.** Theorem 2 says that the spectral mass of v_n in the window is positive, so the window is not empty. The hypothesis C_t(n, 6) <= 1 therefore forces exactly one simple eigenvalue. Let u be its real unit eigenfunction, with the sign chosen so that theta = <u, v_n> >= 0. Then

theta^2 = || P_{n,t} v_n ||^2 >= 1 - 14/pi^4.

Let m_in = int_D v_n^2 and m_out = 1 - m_in. Write v_D for the restriction of v_n to D, extended by 0. Then

theta = <u, v_n> <= <u, v_D> + || v_n 1_{S_t \ D} || = <u, v_D> + sqrt(m_out),

so <u, v_D> >= theta - sqrt(m_out), provided the right-hand side is positive. Cauchy-Schwarz on D gives

<u, v_D> <= (int_D u^2)^{1/2} (m_in)^{1/2}.

Therefore

int_D u^2 >= ( theta - sqrt(m_out) )^2 / m_in.

It remains to feed in an explicit lower bound for m_in and to compare the resulting quantity with the area fraction.

The transverse density is

e_n(y)^2 = (1/pi) ( 1 - cos( 2 n (y + pi/2) ) ).

For 0 <= h <= pi/2,

int_{|y|<h} e_n^2 dy = (2 h)/pi - (1/pi) int_{-h}^{h} cos( 2 n (y + pi/2) ) dy,

and the cosine integral is at most 1/n in absolute value. On the set |x| < rho one has h(x) = sqrt(rho^2 - x^2) < rho < pi/2, so the whole chord lies in the y-interval of the rectangle. Integrating against the normalized longitudinal density therefore yields

m_in >= int_{|x|<rho} chi(x)^2 (2/pi) sqrt(rho^2 - x^2) dx - 1/(pi n).

The integral is estimated from below by splitting [0, rho] into 80 equal slabs. On the slab [a, b], sqrt(rho^2 - x^2) >= sqrt(rho^2 - b^2). Each square root is replaced by a dyadic rational whose square does not exceed rho^2 - b^2. The resulting polynomial integrals of chi_raw(x)^2 = (pi^2/4 - x^2)^4 are monotone in pi^2, so they are lower-bounded by evaluating at a rational lower bound for pi^2. The normalization int chi_raw^2 = pi^9 / 630 puts pi^{10} in the denominator; that power is upper-bounded. The outcome is a rational number G_lo such that the geometric integral is at least G_lo, and hence

m_in >= G_lo - 1/(pi n) >= G_lo - 1/(pi_lo * 40)

for n >= 40, where pi_lo is the Machin lower bound used in the certificate. Call this lower bound m_*. The certificate finds m_* > 9/10 and

theta_* := (1 - K_hi^2 / 36)^{1/2} > (1 - m_*)^{1/2},

where K_hi^2 is an upper bound for K^2. Define

f(m) = ( theta - sqrt(1 - m) )^2 / m

for m in (1 - theta^2, 1). Substituting s = sqrt(1 - m) gives

f = (theta - s)^2 / (1 - s^2),

and the derivative in s has numerator 2 (theta - s) (theta s - 1). For 0 < s < theta < 1 one has theta s - 1 < 0, so f increases with m. Therefore the smallest value on m >= m_* occurs at m_*, and decreasing theta only decreases f. The certificate evaluates this worst-case value and compares it with an upper bound for

|D| / |S_1| = 4 rho^2 / ( pi (4 + pi) ),

obtained from a lower bound for the denominator. The difference is greater than 1/50. Since |S_t| >= |S_1|,

int_D u^2 >= |D| / |S_1| + 1/50 >= |D| / |S_t| + 1/50.

QED.

## 5. The conditional theorem

**Theorem 4.** Fix t in [1, 2]. Suppose the set of integers n >= 40 with C_t(n, 6) <= 1 is infinite. Then there is a sequence of L^2-normalized real Dirichlet eigenfunctions u_j on S_t, with eigenvalues tending to infinity, such that

int_D u_j^2 >= |D| / |S_t| + 1/50.

In particular the sequence does not equidistribute in physical space, and S_t is not quantum uniquely ergodic. The disk D = B(0, 31/20) and the excess 1/50 do not depend on t.

**Proof.** Apply Theorem 3 along that infinite set of n. The corresponding eigenvalues lie in [n^2 - 6, n^2 + 6], so they tend to infinity. QED.

The hypothesis is a statement about one fixed stadium. It is checkable in the following sense: a certified enclosure of the Dirichlet spectrum in any single window [n^2 - 6, n^2 + 6], n >= 40, either exhibits more than one eigenvalue and gives no information, or exhibits at most one and then Theorem 3 applies to that eigenfunction. The asymptotic hypothesis is the assertion that the second alternative occurs for infinitely many n.

The hypothesis is strong. The Weyl main term for the average size of C_t(n, 6) is |S_t| * 6 / (2 pi). At t = 1 this main term equals 3 pi + 3 pi^2 / 4, which is greater than 16. The hypothesis asks for liminf at most 1, not merely for a bound of the order of the main term. No argument in this note proves the hypothesis for any explicit t, and Section 6 records why the natural attempts fail.

## 6. Routes that do not remove the null set

These are obstructions, not additional theorems about S_t.

1. Hassell's proof averages the Hadamard derivative in the aspect ratio. On the set where the boundary flux stays positive, each eigenvalue crosses a window of fixed width in time O(1/n^2). Markov's inequality then bounds the measure of the crowded parameters. The same estimate does not bound the count at one prescribed t.

2. The length-Green function of a single transverse channel, at complex energy n^2 + i A, is holomorphic off the real axis in the length variable. Off the axis, at height about 1/p_m, its imaginary part is O(1/p_m). On the real axis the channel weight D_m = A int |solution|^2 can be as small as a constant multiple of A, so the pointwise bound Im G_m = O(1) per channel only recovers an O(n) count after summing channels. Harmonic-measure averaging restores an integral bound, at the price of an additive error sum_m 1/p_m^2 of size (log n)/n. That error is larger than the continuity scale 1/n^2 of the eigenvalue branches, so it does not yield a pointwise O(1) bound or a Hausdorff dimension strictly less than 1.

3. Dirichlet-Neumann bracketing across the two junctions compares S_t with a rectangle plus two half-disks. The Neumann rectangle has the eigenvalues q^2 for every positive integer q, about n of them up to energy n^2, while the Dirichlet rectangle does not. The difference of the counting functions up to energy n^2 is therefore of order n, and the comparison does not bound C_t(n, 6) by an absolute constant.

4. An o(1) quasimode supported in a strict closed subrectangle is ruled out by the Burq-Zworski observation recalled in Hassell's paper. The explicit quasimode of Theorem 1 has a fixed positive residual K and uses the whole vertical side. Shrinking its longitudinal support increases K like 1/b^2 and forces a wider window, which makes the count hypothesis stronger rather than weaker. Cutting off the transverse mode in y produces an error of order n from the derivative of e_n, which is useless.

5. The literature check through 2 January 2027 found no theorem that names one explicit aspect ratio. The almost-everywhere theorems remain the unconditional state of the subject. Details and the opened sources are in `log.md`.

## 7. What the certificate does

`verify_certificate.py` uses only integer and rational arithmetic. It checks the binomial integral, the identity K^2 = 504/pi^4, the Machin enclosure of pi, the inclusion of the closed disk in every S_t, the positivity of the spectral mass in the window of half-width 6, the comparison of the worst-case disk mass with |D|/|S_1|, and the inequality margin > 1/50. Three negative controls must fail: a window of half-width 2, which is narrower than the residual; a disk of radius 2, which is not inside the stadium; and the false identity that would replace 504 by 503. The script exits 0 on success and exits 2 under `python3 -O`.

## References

All of these were opened.

1. Andrew Hassell, with an appendix by Andrew Hassell and Luc Hillairet, Ergodic billiards that are not quantum unique ergodic, Annals of Mathematics 171 (2010), 605-618. https://arxiv.org/abs/0807.0666

2. Xianyi Han, Invariant measures with uniform projection on surfaces and billiards, arXiv:2611.18817, Section 1.2. The text states that Hassell's argument covers almost every aspect ratio and that the result for every stadium remains open. Theorem 1.6 produces some interior disk from an already non-equidistributing sequence, without locating the disk. The disk in Theorem 4 above is a different, conditional, and completely explicit statement. https://arxiv.org/abs/2611.18817

3. Heng Li and Xizhi Liu, Physical-space scarring in generic Bunimovich stadia, arXiv:2606.02426. Almost every t, not a fixed t. https://arxiv.org/abs/2606.02426

4. Zhenhao Li and Maciej Zworski, Bouncing-ball modes in ergodic billiards, arXiv:2609.36501. Almost every elliptical stretch, not a named circular stadium. https://arxiv.org/abs/2609.36501

5. S. Nonnenmacher, Quantum ergodicity and semiclassical measures: mathematical results, arXiv:2606.12098. Survey; restates the almost-everywhere theorem. https://arxiv.org/abs/2606.12098

6. Lior Mangoubi and Shira Weller Weiser, A note on the semiclassical measure at singular points of the boundary of the Bunimovich stadium, arXiv:2206.06624. Boundary regularity at the junction; still almost every aspect ratio. https://arxiv.org/abs/2206.06624

7. Physics Commons founding entry PC-006796, retrieved from https://openrsi.foundation/openrsi-physics/data/commons_founding.json on 2 January 2027. Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-6796

8. Submission instructions, https://openrsi.foundation/openrsi-physics/join.txt

The classical passage from a bounded spectral window to a positive overlap with a bouncing-ball quasimode is the argument of Heller-O'Connor and Zelditch, as written out by Hassell in the reference above (introduction and the estimate (2) there). Theorem 3 replaces the phase-space conclusion by an explicit physical disk and keeps the aspect ratio fixed, at the price of the window hypothesis.
