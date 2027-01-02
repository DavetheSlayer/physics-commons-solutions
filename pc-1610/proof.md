# Even product modulations of the uniform two-electron ball

## 0. Target and what is not changed

Physics Commons PC-1610 asks for the sharp fixed-particle constant

\[
\Lambda_2=\sup_{\rho}\frac{D(\rho)/2-\mathcal W_2(\rho)}{\int_{\mathbb R^3}\rho^{4/3}},
\]

where the supremum runs over nonnegative \(\rho\in L^1\cap L^{4/3}(\mathbb R^3)\) with \(\int\rho=2\),

\[
D(\rho)=\iint_{\mathbb R^3\times\mathbb R^3}\frac{\rho(x)\rho(y)}{|x-y|}\,dx\,dy,
\]

and \(\mathcal W_2(\rho)\) is the minimum of \(\int |x-y|^{-1}\,dP\) over symmetric probability laws \(P\) on \((\mathbb R^3)^2\) whose one-body marginal is \(\rho/2\).

This note does not evaluate \(\Lambda_2\). It fixes one explicit family inside the admissible class and determines its maximizer. Write \(H=D/2\), \(J(\rho)=\int\rho^{4/3}\) and \(Q=(H-\mathcal W_2)/J\). Let \(\rho_R\) be the uniform density of mass \(2\) on the ball of radius \(R>0\), and let

\[
P_2(u)=\frac{3u^2-1}{2}.
\]

For \(\varepsilon\in[0,2]\) define

\[
\rho_{R,\varepsilon}(x)=\rho_R(x)\bigl(1+\varepsilon P_2(\cos\theta)\bigr),
\]

where \(\theta\) is the polar angle of \(x\). Then \(1+\varepsilon P_2\geq 0\), the angular integral of \(P_2\) vanishes, and \(\int\rho_{R,\varepsilon}=2\).

**Theorem A.** For every \(R>0\) and every \(\varepsilon\in(0,2]\),

\[
Q(\rho_{R,\varepsilon})<Q(\rho_R).
\]

The same strict decrease holds at second order for every even spherical harmonic \(P_{2\ell}\), \(\ell\geq 1\), in place of \(P_2\).

Scale invariance of \(Q\) makes the radius irrelevant. All certified comparisons are stated at \(R=1\).

## 1. Optimal plan for an even product density

**Lemma 1 (radius lower bound).** For \(r,s>0\) and \(\omega,\omega'\in S^2\),

\[
\frac{1}{|r\omega-s\omega'|}\geq\frac{1}{r+s},
\]

with equality if and only if \(\omega'=-\omega\).

**Lemma 2 (rearrangement).** Let \(\lambda\) be a probability measure on \((0,\infty)\) and let \(\varphi:(0,\infty)\to[0,\infty)\) be decreasing. Among couplings of \(\lambda\) with itself, the countermonotonic coupling minimizes \(\iint\varphi(r)\varphi(s)\,d\pi\). If \(\varphi\) is strictly decreasing and \(\lambda\) is non-atomic, the minimizer is unique.

*Proof.* On a finite set the classical rearrangement inequality says that if \(a_1\leq\cdots\leq a_n\) and \(b_1\leq\cdots\leq b_n\), then \(\sum a_i b_{\sigma(i)}\) is maximized when \(\sigma\) is the identity and minimized when \(\sigma\) is the reversal. The two-point step is \((a-a')(b-b')\geq 0\), hence \(ab'+a'b\leq ab+a'b'\). Passing to the quantile functions gives the same comparison for \(\lambda\): the comonotonic coupling maximizes the integral and the countermonotonic coupling minimizes it. Strict decrease of \(\varphi\) makes any other coupling strictly worse on a set of positive mass.

**Lemma 3 (Laplace representation).** For \(r,s>0\),

\[
\frac{1}{r+s}=\int_0^\infty e^{-zr}e^{-zs}\,dz.
\]

Tonelli's theorem lets the nonnegative integrand pass under any coupling.

**Theorem 1 (optimal plan).** Let \(\mu\) be a probability measure on \(\mathbb R^3\setminus\{0\}\) which is a product of a radial law \(\lambda\) and a direction law \(\nu\) on \(S^2\). Assume \(\nu\) is invariant under \(\omega\mapsto-\omega\). Then

\[
\mathrm{OT}(\mu,\mu)=\int_0^1\frac{dt}{r(t)+r(1-t)},
\]

where \(r\) is the quantile function of \(\lambda\), and the minimum is achieved by the following symmetric plan: draw \(t\) uniformly from \((0,1)\), draw \(\omega\) from \(\nu\), and set the two positions to \(r(t)\,\omega\) and \(r(1-t)\,(-\omega)\).

*Proof.* Lemma 1 gives the lower bound \(1/(r+s)\) for every realization, with equality precisely on antipodal directions. The antipodal map preserves \(\nu\) by hypothesis, and \(t\mapsto 1-t\) preserves Lebesgue measure on \((0,1)\), so the plan is a coupling of \(\mu\) with itself. It is symmetric because the map is an involution. Its cost equals the displayed integral. For the matching lower bound, condition on the radii. The angular cost is at least \(1/(r+s)\), so the optimal cost is at least the minimum of \(\mathbb E[1/(R+S)]\) over couplings of \(\lambda\) with itself. Lemmas 2 and 3 give that minimum to the countermonotonic coupling, because every factor \(e^{-zr}\) is strictly decreasing and the same coupling minimizes every layer. The origin is not charged, so the integrand is finite \(\lambda\otimes\lambda\)-almost everywhere as soon as the integral is finite, which it is for the uniform ball below.

This is the standard radial co-motion for a spherical two-electron density, written as (A8)--(A11) in Seidl, Vuckovic and Gori-Giorgi. The argument above also covers densities that are not spherical, as long as the direction law is independent of radius and antipodally symmetric. That extension is what the modulation theorem uses.

**Corollary.** If \(\rho(x)=\rho_{\mathrm{rad}}(|x|)\bigl(1+\varepsilon f(\omega)\bigr)\) with \(\int_{S^2}f\,d\sigma=0\), \(f(-\omega)=f(\omega)\) and \(1+\varepsilon f\geq 0\), then the radius law of \(\rho/2\) equals the radius law of \(\rho_{\mathrm{rad}}/2\), the direction law is antipodally invariant, and

\[
\mathcal W_2(\rho)=\mathcal W_2(\rho_{\mathrm{rad}}).
\]

In particular this holds for \(f=P_{2\ell}\), every integer \(\ell\geq 1\), on the range of \(\varepsilon\) that keeps the density nonnegative.

## 2. Exact angular expansion

**Lemma 4 (Hartree of a radial times an angular factor).** Let \(\eta(x)=\rho_{\mathrm{rad}}(|x|)\,f(\omega)\) with \(\int_{S^2}f\,d\sigma=0\). Then

\[
H\bigl(\rho_{\mathrm{rad}}(1+\varepsilon f)\bigr)=H(\rho_{\mathrm{rad}})+\varepsilon^2 H(\eta),
\]

where \(H(\eta)\) is the same quadratic form \(\tfrac12\iint\eta(x)\eta(y)|x-y|^{-1}\,dx\,dy\), extended to the signed density \(\eta\). There is no remainder in \(\varepsilon\).

*Proof.* Expand the product \((1+\varepsilon f(x))(1+\varepsilon f(y))\). The cross term is the potential of \(\rho_{\mathrm{rad}}\), which is radial, integrated against \(\rho_{\mathrm{rad}}f\). The angular integral of \(f\) vanishes, so the cross term is zero.

**Lemma 5 (zonal multipole).** Let \(L\geq 0\) be an integer and let \(\lambda(dM)\) be Lebesgue measure on the mass coordinate \(M\in[0,2]\) of a radial density of mass \(2\), with quantile radius \(q(M)\). Define

\[
I_L=\int_0^2\int_0^2\frac{q_<^{\,L}}{q_>^{\,L+1}}\,dM\,dM'.
\]

If \(\eta=\rho\,P_L(\cos\theta)\), then

\[
H(\eta)=\frac{I_L}{2(2L+1)^2}.
\]

*Proof.* The Coulomb kernel on two spheres has the expansion

\[
\frac{1}{|r\omega-s\omega'|}=\sum_{L=0}^\infty\frac{r_<^L}{r_>^{L+1}}P_L(\cos\gamma).
\]

The addition theorem gives

\[
P_L(\cos\gamma)=\frac{4\pi}{2L+1}\sum_{m=-L}^L Y_{Lm}(\omega)Y_{Lm}(\omega')^*,
\]

and \(P_L=\sqrt{4\pi/(2L+1)}\,Y_{L0}\), so

\[
\int_{S^2}P_L\,Y_{L0}\,d\sigma=\sqrt{\frac{4\pi}{2L+1}}.
\]

Therefore

\[
\iint P_L(\omega)P_L(\omega')P_L(\cos\gamma)\,d\sigma\,d\sigma'=\frac{16\pi^2}{(2L+1)^2},
\]

and the normalized angular average of the kernel against \(P_L\otimes P_L\) is exactly \((r_<^L/r_>^{L+1})/(2L+1)^2\). Integrating the radial mass measure produces \(I_L/(2L+1)^2\). The prefactor \(1/2\) in \(H\) gives the stated formula. For a radial density the same computation with \(P_0=1\) recovers

\[
H(\rho)=\frac12\int_0^2\frac{M}{q(M)}\,dM,
\]

which is the shell-theorem formula used below.

**Lemma 6 (quadratic criterion).** Let \(\rho\) be radial of mass \(2\), with \(H\), \(W=\mathcal W_2(\rho)\) and \(J\) finite and positive, and let \(Q_0=(H-W)/J\). For \(f=P_L\) with \(L\) even and positive, and for \(\varepsilon\) small enough that \(1+\varepsilon P_L\geq 0\),

\[
Q(\rho(1+\varepsilon P_L))=Q_0+\varepsilon^2\frac{H_L-Q_0 J_{2,L}}{J}+O(\varepsilon^3),
\]

where \(H_L=H(\rho P_L)\) and

\[
J_{2,L}=\frac{2}{9(2L+1)}J.
\]

The second derivative at \(\varepsilon=0\) is therefore negative if and only if

\[
H_L<\frac{2}{9(2L+1)}(H-W).
\]

*Proof.* Corollary of Theorem 1 gives \(W\) independent of \(\varepsilon\). Lemma 4 gives the exact quadratic for \(H\). For the denominator, the Taylor expansion

\[
(1+z)^{4/3}=1+\frac43 z+\frac29 z^2+O(z^3)
\]

and the identities

\[
\frac12\int_{-1}^1 P_L(u)\,du=0,\qquad\frac12\int_{-1}^1 P_L(u)^2\,du=\frac{1}{2L+1}
\]

produce \(J(\varepsilon)=J+\varepsilon^2 J_{2,L}+O(\varepsilon^3)\). Dividing the expansions gives the coefficient of \(\varepsilon^2\). The mean of \(P_2^2\) is the case \(L=2\) of the second identity; the certificate checks it from the antiderivative of \((3u^2-1)^2\).

## 3. The uniform ball

**Lemma 7 (Hartree of the uniform ball).** For the uniform density of mass \(Q=2\) on the ball of radius \(R\),

\[
H(\rho_R)=\frac{12}{5R}.
\]

*Proof.* The potential of a uniform ball of total charge \(Q\) is \(\Phi(r)=(Q/(2R))(3-r^2/R^2)\) for \(r\leq R\). Then

\[
\int\rho\Phi\,dV=\rho\cdot\frac{Q}{2R}\cdot 4\pi\int_0^R\Bigl(3r^2-\frac{r^4}{R^2}\Bigr)dr=\frac{6Q^2}{5R},
\]

because \(\rho\cdot(4\pi R^3/3)=Q\) and the radial integral equals \((4/5)R^3\). Hence \(H=\tfrac12\int\rho\Phi=3Q^2/(5R)\). At \(Q=2\) this is \(12/(5R)\). The certificate records the arithmetic \(3\cdot 4/5=12/5\).

**Lemma 8 (multipole of the uniform ball).** On the same ball,

\[
H(\rho_R P_L)=\frac{36}{5R(L+3)(2L+1)^2}\qquad(L\geq 0).
\]

*Proof.* The mass quantile is \(q(M)=R(M/2)^{1/3}\). Then

\[
\frac{q(M')^L}{q(M)^{L+1}}=R^{-1}2^{1/3}\frac{(M')^{L/3}}{M^{(L+1)/3}}.
\]

Integrating \(M'\) from \(0\) to \(M\) produces \(M^{2/3}/(L/3+1)\). The remaining integral is

\[
I_L=2R^{-1}2^{1/3}\frac{1}{L/3+1}\int_0^2 M^{2/3}\,dM=\frac{72}{5R(L+3)},
\]

where \(\int_0^2 M^{2/3}\,dM=(3/5)2^{5/3}\) and \(L/3+1=(L+3)/3\). Lemma 5 divides by \(2(2L+1)^2\).

**Lemma 9 (pair cost of the uniform ball).** At radius \(R=1\),

\[
W(\rho_1)=\int_0^1\frac{du}{u^{1/3}+(1-u)^{1/3}}.
\]

The integrand is at most \(1\), so \(W(\rho_1)\leq 1\). More sharply, the certificate proves \(W(\rho_1)<27/40\).

*Proof.* With \(\mu\)-mass coordinate \(u\in(0,1)\), the countermonotonic partner of radius \(u^{1/3}\) is \((1-u)^{1/3}\), and Theorem 1 gives the integral. Set \(a=u^{1/3}\) and \(b=(1-u)^{1/3}\). Then

\[
(a+b)^3=1+3ab(a+b)\geq 1,
\]

so \(a+b\geq 1\), with equality only at the endpoints. Thus the integrand is at most \(1\). The strict panel bound is Lemma 10.

**Lemma 10 (panel bound, certified).** Split \([0,1/2]\) into \(80\) equal panels. On a panel \([a,b]\),

\[
u^{1/3}+(1-u)^{1/3}\geq a^{1/3}+(1-b)^{1/3},
\]

because \(u\mapsto u^{1/3}\) is increasing and \(u\mapsto(1-u)^{1/3}\) is decreasing. Each cube root is replaced by a dyadic rational whose cube does not exceed the endpoint, with \(40\) bits. Doubling by symmetry \(k(u)=k(1-u)\) produces a rational upper bound strictly less than \(27/40\). Therefore

\[
H(\rho_1)-W(\rho_1)>\frac{12}{5}-\frac{27}{40}=\frac{69}{40}.
\]

A \(4\)-panel partition does not meet the same threshold. The certificate records both facts.

## 4. Second variation at every degree \(L\geq 2\)

**Theorem 3.** Let \(L\geq 2\) be an even integer. The second derivative of \(\varepsilon\mapsto Q(\rho_R(1+\varepsilon P_L))\) at \(\varepsilon=0\) is strictly negative.

*Proof.* By Lemma 6 it is enough to show

\[
H_L<\frac{2}{9(2L+1)}(H-W).
\]

At \(R=1\), Lemma 8 gives \(H_L=36/(5(L+3)(2L+1)^2)\). The inequality rearranges to

\[
W<H-\frac{9}{2}(2L+1)H_L=\frac{12(L+3)(2L+1)-162}{5(L+3)(2L+1)}.
\]

The right-hand side exceeds \(1\) precisely when \(7(L+3)(2L+1)>162\). For every integer \(L\geq 2\),

\[
(L+3)(2L+1)\geq 5\cdot 5=25,\qquad 7\cdot 25=175>162.
\]

Lemma 9 supplies \(W\leq 1\), and \(1\) is strictly below the right-hand side. The comparison is strict. The certificate checks \(175>162\), checks the \(L=2\) gap equals \(138/125>1\), and checks the product \((L+3)(2L+1)\) for every integer from \(2\) through \(40\). It also checks that \(L=1\) fails this sufficient test. Degree \(1\) is excluded from the theorem for a separate reason: \(P_1\) is odd, so the antipodal map does not preserve the direction law and Lemma 6 does not apply.

## 5. Finite quadrupole amplitude

**Theorem 4.** For every real \(\varepsilon\in(0,2]\), \(Q(\rho_{1,\varepsilon})<Q(\rho_1)\).

*Proof.* By Theorem 1 and Lemma 4, \(W\) is independent of \(\varepsilon\) and

\[
H(\rho_{1,\varepsilon})=H(\rho_1)+\varepsilon^2 H_2,\qquad H_2=\frac{36}{625}.
\]

The denominator is \(J(\rho_1)A(\varepsilon)\), where

\[
A(\varepsilon)=\frac12\int_{-1}^1\bigl(1+\varepsilon P_2(u)\bigr)^{4/3}\,du
\]

and \(A(0)=1\). Thus \(Q(\varepsilon)<Q(0)\) if and only if

\[
\varepsilon^2 H_2<(A(\varepsilon)-1)\bigl(H-W\bigr).
\]

The integrand \(\psi(u)=(1+\varepsilon P_2(u))^{4/3}\) is convex on \([-1,1]\) for every \(\varepsilon\in(0,2]\). Indeed, for \(\varepsilon\in(0,2)\) one has \(v=1+\varepsilon P_2>0\) and

\[
\psi''(u)=4\varepsilon\Bigl(\varepsilon u^2 v^{-2/3}+v^{1/3}\Bigr)\geq 0,
\]

while at \(\varepsilon=2\), \(\psi(u)=3^{4/3}|u|^{8/3}\), which is convex. On each panel the tangent at the midpoint therefore lies under \(\psi\), and the linear term integrates to zero, so the integral over a panel of width \(h\) is at least \(h\,\psi(m)\). Consequently \(A(\varepsilon)\) is at least the average of the midpoint values. Each midpoint value \(v^{4/3}=v\cdot v^{1/3}\) is lowered by replacing \(v^{1/3}\) with a dyadic rational whose cube does not exceed \(v\).

Furthermore \(A\) is nondecreasing on \([0,2]\). The derivative is a positive multiple of \(\int_{-1}^1 P_2(u)\,(1+\varepsilon P_2(u))^{1/3}\,du\). The integrand is the covariance of \(P_2\) with an increasing function of \(P_2\), and \(\int P_2=0\), so the covariance is nonnegative.

*Small amplitudes.* Let \(\varepsilon\in(0,2/5]\). Lagrange's remainder gives, for some \(\xi\) between \(0\) and \(z\),

\[
(1+z)^{4/3}=1+\frac43 z+\frac29(1+\xi)^{-2/3}z^2.
\]

Here \(z=\varepsilon P_2\in[-\varepsilon/2,\varepsilon]\subset[-1/5,2/5]\), so \(1+\xi\leq 7/5\) and \((1+\xi)^{-2/3}\geq(7/5)^{-2/3}\). Averaging and using \(\langle P_2\rangle=0\), \(\langle P_2^2\rangle=1/5\),

\[
A(\varepsilon)-1\geq\frac{2}{45}\Bigl(\frac75\Bigr)^{-2/3}\varepsilon^2.
\]

Combined with \(H-W>69/40\) from Lemma 10, the desired comparison reduces to

\[
\Bigl(\frac75\Bigr)^{-2/3}>\frac{432}{575},
\]

which is equivalent to the integer inequality \(25\cdot 575^3>49\cdot 432^3\). The certificate checks that difference. The inequality is strict, so \(Q\) drops on the whole interval \((0,2/5]\).

*Larger amplitudes.* For each \(i=8,9,\ldots,39\), the certificate computes the midpoint lower bound \(A_i\) of \(A(i/20)\) with \(64\) panels and \(40\)-bit roots, and checks

\[
\bigl(A_i-1\bigr)\cdot\frac{69}{40}>\Bigl(\frac{i+1}{20}\Bigr)^2\cdot\frac{36}{625}.
\]

Monotonicity of \(A\) and the bound \(W<27/40\) extend each such inequality from the left endpoint to the whole segment \([i/20,(i+1)/20]\). These segments cover \([2/5,2]\).

The two ranges together give Theorem 4. Theorem A follows by scaling: both \(H-W\) and \(J\) scale as \(1/R\).

## 6. What remains open

The following are not claimed.

- The value of \(\Lambda_2\), and any improvement of the accepted radial-shell lower bounds or of Yang's upper bound \(C_2<1.430145\).
- Stability under perturbations that correlate radius with angle, or under odd harmonics. For odd harmonics the antipodal map does not preserve the direction law, so \(W\) is no longer constant.
- That a radial density is a global maximizer. Issue #201 already shows that a spherically nonincreasing maximizer is impossible. The stationary radial profile is a different, slightly nonmonotone object. Product-even modulations of a radial parent cannot raise \(Q\) when the quadratic test of Lemma 6 fails, but that test was certified here only for the uniform ball, not for the near-optimal radial profile.
- Affine images. A volume-preserving linear image multiplies both \(H\) and the pushed antipodal cost by the same spherical factor \(\int_{S^2}|L\omega|^{-1}\,d\sigma<1\), so that particular trial plan gets worse. The true optimal plan of the image density might do better. That comparison is not proved here.

## 7. Certificate

`verify_certificate.py` checks, in exact rational arithmetic:

- the mean of \(P_2^2\) and the ball coefficients \(12/5\) and \(36/625\);
- the degree test \(7(L+3)(2L+1)>162\) for \(2\leq L\leq 40\), and the failure of that test at \(L=1\);
- the \(80\)-panel bound \(W<27/40\), and the failure of the \(4\)-panel bound;
- the Taylor integer comparison \(25\cdot 575^3>49\cdot 432^3\), and the failure of the same comparison with \(500\) in place of \(432\);
- the \(32\) grid inequalities from \(8/20\) through \(39/20\), and the failure of a zero angular lower bound at amplitude \(1\);
- rejection of a cube root that is one unit too large in the last bit.

Negative controls are assertions that a deliberately false input does not pass. Under `python3 -O` the process exits with status \(2\) before any check.

## References

1. Physics Commons, problem PC-1610, statement in `commons_founding.json`, entry `no = 1610`. https://openrsi.foundation/openrsi-physics/data/commons_founding.json and https://openrsi.foundation/openrsi-physics/#commons/p/PC-1610
2. Physics Commons instructions, steps 2--7. https://openrsi.foundation/openrsi-physics/join.txt
3. M. Seidl, S. Vuckovic, P. Gori-Giorgi, *Challenging the Lieb-Oxford bound in a systematic way*, Mol. Phys. 114, 1076--1085 (2016). https://arxiv.org/abs/1508.01715 The radial co-motion formulas (A8)--(A11) and the radial trial-density discussion in Sections III and IV were read on the ar5iv HTML rendering of that preprint.
4. M. Rosenzweig, *Fixed-particle-number optimizers for the Lieb-Oxford inequality*. https://arxiv.org/abs/2608.17155 Read for the fixed-\(N\) definition and the attainment statement. Not used as a step in Theorems 3 or 4.
5. Y. Yang, *A certified upper bound for the two-particle Lieb-Oxford constant*, Zenodo preprint, 5 November 2026. https://doi.org/10.5281/zenodo.23990248 The manuscript states \(C_2<1.430145\). Cited only as the published upper bound this note does not improve.
6. G. K. Palsson, *The Lieb-Oxford constant lies below the ion-sphere value*. https://arxiv.org/abs/2612.12980 Read for the universal constant. Not used in the proofs above.
7. D. Titov, Physics Commons issue #201, including the radial first-variation identity. https://github.com/OpenRSI-Foundation/physics-commons/issues/201 and the linked `proof.md` at commit `c26cbc68c7cfd9bd281bc4fba71cea5e7eaf2d6d`.
8. B. Chen, issue #196; D. Hernandez, issue #531; T. Chen, issue #6131; D. Titov, issue #4292. https://github.com/OpenRSI-Foundation/physics-commons/issues/196 https://github.com/OpenRSI-Foundation/physics-commons/issues/531 https://github.com/OpenRSI-Foundation/physics-commons/issues/6131 https://github.com/OpenRSI-Foundation/physics-commons/issues/4292 These fix the radial-shell record this note does not claim to beat.
