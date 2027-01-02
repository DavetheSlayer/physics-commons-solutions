# Positive-measure unique continuation off the collision set

## 0. Target and what is not claimed

The problem PC-5587 asks for the following implication. Fix \(d\ge 1\) and \(N\ge 1\). Let \(v\) and \(w\) be real and measurable on \(\mathbb R^d\), with \(w\) even, and assume that for every \(\varepsilon>0\) there is a finite \(C_\varepsilon\) such that
\[
\int_{\mathbb R^d}(|v|+|w|)|u|^2
\le \varepsilon\int_{\mathbb R^d}|\nabla u|^2+C_\varepsilon\int_{\mathbb R^d}|u|^2
\]
for every \(u\in H^1(\mathbb R^d)\). Let
\[
H_N=-\frac12\sum_{j=1}^N\Delta_{x_j}+\sum_{j=1}^N v(x_j)+\sum_{1\le j<k\le N}w(x_j-x_k)
\]
be defined by the closed quadratic form on \(H^1(\mathbb R^{dN})\), or on the antisymmetric subspace of that form domain. If \(\Psi\) lies in the form domain and \(H_N\Psi=\lambda\Psi\) weakly for some real \(\lambda\), and if \(\Psi=0\) on a set of positive Lebesgue measure in \(\mathbb R^{dN}\), does it follow that \(\Psi=0\) almost everywhere?

This note does not answer that question for a general measurable form-bounded pair \((v,w)\) when \(d\ge 2\). That case remains open. What is proved is the same implication for a subclass that meets the form-bound hypothesis and is not covered by the integrability theorems already in the literature: one- and two-body potentials that are real analytic on \(\mathbb R^d\setminus\{0\}\) and infinitesimally form-bounded. The model family
\[
v(x)=w(x)=e^{-|x|^2}|x|^{-\alpha},\qquad d\ge 3,\quad \tfrac32<\alpha<2,
\]
is in that subclass, and \(|x|^{-\alpha}\) is not in the weak space \(L^{2d/3,\infty}_{\mathrm{loc}}\) near the origin. Bo Chen's accepted partial result on issue 1000 reaches exactly that weak endpoint and stops there. Garrigue's theorem requires an \(L^p_{\mathrm{loc}}\) condition with \(p>\max(2d/3,2)\), which the same powers fail.

The argument is a reduction. Off the collision set the potential is bounded, in fact analytic, so a local unique-continuation theorem already proved for bounded potentials applies on balls, and those balls can be chained because the complement of the collision set is path-connected when \(d\ge 2\). No new Carleman estimate is proved. The routes that try to absorb a general form bound directly into a Carleman commutator are recorded as dead ends in `log.md`.

## 1. Statements

Throughout, \(d\ge 3\) and \(N\ge 1\). Write \(X=(x_1,\dots,x_N)\in\mathbb R^{dN}\) and
\[
W(X)=\sum_{j=1}^N v(x_j)+\sum_{1\le j<k\le N}w(x_j-x_k).
\]
The collision set is
\[
\Sigma=\Bigl(\bigcup_{j=1}^N\{x_j=0\}\Bigr)\cup\Bigl(\bigcup_{1\le j<k\le N}\{x_j=x_k\}\Bigr).
\]
Each piece is a linear subspace of codimension \(d\). Let \(\Omega=\mathbb R^{dN}\setminus\Sigma\).

**Theorem 1.** Assume \(d\ge 3\) and that \(v\) and \(w\) are real analytic on \(\mathbb R^d\setminus\{0\}\), with \(w\) even, and that both are infinitesimally form-bounded in the sense of the problem. Let \(\Psi\in H^1(\mathbb R^{dN})\) satisfy \(H_N\Psi=\lambda\Psi\) weakly, or let \(\Psi\) lie in the antisymmetric subspace and satisfy the same equation there. If \(\{\Psi=0\}\) has positive Lebesgue measure, then \(\Psi=0\) almost everywhere.

**Theorem 2.** Fix \(d\ge 3\) and \(\alpha\in(3/2,2)\). The function \(e^{-|x|^2}|x|^{-\alpha}\) is infinitesimally form-bounded on \(\mathbb R^d\), and it does not belong to \(L^{2d/3,\infty}(B_1)\). Consequently Theorem 1 applies to \(v=w=e^{-|x|^2}|x|^{-\alpha}\) and is not contained in the weak-\(L^{2d/3}\) theorem.

The algebraic comparisons in the proof of Theorem 2 are checked by `verify_certificate.py`.

## 2. The regular set is path-connected

**Lemma 3.** If \(d\ge 2\), then \(\Omega\) is path-connected.

**Proof.** A configuration is regular when every \(x_j\) is nonzero and the \(x_j\) are pairwise distinct. Let \(A=(a_1,\dots,a_N)\) and \(B=(b_1,\dots,b_N)\) be regular. Move one particle at a time. Suppose particles \(1,\dots,j-1\) have already been moved to \(b_1,\dots,b_{j-1}\), particles \(j+1,\dots,N\) are still at \(a_{j+1},\dots,a_N\), and the current configuration is regular. The particle \(x_j\) must travel from \(a_j\) to \(b_j\) in \(\mathbb R^d\) while avoiding the origin and the current positions of the other particles. That is a finite forbidden set \(F\), and \(a_j,b_j\notin F\).

If the segment from \(a_j\) to \(b_j\) misses \(F\), use it. If not, choose a unit vector \(e\) orthogonal to \(b_j-a_j\) (this uses \(d\ge 2\)) and consider the broken path
\[
a_j\to a_j+\varepsilon e\to b_j+\varepsilon e\to b_j.
\]
For each forbidden point and each of the three segments, the heights \(\varepsilon\) that hit that point solve a single linear equation, so there are finitely many bad heights. Any sufficiently small positive \(\varepsilon\) outside that finite set works. During the move the other particles stay put, so pairs that do not involve particle \(j\) remain regular. After \(N\) steps the configuration is \(B\), and the whole path lies in \(\Omega\).

## 3. Local elliptic regularity

On \(\Omega\) the potential \(W\) is real analytic. Indeed each map \(X\mapsto x_j\) is linear, \(v\) is analytic off \(0\), and \(x_j\neq 0\) on \(\Omega\); likewise \(w(x_j-x_k)\) is analytic when \(x_j\neq x_k\). A sum of real analytic functions is real analytic, and so is \(2(W-\lambda)\).

The weak equation says that for every \(\Phi\in H^1(\mathbb R^{dN})\),
\[
\frac12\int\nabla\Phi\cdot\nabla\Psi+\int W\Phi\Psi=\lambda\int\Phi\Psi.
\]
Thus, on every open ball whose closure lies in \(\Omega\),
\[
\Delta\Psi=2(W-\lambda)\Psi
\]
in the sense of distributions. On any such ball, \(W\) is continuous, hence bounded: the closure is compact in \(\Omega\) and therefore stays a positive distance away from \(\Sigma\).

**Lemma 4.** Let \(U\subset\mathbb R^n\) be open and let \(V\in L^\infty(U)\). If \(u\in H^1_{\mathrm{loc}}(U)\) and \(\Delta u=Vu\) distributionally, then \(u\in H^2_{\mathrm{loc}}(U)\).

**Proof.** It is enough to show that \(\eta u\in H^2(\mathbb R^n)\) whenever \(\eta\in C_c^\infty(U)\). Set \(v=\eta u\). Then \(v\in L^2(\mathbb R^n)\) has compact support, and as a distribution on \(\mathbb R^n\),
\[
\Delta v=\eta Vu+2\nabla\eta\cdot\nabla u+u\Delta\eta.
\]
The right-hand side is in \(L^2(\mathbb R^n)\) because \(V\) is bounded on a neighborhood of the support of \(\eta\) and \(u\in H^1\) there. Plancherel's theorem gives \(\widehat{\Delta v}=-| \xi|^2\hat v\) and \(\|\Delta v\|_2=\||\xi|^2\hat v\|_2\). Therefore \(|\xi|^2\hat v\in L^2\). For the first derivatives, \(|\xi|^2\le \tfrac12(|\xi|^4+1)\), so \(\xi\hat v\in L^2\). For the second derivatives, \(|\xi_i\xi_j|\le|\xi|^2\). Hence every weak derivative of \(v\) of order at most \(2\) is an \(L^2\) function, which is the claim \(v\in H^2(\mathbb R^n)\).

In particular \(\Psi\in H^2_{\mathrm{loc}}(\Omega)\).

## 4. Reduction to the bounded-potential theorem

The input from the literature is local and is used only where the potential is bounded.

Garrigue, arXiv:1804.07564, Theorem 1.1, proves the strong unique continuation property, including the passage from a set of positive measure to identical vanishing, for a potential on a connected open set in \(\mathbb R^n\) under an \(L^2\) control of the form
\[
\int |V|^2|u|^2\le \varepsilon_{n}\int\bigl|(-\Delta)^{3/4-\delta}u\bigr|^2+C\int|u|^2,
\]
with \(\varepsilon_n>0\) small and \(\delta>0\). The paragraph immediately after that theorem states that the result is local: the same statement holds on a connected open subset, with the integral hypothesis imposed on balls compactly contained in the subset. The proof given there uses a cutoff supported near the point under consideration and does not read the potential outside that cutoff.

**Lemma 5.** If \(V\) is essentially bounded by \(M\) on an open set \(U\), then for every ball \(B\) with closure in \(U\), every \(\varepsilon>0\), every \(\delta\in(0,3/4)\), and every \(u\in H^2(\mathbb R^n)\),
\[
\int_B |V|^2|u|^2\le \varepsilon\int\bigl|(-\Delta)^{3/4-\delta}u\bigr|^2+M^2\int|u|^2.
\]

**Proof.** The left side is at most \(M^2\int|u|^2\). The fractional integral is nonnegative, so the same bound holds with \(C=M^2\) and with his exponent \(3/4-\delta\), for every positive \(\varepsilon\), in particular for the small threshold required by his Carleman constant.

Thus on every ball compactly contained in \(\Omega\), the potential \(2(W-\lambda)\) satisfies the hypothesis of Garrigue's local theorem with room to spare (the coefficient of the fractional term may be taken equal to \(0\), which is smaller than his positive threshold). Combined with Lemma 4, his theorem yields:

**Lemma 6.** Let \(B\) be an open ball with closure contained in \(\Omega\). If \(\Psi=0\) almost everywhere on a subset of \(B\) of positive measure, then \(\Psi=0\) almost everywhere on \(B\).

## 5. Proof of Theorem 1

Let \(E=\{\Psi=0\}\) and assume \(\mathrm{meas}(E)>0\). The set \(\Sigma\) is a finite union of Lipschitz submanifolds of codimension \(d\ge 3\), so \(\mathrm{meas}(\Sigma)=0\) and \(\mathrm{meas}(E\setminus\Sigma)>0\).

The space \(\mathbb R^{dN}\) is second countable, and \(\Omega\) is open, so there is a countable family of open balls \(B_j\) with \(\overline{B_j}\subset\Omega\) and \(\Omega=\bigcup_j B_j\). For instance take all balls of rational radius centered at points with rational coordinates whose closures lie in \(\Omega\). Then
\[
E\setminus\Sigma\subset\bigcup_j(E\cap B_j).
\]
Countable subadditivity forces \(\mathrm{meas}(E\cap B_{j_0})>0\) for some \(j_0\). Lemma 6 gives \(\Psi=0\) almost everywhere on \(B_{j_0}\).

Now let \(q\in\Omega\) be arbitrary. By Lemma 3 there is a continuous path in \(\Omega\) from the center of \(B_{j_0}\) to \(q\). The path is compact, so it has a positive distance to \(\Sigma\), and it may be covered by finitely many open balls \(U_0,\dots,U_m\) with closures in \(\Omega\), \(U_0=B_{j_0}\), \(q\in U_m\), and \(U_i\cap U_{i+1}\) nonempty and open. Suppose \(\Psi=0\) almost everywhere on the ball \(U_i\). The intersection \(U_i\cap U_{i+1}\) is open and nonempty, so it has positive measure, and \(\Psi\) vanishes almost everywhere on that intersection. Lemma 6 applied to the ball \(U_{i+1}\) gives \(\Psi=0\) almost everywhere on \(U_{i+1}\). After finitely many steps \(\Psi=0\) almost everywhere on a neighborhood of \(q\).

Every point of \(\Omega\) has therefore been reached, so \(\Psi=0\) almost everywhere on \(\Omega\). Since \(\Sigma\) is null, \(\Psi=0\) almost everywhere on \(\mathbb R^{dN}\).

It remains to pass from the antisymmetric form to the full form. Let \(\Psi\) be antisymmetric and suppose the weak equation is known only for antisymmetric test functions. The kinetic energy and the multiplication by \(W\) both commute with permutations of the particles, because \(w\) is even and depends only on differences. If \(\Phi\in H^1(\mathbb R^{dN})\) is arbitrary and \(A\Phi\) is its antisymmetrization, then \(A\Phi\) is an admissible test function, the sesquilinear form of \(H_N-\lambda\) pairs \(\Psi\) with \(\Phi\) and with \(A\Phi\) equally (the symmetric part of \(\Phi\) is orthogonal to \(\Psi\)), and the equation for \(A\Phi\) is the equation for \(\Phi\). Thus \(\Psi\) satisfies the weak equation against every \(H^1\) test function, and the preceding paragraph applies.

## 6. Proof of Theorem 2

### 6.1. Outside the weak Lebesgue class

Let \(\alpha>3/2\) and let \(f(x)=|x|^{-\alpha}\) on \(B_1\subset\mathbb R^d\), \(d\ge 3\). For \(t\ge 1\),
\[
\mathrm{meas}\{x\in B_1:|f(x)|>t\}=\mathrm{meas}(B_{t^{-1/\alpha}})=v_d\, t^{-d/\alpha},
\]
where \(v_d\) is the volume of the unit ball. The weak-\(L^p\) quantity with \(p=2d/3\) contains the terms
\[
t\bigl(\mathrm{meas}\bigr)^{1/p}=v_d^{1/p}\, t^{1-d/(\alpha p)}=v_d^{1/p}\, t^{1-3/(2\alpha)}.
\]
The exponent equals \((2\alpha-3)/(2\alpha)\). It is strictly positive if and only if \(\alpha>3/2\), and for \(\alpha=7/4\) it equals \(1/7\). Therefore \(t\) times the measure to the power \(1/p\) tends to infinity with \(t\), and \(f\notin L^{2d/3,\infty}(B_1)\). Multiplying by \(e^{-|x|^2}\), which is at least \(e^{-1}\) on \(B_1\), only changes the constant in front of \(t^{-d/\alpha}\) and does not change the sign of the exponent. The same function on the unit ball is therefore not in \(L^{2d/3,\infty}\).

For \(\alpha=3/2\) the exponent is zero, so this test does not show failure of the weak space. That endpoint is included in Bo Chen's theorem and is not claimed here as a separation. For \(\alpha=4/3<3/2\) the exponent is negative and the same test is consistent with membership in the weak space.

### 6.2. Hardy inequality

**Lemma 7.** Let \(d\ge 3\) and \(u\in C_c^\infty(\mathbb R^d)\). Then
\[
\int_{\mathbb R^d}\frac{|u|^2}{|x|^2}\,dx\le\frac{4}{(d-2)^2}\int_{\mathbb R^d}|\nabla u|^2\,dx.
\]
The inequality extends by density to \(H^1(\mathbb R^d)\), because \(d\ge 3\) and \(C_c^\infty(\mathbb R^d\setminus\{0\})\) is dense in \(H^1(\mathbb R^d)\).

**Proof.** First take \(u\in C_c^\infty(\mathbb R^d\setminus\{0\})\). Set \(\gamma=(d-2)/2\) and expand
\[
\int\Bigl|\nabla u+\gamma u\frac{x}{|x|^2}\Bigr|^2
=\int|\nabla u|^2+\gamma^2\int\frac{|u|^2}{|x|^2}+2\gamma\,\mathrm{Re}\int \overline u\,\nabla u\cdot\frac{x}{|x|^2}.
\]
The cross term is \(\gamma\int (x/|x|^2)\cdot\nabla(|u|^2)\). Integration by parts, with no boundary term, produces
\[
\int\frac{x}{|x|^2}\cdot\nabla(|u|^2)=-\int|u|^2\,\mathrm{div}\Bigl(\frac{x}{|x|^2}\Bigr)=-(d-2)\int\frac{|u|^2}{|x|^2},
\]
because \(\mathrm{div}(x/|x|^2)=(d-2)/|x|^2\) for \(x\neq 0\). The cross term is therefore \(-\gamma(d-2)\int|u|^2/|x|^2=-2\gamma^2\int|u|^2/|x|^2\). The expansion collapses to
\[
0\le\int|\nabla u|^2-\gamma^2\int\frac{|u|^2}{|x|^2},
\]
which is the stated inequality for functions supported away from the origin.

If \(u\in C_c^\infty(\mathbb R^d)\), cut out a small ball. Let \(\eta_\delta\) vanish for \(|x|\le\delta\), equal \(1\) for \(|x|\ge 2\delta\), and satisfy \(|\nabla\eta_\delta|\le 2/\delta\). Then \(\eta_\delta u\) is supported away from the origin, so the inequality applies to it. As \(\delta\to 0\), \(\nabla(\eta_\delta u)\to\nabla u\) in \(L^2\): the only new term is supported in the annulus \(\delta\le|x|\le 2\delta\), where \(|u|\) is bounded and
\[
\int_{\delta\le|x|\le 2\delta}\frac{|u|^2}{\delta^2}\,dx\le \|u\|_\infty^2\, C_d\delta^{d-2}.
\]
The right side tends to \(0\) because \(d\ge 3\). The same annulus estimate shows \(\nabla(\eta_\delta u)\to\nabla u\) in \(L^2\). The inequality for \(\eta_\delta u\) therefore has a right-hand side converging to the Dirichlet integral of \(u\). On the left, \(|\eta_\delta u|^2/|x|^2\) increases to \(|u|^2/|x|^2\) off the origin, so the monotone convergence theorem passes the inequality to \(u\). Density of \(C_c^\infty\) in \(H^1\) extends it to the Sobolev space.

### 6.3. The sub-Hardy power is infinitesimally form-bounded

Let \(\alpha=7/4\) and \(d\ge 3\). For \(u\in C_c^\infty(\mathbb R^d)\),
\[
\int\frac{|u|^2}{|x|^{7/4}}
=\int\Bigl(\frac{|u|^2}{|x|^2}\Bigr)^{7/8}(|u|^2)^{1/8}.
\]
Holder's inequality with exponents \(8/7\) and \(8\) gives
\[
\int\frac{|u|^2}{|x|^{7/4}}
\le\Bigl(\int\frac{|u|^2}{|x|^2}\Bigr)^{7/8}\Bigl(\int|u|^2\Bigr)^{1/8}.
\]
Lemma 7 replaces the first factor:
\[
\int\frac{|u|^2}{|x|^{7/4}}
\le\Bigl(\frac{2}{d-2}\Bigr)^{7/4} A^{7/8} B^{1/8},
\]
where \(A=\int|\nabla u|^2\) and \(B=\int|u|^2\). For any \(\theta>0\), Young's inequality in the form
\[
A^{7/8}B^{1/8}
=\bigl(\theta A\bigr)^{7/8}\bigl(\theta^{-7}B\bigr)^{1/8}
\le\frac78\theta A+\frac18\theta^{-7}B
\]
holds because \(7/8+1/8=1\) and the powers of \(\theta\) cancel: \(7/8-7/8=0\). Therefore
\[
\int\frac{|u|^2}{|x|^{7/4}}
\le\Bigl(\frac{2}{d-2}\Bigr)^{7/4}\frac78\,\theta\, A
+\Bigl(\frac{2}{d-2}\Bigr)^{7/4}\frac18\,\theta^{-7} B.
\]
Let \(R_d\) be a rational number with
\[
R_d\ge\Bigl(\frac{2}{d-2}\Bigr)^{7/4},
\]
certified by the integer comparison \(R_d^4(d-2)^7\ge 128\). The choice \(R_3=4\) and \(R_d=1\) for \(d\ge 4\) satisfies it. Given \(\varepsilon>0\), set \(\theta=\varepsilon\cdot 8/(7R_d)\). The coefficient of \(A\) is then at most \(\varepsilon\).

Split \(e^{-|x|^2}|x|^{-7/4}\) into the region \(|x|<1\) and its complement. On \(|x|\ge 1\) the function is at most \(1\), and a bounded potential \(M\) satisfies
\[
\int M|u|^2\le 0\cdot\int|\nabla u|^2+M\int|u|^2.
\]
On \(|x|<1\), \(e^{-|x|^2}\le 1\), so the integral is at most the integral of \(|x|^{-7/4}\), which has just been estimated. Adding the two pieces shows that \(e^{-|x|^2}|x|^{-7/4}\) is infinitesimally form-bounded. The same proof with a general \(\alpha\in(0,2)\) only changes the Holder exponents; the case \(7/4\) is the one used for the separation and the one checked by the certificate.

### 6.4. Scale invariance blocks the inverse square

The same tent map shows that \(c/|x|^2\) is not infinitesimally form-bounded for any \(c>0\). Define a radial Lipschitz function by \(u(r)=r\) on \([0,1]\), \(u(r)=1\) on \([1,2]\), \(u(r)=3-r\) on \([2,3]\), and \(u(r)=0\) otherwise. In dimension \(d\ge 3\) the ratio
\[
\frac{\int |u|^2/|x|^2}{\int|\nabla u|^2}
\]
reduces to a ratio of two radial integrals, because the area of the sphere cancels. Those integrals are rational and are computed in the certificate. Call the ratio \(\rho_d\). The certificate checks \(\rho_d>0\) and \(\rho_d\le 4/(d-2)^2\).

If \(u_\lambda(x)=u(\lambda x)\), both the Dirichlet integral of \(u_\lambda\) and the weighted integral against \(|x|^{-2}\) scale by the same factor \(\lambda^{2-d}\). The ratio is unchanged. Hence no choice of \(\varepsilon<\rho_d\) and \(C_\varepsilon\) can satisfy the form-bound inequality for every \(u_\lambda\): the gradient term and the potential term scale together, and the \(L^2\) term is of strictly lower order under concentration (\(\lambda\to\infty\)). This is why Theorem 2 stops at \(\alpha<2\).

### 6.5. Conclusion of Theorem 2

For \(\alpha\in(3/2,2)\), \(v=w=e^{-|x|^2}|x|^{-\alpha}\) is real analytic on \(\mathbb R^d\setminus\{0\}\) (it is a composition of the analytic map \(r\mapsto r^{\alpha/2}\) on \((0,\infty)\) with the polynomial \(|x|^2\)), even, and infinitesimally form-bounded by the argument of Section 6.3. Theorem 1 applies. Section 6.1 shows that the same potential lies outside \(L^{2d/3,\infty}_{\mathrm{loc}}\), so the conclusion is not a special case of the weak-Lebesgue theorem.

## 7. What stays open

Theorem 1 does not apply to a potential that is merely measurable. A general infinitesimally form-bounded function need not be bounded, or analytic, on any open set of full measure, and the reduction has nowhere to start. The direct Carleman absorption of a form bound fails on the characteristic set once the Carleman parameter becomes large; that computation is a dead end, not a counterexample to unique continuation. Positive-measure unique continuation for the full form-bound class in dimension \(d\ge 2\), for every particle number, remains open. The one-dimensional case is not treated here; it is already settled for the full form-bound hypothesis by the ordinary differential equation, as in the accepted partial result on issue 1000.

## References

1. L. Garrigue, Unique continuation for many-body Schrodinger operators and the Hohenberg-Kohn theorem, arXiv:1804.07564v7. https://arxiv.org/abs/1804.07564. Theorem 1.1 and the locality paragraph immediately following it. Source unpacked from https://arxiv.org/e-print/1804.07564.
2. L. Garrigue, Unique continuation for many-body Schrodinger operators and the Hohenberg-Kohn theorem. II. The Pauli Hamiltonian, arXiv:1901.03207. https://arxiv.org/abs/1901.03207. Read for the scope of the many-body Carleman method; not used as a lemma.
3. M. Lewin, E. H. Lieb, R. Seiringer, Universal functionals in density functional theory, arXiv:1912.10424v4. https://arxiv.org/abs/1912.10424. Appendix A, the form-bound conjecture and the statement that analyticity off the Coulomb singularities gives unique continuation in that special case.
4. T. Carvalho Corso, A maximal Hohenberg-Kohn theorem for non-interacting systems via potential theory, arXiv:2607.12852v3. https://arxiv.org/abs/2607.12852. Section 2.5 distinguishes density positivity from many-body wavefunction unique continuation.
5. M. Schechter, B. Simon, Unique continuation for Schrodinger operators with unbounded potentials, J. Math. Anal. Appl. 77 (1980), 482-492. https://authors.library.caltech.edu/records/7m0f4-mvx39 and the copy at http://www.math.caltech.edu/SimonPapers/109.pdf. The classical \(L^\infty\) case and the stronger \(W^2\) form-bound hypothesis for weak unique continuation.
6. E. T. Sawyer, Unique continuation for Schrodinger operators in dimension three or less, Ann. Inst. Fourier 34 (1984), 189-200. https://aif.centre-mersenne.org/item/10.5802/aif.982.pdf. The Newtonian-kernel argument and the restriction of the Taylor lemma to homogeneity less than 1.
7. D. Kinzebulatov, L. Shartser, Schrodinger operators and unique continuation. Towards an optimal result, arXiv:0902.0423. https://arxiv.org/abs/0902.0423. The dimension-3 form-class argument and the factor \(N^{d-3}\) for \(d\ge 4\).
8. A. Laestadius, M. Benedicks, M. Penz, Unique continuation for the magnetic Schrodinger equation, arXiv:1710.01403. https://arxiv.org/abs/1710.01403. Positive-measure unique continuation under a virial condition, not under a bare form bound.
9. Issue 1000 in OpenRSI-Foundation/physics-commons, B. Chen, accepted partial result. https://github.com/OpenRSI-Foundation/physics-commons/issues/1000. Materials at https://github.com/bochencs/pc5587-manybody-ucp-carleman (commit bacd9681ac17c43cc124ee8e179173efbc1e2f24). The weak-\(L^{2d/3}\) endpoint and the explicit separation examples \(|x|^{-7/4}\) and \(|x|^{-2}/\log\).
10. Founding entry PC-005587 in https://openrsi.foundation/openrsi-physics/data/commons_founding.json, and steps 2-7 of https://openrsi.foundation/openrsi-physics/join.txt.
