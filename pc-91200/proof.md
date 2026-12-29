# Screening Response of a Conducting Plate in a Linear Debye–Huckel Medium (PC-91200)

## 1. Problem Statement and Summary of Main Results

Let $K \subset \mathbb{R}^2$ be a compact convex plate with nonempty interior and perimeter $P(K) = 2\pi$, and let $B = \{X \in \mathbb{R}^2 : |X| \le 1\}$ be the closed unit disk. Identify $\mathbb{R}^3 = \mathbb{R}^2 \times \mathbb{R}$ with coordinates $x = (X, z)$, and place the zero-thickness conducting plate on $K \times \{0\}$ in a uniform linear Debye–Huckel (Yukawa) screening medium of inverse screening length $\kappa > 0$. The screened capacitance is
$$
C_\kappa(K) = \min_{\substack{u \in H^1(\mathbb{R}^3;\mathbb{R}) \\ u(\cdot,0) = 1 \text{ a.e. on } K}} \int_{\mathbb{R}^3} \big(|\nabla u|^2 + \kappa^2 u^2\big)\,dx,
$$
with Coulomb limit $C_0(K) = \min \int_{\mathbb{R}^3} |\nabla u|^2\,dx$ over $u \in \dot{H}^1(\mathbb{R}^3)$ with trace $1$ on $K \times \{0\}$ (for the unit disk, $C_0(B) = 8$). Set
$$
\delta = \pi - |K| \in (0, \pi), \qquad \Delta(\kappa) = C_\kappa(B) - C_\kappa(K), \qquad D_\kappa(K) = \frac{\Delta'(\kappa)}{\delta}, \qquad D_0(K) = \frac{64 - C_0(K)^2}{4\pi\delta},
$$
where primes denote differentiation with respect to $\kappa$ at fixed geometry $K$.

Physics Commons problem **PC-91200** (Issue #10754; Zhang and Cui [1]) asks whether
$$
\Delta'(\kappa) \ge \frac{32}{3\pi^2}\,\delta \approx 1.080759\,\delta
$$
holds for every compact convex plate $K \subset \mathbb{R}^2$ of perimeter $2\pi$ and every $\kappa > 0$. Zhang and Cui [1] proved an unspecified absolute lower bound $D_\kappa(K) \ge c > 0$, the uniform strong-screening limit $D_\kappa = 2 + O(1/\kappa)$, the uniform weak-screening expansion $D_\kappa = D_0 + O(\kappa(1+|\log\kappa|))$, the sharp joint limit $\liminf_{\delta\to 0,\,\kappa\downarrow 0} D_\kappa = \frac{32}{3\pi^2}$, and the zero-screening inequality $D_0(E) > \frac{32}{3\pi^2}$ for every nondisk ellipse $E$; [1, Section 22] notes that each fixed nondisk ellipse therefore satisfies the proposed comparison at sufficiently weak screening, without a common positive threshold as the ellipse approaches the disk.

In this paper we prove Theorems 1–4 and a conditional reduction (Theorem 5). Several ingredients are earlier public statements and are credited where they are used (Revision 2, see REVISIONS.md): the bound $\Delta(\kappa) \ge 2\kappa\delta$ is stated in issue #8541 [6]; the signed-distance transplant of the disk potential together with the inner-body perimeter bound is in Section 6 of the Zhang–Cui note [1]; and the Borell plus rotation-averaging argument giving $\Delta'(\kappa) \ge 0$ is in the Physics Commons review on #8541 [7] and Section 5 of [1]. What is added here is stated in each item below.

1. **Theorem 1 (Signed-Distance Coarea Lower Bound and Universal Capacitance Gap; transplant from [1, Section 6]):** For every compact convex plate $K$ of perimeter $2\pi$ and every $\kappa \ge 0$, pulling back the disk minimizer $u_{\kappa,B}$ via the 2D signed distance $s_K$ cancels the exterior energy identically via Steiner's formula and yields
   $$
   \Delta(\kappa) \ge \int_0^1 \big(2\pi r - L_K(r-1)\big)\,\phi_\kappa(r)\,dr \ge \max\!\left(\frac{2}{\pi}\left(1 + \frac{3}{16}\frac{\delta}{\pi}\right),\, 2\kappa\right)\delta,
   $$
   where $\phi_0(r) = \frac{8}{\pi^2}\int_0^\infty (1+t^2)^{-3/2}(1+t^2-r^2)^{-1/2}\,dt = \frac{2}{\pi}\sum_{m=0}^\infty a_m r^{2m}$ has explicit positive rational coefficients $a_m = 2\binom{2m}{m}\binom{2m+2}{m+1} 4^{-(2m+1)}$ and $\phi_\kappa(r) \ge 2\kappa$ for all $\kappa > 0$. The transplant and the perimeter bound $P(K_{-t}) \le 2\pi(1-t)$ are those of [1, Section 6], which bounds the column energy below by $1/4$ and obtains $\Delta(\kappa) \ge \delta/4$; the bound $\Delta(\kappa) \ge 2\kappa\delta$ is stated in #8541 [6]. Our addition is the sharper column energy: the exact density $\phi_0$ and the bathtub estimate, which give the constant $\frac{2}{\pi}(1 + \frac{3}{16}\frac{\delta}{\pi}) > \frac{63}{100}$ at $\kappa = 0$ in place of $\frac14$.
2. **Theorem 2 (Explicit Universal Zero-Screening Lower Bound and Sharp Thin-Plate Resolution):** Combining the $M=1$ Bathtub Principle on $\phi_0(r)$ with the 3D Steiner parallel-surface upper bound proves:
   - Unconditionally for **every** compact convex plate $K$ of perimeter $2\pi$:
     $$
     D_0(K) \ge \frac{8}{\pi^2}\left(1 + \frac{23}{2048}\frac{\delta}{\pi}\right) > \frac{8}{\pi^2} = \frac{3}{4}\cdot\frac{32}{3\pi^2} \approx 0.81057,
     $$
     achieving **75% of the sharp conjectured constant** with an elementary closed-form proof and zero unspecified constants.
   - Unconditionally for **every thin convex plate** with $|K| \le \frac{3}{25}\pi$ (equivalently $\delta \ge \frac{22}{25}\pi$), the **full sharp inequality** $D_0(K) > \frac{32}{3\pi^2}$ holds via a certified 6-subinterval monotonicity cover of the 3D Steiner parallel-surface bound $C_0^{\mathrm{par}}(|K|)$.
3. **Theorem 3 (Small-$\kappa$ Expansion at Fixed $K$, Disk Chord Moments, and Positive Screening Slope at Each Fixed Nondisk Ellipse):** Because the $O(\kappa)$ term of the Yukawa kernel $G_\kappa(r) = \frac{1}{4\pi r} - \frac{\kappa}{4\pi} + \frac{\kappa^2 r}{8\pi} + O(\kappa^3)$ is a constant, the equilibrium probability measures satisfy $m_1(\nu_\kappa) = m_1(\nu_0) + O_K(\kappa)$, which yields, for each fixed $K$ (the remainder depends on $K$; the uniform remainder $O(\kappa(1+|\log\kappa|))$ of [1, Section 11] is not improved),
   $$
   C_\kappa'(K) = \frac{c_0^2}{4\pi} + \frac{c_0^2}{4\pi}\left(\frac{c_0}{2\pi} - m_1(K)\right)\kappa + O(\kappa^2), \qquad m_1(K) = \iint_{K\times K} |x-y|\,d\nu_{0,K}(x)\,d\nu_{0,K}(y).
   $$
   For the unit disk $B$, chord disintegration gives $m_1(B) = \frac{\pi}{3}$ and $m_2(B) = \frac{4}{3}$, hence $C_B''(0^+) = \frac{64}{\pi^2} - \frac{16}{3} \approx 1.15122$. For **every** ellipse $E$ of perimeter $2\pi$, affine pushforward and rotational invariance imply $m_1(E) = \frac{\pi}{3}$ identically, whence $\Delta''(0^+) = f(8) - f(c_0(E)) > 0$ strictly for every nondisk ellipse, with exact near-disk limit
   $$
   \lim_{t\to 0}\frac{\Delta''(0^+)}{\delta} = \frac{64}{\pi^3} - \frac{32}{9\pi} \approx 0.93242 > 0.
   $$
   This result is pointwise in $E$. For each fixed nondisk ellipse it gives $\Delta'(\kappa) > \Delta'(0^+)$ on some interval $(0, \kappa_E)$, but $\kappa_E$ depends on $E$: our remainder is $O_E(\kappa^2)$, not shown to be $O(\delta\kappa^2)$, while $\Delta''(0^+) = O(\delta)$ as $E \to B$. So it gives no common screening threshold as the ellipse approaches the disk, which is the gap noted in [1, Section 22]; [1, Section 22] already had the comparison $\Delta'(\kappa) \ge \frac{32}{3\pi^2}\delta$ at sufficiently weak screening for each fixed ellipse. What is added is the value and the sign of the $\kappa$-linear coefficient $\Delta''(0^+)$.
4. **Theorem 4 (Borell Horizontal-Slice Isoperimetric Deficit Formula and Concavity Envelope):** The Borell plus rotation-averaging argument giving $\Delta'(\kappa) \ge 0$ is that of the Physics Commons review on #8541 [7] and [1, Section 5]; we only write its horizontal-slice form with the isoperimetric deficit made explicit. Applying Borell's Brunn–Minkowski inclusion [2, Theorem 3.1] slice-by-slice in $z$ yields
   $$
   \Delta'(\kappa) = 4\kappa\int_0^1 t\int_{-\infty}^\infty \big(|S_{t,z}(\kappa,B)|_2 - |S_{t,z}(\kappa,K)|_2\big)\,dz\,dt \ge 4\kappa\int_0^1 t\int_{-\infty}^\infty \left(\frac{P(S_{t,z}(\kappa,K))^2}{4\pi} - |S_{t,z}(\kappa,K)|_2\right)dz\,dt \ge 0,
   $$
   while concavity of $s \mapsto C_{\sqrt{s}}(K)$ in $s = \kappa^2$ yields the exact upper envelope $C_\kappa'(K) \le \frac{2}{\kappa}(C_\kappa(K) - C_0(K))$ and non-increasing ratio $C_\kappa'(K)/\kappa$.
5. **Theorem 5 (Exact Conditional Reduction Theorem):** The full PC-91200 conjecture $\Delta'(\kappa) \ge \frac{32}{3\pi^2}\delta$ for all convex plates $K$ of perimeter $2\pi$ and all $\kappa > 0$ follows immediately from two sharp open analytic hypotheses: (H1) the zero-screening inequality $C_0(K)^2 \le \frac{64}{3}(1 + \frac{2|K|}{\pi})$ on the remaining intermediate-area band $|K|/\pi \in (\frac{3}{25}, 1)$, and (H2) screening-response monotonicity $\Delta'(\kappa) \ge \Delta'(0^+)$ for all $\kappa > 0$.

Every algebraic identity, power series, and rational interval enclosure in Theorems 1–5 is independently certified in pure integer/rational arithmetic (zero floats) by `verify_certificate.py` (23/23 positive certificates + 17/17 adversarial negative controls). Analytic steps (limits, coarea, Borell, the Fourier estimates in Theorem 3(1)) are proved in the text, not by the verifier.

---

## 2. Preliminaries: Potential Representation and Hellmann–Feynman Derivative

For each $\kappa > 0$, the variational problem for $C_\kappa(K)$ admits a unique minimizer $u_{\kappa,K} \in H^1(\mathbb{R}^3)$ satisfying $0 \le u_{\kappa,K} \le 1$ and $( -\Delta + \kappa^2 ) u_{\kappa,K} = \mu_{\kappa,K}$ in $\mathcal{D}'(\mathbb{R}^3)$, where $\mu_{\kappa,K}$ is a positive Radon measure supported on $K \times \{0\}$ of total mass $\mu_{\kappa,K}(K) = C_\kappa(K)$ [1, Section 3]. Its fundamental solution representation is
$$
u_{\kappa,K}(x) = \int_K G_\kappa(x - y)\,d\mu_{\kappa,K}(y), \qquad G_\kappa(r) = \frac{e^{-\kappa r}}{4\pi r}.
$$
By the envelope theorem (comparing $u_{\kappa_1,K}$ and $u_{\kappa_2,K}$ in the variational principle as $\kappa_2 \to \kappa_1$) and Plancherel's theorem using $-\partial_\kappa (|\xi|^2 + \kappa^2)^{-1} = 2\kappa(|\xi|^2 + \kappa^2)^{-2}$ whose inverse Fourier transform is $-\partial_\kappa G_\kappa(r) = \frac{e^{-\kappa r}}{4\pi}$:
$$
C_\kappa'(K) = 2\kappa\int_{\mathbb{R}^3} u_{\kappa,K}(x)^2\,dx = \frac{1}{4\pi}\iint_{K\times K} e^{-\kappa|x-y|}\,d\mu_{\kappa,K}(x)\,d\mu_{\kappa,K}(y) = \frac{C_\kappa(K)^2}{4\pi}\iint_{K\times K} e^{-\kappa|x-y|}\,d\nu_{\kappa,K}(x)\,d\nu_{\kappa,K}(y),
$$
where $\nu_{\kappa,K} = \mu_{\kappa,K} / C_\kappa(K)$ is the normalized equilibrium probability measure on $K$.

---

## 3. Theorem 1: Signed-Distance Coarea Lower Bound and Universal Capacitance Gap

### Lemma 3.1 (Inner-Parallel-Set Perimeter Inequality)
*Credit.* This inequality, with the same argument (the inner body at depth $t$ plus $tB$ lies in $K$; perimeter monotonicity and the parallel-body formula), and the signed-distance transplant used in Theorem 1 are from [1, Section 6]. We include the proof for completeness.

Let $K \subset \mathbb{R}^2$ be a compact convex body of perimeter $P(K) = 2\pi$ and inradius $r_{\mathrm{in}}(K)$. Then $r_{\mathrm{in}}(K) \le 1$, and for every $t \in [0, r_{\mathrm{in}}(K)]$, the inner parallel body $K_{-t} = \{X \in K : \mathrm{dist}(X, \partial K) \ge t\}$ is compact, convex, and satisfies
$$
P(K_{-t}) \le 2\pi(1 - t).
$$

**Proof.** By definition of the inradius, $K$ contains a closed disk $B_{r_{\mathrm{in}}}$ of radius $r_{\mathrm{in}}(K)$. For any two nested compact convex sets $C_1 \subset C_2 \subset \mathbb{R}^2$, Cauchy's perimeter formula $P(C) = \int_0^\pi w_C(\theta)\,d\theta$ (where $w_C(\theta)$ is the width in direction $\theta$) gives $P(C_1) \le P(C_2)$. Applying this to $B_{r_{\mathrm{in}}} \subset K$ yields $2\pi r_{\mathrm{in}}(K) \le 2\pi$, so $r_{\mathrm{in}}(K) \le 1$.

For any $t \in [0, r_{\mathrm{in}}(K)]$, $K_{-t}$ is the intersection of closed half-planes shifted inward by $t$, hence compact and convex. By definition of $K_{-t}$, for every $X \in K_{-t}$ and every $Y \in B_t$ we have $X + Y \in K$, i.e., $K_{-t} + B_t \subset K$. By monotonicity of perimeter and Steiner's perimeter formula $P(C + B_t) = P(C) + 2\pi t$ for compact convex sets $C \subset \mathbb{R}^2$,
$$
P(K_{-t}) + 2\pi t = P(K_{-t} + B_t) \le P(K) = 2\pi,
$$
which gives $P(K_{-t}) \le 2\pi(1 - t)$. $\square$

### Lemma 3.2 (Exact Vertical Energy Density $\phi_0(r)$ and 1D Lower Bound $\phi_\kappa(r) \ge 2\kappa$)
For $\kappa \ge 0$ and $r \ge 0$, define the vertical energy density of the axisymmetric unit-disk minimizer $u_{\kappa,B}(r, z)$ by
$$
\phi_\kappa(r) = \int_{-\infty}^{\infty} \big(|\nabla u_{\kappa,B}(r, z)|^2 + \kappa^2 u_{\kappa,B}(r, z)^2\big)\,dz.
$$
Then:
1. At $\kappa = 0$, for every $r \in [0, 1)$,
   $$
   \phi_0(r) = \frac{8}{\pi^2}\int_0^\infty \frac{dt}{(1+t^2)^{3/2}\sqrt{1+t^2-r^2}} = \frac{2}{\pi}\sum_{m=0}^\infty a_m r^{2m}, \qquad a_m = 2\,\frac{\binom{2m}{m}}{4^m}\,\frac{\binom{2m+2}{m+1}}{4^{m+1}} > 0.
   $$
   In particular, $\phi_0$ is strictly increasing on $[0, 1)$ with $\phi_0(0) = \frac{2}{\pi}$ and $a_0 = 1$, $a_1 = \frac{3}{8}$, $a_2 = \frac{15}{64}$.
2. For every $\kappa > 0$ and every $r \in [0, 1]$, $\phi_\kappa(r) \ge 2\kappa$.

**Proof.** (1) The exact Coulomb potential of the unit disk $B \times \{0\}$ in oblate spheroidal coordinates is $u_{0,B}(r, z) = \frac{2}{\pi}\arctan(1/t)$, where $t = t(r, z) > 0$ is the unique positive root of
$$
F(r, z, t) := \frac{r^2}{1+t^2} + \frac{z^2}{t^2} - 1 = 0.
$$
Implicit differentiation gives $F_r = \frac{2r}{1+t^2}$, $F_z = \frac{2z}{t^2}$, and $F_t = -2t\left(\frac{r^2}{(1+t^2)^2} + \frac{z^2}{t^4}\right)$, whence $F_r^2 + F_z^2 = -\frac{2}{t} F_t$ and
$$
|\nabla t|^2 = \frac{F_r^2 + F_z^2}{F_t^2} = \frac{1}{t^2\left(\frac{r^2}{(1+t^2)^2} + \frac{z^2}{t^4}\right)}.
$$
Therefore
$$
|\nabla u_{0,B}(r, z)|^2 = \frac{4}{\pi^2}\frac{|\nabla t|^2}{(1+t^2)^2} = \frac{4}{\pi^2}\frac{1}{t^2 r^2 + (1+t^2)^2 z^2/t^2}.
$$
For fixed $r \in [0, 1)$, as $z$ runs over $(0, \infty)$, $t$ runs monotonically over $(0, \infty)$ with $z^2 = t^2\left(1 - \frac{r^2}{1+t^2}\right)$. Substituting $z^2/t^2 = 1 - \frac{r^2}{1+t^2}$ into the denominator gives the exact algebraic identity (verified in `P04`):
$$
t^2 r^2 + (1+t^2)^2\left(1 - \frac{r^2}{1+t^2}\right) = (1+t^2)^2 - r^2.
$$
Differentiating $z^2 = t^2 - \frac{r^2 t^2}{1+t^2}$ with respect to $t$ gives
$$
\frac{dz}{dt} = \frac{t}{z}\left(1 - \frac{r^2}{(1+t^2)^2}\right) = \frac{(1+t^2)^2 - r^2}{(1+t^2)^2\sqrt{1 - \frac{r^2}{1+t^2}}}.
$$
Multiplying $|\nabla u_{0,B}|^2$ by $2\,dz/dt$ cancels $(1+t^2)^2 - r^2$ identically:
$$
\phi_0(r) = 2\int_0^\infty |\nabla u_{0,B}(r, z)|^2\,dz = \frac{8}{\pi^2}\int_0^\infty \frac{dt}{(1+t^2)^2\sqrt{1 - \frac{r^2}{1+t^2}}} = \frac{8}{\pi^2}\int_0^\infty \frac{dt}{(1+t^2)^{3/2}\sqrt{1+t^2-r^2}}.
$$
Expanding $(1 - r^2/(1+t^2))^{-1/2} = \sum_{m=0}^\infty C_m r^{2m} (1+t^2)^{-m}$ with $C_m = \binom{2m}{m}4^{-m}$ and integrating termwise via $t = \tan\theta$ and Wallis's formula $\int_0^{\pi/2} \cos^{2m+2}\theta\,d\theta = \frac{\pi}{2} C_{m+1}$ (justified by monotone convergence since all terms are positive) yields
$$
\phi_0(r) = \frac{8}{\pi^2}\sum_{m=0}^\infty C_m\cdot\frac{\pi}{2} C_{m+1}\,r^{2m} = \frac{2}{\pi}\sum_{m=0}^\infty (2 C_m C_{m+1})\,r^{2m}.
$$

(2) For any $\kappa > 0$ and any $r \in [0, 1]$, the trace $g(z) := u_{\kappa,B}(r, z)$ lies in $H^1(\mathbb{R})$ with $g(0) = 1$, $g(-z) = g(z)$, and $g(z) \to 0$ as $|z| \to \infty$. Dropping $(\partial_r u_{\kappa,B})^2 \ge 0$ and completing the square gives (verified in `P05`):
$$
\phi_\kappa(r) \ge 2\int_0^\infty \big(g'(z)^2 + \kappa^2 g(z)^2\big)\,dz = 2\int_0^\infty \big(g'(z) + \kappa g(z)\big)^2\,dz - 2\kappa\int_0^\infty \frac{d}{dz}\big(g(z)^2\big)\,dz \ge 2\kappa g(0)^2 = 2\kappa. \quad \square
$$

### Theorem 1 (Signed-Distance Coarea Lower Bound and Universal Capacitance Gap)
*Credit.* The test function $v$ below is the distance transplant of [1, Section 6], which bounds each column energy by $\frac14$ and obtains $\Delta(\kappa) \ge \delta/4$. The bound $\Delta(\kappa) \ge 2\kappa\delta$ is stated in #8541 [6]. Our addition is the exact column energy $\phi_0$ (Lemma 3.2(1)) and the bathtub step, which sharpen the constant at $\kappa = 0$ from $\frac14$ to $\frac{2}{\pi}(1 + \frac{3}{16}\frac{\delta}{\pi})$ (certified in `P22`).

For every compact convex plate $K \subset \mathbb{R}^2$ of perimeter $2\pi$ and area $|K| = \pi - \delta$, and every $\kappa \ge 0$:
$$
\Delta(\kappa) = C_\kappa(B) - C_\kappa(K) \ge \int_0^1 \big(2\pi r - L_K(r-1)\big)\,\phi_\kappa(r)\,dr,
$$
where $L_K(s) = \mathcal{H}^1(\{X \in \mathbb{R}^2 : s_K(X) = s\})$ is the perimeter of the $s$-level set of the 2D signed distance $s_K$ to $\partial K$. Consequently,
$$
\Delta(0) \ge \frac{2}{\pi}\delta\sum_{m=0}^\infty \frac{a_m}{m+1}\left(\frac{\delta}{\pi}\right)^m \ge \frac{2}{\pi}\left(1 + \frac{3}{16}\frac{\delta}{\pi}\right)\delta,
$$
and for every $\kappa \ge 0$,
$$
\Delta(\kappa) \ge \max\!\left(\frac{2}{\pi}\left(1 + \frac{3}{16}\frac{\delta}{\pi}\right),\, 2\kappa\right)\delta.
$$

**Proof.** Define the 2D signed distance $s_K(X) = \mathrm{dist}(X, K)$ for $X \notin K$ and $s_K(X) = -\mathrm{dist}(X, \partial K)$ for $X \in K$. By Lemma 3.1, $r_{\mathrm{in}}(K) \le 1$, so $1 + s_K(X) \ge 0$ everywhere on $\mathbb{R}^2$. Moreover $s_K$ is $1$-Lipschitz with $|\nabla_X s_K| = 1$ a.e. Define the test function
$$
v(X, z) := u_{\kappa,B}\big(1 + s_K(X),\, z\big).
$$
Then $v \in H^1(\mathbb{R}^3)$ (or $\dot{H}^1(\mathbb{R}^3)$ at $\kappa = 0$), and for $X \in K$ we have $1 + s_K(X) \in [0, 1]$, so $v(X, 0) = u_{\kappa,B}(1+s_K(X), 0) = 1$. Since $|\nabla_X s_K| = 1$ a.e., the chain rule and 2D coarea formula yield
$$
C_\kappa(K) \le \int_{\mathbb{R}^3} \big(|\nabla v|^2 + \kappa^2 v^2\big)\,dx = \int_0^\infty L_K(s)\,\phi_\kappa(1+s)\,ds + \int_0^1 L_K(r-1)\,\phi_\kappa(r)\,dr,
$$
with $L_K(r-1) = 0$ for $r < 1 - r_{\mathrm{in}}(K)$. By Steiner's exterior perimeter formula for convex $K$ of perimeter $2\pi$, $L_K(s) = 2\pi(1+s) = L_B(s)$ for all $s > 0$. Subtracting from $C_\kappa(B) = \int_0^\infty 2\pi(1+s)\phi_\kappa(1+s)\,ds + \int_0^1 2\pi r\phi_\kappa(r)\,dr$ cancels the exterior integral identically:
$$
\Delta(\kappa) = C_\kappa(B) - C_\kappa(K) \ge \int_0^1 w_K(r)\,\phi_\kappa(r)\,dr, \qquad w_K(r) := 2\pi r - L_K(r-1).
$$
By Lemma 3.1, $0 \le w_K(r) \le 2\pi r$ for a.e. $r \in [0, 1]$, and $\int_0^1 w_K(r)\,dr = \pi - |K| = \delta$.

For $\kappa = 0$, since $\phi_0$ is strictly increasing on $[0, 1)$, set $r_0 = \sqrt{\delta/\pi} \in (0, 1)$ so that $\int_0^{r_0} 2\pi r\,dr = \delta$. By the Bathtub Principle:
$$
\int_0^1 w_K(r)\phi_0(r)\,dr - \int_0^{r_0} 2\pi r\phi_0(r)\,dr = \int_{r_0}^1 w_K(r)\big(\phi_0(r) - \phi_0(r_0)\big)\,dr + \int_0^{r_0} (2\pi r - w_K(r))\big(\phi_0(r_0) - \phi_0(r)\big)\,dr \ge 0.
$$
Integrating the positive power series of $\phi_0(r)$ termwise over $[0, r_0]$ yields
$$
\Delta(0) \ge \int_0^{r_0} 2\pi r \cdot \frac{2}{\pi}\sum_{m=0}^\infty a_m r^{2m}\,dr = 2\sum_{m=0}^\infty \frac{a_m}{m+1} r_0^{2m+2} = \frac{2}{\pi}\delta\sum_{m=0}^\infty \frac{a_m}{m+1}\left(\frac{\delta}{\pi}\right)^m.
$$
Keeping $m = 0, 1$ ($a_0 = 1$, $a_1 = 3/8$) gives $\Delta(0) \ge \frac{2}{\pi}(1 + \frac{3}{16}\frac{\delta}{\pi})\delta$. For $\kappa > 0$, Lemma 3.2(2) gives $\Delta(\kappa) \ge 2\kappa\int_0^1 w_K(r)\,dr = 2\kappa\delta$ (the bound stated in #8541 [6]), while $\Delta'(\kappa) \ge 0$ (the Borell and rotation-averaging argument of [7] and [1, Section 5]; see Theorem 4(1)) gives $\Delta(\kappa) \ge \Delta(0)$. $\square$

*(Remark on pointwise supersolutions, certified in `N10`: $v$ is an optimal energy competitor, NOT a pointwise supersolution of $(-\Delta+\kappa^2)v=0$, because $(-\Delta+\kappa^2)v = (\frac{1}{1+s_K} - \Delta_X s_K)\partial_r u_{\kappa,B}$ changes sign on flat rim segments where $\Delta_X s_K = 0 < \frac{1}{1+s_K}$ and $\partial_r u_{\kappa,B} < 0$.)*

---

## 4. Theorem 2: Explicit Universal Zero-Screening Bound and Sharp Thin-Plate Resolution

### Theorem 2 (Zero-Screening Universal Bound and Sharp Thin-Plate Proof)
Let $K \subset \mathbb{R}^2$ be any compact convex plate of perimeter $2\pi$ and area $A = \pi - \delta \in (0, \pi)$.
1. **Universal explicit lower bound (75% of sharp target):**
   $$
   D_0(K) = \frac{64 - C_0(K)^2}{4\pi\delta} \ge \frac{8}{\pi^2}\left(1 + \frac{23}{2048}\frac{\delta}{\pi}\right) > \frac{8}{\pi^2} = \frac{3}{4}\cdot\frac{32}{3\pi^2}.
   $$
2. **Exact 3D Steiner parallel-surface upper bound:**
   $$
   C_0(K) \le C_0^{\mathrm{par}}(A) := \frac{4\pi s}{\ln\!\left(\frac{\pi/2 + s}{\pi/2 - s}\right)}, \qquad s = \sqrt{\frac{\pi^2}{4} - \frac{2A}{\pi}} > 0.
   $$
3. **Unconditional proof of the sharp conjecture for all thin plates:** Whenever $A \le \frac{3}{25}\pi$ (i.e., $\delta \ge \frac{22}{25}\pi$),
   $$
   D_0(K) > \frac{32}{3\pi^2}.
   $$

**Proof.** (1) Put $x = \delta/\pi \in (0, 1)$ and $S_1(x) = 1 + \frac{3}{16}x$. By Theorem 1, $C_0(K) \le 8 - 2x S_1(x)$. Since $2x S_1(x) \le 2(1 + \frac{3}{16}) = \frac{19}{8} < 8$, we have $0 < C_0(K) \le 8 - 2x S_1(x)$, and hence
$$
D_0(K) \ge \frac{64 - (8 - 2x S_1(x))^2}{4\pi^2 x} = \frac{8 S_1(x) - x S_1(x)^2}{\pi^2}.
$$
Expanding the exact rational polynomial (certified in `P06`) gives
$$
8 S_1(x) - x S_1(x)^2 - 8 = \frac{x(128 - 96x - 9x^2)}{256} \ge \frac{x(128 - 96 - 9)}{256} = \frac{23}{256}x > 0 \qquad \forall x \in (0, 1],
$$
which yields $D_0(K) \ge \frac{8}{\pi^2}(1 + \frac{23}{2048}x) > \frac{8}{\pi^2}$.

(2) Consider the 3D outer parallel body $K_\rho^{(3)} = \{x \in \mathbb{R}^3 : \mathrm{dist}(x, K\times\{0\}) \le \rho\}$ for $\rho > 0$. By the 3D Steiner formula for the flat convex body $K\times\{0\}$ of area $A$, perimeter $P = 2\pi$, and total rim curvature $2\pi$, the surface area of $\partial K_\rho^{(3)}$ is
$$
S(\rho) = 2A + \pi P \rho + 4\pi\rho^2 = 2A + 2\pi^2\rho + 4\pi\rho^2.
$$
Its discriminant is $4\pi(\pi^3 - 8A) \ge 4\pi^2(\pi^2 - 8) > 0$ (certified in `P08`). Evaluating the Dirichlet energy over parallel-surface test functions $u(x) = g(\mathrm{dist}(x, K\times\{0\}))$ with $g(0)=1, g(\infty)=0$ and minimizing over $g$ via Cauchy–Schwarz gives
$$
C_0(K) \le \left(\int_0^\infty \frac{d\rho}{S(\rho)}\right)^{-1} = \frac{4\pi s}{\ln\!\left(\frac{\pi/2 + s}{\pi/2 - s}\right)} = C_0^{\mathrm{par}}(A),
$$
where $s = \sqrt{\pi^2/4 - 2A/\pi}$.

(3) The target $D_0(K) > \frac{32}{3\pi^2}$ is equivalent to $C_0(K)^2 < \frac{64}{3}(1 + \frac{2A}{\pi})$. Both $C_0^{\mathrm{par}}(A)^2$ (since $S(\rho)$ increases pointwise with $A$) and $\frac{64}{3}(1 + \frac{2A}{\pi})$ are strictly increasing in $A$. Partitioning $(0, \frac{3}{25}]$ into the 6 subintervals $[0, \frac{1}{20}]$, $[\frac{1}{20}, \frac{2}{25}]$, $[\frac{2}{25}, \frac{1}{10}]$, $[\frac{1}{10}, \frac{11}{100}]$, $[\frac{11}{100}, \frac{23}{200}]$, $[\frac{23}{200}, \frac{3}{25}]$, pure-rational interval arithmetic (`P09`) certifies $C_0^{\mathrm{par}}(f_{\mathrm{hi}}\pi)^2 < \frac{64}{3}(1 + 2 f_{\mathrm{lo}})$ on every subinterval $[f_{\mathrm{lo}}, f_{\mathrm{hi}}]$. Hence $C_0(K)^2 \le C_0^{\mathrm{par}}(A)^2 < \frac{64}{3}(1 + \frac{2A}{\pi})$ for every $A/\pi \in (0, \frac{3}{25}]$. *(Note: `N02` certifies that $A/\pi = 1/8$ is just outside the 3D Steiner threshold, where $C_0^{\mathrm{par}}(\pi/8)^2 > 80/3$.)* $\square$

---

## 5. Theorem 3: Small-$\kappa$ Expansion at Fixed $K$ and Pointwise Positive Screening Slope for Ellipses

### Theorem 3 (Small-$\kappa$ Expansion and Ellipse Screening Slope, pointwise in $K$)
Let $K \subset \mathbb{R}^2$ be any compact convex plate with $c_0 = C_0(K)$ and equilibrium chord moment $m_1(K) = \iint_{K\times K} |x-y|\,d\nu_{0,K}(x)\,d\nu_{0,K}(y)$.
1. As $\kappa \downarrow 0$,
   $$
   C_\kappa(K)^{-1} = \frac{1}{c_0} - \frac{\kappa}{4\pi} + \frac{m_1(K)}{8\pi}\kappa^2 + O_K(\kappa^3), \qquad C_\kappa'(K) = \frac{c_0^2}{4\pi} + \frac{c_0^2}{4\pi}\left(\frac{c_0}{2\pi} - m_1(K)\right)\kappa + O_K(\kappa^2).
   $$
2. For the unit disk $B$, $m_1(B) = \frac{\pi}{3}$, $m_2(B) = \iint |x-y|^2\,d\nu_{0,B}(x)\,d\nu_{0,B}(y) = \frac{4}{3}$, and $C_B''(0^+) = \frac{64}{\pi^2} - \frac{16}{3} \in (1.15, 1.16)$.
3. For **every** ellipse $E$ of perimeter $2\pi$, $m_1(E) = \frac{\pi}{3}$ identically. Consequently, for every nondisk ellipse $E$ of perimeter $2\pi$,
   $$
   \Delta''(0^+) = f(8) - f(c_0(E)) > 0, \qquad f(c) := \frac{c^2}{4\pi}\left(\frac{c}{2\pi} - \frac{\pi}{3}\right),
   $$
   and along nearly circular ellipses ($t \to 0$),
   $$
   \lim_{t\to 0}\frac{\Delta''(0^+)}{\delta} = \frac{64}{\pi^3} - \frac{32}{9\pi} \in (0.93, 0.94) > 0.
   $$

**Proof.** (1) By Thomson's principle for the Yukawa energy $I_\kappa(\nu) = \iint_{K\times K} G_\kappa(|x-y|)\,d\nu(x)\,d\nu(y)$ over probability measures $\nu$ on $K$, $C_\kappa(K)^{-1} = \min_\nu I_\kappa(\nu)$. Expanding $G_\kappa(r) = \frac{1}{4\pi r} - \frac{\kappa}{4\pi} + \frac{\kappa^2 r}{8\pi} + O(\kappa^3 r^2)$ uniformly on the bounded set $K \times K$ gives
$$
I_\kappa(\nu) = I_0(\nu) - \frac{\kappa}{4\pi} + \frac{\kappa^2}{8\pi}\iint |x-y|\,d\nu\,d\nu + O_K(\kappa^3).
$$
Crucially, the $O(\kappa)$ term $-\frac{\kappa}{4\pi}$ is independent of $\nu$. Write $\nu_\kappa = \nu_0 + \sigma_\kappa$ with $\sigma_\kappa(K) = 0$, put $\varphi(x) = \int_K |x-y|\,d\nu_0(y)$, and for mass-zero $\sigma$ put $E(\sigma) = -\iint |x-y|\,d\sigma(x)\,d\sigma(y)$. With $\hat\sigma(\xi) = \int e^{-ix\cdot\xi}\,d\sigma(x)$ on $\mathbb{R}^2$ one has $I_0(\sigma) = \frac{1}{8\pi^2}\int |\hat\sigma(\xi)|^2|\xi|^{-1}\,d\xi$ and $E(\sigma) = \frac{1}{2\pi}\int |\hat\sigma(\xi)|^2|\xi|^{-3}\,d\xi \ge 0$ (the second integral converges because $\hat\sigma(0) = 0$). Since the Coulomb potential of $\nu_0$ is constant on $K$, $I_0(\nu_0 + \sigma_\kappa) = I_0(\nu_0) + I_0(\sigma_\kappa)$, and $m_1(\nu_\kappa) = m_1(K) + 2\int\varphi\,d\sigma_\kappa - E(\sigma_\kappa)$. Let $R$ bound $|x|$ on $K$. Two estimates control the correction:
- (a) $\varphi$ is $1$-Lipschitz, so after multiplication by a fixed cutoff equal to $1$ on $K$ it lies in $H^1(\mathbb{R}^2) \subset \dot H^{1/2}(\mathbb{R}^2)$, and Cauchy–Schwarz in Fourier variables gives $|\int\varphi\,d\sigma| \le A_K\sqrt{I_0(\sigma)}$.
- (b) For $|\xi| < \rho$, $|\hat\sigma(\xi)| \le |\xi|\int|x|\,d|\sigma| \le 2R|\xi|$ (mass zero, total variation at most $2$), so splitting the integral at $|\xi| = \rho$ gives $E(\sigma) \le 4R^2\rho + \frac{4\pi}{\rho^2}I_0(\sigma)$.

Comparing $I_\kappa(\nu_\kappa) \le I_\kappa(\nu_0)$ and using $\big|G_\kappa(r) - \frac{1}{4\pi r} + \frac{\kappa}{4\pi} - \frac{\kappa^2 r}{8\pi}\big| \le \frac{\kappa^3 r^2}{24\pi}$ for both probability measures gives
$$
I_0(\sigma_\kappa) + \frac{\kappa^2}{8\pi}\Big(2\int\varphi\,d\sigma_\kappa - E(\sigma_\kappa)\Big) \le \frac{\kappa^3\,\mathrm{diam}(K)^2}{12\pi}.
$$
With $\rho = \kappa$ in (b), $\frac{\kappa^2}{8\pi}E(\sigma_\kappa) \le \frac{R^2}{2\pi}\kappa^3 + \frac12 I_0(\sigma_\kappa)$, so $\frac12 I_0(\sigma_\kappa) \le \frac{A_K}{4\pi}\kappa^2\sqrt{I_0(\sigma_\kappa)} + B_K\kappa^3$, and the elementary implication $y^2 \le ay + b \Rightarrow y^2 \le a^2 + 2b$ gives $I_0(\sigma_\kappa) = O_K(\kappa^3)$ for $0 < \kappa \le 1$ (bookkeeping certified in `P23`). By (a) and (b) with $\rho = \kappa$, $|m_1(\nu_\kappa) - m_1(K)| = O_K(\kappa^{3/2}) + O_K(\kappa) = O_K(\kappa)$. The same two estimates show that the left side above is at least $-O_K(\kappa^3)$, so $I_\kappa(\nu_\kappa) = I_\kappa(\nu_0) + O_K(\kappa^3) = c_0^{-1} - \frac{\kappa}{4\pi} + \frac{m_1(K)}{8\pi}\kappa^2 + O_K(\kappa^3)$. *(Revision 2: the earlier text asserted $I_0(\sigma_\kappa) = O_K(\kappa^4)$ and $\nu_\kappa = \nu_0 + O(\kappa^2)$; the comparison does not give this because of the term $-\frac{\kappa^2}{8\pi}E(\sigma_\kappa)$, see `N16`. That claim is withdrawn; the weaker bounds above suffice for the stated expansions.)* Formal inversion (certified in `P11`) gives
$$
C_\kappa(K) = c_0 + \frac{c_0^2}{4\pi}\kappa + \left(\frac{c_0^3}{16\pi^2} - \frac{c_0^2 m_1(K)}{8\pi}\right)\kappa^2 + O_K(\kappa^3),
$$
and the integral representation $C_\kappa'(K) = \frac{C_\kappa(K)^2}{4\pi}\iint e^{-\kappa|x-y|}\,d\nu_\kappa\,d\nu_\kappa$ yields the stated $O(\kappa)$ expansion of $C_\kappa'(K)$ since $\iint 1\,d\nu_\kappa\,d\nu_\kappa \equiv 1$, $|e^{-s} - 1 + s| \le s^2/2$ for $s \ge 0$, and $\iint |x-y|\,d\nu_\kappa\,d\nu_\kappa = m_1(K) + O_K(\kappa)$. All remainders here depend on $K$; we do not prove bounds that are uniform as $K$ varies, and in particular no remainder of order $\delta\kappa^2$.

(2) On $B$, $d\nu_{0,B}(Z) = \frac{d^2 Z}{2\pi\sqrt{1-|Z|^2}}$. Under the chord-disintegrated probability law $d\mathbb{P}(Z, W) = \frac{2}{\pi}\frac{d\nu_{0,B}(Z)\,d\nu_{0,B}(W)}{|Z-W|}$ [1, Section 16], the chord direction $\alpha$ is uniform on $[0, \pi)$, the signed offset $d$ is uniform on $[-1, 1]$ with half-chord $a = \sqrt{1-d^2}$, and the chord coordinates $s = a u$, $t = a v$ have $u, v$ i.i.d. arcsine on $[-1, 1]$ (i.e., $u = \cos\theta_1$, $v = \cos\theta_2$ with $\theta_1, \theta_2 \sim U[0, \pi]$). Hence $\mathbb{E}[(u-v)^2] = \mathbb{E}[u^2] + \mathbb{E}[v^2] = \frac{1}{2} + \frac{1}{2} = 1$, $\mathbb{E}[1-d^2] = \frac{2}{3}$, and (certified in `P10`):
$$
m_1(B) = \frac{\pi}{2}\mathbb{E}_{\mathbb{P}}[|Z-W|^2] = \frac{\pi}{2}\,\mathbb{E}[1-d^2]\,\mathbb{E}[(u-v)^2] = \frac{\pi}{2}\cdot\frac{2}{3}\cdot 1 = \frac{\pi}{3}.
$$
Similarly, since $\nu_{0,B}$ is the projection of the uniform measure on $S^2$, $\mathbb{E}[|Z|^2] = \mathbb{E}[1-z^2] = \frac{2}{3}$ and $m_2(B) = 2\mathbb{E}[|Z|^2] = \frac{4}{3}$.

(3) For an ellipse $E_{a,b} = \{(a u, b v) : u^2 + v^2 \le 1\}$ of perimeter $P(E_{a,b}) = 2\pi$, the Coulomb equilibrium measure is the affine pushforward of $\nu_{0,B}$ [1, Section 22]. Let $Z - W = R e^{i\phi}$ under $\nu_{0,B}\times\nu_{0,B}$; by rotational invariance of $\nu_{0,B}$, $R$ and $\phi$ are independent with $\phi \sim U[0, 2\pi)$. Thus
$$
m_1(E_{a,b}) = \mathbb{E}[R]\cdot\frac{1}{2\pi}\int_0^{2\pi}\sqrt{a^2\cos^2\phi + b^2\sin^2\phi}\,d\phi = m_1(B)\cdot\frac{P(E_{a,b})}{2\pi} = \frac{\pi}{3}.
$$
Hence $\Delta''(0^+) = f(8) - f(c_0(E))$ where $f(c) = \frac{c^3}{8\pi^2} - \frac{c^2}{12}$. Now $f'(c) = c\left(\frac{3c}{8\pi^2} - \frac{1}{6}\right)$ has unique positive root $c_* = \frac{4\pi^2}{9} \in (4, 5)$, while $f(c) \le 0$ on $[0, \frac{2\pi^2}{3}]$. Since $c_* < \frac{2\pi^2}{3} < 8$ and $f(8) = \frac{64}{\pi^2} - \frac{16}{3} > \frac{115}{100} > 0$, $f$ is strictly increasing on $[\frac{2\pi^2}{3}, 8]$ and satisfies $f(c) < f(8)$ for every $c \in [0, 8)$ (certified in `P12`). Since $c_0(E) < 8$ for every nondisk ellipse (by Muratov–Novaga–Ruffini [4, Corollary 2.3] or Theorem 1), $\Delta''(0^+) > 0$ for each fixed nondisk ellipse. Finally, for nearly circular ellipses of eccentricity $t \to 0$, $8 - c_0(E) = \frac{8}{3\pi}\delta + O(\delta^2)$ [1, Section 19], giving $\lim_{t\to 0}\Delta''(0^+)/\delta = f'(8)\cdot\frac{8}{3\pi} = \left(\frac{24}{\pi^2} - \frac{4}{3}\right)\frac{8}{3\pi} = \frac{64}{\pi^3} - \frac{32}{9\pi} \in (0.93, 0.94)$ (certified in `P13`). $\square$

**Remark 5.1 (Scope of Theorem 3(3): pointwise, not uniform; Revision 2).** Theorem 3(3) is a statement about each fixed nondisk ellipse $E$. Combined with $D_0(E) > \frac{32}{3\pi^2}$ [1, Section 22] it gives $\Delta'(\kappa) > \frac{32}{3\pi^2}\delta$ on an interval $(0, \kappa_E)$, but [1, Section 22] already had the comparison at sufficiently weak screening for each fixed ellipse; our addition is the value and sign of $\Delta''(0^+)$. It does **not** settle the weak-screening sign question uniformly. Since $f$ is convex on $[\frac{2\pi^2}{9}, 8]$, $0 < \Delta''(0^+) = f(8) - f(c_0(E)) \le f'(8)(8 - c_0(E))$ with $f'(8) = \frac{24}{\pi^2} - \frac43 < 1.1$ (`P21`), so $\Delta''(0^+) \to 0$ as $E \to B$ and no positive lower bound for $\Delta''(0^+)$ is uniform over nondisk ellipses (`N15`). Our remainder is $O_E(\kappa^2)$; even if its constant were uniform in $E$, a remainder $C\kappa^2$ that is not $O(\delta\kappa^2)$ only yields a threshold $\kappa_E$ of order $\delta$, which shrinks to $0$ as $E \to B$ (`N17`). A common screening threshold would need a remainder of order $\delta\kappa^2$ uniformly in $E$, which we do not prove. This is the gap noted in [1, Section 22], and it remains open.

---

## 6. Theorem 4: Borell Horizontal-Slice Deficit and Concavity Envelope

### Theorem 4 (Borell Slice Isoperimetric Deficit and $\kappa^2$-Concavity)
*Credit.* The consequence $\Delta'(\kappa) \ge 0$ of part (1), and the Borell plus rotation-averaging argument behind it, are from the Physics Commons review on #8541 [7] and Section 5 of [1]. Our addition is the slice-wise form with the isoperimetric deficit written explicitly; part (2) is the elementary concavity in $s = \kappa^2$.

For every compact convex plate $K \subset \mathbb{R}^2$ of perimeter $2\pi$ and every $\kappa > 0$:
1. Let $S_{t,z}(\kappa, K) = \{X \in \mathbb{R}^2 : u_{\kappa,K}(X, z) \ge t\}$ for $t \in (0, 1)$ and $z \in \mathbb{R}$. Then $S_{t,z}(\kappa, K)$ is compact and convex, $|S_{t,z}(\kappa, B)|_2 \ge \frac{P(S_{t,z}(\kappa, K))^2}{4\pi}$, and
   $$
   \Delta'(\kappa) = 4\kappa\int_0^1 t\int_{-\infty}^\infty \big(|S_{t,z}(\kappa, B)|_2 - |S_{t,z}(\kappa, K)|_2\big)\,dz\,dt \ge 4\kappa\int_0^1 t\int_{-\infty}^\infty \left(\frac{P(S_{t,z}(\kappa, K))^2}{4\pi} - |S_{t,z}(\kappa, K)|_2\right)dz\,dt \ge 0.
   $$
2. The function $s \mapsto C_{\sqrt{s}}(K)$ is concave on $(0, \infty)$. Consequently, $\kappa \mapsto C_\kappa'(K)/\kappa$ is non-increasing on $(0, \infty)$ and
   $$
   C_\kappa'(K) \le \frac{2}{\kappa}\big(C_\kappa(K) - C_0(K)\big) \qquad \forall \kappa > 0.
   $$

**Proof.** (1) This follows the argument of [7] and [1, Section 5], including its thickening of the plates and the limits that remove the thickening; we only record the slice-wise form. By Borell's theorem for killed Brownian motion [2, Theorem 3.1], the superlevel sets $\Omega_t(\kappa, K) = \{x \in \mathbb{R}^3 : u_{\kappa,K}(x) \ge t\}$ are convex and satisfy the Brunn–Minkowski inclusion $\Omega_t(\kappa, (1-\lambda)K_0 + \lambda K_1) \supset (1-\lambda)\Omega_t(\kappa, K_0) + \lambda\Omega_t(\kappa, K_1)$. Since horizontal rotations $R_\theta \in SO(2)$ preserve $z$ and the Minkowski rotation average $\int_{SO(2)} R_\theta K\,\frac{d\theta}{2\pi}$ is the unit disk $B$ of perimeter $2\pi$, taking horizontal slices at height $z$ yields
$$
S_{t,z}(\kappa, B) \supset \int_{SO(2)} R_\theta S_{t,z}(\kappa, K)\,\frac{d\theta}{2\pi}.
$$
The right-hand side is a 2D disk of perimeter $P(S_{t,z}(\kappa, K))$, hence area $\frac{P(S_{t,z}(\kappa, K))^2}{4\pi}$. Subtracting $|S_{t,z}(\kappa, K)|_2$ and integrating via the layer-cake identity $2\kappa\int_{\mathbb{R}^3} u^2\,dx = 4\kappa\int_0^1 t\int_{-\infty}^\infty |S_{t,z}|_2\,dz\,dt$ proves (1).

(2) $f_K(s) := C_{\sqrt{s}}(K) = \inf_{u=1 \text{ on } K} \left(\int |\nabla u|^2\,dx + s\int u^2\,dx\right)$ is the infimum of affine functions of $s$, hence concave in $s > 0$. Therefore $f_K'(s) = \frac{C_{\sqrt{s}}'(K)}{2\sqrt{s}}$ is non-increasing in $s$ (hence $C_\kappa'(K)/\kappa$ is non-increasing in $\kappa$), and $f_K(s) - f_K(0) = \int_0^s f_K'(u)\,du \ge s f_K'(s)$, which at $s = \kappa^2$ is $C_\kappa(K) - C_0(K) \ge \frac{\kappa}{2} C_\kappa'(K)$. $\square$

---

## 7. Theorem 5: Exact Conditional Reduction Theorem and Remaining Obstructions

### Theorem 5 (Exact Conditional Reduction)
Suppose the following two analytic inequalities hold for every compact convex plate $K \subset \mathbb{R}^2$ of perimeter $2\pi$:
- **(H1) Zero-screening sharp inequality on intermediate areas:** For every $K$ with $|K|/\pi \in (\frac{3}{25}, 1)$, $C_0(K)^2 \le \frac{64}{3}\left(1 + \frac{2|K|}{\pi}\right)$.
- **(H2) Screening-response monotonicity:** For every $\kappa > 0$, $\Delta'(\kappa) \ge \Delta'(0^+)$.

Then the full PC-91200 conjecture $\Delta'(\kappa) \ge \frac{32}{3\pi^2}\delta$ holds for every compact convex plate $K$ of perimeter $2\pi$ and every $\kappa > 0$.

**Proof.** By Theorem 2(3), $D_0(K) > \frac{32}{3\pi^2}$ already holds unconditionally for $|K|/\pi \in (0, \frac{3}{25}]$. Combining with (H1) gives $\Delta'(0^+) = D_0(K)\delta \ge \frac{32}{3\pi^2}\delta$ for all convex plates $K$ of perimeter $2\pi$. Applying (H2) gives $\Delta'(\kappa) \ge \Delta'(0^+) \ge \frac{32}{3\pi^2}\delta$ for all $\kappa > 0$. $\square$

### Status of (H1) and (H2)
- **Progress on (H1):** Theorem 2 proves $D_0(K) > \frac{8}{\pi^2}$ universally (75% of $\frac{32}{3\pi^2}$; remaining gap $\frac{8}{3\pi^2}$), proves the full 100% sharp bound for all thin plates $|K|/\pi \le \frac{3}{25}$, and [1, Section 22] proves it for all ellipses (independently certified through $x^{20}$ in `P14`). High-accuracy boundary-fitted BEM scans across regular $m$-gons ($m=3,4,5,6,8$), superellipses, stadiums, lenses, cut disks, Reuleaux triangles, and 46 random convex support functions find zero violations; the lowest non-elliptic value observed is $D_0 \approx 1.108$ (stadium $L \approx 1.2$), well above $1.08076$.
- **Progress on (H2):** Theorem 3 proves $\Delta''(0^+) > 0$ for each fixed nondisk ellipse (pointwise; it gives no common screening threshold, see Remark 5.1), and numerical scans across all tested convex families show $D_\kappa(K)$ increasing monotonically from $D_0(K)$ to $2$ as $\kappa$ runs from $0$ to $\infty$.

---

## 8. Sources

1. X. Zhang and Z. Cui, *PC-91200: Is the sharp area coefficient for the screening response of a conducting plate $32/(3\pi^2)$?*, Physics Commons Issue #10754 (https://github.com/OpenRSI-Foundation/physics-commons/issues/10754) and accompanying note `proof.md` at commit `b7a1bac0ab6ffe60979e21ea88ed498d61e191b3` (https://github.com/DelicateNorman/screening-stability/tree/b7a1bac0ab6ffe60979e21ea88ed498d61e191b3).
2. C. Borell, *Hitting probabilities of killed Brownian motion: a study on geometric regularity*, Ann. Sci. Ecole Norm. Sup. (4) 17(3), 451–467 (1984), https://doi.org/10.24033/asens.1480.
3. C. Alvarez and G. Tellez, *Screening of charged spheroidal colloidal particles*, arXiv:1006.1873v1 (2010), https://arxiv.org/abs/1006.1873v1.
4. C. B. Muratov, M. Novaga, and B. Ruffini, *On equilibrium shapes of charged flat drops*, Comm. Pure Appl. Math. 71, 1049–1073 (2018), arXiv:1607.04920, https://arxiv.org/abs/1607.04920.
5. K. Wang and J. Liu, *The sharp quantitative fractional isocapacitary inequality*, arXiv:2612.16692v1 (2026), https://arxiv.org/abs/2612.16692v1.
6. X. Zhang and Z. Cui, *Does screening increase the capacitance advantage of a circular plate at fixed perimeter?*, Physics Commons Issue #8541 (https://github.com/OpenRSI-Foundation/physics-commons/issues/8541), section "Best known result" (statement of $\Delta(\kappa) \ge 2\kappa\delta$).
7. Physics Commons review on Issue #8541, 2026-12-26 (https://github.com/OpenRSI-Foundation/physics-commons/issues/8541#issuecomment-8093703270): Borell [2, Theorem 3.1] with rotation averaging gives $\Delta'(\kappa) \ge 0$ for every admissible $K$ and $\kappa > 0$.
