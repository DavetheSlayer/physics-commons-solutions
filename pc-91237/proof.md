# Certified Quantitative Analysis of Scintillation-Minimizing Telescope Pupils (PC-91237)

## 1. Problem Setup and Notation

Let $D_L = \{x \in \mathbb{R}^2 : |x| \le L\}$ be the closed disk of radius $L > 0$ in propagation length units $\ell = \sqrt{\lambda z / (4\pi)}$. For any Borel probability measure $\mu \in \mathcal{P}(D_L)$, let $\widehat{\mu}(\xi) = \int_{D_L} e^{-i \xi \cdot x}\,d\mu(x)$ and consider the scintillation energy functional
$$
E(\mu) = \int_{\mathbb{R}^2} w(\xi)\,|\widehat{\mu}(\xi)|^2\,d\xi, \qquad w(\xi) := |\xi|^{-11/3}\sin^2(|\xi|^2).
$$
Since $w(\xi) = O(|\xi|^{1/3})$ as $|\xi| \to 0$ and $w(\xi) \le |\xi|^{-11/3}$ as $|\xi| \to \infty$, we have $w \in L^1(\mathbb{R}^2) \cap C(\mathbb{R}^2)$ with $w(\xi) \ge 0$ everywhere and $w(\xi) > 0$ almost everywhere. Hence $E(\mu) = \iint_{D_L \times D_L} K(|x-y|)\,d\mu(x)\,d\mu(y)$, where the continuous, bounded, radial, strictly positive-definite covariance kernel is
$$
K(d) = \int_{\mathbb{R}^2} |\xi|^{-11/3}\sin^2(|\xi|^2) e^{-i\xi \cdot x}\,d\xi = 2\pi \int_0^\infty k^{-8/3}\sin^2(k^2) J_0(k d)\,dk \qquad (d = |x| \ge 0).
$$
Because $E$ is strictly convex on $\mathcal{P}(D_L)$ and rotationally invariant, there is a unique minimizer $\mu_L \in \mathcal{P}(D_L)$, which is rotationally invariant. Writing $G(r, s) = \frac{1}{\pi}\int_0^\pi K(\sqrt{r^2 + s^2 - 2rs\cos\theta})\,d\theta$ for the circle-averaged kernel and $V_\mu(r) = \int_0^L G(r, s)\,d\nu(s)$ for the radial potential of a radial probability measure $\mu$ (with radial pushforward $\nu$ on $[0, L]$), the Euler--Lagrange characterization of $\mu_L$ states that
$$
V_{\mu_L}(r) \ge E(\mu_L) \quad \text{for all } r \in [0, L], \qquad V_{\mu_L}(r) = E(\mu_L) \quad \text{for all } r \in S_L := \operatorname{supp}(\nu_L).
$$
Let $N(L)$ count maximal open gaps $(a, b)$ of width $b - a \ge 1/2$ with $a, b \in S_L$ and $(a, b) \cap S_L = \varnothing$.

This document builds on [the proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md) (X. Zhang and Z. Cui, Issue #11024, fixed commit 95eba9d). Section 4 there gives the Kummer form of $K$, section 5 gives global derivative bounds, section 7 gives the small-pupil rim-only regime (for example $L \le 1/1000$) and a bound on individual gap widths, and section 8 gives the norm-based gap criterion. The kernel in that source is our $K$ divided by the positive constant $C_2$. What this package adds is the evaluation of the integral bound in Theorem 1(2), the differentiated Laplacian formula, the improvement of the rim-only threshold from $1/1000$ to $L_0 = 21/20 = 1.05$, the explicit tail threshold $d \ge 23$ giving $W_{\max} = 46$, the zero-mode estimate, and certified kernel sign intervals.

The earlier accepted submission [#11758](https://github.com/OpenRSI-Foundation/physics-commons/issues/11758) (Y. Sultan Abylkairov) proves that $\sup_{L>0} N(L)$ is finite; it was accepted with the status AI-checked. This package does not prove or use that finiteness result.

---

## 2. Theorem 1: Closed-Form Kummer Kernel, Global Lipschitz Bound, and RKHS/Duality Criteria

**Theorem 1.**
1. *(Kummer representation of $K$ from [the proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md), section 4, and its Laplacian.)* For all $d \ge 0$, with $x = d^2/8$,
$$
K(d) = A_0 \operatorname{Re}\!\left[e^{-5\pi i/12}\,{}_1F_1\!\left(-\frac{5}{6}; 1; -i x\right)\right] - C_2 d^{5/3},
$$
where
$$
A_0 := -\frac{\pi}{2}\Gamma\!\left(-\frac{5}{6}\right) 2^{5/6} > 0, \qquad C_2 := -\pi 2^{-8/3}\frac{\Gamma(-5/6)}{\Gamma(11/6)} > 0.
$$
In particular, $K(0) = A_0 \cos(5\pi/12) \in [4.83864256, 4.83864257]$. Moreover, for all $d > 0$, the 2D radial Laplacian $\Delta K(d) = K''(d) + d^{-1} K'(d)$ satisfies
$$
\Delta K(d) = \frac{5}{12} A_0 \operatorname{Re}\!\left[i e^{-5\pi i/12}\,{}_1F_1\!\left(\frac{1}{6}; 1; -i x\right)\right] - \frac{25}{9} C_2 d^{-1/3}.
$$
2. *(Global Lipschitz regularity.)* For every $d \ge 0$,
$$
|K'(d)| \le L_K := 3\pi\sqrt{3}\,2^{-5/3}\Gamma\!\left(\frac{2}{3}\right) \in [6.96260226, 6.96260227] < \frac{697}{100}.
$$
Consequently, for every Borel probability measure $\mu$ on $\mathbb{R}^2$ (and in particular every radial probability measure on $D_L$), its potential satisfies
$$
|V_\mu(r_1) - V_\mu(r_2)| \le L_K |r_1 - r_2| \le \frac{697}{100}|r_1 - r_2| \qquad \text{for all } r_1, r_2 \ge 0.
$$
Here $L_K$ is an upper bound on the Lipschitz constant, not necessarily the optimal one. [The proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md) already gives a global Lipschitz bound in section 5.

3. *(RKHS gap-exclusion, following [the proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md), section 8, and Cauchy--Schwarz intervening-mass duality.)* Equip signed finite Borel measures on $D_L$ with the positive-definite inner product $\langle \mu, \eta \rangle_H = \int_{\mathbb{R}^2} w(\xi) \widehat{\mu}(\xi)\overline{\widehat{\eta}(\xi)}\,d\xi$ and norm $\|\mu\|_H = \sqrt{\langle \mu, \mu \rangle_H}$. For any radial trial measure $\tilde{\mu} \in \mathcal{P}(D_L)$ with continuum deficit $\delta := E(\tilde{\mu}) - \inf_{r \in [0,L]} V_{\tilde{\mu}}(r) \ge 0$:
   - $\|\tilde{\mu} - \mu_L\|_H^2 \le \delta$ and $E(\mu_L) \le E(\tilde{\mu})$;
   - for all $r \in [0, L]$, $V_{\mu_L}(r) - E(\mu_L) \ge V_{\tilde{\mu}}(r) - E(\tilde{\mu}) - \sqrt{G(r, r)\,\delta}$;
   - for any closed subset $F \subset [0, L]$ and any radial measure $\sigma \in \mathcal{P}(D_L)$ with $m_F := \inf_{r \in F} V_\sigma(r) > 0$,
     $$
     \inf_{\operatorname{supp}(\nu) \subset F} E(\mu) \ge \frac{m_F^2}{E(\sigma)}.
     $$
     In particular, if $m_F^2 / E(\sigma) > E(\tilde{\mu})$, then $S_L \cap ([0, L] \setminus F) \ne \varnothing$.

### Proof of Theorem 1

**Part 1.** The formula for $K$ is the Kummer representation of [the proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md), section 4, rescaled by $C_2$. We include a derivation. Write $\sin^2(k^2) = \frac{1}{2}\operatorname{Re}(1 - e^{2ik^2})$. For $\operatorname{Re}(a) > 0$, consider $I(a, d) := \int_0^\infty k^{-8/3}(1 - e^{-a k^2}) J_0(k d)\,dk$. Expanding $J_0(k d)$ in power series for the Gaussian term and evaluating the Mellin--Hankel integral (DLMF 10.22.43 and 10.22.54) gives
$$
I(a, d) = -\frac{1}{2}\Gamma\!\left(-\frac{5}{6}\right) a^{5/6} {}_1F_1\!\left(-\frac{5}{6}; 1; -\frac{d^2}{4a}\right) + 2^{-8/3}\frac{\Gamma(-5/6)}{\Gamma(11/6)} d^{5/3}.
$$
Since $k^{-8/3}(1 - e^{-ak^2}) J_0(kd)$ is uniformly integrable on $(0, \infty)$ for $\operatorname{Re}(a) \ge 0$ with $a \ne 0$, analytic continuation to $a = -2i = 2e^{-i\pi/2}$ yields $a^{5/6} = 2^{5/6} e^{-5\pi i/12}$ and $-d^2/(4a) = -i d^2 / 8 = -i x$. Multiplying $\operatorname{Re}(I(-2i, d))$ by $\pi$ yields the stated formula for $K(d)$.

For $\Delta K(d)$, apply $\Delta = \partial_d^2 + d^{-1}\partial_d$ termwise to the entire power series ${}_1F_1(a; 1; -id^2/8) = \sum_{n=0}^\infty \frac{(a)_n}{(n!)^2}(-i/8)^n d^{2n}$. Using $\Delta(d^{2n}) = 4n^2 d^{2n-2}$, the $n=0$ term vanishes and shifting $m = n-1$ gives
$$
\Delta\left[{}_1F_1\!\left(a; 1; -\frac{i d^2}{8}\right)\right] = -\frac{i a}{2}\,{}_1F_1\!\left(a+1; 1; -\frac{i d^2}{8}\right).
$$
Substituting $a = -5/6$ gives $-i a / 2 = \frac{5}{12} i$, while $\Delta(d^{5/3}) = (5/3)^2 d^{-1/3} = \frac{25}{9} d^{-1/3}$.

**Part 2.** Differentiating $K(d) = 2\pi \int_0^\infty k^{-8/3}\sin^2(k^2) J_0(kd)\,dk$ under the integral sign (justified by dominated convergence since $|J_0'(u)| = |J_1(u)| \le 1$ and $k^{-5/3}\sin^2(k^2) \in L^1(0,\infty)$) gives
$$
|K'(d)| \le 2\pi \int_0^\infty k^{-5/3}\sin^2(k^2)\,dk = \pi \int_0^\infty k^{-5/3}(1 - \cos(2k^2))\,dk.
$$
Substituting $u = 2k^2$ ($k = (u/2)^{1/2}$, $dk = 2^{-3/2} u^{-1/2} du$) yields
$$
\pi \cdot 2^{5/6} \cdot 2^{-3/2} \int_0^\infty u^{-4/3}(1 - \cos u)\,du = \pi 2^{-2/3} \left(-\Gamma\!\left(-\frac{1}{3}\right)\cos\frac{\pi}{6}\right) = 3\pi\sqrt{3}\,2^{-5/3}\Gamma\!\left(\frac{2}{3}\right) = L_K,
$$
using $\Gamma(-1/3) = -3\Gamma(2/3)$ and $\cos(\pi/6) = \sqrt{3}/2$. To evaluate the integral in $u$, let $s=-1/3$ and, for $\varepsilon>0$, consider
$$
\int_0^\infty u^{s-1}\left(e^{-au}-e^{-bu}\right)\,du, \qquad a=\varepsilon,\quad b=\varepsilon-i.
$$
Integrating by parts, with vanishing boundary terms, turns this into
$$
\frac{1}{s}\int_0^\infty u^{s}\left(a e^{-au}-b e^{-bu}\right)\,du
=\frac{\Gamma(s+1)}{s}\left(a^{-s}-b^{-s}\right)
=\Gamma(s)\left(\varepsilon^{-s}-(\varepsilon-i)^{-s}\right).
$$
Taking real parts, this gives $\int_0^\infty u^{-4/3}e^{-\varepsilon u}(1-\cos u)\,du$. Its nonnegative integrand increases to $u^{-4/3}(1-\cos u)$ as $\varepsilon \downarrow 0$, so monotone convergence applies. On the right, $\varepsilon^{-s}=\varepsilon^{1/3}\to 0$ and $(\varepsilon-i)^{-s}\to e^{-i\pi/6}$. Taking real parts gives the stated value. The previous version incorrectly wrote the combined power as $2^{-7/3}$; the correct power is $2^{-2/3}\cdot 2^{-1}=2^{-5/3}$.

For any $r_1, r_2, s \ge 0$ and $\theta \in [0, \pi]$, the triangle inequality gives $|\sqrt{r_1^2 + s^2 - 2r_1 s\cos\theta} - \sqrt{r_2^2 + s^2 - 2r_2 s\cos\theta}| \le |r_1 - r_2|$, so $|G(r_1, s) - G(r_2, s)| \le L_K |r_1 - r_2|$, and integrating against $\nu$ gives $|V_\mu(r_1) - V_\mu(r_2)| \le L_K |r_1 - r_2|$.

**Part 3.** The norm-based comparison of a trial measure with the minimizer, and its use to exclude support, is due to [the proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md), section 8. The argument below writes that criterion in radial form with $\sqrt{G(r,r)}$ in place of $\sqrt{K(0)}$, and adds the Cauchy--Schwarz lower bound for measures supported in $F$. Since $\mu_L$ minimizes $E$, we have $\langle \mu_L, \tilde{\mu} - \mu_L \rangle_H = \int V_{\mu_L}\,d\tilde{\mu} - E(\mu_L) \ge 0$. Also $\langle \tilde{\mu}, \tilde{\mu} - \mu_L \rangle_H = E(\tilde{\mu}) - \int V_{\tilde{\mu}}\,d\mu_L \le E(\tilde{\mu}) - \inf_{[0,L]} V_{\tilde{\mu}} = \delta$. Subtracting yields $\|\tilde{\mu} - \mu_L\|_H^2 = \langle \tilde{\mu} - \mu_L, \tilde{\mu} - \mu_L \rangle_H \le \delta$. By Cauchy--Schwarz against the uniform circle measure $\sigma_r$ of radius $r$ (which has $\|\sigma_r\|_H^2 = G(r, r)$), $|V_{\tilde{\mu}}(r) - V_{\mu_L}(r)| = |\langle \sigma_r, \tilde{\mu} - \mu_L \rangle_H| \le \sqrt{G(r, r)}\,\|\tilde{\mu} - \mu_L\|_H \le \sqrt{G(r, r)\,\delta}$. Since $E(\mu_L) \le E(\tilde{\mu})$, this yields $V_{\mu_L}(r) - E(\mu_L) \ge V_{\tilde{\mu}}(r) - E(\tilde{\mu}) - \sqrt{G(r, r)\,\delta}$. Finally, for any radial $\mu$ with $\operatorname{supp}(\nu) \subset F$, $m_F \le \int_F V_\sigma\,d\nu = \langle \sigma, \mu \rangle_H \le \sqrt{E(\sigma) E(\mu)}$, whence $E(\mu) \ge m_F^2 / E(\sigma)$. $\square$

---

## 3. Theorem 2: Explicit Small-Pupil Rim-Only Regime $0 < L \le 21/20$

**Theorem 2.** *For every $d \in (0, 21/10]$, $\Delta K(d) < 0$ (with certified upper bound $\Delta K(d) \le -0.014303$), $\Delta K(d) < 0$ also on $[21/10, 212/100]$, and the first zero of $\Delta K(d)$ lies in $[212/100, 213/100]$. Consequently, for every pupil radius $0 < L \le 21/20 = 1.05$, the unique minimizer $\mu_L$ is the uniform measure $\sigma_L$ on the outer rim $\partial D_L$; hence $S_L = \{L\}$ and $N(L) = 0$.*

### Proof of Theorem 2

The superharmonicity argument for small rim-only pupils is that of [the proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md), section 7, which shows that $L \le 1/1000$ suffices; the interval certificate below extends the range to $L \le 21/20$.

Let $0 < L \le 21/20$. For any $x \in D_L$ and $y \in \partial D_L$, we have $|x - y| \le |x| + |y| \le 2L \le 21/10$. On $(0, 1/4]$, $x = d^2/8 \in (0, 1/128]$ and `verify_certificate.py` certifies that the smooth part $\Delta H(d)$ satisfies $\Delta H(d) - \frac{25}{9} C_2 (1/4)^{-1/3} < 0$; since $-d^{-1/3} \le -(1/4)^{-1/3}$ on $(0, 1/4]$, we obtain $\Delta K(d) < 0$ for all $d \in (0, 1/4]$. On $[1/4, 21/10]$, `verify_certificate.py` covers $[5/20, 42/20]$ with 37 uniform dyadic interval cells of width $1/20$ and certifies $\Delta K(d) \le -0.014303 < 0$ on every cell.

Therefore, for every $y \in \partial D_L$, the function $x \mapsto K(|x - y|)$ is strictly superharmonic on the open disk $D_L^\circ$ (smooth and strictly superharmonic away from $y$, continuous up to $\partial D_L$). Averaging over $y \in \partial D_L$ with respect to $\sigma_L$ shows that the rim potential $u_L(x) = V_{\sigma_L}(|x|) = G(|x|, L)$ is continuous on $D_L$ and strictly superharmonic on $D_L^\circ$ (its Laplacian at any $x \in D_L^\circ$ is $\int_{\partial D_L} \Delta K(|x-y|)\,d\sigma_L(y) < 0$). By the minimum principle for superharmonic functions, $u_L(x) > \min_{\partial D_L} u_L = G(L, L) = E(\sigma_L)$ for all $x \in D_L^\circ$. Thus $\sigma_L$ satisfies the Euler--Lagrange optimality condition $V_{\sigma_L}(r) \ge E(\sigma_L)$ on $[0, L]$ with equality solely at $r = L$. By uniqueness of the minimizer, $\mu_L = \sigma_L$, $S_L = \{L\}$, and $N(L) = 0$. Finally, `verify_certificate.py` certifies $\Delta K(212/100) < 0 < \Delta K(213/100)$, giving a sign change. To exclude an earlier zero, it also covers $[21/10, 212/100]$ with 4 direct interval cells of width $1/200$, on each of which $\Delta K(d) < -0.0007$. Combined with the checks on $(0, 21/10]$, this gives $\Delta K(d) < 0$ for all $d \in (0, 212/100]$. By continuity, $\Delta K$ has a zero in $(2.12, 2.13)$, and its first positive zero lies there. $\square$

---

## 4. Theorem 3: Explicit Negative-Covariance Tail $d \ge 23$ and Universal Gap-Width Bound $W_{\max} = 46$

**Theorem 3.** *For all $d \ge 23$,*
$$
d^{7/3} K(d) \le -0.126224 < 0.
$$
*Consequently, for every pupil radius $L > 0$, every open gap $(a, b) \subset [0, L] \setminus S_L$ has width $b - a < 46$ (and in fact every open disk of radius $23$ contained in $D_L$ intersects $\operatorname{supp}(\mu_L)$).*

### Proof of Theorem 3

Let $a = -5/6$, $x = d^2/8 > 0$, and $z = -i x$ (with $\arg z = -\pi/2$, $-z = i x$ with $\arg(-z) = +\pi/2$). By the Kummer--Tricomi connection formula (DLMF 13.2.42),
$$
{}_1F_1(a; 1; z) = \frac{e^{-i\pi a}}{\Gamma(1-a)} U(a, 1, z) + \frac{e^{i\pi(1-a)}}{\Gamma(a)} e^z U(1-a, 1, -z).
$$
For $U(-5/6, 1, z)$, the three-term contiguous recurrence (DLMF 13.3.7 with $b=1$) gives
$$
U\!\left(-\frac{5}{6}, 1, z\right) = \left(z - \frac{2}{3}\right) U\!\left(\frac{1}{6}, 1, z\right) - \frac{1}{36} U\!\left(\frac{7}{6}, 1, z\right).
$$
Now for any $\alpha > 0$ and $w = \mp i x$ ($x > 0$), rotate the integration ray in the Tricomi Laplace integral $U(\alpha, 1, w) = \frac{1}{\Gamma(\alpha)} \int_0^\infty e^{-w t} t^{\alpha - 1}(1+t)^{-\alpha}\,dt$ (DLMF 13.4.4) to $t = \pm i u$ ($u \ge 0$), so $e^{-w t} = e^{-x u}$ decays exponentially and monotonically on $[0, \infty)$:
$$
U(\alpha, 1, \mp i x) = \frac{(\pm i)^\alpha}{\Gamma(\alpha)} \int_0^\infty e^{-x u} u^{\alpha - 1} (1 \pm i u)^{-\alpha}\,du.
$$
By Taylor's theorem with integral remainder applied to $g(u) = (1 \pm i u)^{-\alpha}$ at $u = 0$, for every integer $N \ge 1$ and every $u \ge 0$, since $|g^{(N)}(u)| = (\alpha)_N (1 + u^2)^{-(\alpha+N)/2} \le (\alpha)_N$,
$$
\left|(1 \pm i u)^{-\alpha} - \sum_{n=0}^{N-1} \frac{(\alpha)_n}{n!}(\mp i u)^n\right| \le \frac{(\alpha)_N}{N!} u^N.
$$
Integrating against $e^{-x u} u^{\alpha-1} du$ and using $\int_0^\infty e^{-xu} u^{\alpha+n-1}\,du = \Gamma(\alpha+n) x^{-\alpha-n} = \Gamma(\alpha)(\alpha)_n x^{-\alpha-n}$ yields the exact remainder bound
$$
U(\alpha, 1, \mp i x) = (\pm i)^\alpha x^{-\alpha} \left(\sum_{n=0}^{N-1} \frac{((\alpha)_n)^2}{n!} (\mp i)^n x^{-n} + R_{\alpha, N}(x)\right), \qquad |R_{\alpha, N}(x)| \le \frac{((\alpha)_N)^2}{N!} x^{-N}.
$$

Apply this with $(\alpha, N) = (1/6, 4)$ and $(7/6, 3)$ in Branch 1, and $(\alpha, N) = (11/6, 1)$ in Branch 2:
- In Branch 1, the $m=0$ power $x^{5/6}$ cancels $-C_2 d^{5/3}$ identically; the $m=1$ and $m=3$ terms are purely imaginary and vanish upon taking real parts; the $m=2$ term yields $-C_0 d^{-7/3}$ with $C_0 = \frac{50}{81} C_2 \in [2.16873526, 2.16873527]$; and the $m=4$ term plus the exact remainders $R_{1/6, 4}$ and $R_{7/6, 3}$ contribute terms of order $O(x^{-2})$ and $O(x^{-3})$ to $d^{7/3} K(d)$.
- In Branch 2, $|e^z| = 1$, $\Gamma(-5/6)$ cancels $\Gamma(a)$, and $|U(11/6, 1, ix)| \le x^{-11/6}(1 + \frac{121}{36} x^{-1})$, contributing at most $8\pi 2^{1/3} x^{-2/3}(1 + \frac{121}{36} x^{-1})$ to $d^{7/3} K(d)$.

Every positive term in the resulting upper bound for $d^{7/3} K(d)$ is strictly decreasing in $x = d^2/8$ (and hence in $d$). Evaluating this monotone upper bound at $d = 23$ ($x = 529/8$), `verify_certificate.py` certifies $d^{7/3} K(d) \le -0.126224 < 0$ for all $d \ge 23$.

A uniform bound on individual gap widths, of the form $b-a<2D$ for some unspecified $D$, was already proved by the same midpoint argument in [the proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md), section 7; the computation above makes $D=23$ explicit.

Finally, suppose $(a, b) \subset [0, L] \setminus S_L$ were an open gap of width $b - a \ge 46$, and let $m = (a+b)/2 \in (0, L)$. For any $x \in D_L$ with $|x| = m$ and any $y \in \operatorname{supp}(\mu_L)$, the reverse triangle inequality gives $|x - y| \ge ||x| - |y|| \ge (b-a)/2 \ge 23$, so $K(|x-y|) < 0$ everywhere on $\operatorname{supp}(\mu_L)$. Integrating against $\mu_L$ yields $V_{\mu_L}(m) < 0 < E(\mu_L)$, contradicting the Euler--Lagrange optimality condition $V_{\mu_L}(m) \ge E(\mu_L)$. Hence $b - a < 46$. $\square$

---

## 5. Theorem 4: Spectral Zero-Mode Structure and Certified Kernel Sign-Change Profile

**Theorem 4.**
1. *(Uniformly bounded energy of radial zero-modes.)* For every integer $m \ge 1$, the truncated radial Bessel mode $\phi_{m, L}(x) := J_0(\sqrt{m\pi}|x|)\,\mathbf{1}_{|x| \le L}$ satisfies $E(\phi_{m, L}) = O_m(1)$ uniformly as $L \to \infty$, whereas $\|\phi_{m, L}\|_{L^2(D_L)}^2 = \Theta_m(L)$.
2. *(Certified sign-change structure of $K(d)$ on $[0, 23]$.)* The kernel $K(d)$ is not eventually negative after its first zero:
   - $K(d) > 0$ for all $d \in [0, 293/100]$, and its first zero lies in $[293/100, 294/100]$ ($K(2.93) > 0 > K(2.94)$);
   - $K(d) < 0$ for all $d \in [3, 55/10]$;
   - $K(64/10) \in [0.087193, 0.087194] > 0$ (certified second positive lobe);
   - $K(d) < 0$ permanently for all $d \ge 23$ (Theorem 3).

### Proof of Theorem 4

**Part 1.** The 2D Fourier transform of $\phi_{m, L}$ is given by Lommel's integral:
$$
\widehat{\phi_{m, L}}(k) = 2\pi \int_0^L r J_0(\sqrt{m\pi} r) J_0(k r)\,dr = 2\pi L \frac{k J_0(\sqrt{m\pi} L) J_1(k L) - \sqrt{m\pi} J_1(\sqrt{m\pi} L) J_0(k L)}{k^2 - m\pi}.
$$
Using the standard uniform Bessel bound $|J_\nu(u)| \le C (1 + u)^{-1/2}$ ($\nu \in \{0, 1\}$), the numerator has magnitude $O_m(1 + k^{1/2} L^{-1/2})$ for $k \ge 1/L$ and $O_m(L^{1/2})$ near $k = 0$. Crucially, the spectral weight $w(k) = k^{-11/3}\sin^2(k^2)$ vanishes quadratically at $k = \sqrt{m\pi}$: $|\sin(k^2) / (k^2 - m\pi)| \le 1$ for all $k > 0$. Therefore, on $[1/L, \infty)$, $k^{-8/3}\sin^2(k^2) |\widehat{\phi_{m, L}}(k)|^2 = O_m(k^{-8/3})$ uniformly in $L$, which is integrable at $\infty$, while on $[0, 1/L]$ the integrand is $O_m(k^{4/3} L) = O_m(L^{-4/3})$ over length $1/L$. Hence $E(\phi_{m, L}) = 2\pi \int_0^\infty k^{-8/3}\sin^2(k^2)|\widehat{\phi_{m,L}}(k)|^2\,dk = O_m(1)$ uniformly as $L \to \infty$. By contrast, $\int_{D_L} J_0(\sqrt{m\pi}|x|)^2\,dx = \pi L^2 (J_0(\sqrt{m\pi}L)^2 + J_1(\sqrt{m\pi}L)^2) = \Theta_m(L)$.

**Part 2.** First we show that $K$ is strictly decreasing on $[0, 2.93]$. Differentiating the series for ${}_1F_1\!\left(-\frac{5}{6}; 1; -i d^2/8\right)$ termwise, for $d>0$,
$$
K'(d) = \frac{5}{24} A_0 d\,\operatorname{Re}\!\left[i e^{-5\pi i/12}\,{}_1F_1\!\left(\frac{1}{6}; 2; -i x\right)\right] - \frac{5}{3} C_2 d^{2/3}, \qquad x=d^2/8.
$$
Indeed, differentiating the $n$-th series term and shifting $m=n-1$, then using $(2)_m=(m+1)!$, gives the coefficient $(-i/4)(-5/6)=5i/24$. Dividing by $d^{2/3}>0$ gives a function that extends continuously to $d=0$. On the six cells $[0,1/2]$, $[1/2,1]$, $[1,3/2]$, $[3/2,2]$, $[2,5/2]$ and $[5/2,293/100]$, `verify_certificate.py` evaluates this divided function by direct interval arithmetic and certifies $K'(d)/d^{2/3} \le -0.395067 < 0$. The series is summed over $m<36$; the remaining terms are bounded by a geometric series, since for $m \ge 36$ the ratio of successive term magnitudes is at most $x/37$. Since $K$ is continuous at $0$, $K(d) \ge K(293/100)$ for all $d \in [0, 2.93]$.

Verified directly by `verify_certificate.py` using 96-bit dyadic rational intervals: $K(293/100) \in [0.000156, 0.000157] > 0$, $K(294/100) \in [-0.008919, -0.008918] < 0$, 142 Lipschitz-covered cells on $[3, 5.5]$ (20 cells of width $1/100$ on $[3.0, 3.2]$, 72 cells of width $1/40$ on $[3.2, 5.0]$, and 50 cells of width $1/100$ on $[5.0, 5.5]$), using the corrected constant $L_K$, certifying $K(d) < 0$ on $[3, 5.5]$, and $K(64/10) \in [0.087193, 0.087194] > 0$. Thus $K(d)>0$ on $[0,2.93]$, and continuity gives a zero in $(2.93,2.94)$, which is the first zero of $K$. $\square$

---

## 6. Theorem-to-Check Mapping

| Theorem / Result | Verification in `verify_certificate.py` | Exact Checks |
|---|---|---|
| Theorem 1 ($\pi$, $\Gamma(1/6)$, $\Gamma(2/3)$, $K(0)$, $L_K < 697/100$) | Section 1 (5 constant checks + 2 checks of the substitution) | 7 |
| Theorem 2 ($\Delta K < 0$ on $(0, 21/10]$ and $[21/10, 212/100]$, first zero in $[2.12, 2.13]$) | Section 2 (1 analytic near-origin + 37 cells + 6 extension checks + 1 bracket) | 45 |
| Theorem 3 ($m=0$ cancellation, $m=2$ exact rational $-25/2592$, $C_0$, monotone tail at $d=23$) | Section 3 | 5 |
| Theorem 4 ($K' < 0$ and $K > 0$ before $2.93$, first zero of $K$ in $[2.93, 2.94]$, $K < 0$ on $[3, 5.5]$, $K(6.4) > 0$) | Section 4 (1 bracket + 7 derivative checks + 142 Lipschitz cells + 1 coverage check + 1 positive lobe) | 152 |
| Adversarial Negative Controls (NC1--NC14) | Section 5 | 14 |
| **Total** | `python3 verify_certificate.py` | **209 exact checks + 14 negative controls** |

NC7--NC10 reject the superseded exponent, the superseded value of the bounding integral, and the two superseded cells $[5.10, 5.15]$ and $[5.15, 5.20]$. The fact that the bounding integral exceeds $439/100$ does not by itself show that $|K'|$ exceeds $439/100$; it only means that the former argument did not prove that bound. NC11--NC14 test extensions of the first-zero certificates beyond their ranges and a partition with a missing cell.

## 7. Relation to Previous Work and the Gap-Count Question

- [The proposers' proof](https://github.com/DelicateNorman/scintillation-rim-weight/blob/95eba9db5784f36385bf676315dfac90bf6d1330/proof.md): section 4 (Kummer form), section 5 (Laplacian and global derivative bounds), section 7 (rim-only regime for $L \le 1/1000$ and bounded individual gap widths), and section 8 (norm-based gap criterion).
- [#11758](https://github.com/OpenRSI-Foundation/physics-commons/issues/11758), the earlier accepted submission by Y. Sultan Abylkairov: proves that $\sup_{L>0} N(L) < \infty$. Its accepted status is AI-checked. This package does not independently reproduce that proof and does not depend on it.
