# Disproof of PC-91247: Centrally Symmetric Convex Hexagons Strictly Beat All Kites and Isosceles Triangles at High Anisotropy

*Filing note (Revision 2, 2026-12-28).* This work answers the question of proposal #11157, accepted as PC-91247. It was first filed in Physics Commons issue #12113 under the wrong number PC-91040, which is a different problem (#9296, on three-dimensional added mass and Stokes pressure drag); nothing here concerns PC-91040. The mathematics is unchanged from the original filing. Section 10 explains how this submission relates to #12276.

## 1. Problem Statement and Main Result

Let $K \subset \mathbb{R}^2$ be a compact convex body with nonempty interior immersed in an unbounded, incompressible, inviscid planar fluid of unit density, at rest at infinity with zero circulation. Following Zhang and Cui (PC-91247, issue #11157), let $m_+ \ge m_- > 0$ be the principal translational added masses, and let
$$
I_K = \min_{p \in \mathbb{R}^2} E_K\big((x - p)^\perp\big)
$$
be the reduced added moment of inertia. Define the scale-invariant anisotropy and reduced rotational inertia
$$
m = \frac{m_+ + m_-}{2}, \qquad r = \frac{m_+ - m_-}{2m} \in [0, 1), \qquad R = \frac{\pi I_K}{m^2}.
$$
Let $\mathcal{F}$ denote the comparison family consisting of all compact convex kites (quadrilaterals symmetric about one diagonal, including rhombi) and all isosceles triangles.

**Question (PC-91247).** *For every compact convex section $K \subset \mathbb{R}^2$ with nonempty interior, does there exist $P \in \mathcal{F}$ with exactly the same $(m_+, m_-)$ and $I_P \ge I_K$?*

**Answer.** **No.** We construct an explicit one-parameter family of centrally symmetric convex hexagons $H_{h, s}$ ($h \in (0, 1)$, $s = 1249/1250$) and prove that there exists $r_0 \in (0, 1)$ such that for every anisotropy $r \in (r_0, 1)$, the hexagon $H_{h(r), 1249/1250}$ satisfies $r(H_{h(r), 1249/1250}) = r$ and
$$
R\big(H_{h(r), 1249/1250}\big) > \sup_{\substack{P \in \mathcal{F} \\ r(P) = r}} R(P).
$$
Scaling $H_{h(r), 1249/1250}$ to match any prescribed $m_+ > m_- > 0$ with $(m_+ - m_-)/(m_+ + m_-) \in (r_0, 1)$ yields a compact convex section strictly beating every matching convex kite and every matching isosceles triangle.

**Mechanism.** As $r \to 1^-$ (slender bodies approaching a line segment, where $R \to 1/2$), the optimal kite/isosceles branch is the slender rhombus, which satisfies the exact closed-form scaling
$$
\lim_{r \to 1^-} \frac{R_{\text{rhomb}}(r) - 1/2}{\sqrt{1 - r}} = \frac{1}{3\sqrt{\ln 2}} \approx 0.40037414.
$$
Slightly splitting the two obtuse vertices of the slender rhombus at $z = \pm i$ by a small angle $a > 0$ ($s = \cos(2a)$) produces a centrally symmetric convex hexagon whose numerator $(b_4/\delta)$ drops by only $O(a^2)$, while its weighted coefficient norm $I(s) = 1 + \sum_{m \ge 2} (2m-1)\tilde{b}_{2m}(s)^2$ drops by $O(a^2 \ln(1/a))$ due to smoothing the boundary poles of the limiting Caratheodory function $Q(z) = (1-z^2)/(1+z^2)$ at $z = \pm i$. At the concrete rational parameter $s = 1249/1250$ ($a \approx 0.0200$), we certify with pure rational arithmetic that
$$
\lim_{h \to 1^-} \left(\frac{R(H_{h, 1249/1250}) - 1/2}{\sqrt{1 - r(H_{h, 1249/1250})}}\right)^2 > \frac{16035}{100000} > \frac{16034}{100000} > \limsup_{\substack{P \in \mathcal{F} \\ r(P) \to 1^-}} \left(\frac{R(P) - 1/2}{\sqrt{1 - r(P)}}\right)_+^2.
$$

---

## 2. Exterior Conformal Map Setup (Following Zhang and Cui)

Identify $\mathbb{R}^2$ with $\mathbb{C}$. Translate and rescale $K$ so its normalized exterior conformal map is
$$
f(\zeta) = \zeta F(1/\zeta), \qquad F(z) = 1 + \sum_{n \ge 2} b_n z^n, \qquad D(z) = f'(1/z) = 1 - \sum_{n \ge 2} (n - 1) b_n z^n,
$$
where $b_1 = 0$. Setting $P = 1 - z D'/D$ and $w = (P - 1)/(P + 1)$, exterior convexity holds if and only if $\operatorname{Re} P(z) > 0$ on $\mathbb{D} = \{|z| < 1\}$, equivalently $|w(z)| < 1$ on $\mathbb{D}$ with $w(z) = h z^2 + O(z^3)$ ($h = b_2$) and
$$
-z D'(z) = w(z)\big(2 D(z) - z D'(z)\big), \qquad D(0) = 1.
\tag{2.1}
$$
Every compact convex body satisfies the coefficient budget (Zhang and Cui, Eq. (1))
$$
\sum_{n \ge 2} (n - 1)^3 |b_n|^2 \le 1.
\tag{2.2}
$$
With $d = \sum_{n \ge 2} (n - 1) |b_n|^2$, $H = 1 + d \in [1, 2)$, $h = b_2$,
$$
Y_n = b_n + \sum_{j \ge 2} \overline{b_j} b_{j+n} \quad (n \ge 1), \qquad
S = \sum_{n \ge 1} n |Y_n|^2, \qquad
L = Y_1 + \sum_{n \ge 1} n \overline{Y_n} b_{n+1},
$$
the observables are
$$
r = \frac{2 |h|}{H}, \qquad R = \frac{1}{H^2}\left[S - \frac{H|L|^2 - 2\operatorname{Re}(\bar{h} L^2)}{H^2 - 4|h|^2}\right].
\tag{2.3}
$$
Because $H > 2|h|$, the subtracted pivot-loss term is always nonnegative:
$$
\frac{H|L|^2 - 2\operatorname{Re}(\bar{h} L^2)}{H^2 - 4|h|^2} \ge \frac{(H - 2|h|)|L|^2}{H^2 - 4|h|^2} = \frac{|L|^2}{H + 2|h|} \ge 0,
$$
and vanishes identically whenever $K$ is centrally symmetric ($b_{2k+1} = 0$ for all $k \ge 0$, which forces $Y_{2k+1} = 0$ and $L = 0$).

By Zhang and Cui's exhaustive parameterization of $\mathcal{F}$ (Eq. (2)), every convex kite or isosceles triangle $P \in \mathcal{F}$ is represented up to similarity by $(h, t) \in (-1, 1) \times [0, 1]$ with $c = t(1 + h)$ and
$$
w_{h, t}^{\mathcal{F}}(z) = z^2 \frac{h + c z + z^2}{1 + c z + h z^2}.
\tag{2.4}
$$
Here $t = 0$ is a rhombus, $0 < t < 1$ is a strict kite, and $t = 1$ is an isosceles triangle.

---

## 3. Proposition 1: The Centrally Symmetric Convex Hexagon Family $H_{h, s}$

**Proposition 1.** *For any $h \in (0, 1)$ and $s \in (0, 1)$, set $c = s(1 + h)$ and $q = 1 - h + c = (1 + s) - (1 - s)h$. Define*
$$
w_{h, s}(z) = z^2 \frac{h + c z^2 + z^4}{1 + c z^2 + h z^4}, \qquad
D_{h, s}(z) = (1 - z^2)^{\alpha} (1 + q z^2 + z^4)^{\gamma},
\tag{3.1}
$$
*where*
$$
\alpha = \frac{(1 + h)(1 + s)}{3 + s - h(1 - s)}, \qquad
\gamma = \frac{1 - h}{3 + s - h(1 - s)}.
\tag{3.2}
$$
*Then:*
1. *$|w_{h, s}(z)| < 1$ on $\mathbb{D}$ with $w_{h, s}(z) = h z^2 + O(z^4)$, and $D_{h, s}$ is the unique holomorphic solution of (2.1) with $D_{h, s}(0) = 1$.*
2. *$\alpha \in (0, 1)$, $\gamma \in (0, 1/2)$, $\alpha + 2\gamma = 1$, and $q \in (0, 2)$. Consequently $D_{h, s}$ defines a compact, centrally symmetric convex hexagon $H_{h, s} \subset \mathbb{R}^2$ with nonempty interior, six distinct prevertices $\pm 1, \pm e^{\pm i\phi}$ ($\cos(2\phi) = -q/2 \in (-1, 0)$), exterior turning angles $\alpha\pi$ at $\pm 1$ and $\gamma\pi$ at $\pm e^{\pm i\phi}$, and $L(H_{h, s}) = 0$.*
3. *For fixed $s \in (0, 1)$, $h \mapsto r(H_{h, s})$ is continuous on $(0, 1)$.*

*Proof.*
1. Write $g_s(z) = z^2 \frac{s + z^2}{1 + s z^2}$. Since $|s| < 1$, $g_s$ is a degree-4 finite Blaschke product mapping $\mathbb{D}$ into $\mathbb{D}$ with $g_s(0) = 0$. Composing with the disk automorphism $u \mapsto (h + u)/(1 + h u)$ ($h \in (0, 1)$) gives
$$
z^2 \frac{h + g_s(z)}{1 + h g_s(z)} = z^2 \frac{h(1 + s z^2) + z^2(s + z^2)}{(1 + s z^2) + h z^2(s + z^2)} = z^2 \frac{h + s(1+h)z^2 + z^4}{1 + s(1+h)z^2 + h z^4} = w_{h, s}(z).
$$
Hence $|w_{h, s}(z)| < 1$ on $\mathbb{D}$ and $w_{h, s}(z) = h z^2 + O(z^4)$.

For the ODE (2.1), set $u = z^2$. Direct polynomial expansion gives
$$
(1 + c u + h u^2) - u(h + c u + u^2) = 1 + (c - h)u + (h - c)u^2 - u^3 = (1 - u)(1 + q u + u^2),
$$
since $q = 1 - h + c$. Thus
$$
\frac{2 w_{h, s}(z)}{1 - w_{h, s}(z)} = \frac{2 u (h + c u + u^2)}{(1 - u)(1 + q u + u^2)}.
$$
On the other hand, logarithmic differentiation of $D_{h, s}(z) = (1 - u)^\alpha (1 + q u + u^2)^\gamma$ gives
$$
-\frac{z D'_{h, s}(z)}{D_{h, s}(z)} = \frac{2 u \alpha}{1 - u} - \frac{2 u \gamma (q + 2 u)}{1 + q u + u^2} = \frac{2 u \big[\alpha(1 + q u + u^2) - \gamma(q + 2 u)(1 - u)\big]}{(1 - u)(1 + q u + u^2)}.
$$
Using $\alpha + 2\gamma = 1$, $2 + q = 3 + s - h(1 - s)$, and $\alpha = (1 + h + c)/(2 + q)$, the bracketed quadratic evaluates to:
- $u^2$-coefficient: $\alpha + 2\gamma = 1$;
- $u^0$-coefficient: $\alpha - \gamma q = \frac{(1+h)(1+s) - (1-h)(1-h+s+sh)}{3+s-h(1-s)} = \frac{h(3+s-h+hs)}{3+s-h(1-s)} = h$;
- $u^1$-coefficient: $\alpha q - \gamma(2 - q) = \frac{(1+h)(1+s)q - (1-h)(2-q)}{3+s-h(1-s)} = \frac{s(1+h)(3+s-h+hs)}{3+s-h(1-s)} = c$.
(Also independently verified in verify_certificate.py, Check 1.) Hence $-z D'_{h,s}/D_{h,s} = 2 w_{h,s}/(1 - w_{h,s})$, which is equivalent to (2.1), with $D_{h,s}(0) = 1$.

2. For $h, s \in (0, 1)$, $3 + s - h(1 - s) > 2 + 2s > 0$, so $\alpha > 0$, $\gamma > 0$, and $\alpha + 2\gamma = \frac{(1+h)(1+s) + 2(1-h)}{3+s-h(1-s)} = 1$. Moreover $q = 2s + (1-s)(1-h) \in (2s, 1+s) \subset (0, 2)$, so $1 + q z^2 + z^4$ has four distinct simple roots $\pm e^{\pm i\phi}$ on $\mathbb{T}$ disjoint from $\pm 1$. Since $D_{h,s}$ is even in $z$, $D'_{h,s}(0) = 0$ ($b_1 = 0$), all odd $b_{2k+1} = 0$, $H_{h,s}$ is centrally symmetric, and $L(H_{h,s}) = 0$. The exterior Schwarz-Christoffel formula with turning angles $\alpha\pi$ (twice) and $\gamma\pi$ (four times), summing to $(2\alpha + 4\gamma)\pi = 2\pi$, gives a non-degenerate compact convex hexagon.

3. By (2.2), $\sum_{n > N} (n - 1) |b_n|^2 \le N^{-2}$ uniformly in $(h, s)$, while each fixed $b_n(h, s)$ is continuous in $h$; hence $d(h, s)$, $H(h, s)$, and $r(h, s) = 2h/H(h, s)$ are continuous on $(0, 1)$. $\square$

---

## 4. Lemma 1: Universal High-Anisotropy Energy Bounds

**Lemma 1.** *Let $K \subset \mathbb{R}^2$ be any compact convex body normalized by rotation so that $h = b_2 \in (-1, 1)$ is real. Put $\delta = 1 - |h| \in (0, 1)$, $d_{\ge 3} = \sum_{n \ge 3} (n - 1) |b_n|^2$, $H = 1 + h^2 + d_{\ge 3} \in [1, 2)$, and*
$$
\eta := H - 2|h| = \delta^2 + d_{\ge 3} = H(1 - r) > 0.
\tag{4.1}
$$
*Then:*
1. *(General upper bound)*
$$
S - \frac{1}{2} H^2 \le 4 h^2 \operatorname{Re}(b_4) + 12 \eta, \qquad
\frac{R(K) - 1/2}{\sqrt{1 - r(K)}} \le \frac{4 h^2 \operatorname{Re}(b_4)}{H^2 \sqrt{1 - r(K)}} + \frac{12}{H} \sqrt{1 - r(K)}.
\tag{4.2}
$$
2. *(Centrally symmetric lower bound)* *If $K$ is centrally symmetric with real coefficients ($b_{2k+1} = 0$, $L = 0$), then*
$$
S - \frac{1}{2} H^2 \ge 4 h^2 b_4 - 6 \eta, \qquad
\frac{R(K) - 1/2}{\sqrt{1 - r(K)}} \ge \frac{4 h^2 b_4}{H^2 \sqrt{1 - r(K)}} - \frac{6}{H} \sqrt{1 - r(K)}.
\tag{4.3}
$$

*Proof.* First observe the exact identity $H - 2|h| = 1 + h^2 - 2|h| + d_{\ge 3} = (1 - |h|)^2 + d_{\ge 3} = \delta^2 + d_{\ge 3}$, and $H(1 - r) = H - 2|h| = \eta$. In particular $d_{\ge 3} \le \eta$ and
$$
\frac{1}{2} H^2 = \frac{1}{2}(2|h| + \eta)^2 = 2 h^2 + 2|h|\eta + \frac{1}{2}\eta^2.
\tag{4.4}
$$
Write $Y_2 = b_2 + \overline{b_2} b_4 + \tilde{Y}_2$, where $\tilde{Y}_2 = \sum_{j \ge 3} \overline{b_j} b_{j+2}$. By Cauchy-Schwarz,
$$
|\tilde{Y}_2| \le \left(\sum_{j \ge 3} |b_j|^2\right)^{1/2} \left(\sum_{j \ge 5} |b_j|^2\right)^{1/2}
\le \left(\frac{d_{\ge 3}}{2}\right)^{1/2} \left(\frac{d_{\ge 3}}{4}\right)^{1/2}
= \frac{d_{\ge 3}}{2\sqrt{2}} \le \frac{\eta}{2\sqrt{2}}.
\tag{4.5}
$$
By (2.2), $27 |b_4|^2 = (4 - 1)^3 |b_4|^2 \le 1$, so $|b_4| \le 1/(3\sqrt{3}) < 1/5$. Since $b_2 = h \in \mathbb{R}$, $|b_2 + \overline{b_2} b_4| \le 1 + |b_4| < 6/5$, so
$$
4 |b_2 + \overline{b_2} b_4| \cdot |\tilde{Y}_2| \le \frac{12}{5\sqrt{2}} \eta < 2 \eta, \qquad
2 |\tilde{Y}_2|^2 \le \frac{1}{4} \eta^2, \qquad
2 h^2 |b_4|^2 \le \frac{2}{3} d_{\ge 3} \le \frac{2}{3} \eta.
$$
Expanding $2|Y_2|^2 = 2|b_2 + \overline{b_2} b_4|^2 + 4\operatorname{Re}((b_2 + \overline{b_2} b_4)\overline{\tilde{Y}_2}) + 2|\tilde{Y}_2|^2$ and subtracting (4.4) (noting $2h^2$ cancels identically and $\frac{1}{4}\eta^2 - \frac{1}{2}\eta^2 < 0$) yields
$$
2|Y_2|^2 - \frac{1}{2} H^2 \le 4 h^2 \operatorname{Re}(b_4) + \frac{8}{3} \eta.
\tag{4.6}
$$

To bound $\sum_{n \ne 2} n |Y_n|^2$, split $Y_n = u_n + v_n + w_n$ for $n \ne 2$, where $u_n = b_n \mathbf{1}_{n \ge 3}$, $v_n = h b_{n+2}$, and $w_n = \sum_{j \ge 3} \overline{b_j} b_{j+n}$. Then:
- $\sum_{n \ge 3} n |u_n|^2 = \sum_{n \ge 3} n |b_n|^2 \le \frac{3}{2} \sum_{n \ge 3} (n - 1) |b_n|^2 = \frac{3}{2} d_{\ge 3}$;
- $\sum_{n \ge 1} n |v_n|^2 \le \sum_{n \ge 1} n |b_{n+2}|^2 = \sum_{m \ge 3} (m - 2)|b_m|^2 \le d_{\ge 3}$;
- By Minkowski's inequality in $\ell^2(\mathbb{N}, n)$, $\left(\sum_{n \ge 1} n |w_n|^2\right)^{1/2} \le \left(\sum_{j \ge 3} |b_j|\right) \sqrt{d_{\ge 3}}$.

For every integer $k \ge 2$, $\frac{1}{(k-1)^2} - \frac{1}{k^2} = \frac{2k-1}{k^2(k-1)^2} > \frac{2}{k^3}$, so telescoping gives
$$
\sum_{k=2}^\infty \frac{1}{k^3} = \frac{1}{8} + \sum_{k=3}^\infty \frac{1}{k^3} < \frac{1}{8} + \frac{1}{2} \cdot \frac{1}{2^2} = \frac{1}{4}.
$$
By Cauchy-Schwarz and (2.2), $\sum_{j \ge 3} |b_j| \le \left(\sum_{j \ge 3} (j-1)^3 |b_j|^2\right)^{1/2} \left(\sum_{k \ge 2} k^{-3}\right)^{1/2} < \frac{1}{2}$, hence $\sum_{n \ge 1} n |w_n|^2 \le \frac{1}{4} d_{\ge 3}$.

By $|u_n + v_n + w_n|^2 \le 3(|u_n|^2 + |v_n|^2 + |w_n|^2)$,
$$
\sum_{n \ne 2} n |Y_n|^2 \le 3\left(\frac{3}{2} + 1 + \frac{1}{4}\right) d_{\ge 3} = \frac{33}{4} d_{\ge 3} \le \frac{33}{4} \eta.
$$
Adding (4.6) gives $S - \frac{1}{2} H^2 \le 4 h^2 \operatorname{Re}(b_4) + \frac{131}{12}\eta \le 4 h^2 \operatorname{Re}(b_4) + 12\eta$. Since $R \le S/H^2$ and $\eta = H(1-r)$, dividing by $H^2 \sqrt{1-r}$ yields (4.2).

For (4.3), when $K$ is centrally symmetric with real coefficients, $L = 0$ and $S \ge 2|Y_2|^2$. Since $\eta = H(1-r) < 2$, we have $\frac{1}{2}\eta^2 < \eta$ and $2|h|\eta < 2\eta$, so
$$
S - \frac{1}{2} H^2 \ge 2|Y_2|^2 - \frac{1}{2} H^2 \ge 4 h^2 b_4 - 2\eta - 2\eta - \eta = 4 h^2 b_4 - 5\eta \ge 4 h^2 b_4 - 6\eta.
$$
Dividing by $H^2 \sqrt{1-r}$ gives (4.3). $\square$

---

## 5. Theorem 1: Exact $r \to 1^-$ Asymptotics of $H_{h, s}$ and the Rhombus

**Theorem 1.** *Fix $s \in (0, 1]$ (where $s = 1$ is the rhombus $H_{h, 1}$). Define the Chebyshev polynomials $T_0(s) = 1$, $T_1(s) = s$, $T_{m+1}(s) = 2s T_m(s) - T_{m-1}(s)$, and set*
$$
e_m(s) = \frac{1 - (-1)^m T_m(s)}{m(1 + s)} \quad (m \ge 1), \qquad
I(s) = 1 + \sum_{m=2}^\infty \frac{\big(e_{m-1}(s) - e_m(s)\big)^2}{2m - 1}.
\tag{5.1}
$$
*Then:*
1. *As $h \to 1^-$ ($\delta = 1 - h \to 0^+$),*
$$
\lim_{h \to 1^-} \frac{1 - r(H_{h, s})}{(1 - h)^2} = \frac{I(s)}{2}, \qquad
\lim_{h \to 1^-} \frac{R(H_{h, s}) - 1/2}{\sqrt{1 - r(H_{h, s})}} = \Lambda(s) := \frac{\frac{s}{3}\sqrt{2}}{\sqrt{I(s)}}.
\tag{5.2}
$$
2. *For the rhombus ($s = 1$), $I(1) = 2\ln 2$ and $\Lambda(1) = \frac{1}{3\sqrt{\ln 2}} \approx 0.40037414$.*
3. *For $s = 1249/1250$,*
$$
\Lambda\!\left(\frac{1249}{1250}\right)^2 > \frac{16035}{100000}.
\tag{5.3}
$$

*Proof.*
1. Write $u = z^2$ and $D_{h, s}(z) = (1 - u) F_\gamma(u)$, where from (3.1)-(3.2) with $\alpha = 1 - 2\gamma$,
$$
F_\gamma(u) = (1 - u)^{-2\gamma} (1 + q u + u^2)^\gamma = \exp\big(\gamma \, g_q(u)\big),
$$
with $q = 1 - h + s(1+h) \in (0, 2]$ and $\gamma = \frac{\delta}{2(1+s) + (1-s)\delta} \in (0, \frac{\delta}{2(1+s)})$. Writing $q = -2\cos(2\phi)$ ($\phi \in [\pi/4, \pi/2]$),
$$
g_q(u) = \ln(1 - 2\cos(2\phi) u + u^2) - 2\ln(1 - u) = \sum_{k=1}^\infty \frac{2 - 2\cos(2k\phi)}{k} u^k = \sum_{k=1}^\infty \frac{4\sin^2(k\phi)}{k} u^k.
$$
Every Taylor coefficient of $g_q(u)$ satisfies $0 \le [u^k] g_q(u) \le 4/k = [u^k](-4\ln(1 - u))$. Because $\gamma > 0$ and $\exp$ has nonnegative Taylor coefficients, term-by-term majorization gives, for every $k \ge 1$,
$$
0 \le [u^k]\big(F_\gamma(u) - 1\big) \le [u^k]\big((1 - u)^{-4\gamma} - 1\big) = \frac{4\gamma}{k} \prod_{j=1}^{k-1}\left(1 + \frac{4\gamma}{j}\right).
$$
Using $1 + x \le e^x$ and $\sum_{j=1}^{k-1} 1/j \le 1 + \ln k$, we have $\prod_{j=1}^{k-1}(1 + 4\gamma/j) \le (e k)^{4\gamma}$. Restricting to $\delta \le (1+s)/8$, we have $4\gamma \le 1/4$, so
$$
0 \le [u^k]\big(F_\gamma(u) - 1\big) \le \frac{4 e^{1/4} \gamma}{k^{3/4}} \le \frac{2 e \delta}{k^{3/4}}.
$$
Since $D_{2m}(h, s) = [u^m] F_\gamma - [u^{m-1}] F_\gamma$ and both terms are nonnegative, $|D_{2m}(h, s)| \le \max([u^m]F_\gamma, [u^{m-1}]F_\gamma) \le 2 e \delta (m - 1)^{-3/4}$ for all $m \ge 2$. Therefore, for all $m \ge 2$ and $\delta \in (0, (1+s)/8]$,
$$
(2m - 1) \left|\frac{b_{2m}(h, s)}{\delta}\right|^2 = \frac{|D_{2m}(h, s)|^2}{(2m - 1)\delta^2} \le \frac{4 e^2}{(2m - 1)(m - 1)^{3/2}},
$$
which is summable over $m \ge 2$.

Pointwise for each fixed $k \ge 1$, as $\delta \to 0^+$ we have $\gamma/\delta \to \frac{1}{2(1+s)}$ and $q \to 2s = 2\cos(2a)$ (so $\cos(2\phi) \to -\cos(2a)$, hence $\cos(2k\phi) \to (-1)^k \cos(2ka) = (-1)^k T_k(s)$). Thus
$$
\lim_{\delta \to 0^+} \frac{[u^k](F_\gamma - 1)}{\delta} = \frac{2 - 2(-1)^k T_k(s)}{2(1+s)k} = e_k(s),
$$
and for every fixed $m \ge 2$, $\lim_{\delta \to 0^+} b_{2m}(h, s)/\delta = (e_{m-1}(s) - e_m(s))/(2m - 1)$. In particular, $e_1(s) = 1$ and $e_2(s) = 1 - s$, so $b_4(h, s)/\delta \to s/3$.

By the Dominated Convergence Theorem,
$$
\lim_{\delta \to 0^+} \frac{\eta(H_{h, s})}{\delta^2} = 1 + \lim_{\delta \to 0^+} \sum_{m=2}^\infty (2m - 1)\left(\frac{b_{2m}(h, s)}{\delta}\right)^2 = I(s).
$$
Since $H(H_{h, s}) = 2 - 2\delta + \eta \to 2$ and $1 - r = \eta/H$, we obtain $\lim_{\delta \to 0^+} (1 - r)/\delta^2 = I(s)/2$. Combining the upper and lower bounds (4.2) and (4.3) of Lemma 1 gives
$$
\lim_{h \to 1^-} \frac{R(H_{h, s}) - 1/2}{\sqrt{1 - r(H_{h, s})}} = \lim_{\delta \to 0^+} \frac{4 h^2 (b_4/\delta)}{H^2 \sqrt{(1 - r)/\delta^2}} = \frac{4(s/3)}{4\sqrt{I(s)/2}} = \frac{\frac{s}{3}\sqrt{2}}{\sqrt{I(s)}} = \Lambda(s).
$$

2. At $s = 1$, $T_m(1) = 1$, so $e_{2j}(1) = 0$ and $e_{2j+1}(1) = \frac{1}{2j+1}$. Grouping consecutive terms $m = 2j+1$ and $m = 2j+2$ (for $j \ge 0$, with the $m=1$ term absorbed into the leading $1$):
$$
I(1) = \sum_{j=0}^\infty \left(\frac{1}{(4j+1)(2j+1)^2} + \frac{1}{(4j+3)(2j+1)^2}\right)
= 4\sum_{j=0}^\infty \left(\frac{1}{4j+1} + \frac{1}{4j+3} - \frac{2}{4j+2}\right)
= 4 \int_0^1 \frac{(1 - x)^2}{1 - x^4} \, dx
= 4 \int_0^1 \left(\frac{1}{1+x} - \frac{x}{1+x^2}\right) dx = 2\ln 2.
$$
Hence $\Lambda(1) = \frac{\sqrt{2}/3}{\sqrt{2\ln 2}} = \frac{1}{3\sqrt{\ln 2}}$.

3. For any $s \in (0, 1]$ and $M \ge 4$, since $0 \le e_m(s) \le \frac{2}{m(1+s)}$, we have $|e_{m-1}(s) - e_m(s)| \le \max(e_{m-1}(s), e_m(s)) \le \frac{2}{(m-1)(1+s)}$. Using $2m - 1 > 2(m - 1)$ and the telescoping bound $\frac{1}{k^3} < \frac{1}{2}(\frac{1}{(k-1)^2} - \frac{1}{k^2})$ for $k \ge 2$,
$$
\sum_{m=M+1}^\infty \frac{(e_{m-1}(s) - e_m(s))^2}{2m - 1}
\le \frac{4}{(1+s)^2} \sum_{m=M+1}^\infty \frac{1}{2(m-1)^3}
< \frac{2}{(1+s)^2} \cdot \frac{1}{2(M - 1)^2}
= \frac{1}{(1+s)^2 (M - 1)^2}.
$$
At $s = 1249/1250$ and $M = 250$, exact rational evaluation in verify_certificate.py (Check 3) certifies $I(s) \le I_{\text{partial}}(s) + \frac{1}{(1+s)^2 (249)^2} < 1.383629$ and
$$
\Lambda\!\left(\frac{1249}{1250}\right)^2 \ge \frac{2 s^2 / 9}{I_{\text{ub}}(s)} = 0.1603514688\ldots > \frac{16035}{100000}. \qquad \square
$$

---

## 6. Theorem 2: Universal High-Anisotropy Upper Bound for $\mathcal{F}$

**Theorem 2.** *For every sequence $P_k \in \mathcal{F}$ (convex kites, including rhombi, and isosceles triangles) with $r(P_k) \to 1^-$,*
$$
\limsup_{k \to \infty} \left(\frac{R(P_k) - 1/2}{\sqrt{1 - r(P_k)}}\right)_+^2 < \frac{16034}{100000}.
\tag{6.1}
$$

*Proof.* Parameterize $P_k$ by $(h_k, t_k) \in (-1, 1) \times [0, 1]$ via (2.4). Set $\delta_k = 1 - |h_k| \in (0, 1)$. Since $r = 2|h|/H \le 2|h|/(1 + h^2)$, we have $1 - r \ge \delta_k^2 / (1 + h_k^2) \ge \delta_k^2 / 2$, so $\delta_k \to 0^+$ and $H(P_k) = 2|h_k| + \eta_k \to 2$.

Pass to a subsequence realizing the $\limsup$ in (6.1) along which $\operatorname{sgn}(h_k)$ is constant and $t_k \to t_* \in [0, 1]$. For every fixed $n \ge 2$, the Taylor coefficients $w_n(h, t)$ of (2.4) satisfy $w_2 = h$, $w_3 = t(1 - h^2)$, and $w_n = \mathbf{1}_{n=4} - t(1+h)w_{n-1} - h w_{n-2}$ ($n \ge 4$), so each $w_n(h, t)$ is a polynomial in $(h, t)$. By (2.1), $n D_n = \sum_{k=0}^{n-2} (k - 2) D_k w_{n-k}$, so every $b_n(h, t) = -D_n(h, t)/(n-1)$ ($n \ge 2$) is a polynomial in $(h, t)$. In particular,
$$
b_4(h, t) = \frac{w_4(h, t)}{6} = \frac{1 - h^2}{6}\big(1 - t^2(1 + h)\big).
\tag{6.2}
$$
At $h = \pm 1$, $w(z) = \pm z^2$ and $D(z) = 1 \mp z^2$ identically in $t$, so $b_n(\pm 1, t) \equiv 0$ for all $n \ge 3$. By polynomial divisibility by $\delta = 1 - |h|$, for every fixed $n \ge 3$,
$$
\lim_{k \to \infty} \frac{b_n(P_k)}{\delta_k} = \tilde{b}_n^{(\pm)}(t_*),
$$
where $\tilde{D}^{(\pm)}(z) = \left.\frac{\partial D}{\partial \delta}\right|_{\delta = 0}$ and $\tilde{b}_n^{(\pm)}(t) = -\tilde{D}_n^{(\pm)}(t)/(n - 1)$. Differentiating (2.1) with respect to $\delta$ at $\delta = 0$ gives
$$
\frac{d}{dz}\left(\frac{\tilde{D}^{(\pm)}(z)}{1 \mp z^2}\right) = -\frac{2 \dot{w}^{(\pm)}(z)}{z (1 \mp z^2)^2}.
\tag{6.3}
$$

**Case 2 ($h_k = -1 + \delta_k \to -1^+$).** Here $c = t\delta$ and $\dot{w}^{(-)}(z) = \frac{z^2(1 + 2tz + z^2)}{1 - z^2}$, so (6.3) becomes
$$
\frac{d}{dz}\left(\frac{\tilde{D}^{(-)}(z)}{1 + z^2}\right) = \frac{-2z}{1 - z^4} + \frac{-4tz^2}{(1 - z^2)(1 + z^2)^2}.
$$
The even part is $-2z/(1 - z^4)$, completely independent of $t$, integrating to $E^{(-),\text{even}}(z) = \frac{1}{2}\ln\frac{1-z^2}{1+z^2}$ and $\tilde{D}^{(-),\text{even}}(z) = (1+z^2)E^{(-),\text{even}}(z)$. Hence for every even $n = 2m \ge 4$, $|\tilde{b}_{2m}^{(-)}(t_*)| = |\tilde{b}_{2m}^{\text{rhomb}}|$ is independent of $t_*$, and by (6.2), $b_4(P_k)/\delta_k \to 1/3$. Dropping odd terms and all terms $n > 64$ before taking $\liminf$,
$$
\liminf_{k \to \infty} \frac{\eta(P_k)}{\delta_k^2} \ge 1 + \sum_{m=2}^{32} (2m - 1)\big(\tilde{b}_{2m}^{\text{rhomb}}\big)^2 = \Phi_{64}(0).
$$
(Applying Fatou's lemma to all even modes gives the sharp lower bound $2\ln 2$.) By Lemma 1 (Eq. (4.2)),
$$
\limsup_{k \to \infty} \left(\frac{R(P_k) - 1/2}{\sqrt{1 - r(P_k)}}\right)_+^2
\le \frac{2 (1/3)^2}{\Phi_{64}(0)} = \frac{2/9}{\Phi_{64}(0)} = 0.1603276602\ldots < \frac{16034}{100000},
$$
certified in verify_certificate.py (Check 4).

**Case 1 ($h_k = 1 - \delta_k \to +1^-$).** Here $c = t(2 - \delta)$ and $\dot{w}^{(+)}(z) = -\frac{z^2(1 - z^2)}{1 + 2tz + z^2}$, so (6.3) becomes
$$
\frac{d}{dz}\left(\frac{\tilde{D}^{(+)}(z)}{1 - z^2}\right) = \frac{2z}{(1 - z^2)(1 + 2tz + z^2)}.
$$
By (6.2), $b_4(P_k)/\delta_k \to \frac{1 - 2 t_*^2}{3}$.

- *Subcase 1a ($t_* > 1/\sqrt{2}$):* Then $\frac{1 - 2 t_*^2}{3} < 0$. Since $H^2 \sqrt{1 - r} \ge \frac{1}{2}\delta_k$ eventually, Lemma 1 (Eq. (4.2)) immediately yields $\limsup_{k \to \infty} \frac{R(P_k) - 1/2}{\sqrt{1 - r(P_k)}} \le 0$.

- *Subcase 1b ($t_* \in [0, 1/\sqrt{2}]$):* For any truncation $N \ge 4$, dropping terms $n > N$ gives
$$
\liminf_{k \to \infty} \frac{\eta(P_k)}{\delta_k^2} \ge \Phi_N(t_*) := 1 + \sum_{n=3}^{N} (n - 1)\big(\tilde{b}_n^{(+)}(t_*)\big)^2,
$$
and Lemma 1 (Eq. (4.2)) yields
$$
\limsup_{k \to \infty} \left(\frac{R(P_k) - 1/2}{\sqrt{1 - r(P_k)}}\right)_+^2 \le \frac{\frac{2}{9}(1 - 2 t_*^2)^2}{\Phi_N(t_*)}.
$$
Thus (6.1) holds provided $\Phi_N(t_*) > C_{\text{thresh}}(1 - 2 t_*^2)^2$ with $C_{\text{thresh}} = \frac{2/9}{16034/100000} = \frac{100000}{72153}$. Set $u = t_*^2 \in [0, 1/2]$.

  - *On $u \in [1/64, 1/2]$ ($t_* \in [1/8, 1/\sqrt{2}]$):* Take $N = 4$. Since $\tilde{b}_3^{(+)}(t) = \frac{2}{3} t$ and $\tilde{b}_4^{(+)}(t) = \frac{1 - 2 t^2}{3}$, we have $\Phi_4(\sqrt{u}) = 1 + \frac{8}{9} u + \frac{1}{3}(1 - 2u)^2 = \frac{4}{3} - \frac{4}{9} u + \frac{4}{3} u^2$. The quadratic $Q_4(u) = \Phi_4(\sqrt{u}) - C_{\text{thresh}}(1 - 2u)^2$ has $u^2$-coefficient $\frac{4}{3} - 4 C_{\text{thresh}} < -4.21 < 0$ (strictly concave), and satisfies $Q_4(1/64) > 0.026 > 0$ and $Q_4(1/2) = \frac{13}{9} > 0$ (verify_certificate.py, Check 5a). Hence $Q_4(u) > 0$ for all $u \in [1/64, 1/2]$.

  - *On $u \in [0, 1/64]$ ($t_* \in [0, 1/8]$):* Take $N = 64$. Because $t \mapsto -t$ sends $z \mapsto -z$ in the ODE, $\tilde{b}_n^{(+)}(-t) = (-1)^n \tilde{b}_n^{(+)}(t)$, so $\Phi_{64}(t) = P_{64}(t^2)$ is an exact degree-62 polynomial in $u = t^2$ with rational coefficients. Let $Q_{64}(u) = P_{64}(u) - C_{\text{thresh}}(1 - 2u)^2$. Under the Mobius map $u = \frac{y}{64(1 + y)}$ ($y \in [0, \infty)$), the transformed polynomial
  $$
  R_{64}(y) = (1 + y)^{62} Q_{64}\!\left(\frac{y}{64(1 + y)}\right)
  $$
  has all 63 exact rational coefficients strictly positive, with minimum coefficient $> 0.0001066 > 0$ (verify_certificate.py, Check 5b). Hence $Q_{64}(u) > 0$ for all $u \in [0, 1/64]$.

Combining Cases 1 and 2 completes the proof of Theorem 2. $\square$

---

## 7. Theorem 3: Main Disproof of PC-91247

**Theorem 3 (Disproof of PC-91247).** *There exists $r_0 \in (0, 1)$ such that for every anisotropy $r \in (r_0, 1)$, there exists a centrally symmetric convex hexagon $K = H_{h(r), 1249/1250}$ with $r(K) = r$ and*
$$
R(K) > \sup_{\substack{P \in \mathcal{F} \\ r(P) = r}} R(P).
$$
*In particular, for every pair of prescribed translational added masses $m_+ > m_- > 0$ with $(m_+ - m_-)/(m_+ + m_-) \in (r_0, 1)$, scaling $K$ produces a compact convex section with the same $(m_+, m_-)$ and strictly larger reduced added moment of inertia than every matching isosceles triangle and every matching convex kite.*

*Proof.* Set $s = 1249/1250$. By Theorem 2, there exists $r_1 \in (0, 1)$ such that every $P \in \mathcal{F}$ with $r(P) \in (r_1, 1)$ satisfies
$$
\frac{R(P) - 1/2}{\sqrt{1 - r(P)}} < \sqrt{\frac{16034}{100000}}.
$$
By Theorem 1 (Eqs. (5.2)-(5.3)), there exists $h_1 \in (0, 1)$ such that every $h \in (h_1, 1)$ satisfies $r(H_{h, s}) > r_1$ and
$$
\frac{R(H_{h, s}) - 1/2}{\sqrt{1 - r(H_{h, s})}} > \sqrt{\frac{16035}{100000}}.
$$
By Proposition 1 (part 3) and Theorem 1, $h \mapsto r(H_{h, s})$ is continuous on $[h_1, 1)$ and tends to $1$ as $h \to 1^-$. Setting $r_0 = r(H_{h_1, s}) \in (r_1, 1)$, the Intermediate Value Theorem gives for every $r \in (r_0, 1)$ some $h(r) \in (h_1, 1)$ with $r(H_{h(r), s}) = r$. Then for every $P \in \mathcal{F}$ with $r(P) = r$,
$$
R\big(H_{h(r), s}\big) > \frac{1}{2} + \sqrt{\frac{16035}{100000}(1 - r)} > \frac{1}{2} + \sqrt{\frac{16034}{100000}(1 - r)} > R(P).
$$
Since $m_\pm$ scale as $c^2$ and $I$ scales as $c^4$ under dilation by $c > 0$, rescaling $H_{h(r), s}$ matches any prescribed $(m_+, m_-)$ with ratio $(1+r)/(1-r)$ while preserving $R = \pi I / m^2$, giving $I_K > I_P$ for every matching $P \in \mathcal{F}$. $\square$

---

## 8. Numerical Diagnostic at Finite Anisotropy (Illustrative, Not Used in Proof)

To illustrate that the counterexample already operates well before the extreme $r \to 1^-$ limit, we evaluated $H_{h, 1249/1250}$ against the matching rhombus $H_{0.95, 1}$ ($r \approx 0.99820991$) at truncations $N = 400, 800, 1600$:

| Modes $N$ | $h_{\text{hex}}$ | Matched $r$ | $R_{\text{rhomb}}$ | $R_{\text{hex}}$ | $R_{\text{hex}} - R_{\text{rhomb}}$ |
|---:|---:|---:|---:|---:|---:|
| 400 | 0.9499585262 | 0.9982099135 | 0.5146727701 | 0.5146738939 | $+1.1237 \times 10^{-6}$ |
| 800 | 0.9499584990 | 0.9982099092 | 0.5146727656 | 0.5146738983 | $+1.1327 \times 10^{-6}$ |
| 1600 | 0.9499584925 | 0.9982099081 | 0.5146727645 | 0.5146738993 | $+1.1348 \times 10^{-6}$ |

Numerically, the hexagon family already beats the rhombus for all $h_0 \gtrsim 0.80$ ($r \gtrsim 0.9685$), right past the global peak of $R_{\text{rhomb}}$ ($\approx 0.5310$ near $r \approx 0.978$).

---

## 9. Scope and Remaining Open Questions

- **Resolved:** The main question of PC-91247 is answered **No** (Theorem 3, for every anisotropy in some interval $(r_0, 1)$; $r_0$ is not made explicit): isosceles triangles and convex kites do **not** suffice to maximize reduced added rotational inertia at all prescribed translational added masses.
- **Still open:**
  1. Determining the exact threshold $r_* \in (0, 1)$ (numerically $r_* \approx 0.968$) below which kites and isosceles triangles may still be globally optimal.
  2. Identifying the true global maximizer among all compact convex bodies for $r \in (0, 1)$ (in particular, whether the optimal high-anisotropy limiting measure $\nu$ in $\Lambda(\nu)$ is smooth/continuous rather than atomic, since our numerical diagnostic found uniform densities on $[-0.04, 0.04]$ around $\pm i$ achieving $\Lambda \approx 0.400445 > 0.400440$).

---

## 10. Relation to #12276 and Filing History

- **Filing history.** This proof was submitted as Physics Commons issue #12113 on Dec 28, 2026, under the wrong number PC-91040. Revision 2 corrects the number to PC-91247 (proposal #11157) in the issue and in every file of this package, which now lives in the folder `pc-91247-issue-12113/` of the solutions repository. The original files remain unchanged in `pc-91040/` as history.
- **Relation to #12276.** Issue #12276 (filed later the same day under PC-91247, package folder `pc-91247/`) answers the same question with essentially the same construction. Both use centrally symmetric convex hexagons obtained by splitting the two obtuse vertices of a thin rhombus, and both compare their $r \to 1^-$ constant with a uniform bound for all kites and isosceles triangles. In both submissions the exterior derivative has the form $(1 - z^2)^{a}(1 + q z^2 + z^4)^{(1 - a)/2}$. Here $a = \alpha$ and $q = 1 - h + s(1+h) \to 2s$ as $h \to 1^-$, with $s = 1249/1250$. In #12276, $a = 1 - \delta$ and $q = 2c_0$ is fixed, with $c_0 = 999/1000$. The certificates are independent: this package uses a Chebyshev series with an exact tail bound and a degree-62 Bernstein certificate, and #12276 uses a 16-leaf dyadic interval tiling. Theorem 3 here states the counterexample for every anisotropy in an interval $(r_0, 1)$. #12276 states it for all sufficiently small chamfer parameters $\delta$. Neither is claimed as a different result: the two are cross-referenced proofs of the same disproof, and neither relies on the other.
