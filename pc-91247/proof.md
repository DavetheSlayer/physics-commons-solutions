# Disproof of PC-91247: Chamfered Rhombi Beat All Kites and Isosceles Triangles at High Anisotropy

## 1. Main Result

Let $K \subset \mathbb{R}^2$ be a compact convex section with nonempty interior, surrounded by an unbounded, incompressible, inviscid fluid of unit density at rest at infinity with zero circulation. For any rigid boundary velocity $v$, let $\phi_v$ be the single-valued exterior harmonic potential decaying at infinity with weak Neumann trace $\partial_n \phi_v = v \cdot n$ on $\partial K$, and define twice the fluid kinetic energy by
$$
E_K(v) = \int_{\mathbb{R}^2 \setminus K} |\nabla \phi_v|^2 \, dx.
$$
For constant translations $U \in \mathbb{R}^2$, write $E_K(U) = U^T M_K U$ with eigenvalues $m_+ \ge m_- > 0$, and define the reduced added moment of inertia
$$
I_K = \min_{p \in \mathbb{R}^2} E_K\big((x - p)^\perp\big), \qquad x^\perp = (-x_2, x_1).
$$
Set the scale-invariant observables
$$
m = \frac{m_+ + m_-}{2}, \qquad r = \frac{m_+ - m_-}{2m} \in [0, 1), \qquad R = \frac{\pi I_K}{m^2}.
$$
Let $\mathcal{K}$ denote the family of all compact convex isosceles triangles and convex kites (quadrilaterals symmetric about one diagonal, including rhombi) in $\mathbb{R}^2$ with nonempty interior. Since scaling $K \mapsto c K$ ($c > 0$) multiplies $(m_+, m_-)$ by $c^2$ and $I_K$ by $c^4$, two sections can be scaled and rotated to have identical $(m_+, m_-)$ if and only if they have the same anisotropy $r$, and then $I_P \ge I_K$ is equivalent to $R(P) \ge R(K)$.

**Main Theorem (Disproof of PC-91247).** *The answer to PC-91247 is **no**. Fix $c_0 = \frac{999}{1000}$ and $\varepsilon = \frac{1}{2}\arccos(c_0) \in (0, \pi/4)$. For every $\delta \in (0, 1/2)$, let $K_{\delta, \varepsilon}$ be the centrally symmetric compact convex hexagon (chamfered rhombus) whose normalized exterior conformal map has derivative*
$$
D_{\delta, \varepsilon}(z) = (1 - z^2)^{1 - \delta}\left(1 + 2 c_0 z^2 + z^4\right)^{\delta/2}.
$$
*Then $K_{\delta, \varepsilon}$ has nonempty interior, $r(K_{\delta, \varepsilon}) \to 1^-$ as $\delta \to 0^+$, and*
$$
\lim_{\delta \to 0^+} \frac{R(K_{\delta, \varepsilon}) - \tfrac{1}{2}}{\sqrt{1 - r(K_{\delta, \varepsilon})}} = C_{\mathrm{hex}}(c_0) > \sqrt{\frac{160351}{1000000}} > \sqrt{\frac{160335}{1000000}} > \limsup_{\substack{P \in \mathcal{K} \\ r(P) \to 1^-}} \frac{R(P) - \tfrac{1}{2}}{\sqrt{1 - r(P)}}.
$$
*In particular, there exists $\delta_0 > 0$ such that for every $\delta \in (0, \delta_0)$, every isosceles triangle or convex kite $P \in \mathcal{K}$ with the same principal translational added masses $(m_+, m_-)$ as $K_{\delta, \varepsilon}$ satisfies $I_P < I_{K_{\delta, \varepsilon}}$.*

We also determine the exact sharp asymptotic constant for the kite/isosceles family: thin rhombi achieve
$$
\lim_{\substack{P \text{ rhombus} \\ r(P) \to 1^-}} \frac{R(P) - \tfrac{1}{2}}{\sqrt{1 - r(P)}} = \frac{1}{3\sqrt{\ln 2}} \approx 0.40037415,
$$
whereas chamfering the two obtuse side vertices of a thin rhombus into four symmetric vertices at $\pm(\pi/2 \pm \varepsilon)$ increases the asymptotic constant to $C_{\mathrm{hex}}(999/1000) \in [0.40043969, 0.40043980]$. The mechanism is a logarithmic reduction in the high-frequency Dirichlet sum $E_3 = \sum_{n \ge 3}(n-1)|b_n|^2$ (of order $-\varepsilon^2 \ln(1/\varepsilon)$) against only a quadratic loss in $b_4$ (of order $-\varepsilon^2$).

---

## 2. Exterior Conformal Map, Added-Mass Formulas, and Convexity Budget

Identify $\mathbb{R}^2 \cong \mathbb{C}$. After translation and dilation to unit logarithmic capacity, the exterior conformal map $f : \{|\zeta| > 1\} \to \mathbb{C} \setminus K$ has the Laurent expansion
$$
f(\zeta) = \zeta F(1/\zeta), \qquad F(z) = 1 + \sum_{n=2}^{\infty} b_n z^n, \qquad D(z) = f'(1/z) = 1 - \sum_{n=2}^{\infty} (n-1) b_n z^n
$$
for $z \in \mathbb{D} = \{|z| < 1\}$. Following the standard stream-function representation (Vankerschaver-Kanso-Marsden, Eq. (4.4); Newman 1979; Korotkin 2009), define $b_1 = 0$ and
$$
d = \sum_{n=2}^{\infty} (n-1)|b_n|^2, \qquad H = 1 + d, \qquad h = b_2,
$$
$$
Y_n = b_n + \sum_{j=2}^{\infty} \overline{b_j} b_{j+n} \quad (n \ge 1), \qquad S = \sum_{n=1}^{\infty} n |Y_n|^2, \qquad L = Y_1 + \sum_{n=1}^{\infty} n \overline{Y_n} b_{n+1}.
$$
Then the principal added masses and dimensionless observables are
$$
m_\pm = \pi(H \pm 2|h|), \qquad r = \frac{2|h|}{H}, \qquad R = \frac{1}{H^2}\left[S - \frac{H|L|^2 - 2\operatorname{Re}(\overline{h} L^2)}{H^2 - 4|h|^2}\right].
$$
Since $d \ge |h|^2$ and the area theorem gives $\operatorname{Area}(K) = \pi(1 - d) > 0$, we have $d < 1$, $H - 2|h| = (1 - |h|)^2 + \sum_{n \ge 3}(n-1)|b_n|^2 > 0$, and $H^2 - 4|h|^2 > 0$. Moreover, for any $h \in (0, 1)$ and $L = L_x + i L_y$,
$$
\frac{H|L|^2 - 2 h \operatorname{Re}(L^2)}{H^2 - 4h^2} = \frac{L_x^2}{H + 2h} + \frac{L_y^2}{H - 2h} \ge 0,
$$
so $R \le S / H^2$ unconditionally, with equality whenever $L = 0$ (in particular, whenever $K$ is centrally symmetric so $b_{2k+1} = 0$ for all $k$).

**Lemma 2.1 (Convexity criterion and universal coefficient budget).** *For every compact convex section $K$ with nonempty interior, the holomorphic function $P(z) = 1 - z D'(z)/D(z)$ satisfies $\operatorname{Re} P(z) > 0$ on $\mathbb{D}$, $P(0) = 1$, $P'(0) = 0$. Conversely, any Borel probability measure $\mu$ on $S^1$ with $\int_{S^1} e^{-i\theta} d\mu(\theta) = 0$ not supported on two antipodal points defines a compact convex section $K$ with nonempty interior via*
$$
D(z) = \exp\left(2 \int_{S^1} \log(1 - e^{-i\theta} z) \, d\mu(\theta)\right).
$$
*Furthermore, the Laurent coefficients of every compact convex section satisfy*
$$
\sum_{n=2}^{\infty} (n-1)^3 |b_n|^2 \le 1.
$$

*Proof.* The Herglotz characterization of exterior convex maps is classical (Chuaqui-Osgood, Eqs. (1.4)-(1.5); Chuaqui-Pommerenke, Eq. (1.4)). Set $w(z) = (P(z)-1)/(P(z)+1)$. Then $|w(z)| < 1$ on $\mathbb{D}$ and $-z D'(z)/D(z) = P(z)-1 = 2w(z)/(1-w(z))$, which rearranges to
$$
-z D'(z) = w(z)\big(2 D(z) - z D'(z)\big).
$$
Comparing power series, $-z D'(z) = \sum_{n \ge 2} n(n-1) b_n z^n$ and $2 D(z) - z D'(z) = 2 + \sum_{n \ge 2} (n-2)(n-1) b_n z^n$. For any $0 < \rho < 1$, integrating $|-z D'(z)|^2 \le |2 D(z) - z D'(z)|^2$ on $|z| = \rho$ via Parseval yields
$$
\sum_{n=2}^{\infty} n^2 (n-1)^2 |b_n|^2 \rho^{2n} \le 4 + \sum_{n=2}^{\infty} (n-2)^2 (n-1)^2 |b_n|^2 \rho^{2n}.
$$
Using the exact identity $n^2 - (n-2)^2 = 4(n-1)$ (verified in Check 1), subtracting the right-hand sum and dividing by $4$ gives $\sum_{n \ge 2} (n-1)^3 |b_n|^2 \rho^{2n} \le 1$. Letting $\rho \to 1^-$ by monotone convergence proves the lemma. $\square$

---

## 3. Universal High-Anisotropy Upper Bound

**Lemma 3.1 (Universal asymptotic bound as $r \to 1^-$).** *There exists an absolute constant $C_1 > 0$ (explicitly $C_1 = 20$) such that for every compact convex section $K$ rotated so that $h = b_2 \in (0, 1)$, setting $\delta = 1 - h > 0$ and $E_3 = \sum_{n=3}^{\infty} (n-1)|b_n|^2 \ge 0$, we have*
$$
1 - r = \frac{\delta^2 + E_3}{H}, \qquad \frac{R(K) - \tfrac{1}{2}}{\sqrt{1 - r(K)}} \le \frac{4 h^2 \operatorname{Re} b_4}{H^{3/2} \sqrt{\delta^2 + E_3}} + \frac{C_1}{H^{3/2}} \sqrt{\delta^2 + E_3}.
$$

*Proof.* Since $d = h^2 + E_3$ and $H = 1 + h^2 + E_3$, we have
$$
H - 2h = (1 - h)^2 + E_3 = \delta^2 + E_3, \qquad 1 - r = \frac{H - 2h}{H} = \frac{\delta^2 + E_3}{H}.
$$
By Lemma 2.1, $\sum_{j \ge 3} (j-1)^3 |b_j|^2 \le 1 - h^2 \le 1$, so by Cauchy-Schwarz
$$
\sum_{j=3}^{\infty} |b_j| \le \left(\sum_{j=3}^{\infty} (j-1)^3 |b_j|^2\right)^{1/2} \left(\sum_{j=3}^{\infty} \frac{1}{(j-1)^3}\right)^{1/2} \le \sqrt{\zeta(3) - 1} < \frac{1}{2}.
$$
Now split $S = 2|Y_2|^2 + \sum_{n \ne 2} n |Y_n|^2$.
For $n = 2$, write $Y_2 = h(1 + b_4) + \rho_2$ where $\rho_2 = \sum_{j=3}^{\infty} \overline{b_j} b_{j+2}$. By Cauchy-Schwarz,
$$
|\rho_2| \le \left(\sum_{j=3}^{\infty} |b_j|^2\right)^{1/2}\left(\sum_{j=5}^{\infty} |b_j|^2\right)^{1/2} \le \frac{E_3}{\sqrt{2 \cdot 4}} = \frac{E_3}{2\sqrt{2}}.
$$
Since $h < 1$, $|b_4| \le \sqrt{E_3/3} < 1$, and $|\rho_2| < 1/2$, expanding $2|Y_2|^2 = 2|h + h b_4 + \rho_2|^2$ gives
$$
2|Y_2|^2 \le 2h^2 + 4 h^2 \operatorname{Re} b_4 + 2 h^2 |b_4|^2 + 4|h(1+b_4)||\rho_2| + 2|\rho_2|^2 \le 2h^2 + 4 h^2 \operatorname{Re} b_4 + 5 E_3.
$$
For $n \ne 2$, write $Y_n = b_n + h b_{n+2} + r_n$ where $r_n = \sum_{j=3}^{\infty} \overline{b_j} b_{j+n}$ (with $b_1 = 0$). In the weighted $\ell^2(\sqrt{n})$ norm:
- $\sum_{n \ge 3} n |b_n|^2 = \sum_{n \ge 3} \frac{n}{n-1}(n-1)|b_n|^2 \le \frac{3}{2} E_3$;
- $\sum_{n \ge 1} n |b_{n+2}|^2 = \sum_{n \ge 1} \frac{n}{n+1}(n+1)|b_{n+2}|^2 \le E_3$;
- by Minkowski's inequality, $\left(\sum_{n \ge 1} n |r_n|^2\right)^{1/2} \le \sum_{j=3}^{\infty} |b_j| \left(\sum_{n \ge 1} n |b_{j+n}|^2\right)^{1/2} \le \left(\sum_{j=3}^{\infty} |b_j|\right) \sqrt{E_3} \le \frac{1}{2}\sqrt{E_3}$.

Therefore, by the triangle inequality in $\ell^2(\sqrt{n})$, $\left(\sum_{n \ne 2} n |Y_n|^2\right)^{1/2} \le (\sqrt{3/2} + 1 + 1/2)\sqrt{E_3} < 3\sqrt{E_3}$, so $\sum_{n \ne 2} n |Y_n|^2 \le 9 E_3$. Meanwhile, $H = 2h + \delta^2 + E_3$ implies $\frac{1}{2} H^2 \ge 2 h^2$. Combining these estimates with $R \le S / H^2$:
$$
R - \frac{1}{2} \le \frac{2|Y_2|^2 + \sum_{n \ne 2} n |Y_n|^2 - \tfrac{1}{2} H^2}{H^2} \le \frac{4 h^2 \operatorname{Re} b_4 + 14 E_3}{H^2} \le \frac{4 h^2 \operatorname{Re} b_4 + 20(\delta^2 + E_3)}{H^2}.
$$
Dividing by $\sqrt{1 - r} = \sqrt{\delta^2 + E_3}/\sqrt{H}$ completes the proof. $\square$

---

## 4. Theorem 1: Certified Lower Bound for the Chamfered Rhombus Hexagon

Fix $c_0 = \frac{999}{1000}$ and $\varepsilon = \frac{1}{2}\arccos(c_0) \in (0, \pi/4)$. For $\delta \in (0, 1/2)$, consider the discrete probability measure
$$
\mu_{\delta, \varepsilon} = \frac{1 - \delta}{2}(\delta_0 + \delta_\pi) + \frac{\delta}{4}\left(\delta_{\frac{\pi}{2}-\varepsilon} + \delta_{\frac{\pi}{2}+\varepsilon} + \delta_{-\frac{\pi}{2}-\varepsilon} + \delta_{-\frac{\pi}{2}+\varepsilon}\right).
$$
Its six atoms are distinct with strictly positive weights summing to $1$, and $\int e^{-i\theta} d\mu_{\delta,\varepsilon} = 0$ by central symmetry. By Lemma 2.1, its exterior map derivative
$$
D_{\delta,\varepsilon}(z) = (1 - z^2)^{1 - \delta}\left(1 + 2 c_0 z^2 + z^4\right)^{\delta/2}
$$
defines a compact convex centrally symmetric hexagon $K_{\delta,\varepsilon}$ with nonempty interior.

**Theorem 1 (Asymptotic lower bound for $K_{\delta,\varepsilon}$).** *As $\delta \to 0^+$, $r(K_{\delta,\varepsilon}) \to 1^-$ and*
$$
\lim_{\delta \to 0^+} \frac{R(K_{\delta,\varepsilon}) - \tfrac{1}{2}}{\sqrt{1 - r(K_{\delta,\varepsilon})}} = C_{\mathrm{hex}}(c_0) := \left(\frac{2 \beta_4(c_0)^2}{D_{\mathrm{hex}}(c_0)}\right)^{1/2},
$$
*where $\beta_4(c_0) = \frac{c_0(1+c_0)}{3} = \frac{999 \cdot 1999}{3 \cdot 10^6}$ and*
$$
D_{\mathrm{hex}}(c_0) = (1 + c_0)^2 + \sum_{m=2}^{\infty} \frac{g_m(c_0)^2}{2m - 1}, \qquad g_m(c_0) = \frac{1 - (-1)^m T_m(c_0)}{m} - \frac{1 - (-1)^{m-1} T_{m-1}(c_0)}{m - 1},
$$
*with $T_m$ the Chebyshev polynomial of the first kind. Moreover,*
$$
C_{\mathrm{hex}}(999/1000)^2 \in [0.1603519508,\; 0.1603520318] > \frac{160351}{1000000} > \frac{160335}{1000000}.
$$

*Proof.* Set $u(z) = \frac{1}{2}\log(1 + 2 c_0 z^2 + z^4) - \log(1 - z^2)$ on $\mathbb{D}$. Using $\log(1 - z^2) = -\sum_{m \ge 1} z^{2m}/m$ and $\frac{1}{2}\log(1 + 2 c_0 z^2 + z^4) = -\sum_{m \ge 1} (-1)^m T_m(c_0) z^{2m}/m$, we have
$$
u(z) = \sum_{m=1}^{\infty} \frac{1 - (-1)^m T_m(c_0)}{m} z^{2m}, \qquad (1 - z^2) u(z) = (1 + c_0) z^2 + \sum_{m=2}^{\infty} g_m(c_0) z^{2m}.
$$
Write $D_{\delta,\varepsilon}(z) - (1 - z^2) = (1 - z^2)(e^{\delta u(z)} - 1)$. On the unit circle $z = e^{i\theta}$, near the four roots of $1 + 2 c_0 z^2 + z^4 = 0$ we have $\operatorname{Re} u(z) \to -\infty$, so $(\operatorname{Re} u(z))_+$ is bounded there; near $z = \pm 1$ we have $\operatorname{Re} u(z) = -\log|1 - z^2| + O(1)$, so for $\delta \in (0, 1/4)$, $|1 - z^2| e^{\delta (\operatorname{Re} u(z))_+} \le C |1 - z^2|^{3/4}$; and $|u| \in L^4(S^1)$. By $|e^w - 1 - w| \le \frac{1}{2}|w|^2 e^{(\operatorname{Re} w)_+}$,
$$
\left|\frac{D_{\delta,\varepsilon}(z) - (1 - z^2)}{\delta} - (1 - z^2) u(z)\right| \le \frac{\delta}{2} |1 - z^2| \cdot |u(z)|^2 e^{\delta(\operatorname{Re} u(z))_+} \le C \delta |1 - z^2|^{3/4} |u(z)|^2 \in L^2(S^1).
$$
Hence $\frac{D_{\delta,\varepsilon}(z) - (1 - z^2)}{\delta} \to (1 - z^2) u(z)$ in $H^2(\mathbb{D})$ as $\delta \to 0^+$. Writing $D_{\delta,\varepsilon}(z) = 1 - \sum_{m \ge 1} (2m-1) b_{2m}(\delta) z^{2m}$ (odd coefficients vanish by central symmetry): $h(\delta) = b_2(\delta) = 1 - (1+c_0)\delta$, $b_4(\delta) = -\frac{g_2(c_0)}{3}\delta + O(\delta^2) = \beta_4(c_0)\delta + O(\delta^2)$, and since $\sum_{m \ge 2} (2m-1)|b_{2m}(\delta)/\delta|^2 = \sum_{m \ge 2} |d_{2m}(\delta)/\delta|^2/(2m-1)$ is dominated by the $H^2$ norm,
$$
\lim_{\delta \to 0^+} \frac{(1 - h(\delta))^2 + E_3(\delta)}{\delta^2} = (1 + c_0)^2 + \sum_{m=2}^{\infty} \frac{g_m(c_0)^2}{2m - 1} = D_{\mathrm{hex}}(c_0),
$$
with $E_3(\delta) = O(\delta^2)$. Because $L = 0$, $R = S/H^2 = \frac{1}{2} + \beta_4(c_0)\delta + O(\delta^2)$ while $1 - r = \frac{1}{2} D_{\mathrm{hex}}(c_0) \delta^2 + o(\delta^2)$, giving the limit $C_{\mathrm{hex}}(c_0)$.

For the certified lower bound on $C_{\mathrm{hex}}(c_0)^2$, $|T_m(c_0)| \le 1$ gives $|g_m(c_0)| \le \frac{2}{m-1}$ and $\frac{g_m(c_0)^2}{2m-1} \le \frac{4}{(2m-1)(m-1)^2} \le \frac{2}{(m-1)^3}$. By the exact telescoping identity $\frac{1}{(k-1)^2} - \frac{1}{k^2} - \frac{2}{k^3} = \frac{3k-2}{k^3(k-1)^2} > 0$ for all $k \ge 2$ (Check 1),
$$
\sum_{m=M+1}^{\infty} \frac{g_m(c_0)^2}{2m - 1} \le \sum_{k=M}^{\infty} \frac{2}{k^3} < \frac{1}{(M - 1)^2}.
$$
In `verify_certificate.py` (Check 4), evaluating $D_{\mathrm{hex}}(999/1000)$ through $M = 600$ with $O(\log m)$ binary Chebyshev doubling in 128-bit outward-rounded dyadic rational intervals and adding $[0, 1/599^2]$ certifies $C_{\mathrm{hex}}(999/1000)^2 \in [0.1603519508, 0.1603520318] > 0.160351 > 0.160335$. $\square$

---

## 5. Theorem 2: Uniform Asymptotic Upper Bound for All Kites and Isosceles Triangles

Every $P \in \mathcal{K}$ has an axis of reflection symmetry. Aligning this axis with the real line and applying $x \mapsto -x$ if needed, its exterior Schwarz-Christoffel derivative is
$$
D(z) = (1 - z)^{2\alpha_0}(1 + z)^{2\alpha_\pi}(1 - 2\cos\phi\, z + z^2)^{2\alpha_1},
$$
with $\phi \in (0, \pi/2]$, $\alpha_1 \in (0, \frac{1}{2(1+\cos\phi)}]$, $\alpha_0 = \frac{1 - 2\alpha_1(1+\cos\phi)}{2} \ge 0$, and $\alpha_\pi = \frac{1 - 2\alpha_1(1-\cos\phi)}{2} \ge 0$. (Isosceles triangles are $\alpha_0 = 0$; rhombi are $\phi = \pi/2$.) Let $c = \cos\phi \in [0, 1)$. The moments $\mu_k = \alpha_0 + (-1)^k \alpha_\pi + 2\alpha_1 T_k(c)$ satisfy $\mu_1 = 0$, $h = b_2 = \mu_2 = 1 - 4\alpha_1(1 - c^2)$, $\mu_4 = 1 - 16\alpha_1 c^2(1 - c^2)$, and with $\delta = 1 - h = 4\alpha_1(1 - c^2)$ (verified in Check 2):
$$
b_4 = \frac{\mu_4 - \mu_2^2}{6} = \frac{\delta(1 - 2c^2)}{3} - \frac{\delta^2}{6}.
$$

**Theorem 2 (Uniform upper bound on $\mathcal{K}$ as $r \to 1^-$).** *Every sequence $P_k \in \mathcal{K}$ with $r(P_k) \to 1^-$ satisfies*
$$
\limsup_{k \to \infty} \frac{R(P_k) - \tfrac{1}{2}}{\sqrt{1 - r(P_k)}} < \sqrt{\frac{160335}{1000000}} \approx 0.40041853.
$$
*Moreover, thin rhombi achieve the exact limit $\frac{1}{3\sqrt{\ln 2}} \approx 0.40037415$.*

*Proof.* Since $r = 2|h|/(1+d) \le 2|h|/(1+|h|^2)$, $r(P_k) \to 1^-$ forces $|h_k| \to 1^-$ and $E_3(P_k) \to 0$. Passing to a subsequence, every sequence falls into one of three exhaustive regimes:

**Regime 2 ($h_k = 1 - \delta_k \to +1^-$ and $c_k = \cos\phi_k \ge 1/\sqrt{2}$).** Here $1 - 2c_k^2 \le 0$, so $b_4(P_k) \le 0$. By Lemma 3.1,
$$
\frac{R(P_k) - \tfrac{1}{2}}{\sqrt{1 - r(P_k)}} \le \frac{C_1}{H_k^{3/2}}\sqrt{\delta_k^2 + E_3(P_k)} \longrightarrow 0.
$$

**Regime 1 ($h_k = 1 - \delta_k \to +1^-$ and $c_k = \cos\phi_k \in [0, 1/\sqrt{2}]$).** Passing to a subsequence, $c_k \to c_* \in [0, 1/\sqrt{2}]$. Since $1 - c_k^2 \ge 1/2$, we have $\alpha_{1,k} = \frac{\delta_k}{4(1 - c_k^2)} \le \frac{\delta_k}{2} \to 0$. Write $\log\frac{D_k(z)}{1-z^2} = \delta_k u_{c_k}(z)$ where $u_c(z) = \sum_{k=1}^{\infty} u_k(c) z^k$, $u_1(c) = 0$, and by the exact Chebyshev identities $1 - T_{2m}(c) = 2(1-c^2)U_{m-1}(c)^2$ and $c - T_{2m+1}(c) = 2(1-c^2)U_m(c)U_{m-1}(c)$ (verified in $\mathbb{Q}[c]$ in Check 2),
$$
u_{2m}(c) = \frac{U_{m-1}(c)^2}{m}, \qquad u_{2m+1}(c) = \frac{2 U_m(c) U_{m-1}(c)}{2m + 1} \qquad (m \ge 1).
$$
Fix $N = 80$. For each finite index $3 \le n \le N$, $b_n(P_k)$ is a polynomial in $(\delta_k, c_k)$ with $\lim_{k \to \infty} b_n(P_k)/\delta_k = -(u_n(c_*) - u_{n-2}(c_*))/(n-1)$. Dropping the nonnegative tail $n > N$ gives
$$
\liminf_{k \to \infty} \frac{\delta_k^2 + E_3(P_k)}{\delta_k^2} \ge 1 + \sum_{n=3}^{N} \frac{\big(u_n(c_*) - u_{n-2}(c_*)\big)^2}{n - 1} =: D_N(c_*).
$$
Applying Lemma 3.1 with $h_k \to 1$, $H_k \to 2$, and $b_4(P_k)/\delta_k \to (1 - 2c_*^2)/3 \ge 0$ gives
$$
\limsup_{k \to \infty} \frac{R(P_k) - \tfrac{1}{2}}{\sqrt{1 - r(P_k)}} \le \left(\frac{2(1 - 2c_*^2)^2}{9 D_N(c_*)}\right)^{1/2} =: C_N(c_*).
$$
Since $(71/100)^2 = 5041/10000 > 1/2$, we have $c_* \in [0, 71/100]$. Check 5b of `verify_certificate.py` certifies via a gapless 16-leaf outward-rounded dyadic rational interval tiling of $[0, 71/100]$ that $C_{80}(c)^2 < \frac{160335}{1000000}$ for every $c \in [0, 71/100]$.

**Regime 3 ($h_k = -(1 - \delta_k) \to -1^+$).** Here $4\alpha_{1,k}(1 - c_k^2) = 2 - \delta_k$. Since $\alpha_{1,k} \le 1/2$ and $1 - c_k^2 \le 1$, we have $\alpha_{0,k} + \alpha_{\pi,k} = 1 - 2\alpha_{1,k} \le \delta_k/2$ and $0 \le 2\alpha_{1,k} c_k = \alpha_{\pi,k} - \alpha_{0,k} \le \delta_k/2$, so $c_k = O(\delta_k)$ and $\alpha_{0,k} + \alpha_{\pi,k} = \frac{\delta_k}{2} + O(\delta_k^2)$. Passing to a subsequence, $\frac{\alpha_{0,k} - \alpha_{\pi,k}}{\delta_k/2} \to t \in [-1, 1]$ and $c_k/(\delta_k/2) \to -t$. Rotating $P_k$ by $\pi/2$ ($z \mapsto i z$, invariant for $r$ and $R$, giving $h_{\mathrm{rot},k} = 1 - \delta_k > 0$),
$$
\frac{D_{\mathrm{rot},k}(z) - (1 - z^2)}{\delta_k} \longrightarrow (1 - z^2)\left[\frac{1}{2}\log\frac{1 + z^2}{1 - z^2}\right] + t\left[\frac{1 - z^2}{2}\log\frac{1 - i z}{1 + i z} - i z\right]
$$
coefficientwise on $3 \le n \le 80$. The even part is identical to the rhombus ($c = 0$) independently of $t$, while the odd part is purely imaginary. Hence $b_4(P_k)/\delta_k \to 1/3$ and $\liminf (\delta_k^2 + E_3(P_k))/\delta_k^2 \ge D_{80}(0)$, so by Lemma 3.1 and Check 5a,
$$
\limsup_{k \to \infty} \frac{R(P_k) - \tfrac{1}{2}}{\sqrt{1 - r(P_k)}} \le C_{80}(0) < \sqrt{\frac{160318}{1000000}} < \sqrt{\frac{160335}{1000000}}.
$$

**Exact rhombus constant.** At $c = 0$, $u_{2m}(0) = 1/m$ for odd $m$ and $0$ for even $m$, so $D_\infty(0) = 1 + \sum_{j=1}^\infty \left[\frac{1}{(4j-1)(2j-1)^2} + \frac{1}{(4j+1)(2j+1)^2}\right]$. By the exact partial-fraction identities (Check 3) $\frac{1}{(4j-1)(2j-1)^2} = \frac{1}{(2j-1)^2} - \frac{2}{2j-1} + \frac{4}{4j-1}$ and $\frac{1}{(4j+1)(2j+1)^2} = -\frac{1}{(2j+1)^2} - \frac{2}{2j+1} + \frac{4}{4j+1}$, the $J$-th partial sum telescopes to $4\sum_{m=J}^{2J} \frac{1}{2m+1} - \frac{2}{2J+1} - \frac{1}{(2J+1)^2} \to 2\ln 2$. Thus thin rhombi achieve $\frac{\sqrt{2}/3}{\sqrt{2\ln 2}} = \frac{1}{3\sqrt{\ln 2}}$. $\square$

---

## 6. Proof of the Main Theorem

By Theorem 1 and Theorem 2, setting $S_{\mathrm{sep}} = \frac{160335}{1000000}$,
$$
\lim_{\delta \to 0^+} \frac{R(K_{\delta,\varepsilon}) - \tfrac{1}{2}}{\sqrt{1 - r(K_{\delta,\varepsilon})}} > \sqrt{S_{\mathrm{sep}}} > \limsup_{\substack{P \in \mathcal{K} \\ r(P) \to 1^-}} \frac{R(P) - \tfrac{1}{2}}{\sqrt{1 - r(P)}}.
$$
Hence there exists $r_0 \in (0, 1)$ such that every $P \in \mathcal{K}$ with $r(P) \ge r_0$ satisfies $R(P) < \frac{1}{2} + \sqrt{S_{\mathrm{sep}}}\sqrt{1 - r(P)}$, and there exists $\delta_0 \in (0, 1/2)$ such that every $\delta \in (0, \delta_0)$ satisfies both $r(K_{\delta,\varepsilon}) \ge r_0$ and $R(K_{\delta,\varepsilon}) > \frac{1}{2} + \sqrt{S_{\mathrm{sep}}}\sqrt{1 - r(K_{\delta,\varepsilon})}$. Therefore, for every $\delta \in (0, \delta_0)$, every $P \in \mathcal{K}$ with $r(P) = r(K_{\delta,\varepsilon})$ has $R(P) < R(K_{\delta,\varepsilon})$, and hence $I_P < I_{K_{\delta,\varepsilon}}$ when scaled to match $(m_+, m_-)$. This disproves PC-91247. $\square$

---

## 7. Theorem-to-Check Mapping (`verify_certificate.py`)

| Check in `verify_certificate.py` | Mathematical Role in `proof.md` | Verification Method |
|---|---|---|
| Check 1 (3 checks) | Lemma 2.1 Parseval weight $n^2-(n-2)^2=4(n-1)$, Theorem 1 telescoping tail $\frac{2}{k^3} < \frac{1}{(k-1)^2} - \frac{1}{k^2}$, and $\frac{71}{100} > \frac{1}{\sqrt{2}}$ | Exact `int` / `fractions.Fraction` |
| Check 2 (2 checks) | Section 5 exact kite $b_2, b_4$ formulas and $\mathbb{Q}[c]$ Chebyshev $U_m$ polynomial identities | Exact `Fraction` and polynomial arithmetic in $\mathbb{Q}[c]$ |
| Check 3 (2 checks) | Theorem 2 exact rhombus partial-fraction & partial-sum identity $\to 2\ln 2$ | Exact `Fraction` |
| Check 4 (2 checks) | Theorem 1 certified lower bound $C_{\mathrm{hex}}(999/1000)^2 \in [0.1603519508, 0.1603520318] > 0.160351 > 0.160335$ | 128-bit outward-rounded dyadic intervals ($M=600$, binary Chebyshev doubling) |
| Check 5a (1 check) | Theorem 2 Regime 3 & rhombus endpoint $C_{80}(0)^2 \in [0.1603175085, 0.1603175086] < 0.160335$ | 128-bit outward-rounded dyadic intervals ($N=80$) |
| Check 5b (2 checks) | Theorem 2 Regime 1 uniform bound $C_{\mathrm{kite}}(c)^2 < 0.160335$ on $[0, 71/100]$ | Gapless 16-leaf adaptive bisection tiling (5 fast $N=10$, 11 full $N=80$) |
| Check 6 (6 checks) | Adversarial negative controls (unchamfered rhombus $c_0=1$, over-tight thresholds, coarse $N=20$, Regime 2 sign, broken tiling) | Exact fail-closed assertions |
