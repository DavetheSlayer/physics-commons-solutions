# PC-91252: Higher-Order WKB Invariants, Universal Liouville Kernel Constraints, Exact Legendre Spectral Gap, and Fixed-Pair Nonlinear Stability for Two-Degree Internal Gravity Mode Inversion

## 1. Problem Setup and Scope

Consider the inviscid nonrotating Boussinesq shell on $x \in [0, 1]$ with squared Brunt--V\"ais\"al\"a frequency profile
$$
\rho \in \mathcal{A} := \{ \rho \in C^\infty[0, 1] : \rho(x) > 0 \text{ and } \rho'(x) < 0 \text{ for all } x \in [0, 1] \}.
$$
For each angular degree $\ell \in \{1, 2\}$, let $a_1 = 3/2$ ($A_1 = a_1^2 = 9/4$) and $a_2 = 5/2$ ($A_2 = a_2^2 = 25/4$), and let $\{\lambda_{\ell, n}(\rho)\}_{n=1}^\infty$ be the increasing Dirichlet eigenvalues of
$$
-y''(x) + a_\ell^2 y(x) = \lambda \rho(x) y(x), \qquad y(0) = y(1) = 0.
\tag{1}
$$
Let $y_a(x, \lambda)$ solve (1) with initial data $y_a(0, \lambda) = 0$, $y_a'(0, \lambda) = 1$, and set $D_a(\lambda; \rho) := y_a(1, \lambda)$. By Hadamard factorization (as established in the proposer's analysis, Section 2), $D_a(\lambda; \rho) = \frac{\sinh a}{a} \prod_{n=1}^\infty (1 - \lambda/\lambda_{\ell, n}(\rho))$ is uniquely determined by the spectrum $\{\lambda_{\ell, n}(\rho)\}_{n=1}^\infty$.

**Scope (Partial progress).** Full global injectivity of the two-degree spectral map $\Phi(\rho) = (\{\lambda_{1,n}(\rho)\}, \{\lambda_{2,n}(\rho)\})$ across all of $\mathcal{A}$ remains open. In this work we prove four self-contained theorems that directly address the main gaps identified in the proposer's analysis:

1. **Theorem 1 (Higher-Order Exact WKB/KdV Bulk and Boundary Invariants):** Extends the proposer's $O(k^{-2})$ expansion of $\log(2k D_a(-k^2))$ through $O(k^{-4})$, extracting four new exact global spectral invariants ($I_{1,0}$, $B_{2,0}$, $I_{3,1}$, $B_{4,1}$) for every $\rho \in \mathcal{A}$, separating an explicit pair of distinct strictly decreasing profiles that match all lower-order invariants ($\rho(0)$, $\rho(1)$, $T$, $J$, $I_{1,0}$), and yielding unconditional uniqueness for all real-coefficient cubic polynomials without any algebraic-coefficient hypothesis.
2. **Theorem 2 (Universal Liouville Asymptotics and Linearized Kernel Constraints at Every $\rho_0 \in \mathcal{A}$):** At every strictly decreasing profile $\rho_0 \in \mathcal{A}$ (not only the uniform background), establishes the uniform asymptotic decomposition of $u_{\ell, n}(s)^2$ and $\omega_n(u_{2,n}(s)^2 - u_{1,n}(s)^2)$ with strictly negative convex weight $W(s) < 0$ on $(0, T)$, proves exact endpoint vanishing $h(0) = h(1) = 0$ for every $h \in \ker D\Phi(\rho_0) \cap C^2[0,1]$, and establishes coupled Appell--Lenard invariance $\mathcal{L}_{V_\ell} F \in \{u_{\ell,n}^2\}^\perp$.
3. **Theorem 3 (Exact Legendre Spectrum, Universal Spectral Gap, and Linear $L^2$-Stability of $\mathcal{T}_b$):** Diagonalizes the proposer's folded positive-average operator $\mathcal{T}_b$ explicitly for $b_{\mathrm{lin}}(x) = \frac{1}{2} - x$ in terms of odd Legendre derivatives $P'_{2k-1}(1-2x)$ with exact eigenvalues $\lambda_k = 1 - \frac{1}{k(2k-1)}$ ($k \ge 1$, sharp gap $\lambda_2 = 5/6$), proves the universal spectral gap $\frac{5}{6}\eta$ for every strictly decreasing $b \in C^1[0,1]$ with $-\bar\eta \le b' \le -\eta < 0$, and derives an explicit quantitative linear $L^2$-stability bound (plus an elementary cubic sup-norm bound) when $C(0) = 0$.
4. **Theorem 4 (Fixed-Pair Nonlinear Uniqueness and Quantitative Stability Near Any Uniform State):** Combines imaginary-wavenumber ($k = i n \pi$) Volterra identities with Theorem 3 to prove true nonlinear uniqueness for **one fixed pair** $(\rho, \sigma)$ near any uniform background $c > 0$ inside any Sobolev-ratio cone $\|h\|_{C^2} \le \Lambda(\|h_e\|_{L^2} + \|H_o\|_{L^2})$ (which automatically includes all real-coefficient polynomials of any fixed degree $d \ge 1$), eliminating both the proposer's analytic-family/path assumption and the algebraic-coefficient restriction, with explicit rational constants.

---

## 2. Theorem 1: Exact Higher-Order WKB/KdV Bulk and Boundary Invariants

### Theorem 1
Let $\rho \in \mathcal{A}$. For $a > 0$ and $A = a^2$, define the Riccati densities $R_m(x; A)$ ($m \ge -1$) recursively by
$$
R_{-1} = \sqrt{\rho}, \qquad R_0 = -\frac{\rho'}{4\rho}, \qquad R_1 = \frac{A - R_0' - R_0^2}{2\sqrt{\rho}}, \qquad
R_m = \frac{-R_{m-1}' - \sum_{j=0}^{m-1} R_j R_{m-1-j}}{2\sqrt{\rho}} \quad (m \ge 2).
\tag{2}
$$
Then as $k \to +\infty$,
$$
\log\big(2k D_a(-k^2; \rho)\big) = k \int_0^1 \sqrt{\rho(x)}\,dx - \frac{1}{4}\log\big(\rho(0)\rho(1)\big) + \sum_{r=0}^R \frac{I_{2r+1}(A)}{k^{2r+1}} + \sum_{m=1}^R \frac{B_{2m}(A)}{k^{2m}} + O\big(k^{-(2R+2)}\big),
\tag{3}
$$
where $I_{2r+1}(A) = \int_0^1 R_{2r+1}(x; A)\,dx$ and $B_{2m}(A)$ is the coefficient of $k^{-2m}$ in $-\frac{1}{2}\big[\log(1 + u_A(0,k)) + \log(1 + u_A(1,k))\big]$ with $u_A(x, k) = \sum_{r \ge 0} \frac{R_{2r+1}(x; A)}{k^{2r+2}\sqrt{\rho(x)}}$.

In particular, the two spectra at $a_1 = 3/2$ ($A_1 = 9/4$) and $a_2 = 5/2$ ($A_2 = 25/4$) uniquely determine, in addition to $\rho(0)$, $\rho(1)$, $T = \int_0^1 \sqrt{\rho}\,dx$, and $J = \int_0^1 \rho^{-1/2}\,dx$, the following four exact global invariants:
1. ($O(k^{-1})$, $A^0$ bulk energy):
$$
I_{1,0}(\rho) := \frac{1}{8}\left(\frac{\rho'(1)}{\rho(1)^{3/2}} - \frac{\rho'(0)}{\rho(0)^{3/2}}\right) + \frac{1}{32}\int_0^1 \frac{\rho'(x)^2}{\rho(x)^{5/2}}\,dx.
\tag{4}
$$
2. ($O(k^{-2})$, $A^0$ endpoint curvature):
$$
B_{2,0}(\rho) := -\frac{4\rho(0)\rho''(0) - 5\rho'(0)^2}{64\rho(0)^3} - \frac{4\rho(1)\rho''(1) - 5\rho'(1)^2}{64\rho(1)^3}.
\tag{5}
$$
3. ($O(k^{-3})$, $(I_3(A_2) - I_3(A_1))/(A_2 - A_1)$ coupled bulk-energy and $\rho^{-3/2}$-moment):
$$
I_{3,1}(\rho) := -\frac{3}{16}\left(\frac{\rho'(1)}{\rho(1)^{5/2}} - \frac{\rho'(0)}{\rho(0)^{5/2}}\right) - \frac{5}{64}\int_0^1 \frac{\rho'(x)^2}{\rho(x)^{7/2}}\,dx - \frac{17}{16}\int_0^1 \frac{dx}{\rho(x)^{3/2}}.
\tag{6}
$$
4. ($O(k^{-4})$, $(B_4(A_2) - B_4(A_1))/(A_2 - A_1)$ minus the known endpoint term $\frac{17}{16}(\rho(0)^{-2} + \rho(1)^{-2})$):
$$
B_{4,1}(\rho) := \frac{8\rho(0)\rho''(0) - 15\rho'(0)^2}{64\rho(0)^4} + \frac{8\rho(1)\rho''(1) - 15\rho'(1)^2}{64\rho(1)^4}.
\tag{7}
$$

### Proof of Theorem 1
At $\lambda = -k^2$ ($k > 0$), equation (1) reads $y'' = (k^2 \rho(x) + A) y$. For $k$ sufficiently large, standard Liouville--Green (WKB) theory yields two linearly independent solutions $y_\pm(x, k) = \exp\big(\int_0^x R_\pm(t, k)\,dt\big)$ whose logarithmic derivatives satisfy the Riccati equation $R_\pm' + R_\pm^2 = k^2 \rho + A$ and have asymptotic expansions
$$
R_+(x, k) \sim k\sqrt{\rho(x)} + \sum_{m=0}^\infty \frac{R_m(x; A)}{k^m}, \qquad R_-(x, k) = R_+(x, -k).
$$
Substituting into $R_+' + R_+^2 = k^2 \rho + A$ and equating coefficients of $k^{1-m}$ yields (2) identically.

Write $R_+ = R_{\mathrm{odd}} + R_{\mathrm{even}}$, where $R_{\mathrm{odd}}(x, k) = k\sqrt{\rho(x)} + \sum_{r \ge 0} R_{2r+1}(x; A) k^{-(2r+1)}$ and $R_{\mathrm{even}}(x, k) = \sum_{m \ge 0} R_{2m}(x; A) k^{-2m}$. Then $R_+ + R_- = 2 R_{\mathrm{even}}$ and $R_+ - R_- = 2 R_{\mathrm{odd}}$. By constancy of the Wronskian $W(y_-, y_+) = y_- y_+ (R_+ - R_-)$, taking the logarithmic derivative gives
$$
(R_+ + R_-) + \frac{(R_+ - R_-)'}{R_+ - R_-} = 0 \implies R_{\mathrm{even}}(x, k) = -\frac{1}{2}\frac{d}{dx}\log R_{\mathrm{odd}}(x, k) = -\frac{\rho'(x)}{4\rho(x)} - \frac{1}{2}\frac{d}{dx}\log\big(1 + u_A(x, k)\big).
$$
In particular, at $m = 1$, $R_2 = -\frac{1}{2}(R_1/\sqrt{\rho})'$ identically (checked in exact differential-polynomial arithmetic in `verify_certificate.py`). Integrating $R_{\mathrm{even}}$ from $0$ to $1$ gives
$$
\int_0^1 R_{\mathrm{even}}(x, k)\,dx = -\frac{1}{4}\log\frac{\rho(1)}{\rho(0)} - \frac{1}{2}\log\frac{1 + u_A(1, k)}{1 + u_A(0, k)}.
$$
Since $y_a(x, -k^2) = \frac{y_+(x, k) - y_-(x, k)}{R_+(0, k) - R_-(0, k)}$ and $y_-(1, k)/y_+(1, k) = O(e^{-2kT})$ (smaller than every power $k^{-N}$), we obtain
$$
2k D_a(-k^2; \rho) = \frac{2k}{2 R_{\mathrm{odd}}(0, k)} \exp\left(\int_0^1 R_{\mathrm{odd}}(x, k)\,dx + \int_0^1 R_{\mathrm{even}}(x, k)\,dx\right)\big(1 + O(e^{-2kT})\big).
$$
Using $R_{\mathrm{odd}}(0, k) = k\sqrt{\rho(0)}\,(1 + u_A(0, k))$ and taking logarithms gives (3) verbatim.

Evaluating (2) explicitly:
- $R_1(x; A) = \frac{A}{2\sqrt{\rho}} + \frac{4\rho\rho'' - 5(\rho')^2}{32\rho^{5/2}}$. Since $\frac{1}{8}\big(\frac{\rho'}{\rho^{3/2}}\big)' = \frac{4\rho\rho'' - 6(\rho')^2}{32\rho^{5/2}}$, integrating over $[0, 1]$ gives $I_1(A) = \frac{A}{2} J + I_{1,0}(\rho)$. Since $I_1(A_1)$ and $I_1(A_2)$ are both spectral invariants and $A_1 \neq A_2$, both $J$ and $I_{1,0}(\rho)$ are uniquely determined, proving (4).
- $B_2(A) = -\frac{1}{2}\big[R_1/\sqrt{\rho}\big]_{x=0} - \frac{1}{2}\big[R_1/\sqrt{\rho}\big]_{x=1} = -\frac{A}{4}(\rho(0)^{-1} + \rho(1)^{-1}) + B_{2,0}(\rho)$. Separating $A^1$ and $A^0$ using $A_1 \neq A_2$ determines $\rho(0)^{-1} + \rho(1)^{-1}$ (hence $\rho(0), \rho(1)$ together with $\rho(0)\rho(1)$ and $\rho' < 0$) and $B_{2,0}(\rho)$, proving (5).
- For $R_3(x; A)$, exact recursion yields
  $$
  R_3|_{A^2} = -\frac{1}{8\rho^{3/2}}, \qquad R_3|_{A^1} = -\frac{12\rho\rho'' - 25(\rho')^2}{64\rho^{7/2}} = -\frac{3}{16}\frac{d}{dx}\left(\frac{\rho'}{\rho^{5/2}}\right) - \frac{5}{64}\frac{(\rho')^2}{\rho^{7/2}}.
  $$
  Taking $\frac{I_3(A_2) - I_3(A_1)}{A_2 - A_1}$ eliminates the $A^0$ term and multiplies $R_3|_{A^2}$ by $A_1 + A_2 = \frac{9}{4} + \frac{25}{4} = \frac{17}{2}$, giving coefficient $-\frac{17}{16}$ and proving (6).
- For $B_4(A)$, the $k^{-4}$ coefficient of $-\frac{1}{2}\log(1 + u_A)$ is $-\frac{1}{2}\frac{R_3}{\sqrt{\rho}} + \frac{1}{4}\big(\frac{R_1}{\sqrt{\rho}}\big)^2$. Its $A^2$ part is $\frac{1}{8\rho^2}$ (already known at $x \in \{0, 1\}$) and its $A^1$ part is $\frac{8\rho\rho'' - 15(\rho')^2}{64\rho^4}$. Subtracting $A_1$ from $A_2$, dividing by $A_2 - A_1 = 4$, and subtracting $\frac{A_1+A_2}{8}(\rho(0)^{-2}+\rho(1)^{-2}) = \frac{17}{16}(\rho(0)^{-2}+\rho(1)^{-2})$ determines $B_{4,1}(\rho)$, proving (7). $\square$

### Corollary 1A (Exact Separation Beyond Lower-Order Invariants)
There exist two distinct profiles $\rho_+,\rho_-\in\mathcal A$ with the same $\rho(0)$, $\rho(1)$, $T=\int_0^1\sqrt{\rho}\,dx$, $J=\int_0^1\rho^{-1/2}\,dx$, and $I_{1,0}$, but with different values of $B_{2,0}$.

For $u\in[-1,1]$, define
$$
f(u)=u(1-u^2)(9-u^2)^2\left(1833u^4-1660u^2+275\right),
\qquad
D_\pm(u)=1\pm\frac{f(u)}{100000},
$$
$$
X_\pm(u)=\frac12\int_{-1}^{u}D_\pm(v)\,dv,
\qquad
\rho_\pm\bigl(X_\pm(u)\bigr)=\left(\frac{3+u}{2}\right)^{-4}.
$$

*Proof.* Let $q(r)=1833r^2-1660r+275$. For $0\le r\le1$,
$$
448-q(r)=(1-r)(173+1833r)\ge0,
$$
$$
q(r)=1833\left(r-\frac{830}{1833}\right)^2+275-\frac{830^2}{1833}>-101,
$$
so $|q(r)|\le448$. Hence $|f(u)|\le81\cdot448=36288$ and $D_\pm(u)>1/2$ on $[-1,1]$. Since $f$ is odd, $X_\pm(-1)=0$ and $X_\pm(1)=1$. As $X_\pm'=D_\pm/2>0$, each $X_\pm$ is a smooth diffeomorphism of $[-1,1]$ onto $[0,1]$. Therefore $\rho_\pm\in C^\infty[0,1]$, $\rho_\pm>0$, and $\rho_\pm'<0$. Their endpoint values are $\rho_\pm(0)=1$ and $\rho_\pm(1)=1/16$. They are distinct: both are strictly decreasing functions of the same parameter $u$, and $X_+'\ne X_-'$.

Set $z(u)=(3+u)/2$ and $p_\pm=\sqrt{\rho_\pm}$, so $p_\pm(X_\pm(u))=z(u)^{-2}$. Then
$$
T(\rho_\pm)=\frac12\int_{-1}^{1}z(u)^{-2}D_\pm(u)\,du,
\qquad
J(\rho_\pm)=\frac12\int_{-1}^{1}z(u)^{2}D_\pm(u)\,du.
$$
Clearing the first denominator gives
$$
\frac{f(u)}{z(u)^2}=4u(1-u^2)(3-u)^2(1833u^4-1660u^2+275),
$$
and exact integration gives
$$
\int_{-1}^{1}\frac{f(u)}{z(u)^2}\,du=0,
\qquad
\int_{-1}^{1}z(u)^2f(u)\,du=0.
$$
The unperturbed map $D=1$ gives $z=1+x$. Consequently,
$$
T(\rho_\pm)=\int_0^1(1+x)^{-2}\,dx=\frac12,
\qquad
J(\rho_\pm)=\int_0^1(1+x)^2\,dx=\frac73.
$$

For $\rho=p^2$ with $p>0$, formula (4) becomes
$$
I_{1,0}(\rho)=\frac14\left[\frac{p'(x)}{p(x)^2}\right]_{x=0}^{x=1}
+\frac18\int_0^1\frac{p'(x)^2}{p(x)^3}\,dx.
$$
Since $f(\pm1)=0$, $D_\pm(\pm1)=1$. Differentiating with respect to $x$ gives $p_\pm'(0)=-2$ and $p_\pm'(1)=-1/4$, hence
$$
\frac14\left[\frac{p_\pm'}{p_\pm^2}\right]_0^1=-\frac12.
$$
Moreover, $\frac{d}{du}z^{-2}=-z^{-3}$, and therefore
$$
\int_0^1\frac{(p_\pm'(x))^2}{p_\pm(x)^3}\,dx
=2\int_{-1}^{1}\frac{du}{D_\pm(u)}.
$$
Because $D_-(-u)=D_+(u)$, substituting $u\mapsto-u$ shows that these integrals are equal. Thus $I_{1,0}(\rho_+)=I_{1,0}(\rho_-)$.

Finally, differentiating twice with respect to $x$ gives
$$
\rho_+''(0)=\frac{48164}{3125},\quad
\rho_+''(1)=\frac{8457}{50000},\quad
\rho_-''(0)=\frac{76836}{3125},\quad
\rho_-''(1)=\frac{22793}{50000}.
$$
Substitution into (5) gives
$$
B_{2,0}(\rho_+)=\frac{8064}{3125},
\qquad
B_{2,0}(\rho_-)=-\frac{8064}{3125}.
$$
Thus $B_{2,0}$ separates $\rho_+$ and $\rho_-$. All algebraic and integral identities in this construction are also checked in exact rational arithmetic in `verify_certificate.py`. $\square$

*Remark on the pair used before Revision 2.* The previous pair $\rho_A(x)=(2-x)^2$ and $\rho_B(x)=\big(2-x+\frac1{10}x(1-x)(1-2x)\big)^2$ shares $\rho(0)=4$, $\rho(1)=1$, and $T=3/2$. It is already separated by the lower-order invariants:
$$
\begin{aligned}
J(\rho_A)&=\ln 2\in(0.693147,\,0.693148),&
J(\rho_B)&\in(0.6941,\,0.6943),\\
I_{1,0}(\rho_A)&=-\frac9{64},&
I_{1,0}(\rho_B)&\in(-0.123,\,-0.121).
\end{aligned}
$$
The bounds follow from the series for $\ln 2$ and the midpoint rule with its second-derivative error bound, as checked in `verify_certificate.py`. This previous pair is therefore not used as evidence of separation beyond the lower-order invariants.

### Corollary 1B (Unconditional Uniqueness for Real-Coefficient Cubics)
If $\rho, \sigma \in \mathcal{A}$ are polynomials of degree at most $3$ with arbitrary real coefficients (no algebraic-coefficient restriction) and identical $\ell = 1, 2$ spectra, then $\rho \equiv \sigma$.

*Proof.* By Theorem 1, $\rho(0) = \sigma(0)$ and $\rho(1) = \sigma(1)$, so $\rho(x) - \sigma(x) = x(1-x)(\alpha + \beta x)$ changes sign at most once in $(0, 1)$. Since $\int_0^1 (\sqrt{\rho} - \sqrt{\sigma})\,dx = 0$ and $\int_0^1 (\sqrt{\rho} - \sqrt{\sigma})(\rho\sigma)^{-1/2}\,dx = 0$ with strictly increasing weight $(\rho\sigma)^{-1/2}$, the proposer's single-crossing exclusion forces $\rho \equiv \sigma$. $\square$

---

## 3. Theorem 2: Universal Liouville Asymptotics and Linearized Kernel Constraints at Every $\rho_0 \in \mathcal{A}$

Let $\rho_0 \in \mathcal{A}$ be any strictly decreasing profile. Pass to Liouville coordinates
$$
s(x) = \int_0^x \sqrt{\rho_0(t)}\,dt, \qquad T = s(1), \qquad H(s) = \rho_0(x(s))^{1/4}, \qquad w(s) = H(s)^{-4} = \frac{1}{\rho_0(x(s))}.
$$
Then $w \in C^\infty[0, T]$ is strictly positive and strictly increasing ($w'(s) > 0$), and $u_{\ell, n}(s) = H(s) y_{\ell, n}(x(s))$ (normalized by $\int_0^T u_{\ell, n}(s)^2\,ds = 1$) solves
$$
-u_{\ell, n}''(s) + V_\ell(s) u_{\ell, n}(s) = \lambda_{\ell, n} u_{\ell, n}(s), \qquad u_{\ell, n}(0) = u_{\ell, n}(T) = 0,
\tag{8}
$$
where $V_\ell(s) = q_0(s) + A_\ell w(s)$ and $q_0(s) = H''(s)/H(s)$.

By first-order perturbation theory of (1), the Fr\'echet derivative of $\lambda_{\ell, n}$ at $\rho_0$ in direction $h \in C^2[0, 1]$ is $\delta\lambda_{\ell, n}[h] = -\lambda_{\ell, n} \int_0^1 h(x) y_{\ell, n}(x)^2\,dx / \int_0^1 \rho_0 y_{\ell, n}^2\,dx$. In Liouville coordinates, setting $g(s) := h(x(s))/\rho_0(x(s))$, we have $h \in \ker D\Phi(\rho_0)$ if and only if
$$
\int_0^T g(s) u_{\ell, n}(s)^2\,ds = 0 \qquad \text{for } \ell \in \{1, 2\} \text{ and all } n \ge 1.
\tag{9}
$$

### Theorem 2
For every $\rho_0 \in \mathcal{A}$, set $\omega_n := n\pi/T$ and define
$$
W(s) := \int_0^s w(t)\,dt - \frac{s}{T}\int_0^T w(t)\,dt \qquad (s \in [0, T]).
$$
Then:
1. **(Strict Convexity and Sign of $W$):** $W(0) = W(T) = 0$, $W''(s) = w'(s) > 0$ on $[0, T]$, and consequently **$W(s) < 0$ for every $s \in (0, T)$**.
2. **(Universal Squared-Eigenfunction Decomposition):** Uniformly for $s \in [0, T]$ as $n \to \infty$,
   $$
   u_{1, n}(s)^2 = \frac{1}{T}\big(1 - \cos(2\omega_n s)\big) + O(\omega_n^{-1}),
   \tag{10}
   $$
   $$
   \frac{\omega_n}{A_2 - A_1}\big(u_{2, n}(s)^2 - u_{1, n}(s)^2\big) = -\frac{1}{T} W(s) \sin(2\omega_n s) + O(\omega_n^{-1}).
   \tag{11}
   $$
3. **(Exact Endpoint Vanishing and Integral Constraints on $\ker D\Phi(\rho_0)$):** Every $h \in \ker D\Phi(\rho_0) \cap C^2[0, 1]$ satisfies
   $$
   \int_0^1 \frac{h(x)}{\sqrt{\rho_0(x)}}\,dx = 0, \qquad \int_0^1 \frac{h(x)}{\rho_0(x)^{3/2}}\,dx = 0, \qquad h(0) = h(1) = 0.
   \tag{12}
   $$
4. **(Coupled Appell--Lenard Invariance):** For every $h \in \ker D\Phi(\rho_0) \cap C^2[0, 1]$, let $g(s) = h(x(s))/\rho_0(x(s))$ and $F(s) = \int_0^s g(t)\,dt$ (which satisfies $F(0) = F(T) = 0$). Then the third-order Appell--Lenard operator $\mathcal{L}_V F := -\frac{1}{4} F''' + V F' + \frac{1}{2} V' F$ satisfies
   $$
   \int_0^T \big(\mathcal{L}_{V_\ell} F(s)\big) u_{\ell, n}(s)^2\,ds = 0 \qquad (\ell \in \{1, 2\},\; n \ge 1).
   \tag{13}
   $$

### Proof of Theorem 2
1. $W(0) = W(T) = 0$ is immediate and $W''(s) = w'(s) > 0$ on $[0, T]$, so $W$ is strictly convex on $[0, T]$ and therefore strictly negative on $(0, T)$.

2. For any smooth potential $V\in C^\infty[0,T]$, standard Sturm--Liouville asymptotics for normalized Dirichlet eigenfunctions on $[0,T]$, with the sign chosen to agree with $\sin(\omega_ns)$, give uniformly on $[0,T]$:
   $$
   u_n(s)=\sqrt{\frac2T}\left[\sin(\omega_ns)-\frac1{2\omega_n}\left(\int_0^sV(t)\,dt-\frac sT\int_0^TV(t)\,dt\right)\cos(\omega_ns)\right]+O(\omega_n^{-2}).
   $$
   To see the sign, set $\overline V=T^{-1}\int_0^TV(t)\,dt$ and $Q(s)=\int_0^sV(t)\,dt-\frac sT\int_0^TV(t)\,dt$, so $Q(0)=Q(T)=0$. For
   $$
   \widetilde u_n(s)=\sqrt{\frac2T}\left[\sin(\omega_ns)-\frac{Q(s)}{2\omega_n}\cos(\omega_ns)\right],
   $$
   direct differentiation gives
   $$
   -\widetilde u_n''+(V-\omega_n^2-\overline V)\widetilde u_n
   =\sqrt{\frac2T}\frac{\cos(\omega_ns)}{2\omega_n}
   \left[Q''(s)-(V(s)-\overline V)Q(s)\right]
   =O(\omega_n^{-1}).
   $$
   Here $\lambda_n=\omega_n^2+\overline V+O(\omega_n^{-2})$; with the opposite sign of $Q$, the order-$\omega_n^0$ terms would leave $2(V-\overline V)\sqrt{2/T}\sin(\omega_ns)$.

   Squaring and using $2\sin^2(\omega_ns)=1-\cos(2\omega_ns)$ and $2\sin(\omega_ns)\cos(\omega_ns)=\sin(2\omega_ns)$ gives
   $$
   u_n(s)^2=\frac1T\left[1-\cos(2\omega_ns)-\frac1{\omega_n}\left(\int_0^sV(t)\,dt-\frac sT\int_0^TV(t)\,dt\right)\sin(2\omega_ns)\right]+O(\omega_n^{-2}).
   $$
   Applying this to $V_1$ gives (10), and subtracting $V_1$ from $V_2=V_1+(A_2-A_1)w$ cancels both $1-\cos(2\omega_ns)$ and the $q_0$ integral identically, giving (11).

3. Let $G_\ell(s, s; \lambda) = \sum_{n=1}^\infty \frac{u_{\ell, n}(s)^2}{\lambda_{\ell, n} - \lambda}$ be the Dirichlet resolvent diagonal of $-\frac{d^2}{ds^2} + V_\ell$. Condition (9) is equivalent to
   $$
   \int_0^T g(s) G_\ell(s, s; -k^2)\,ds = 0 \qquad \text{for all } k > 0,\; \ell \in \{1, 2\}.
   \tag{14}
   $$
   Writing $v_\pm(s, k) = \exp(\pm ks + \int_0^s \sigma_\pm(t, k)\,dt)$ for the WKB solutions of $-v'' + (V + k^2) v = 0$ with $v_\pm(0, k) = 1$, up to $O(e^{-2k(T-s)})$ near $s = 0$ we have
   $$
   G(s, s; -k^2) = \frac{v_+(s) v_-(s) - v_-(s)^2}{v_+'(0) - v_-'(0)} = \frac{1}{2k + 2\sigma_{\mathrm{odd}}(s, k)} - \frac{v_-(s, k)^2}{2k + 2\sigma_{\mathrm{odd}}(0, k)},
   $$
   with the symmetric boundary layer at $s = T$ (and cross-terms $O(e^{-2kT})$). The bulk term $\frac{1}{2k + 2\sigma_{\mathrm{odd}}(s, k)} = \frac{1}{2k} - \frac{V(s)}{4k^3} + O(k^{-5})$ contains **only odd powers of $k^{-1}$**. Integrating the bulk term against $g$ gives:
   - At $O(k^{-1})$: $\frac{1}{2}\int_0^T g(s)\,ds = 0$, i.e. $\int_0^1 h \rho_0^{-1/2}\,dx = 0$.
   - At $O(k^{-3})$ (subtracting $\ell = 2$ and $\ell = 1$, since the boundary $k^{-3}$ term $-\frac{g'(0) - g'(T)}{8}$ is independent of $V$): $-\frac{A_2 - A_1}{4}\int_0^T g(s) w(s)\,ds = 0$, i.e. $\int_0^1 h \rho_0^{-3/2}\,dx = 0$.

   For the boundary layer at $s = 0$, $\sigma_-(s, k) = -\frac{V(s)}{2k} - \frac{V'(s)}{4k^2} + O(k^{-3})$, so integrating $-g(s) e^{-2ks} \exp(2\int_0^s \sigma_-)/(2k + V(0)/k + O(k^{-3}))$ over $[0, \infty)$ via $\int_0^\infty s^m e^{-2ks}\,ds = m!/(2k)^{m+1}$ yields (verified in exact rational polynomial arithmetic in `verify_certificate.py`):
   $$
   \text{coeff}_{k^{-2}} = -\frac{g(0)}{4}, \qquad \text{coeff}_{k^{-4}} = \frac{V(0) g(0)}{4} - \frac{g''(0)}{16},
   $$
   and symmetrically $-\frac{g(T)}{4}$ and $\frac{V(T) g(T)}{4} - \frac{g''(T)}{16}$ at $s = T$. Because there is zero bulk contribution at even powers $k^{-2}$ and $k^{-4}$, (14) implies:
   - From $k^{-2}$: $g(0) + g(T) = 0$.
   - From $k^{-4}$ (subtracting $\ell = 2$ and $\ell = 1$, cancelling $g''(0) + g''(T)$): $\frac{A_2 - A_1}{4}(w(0) g(0) + w(T) g(T)) = 0$.

   Since $w(T) - w(0) = \rho_0(1)^{-1} - \rho_0(0)^{-1} > 0$, the $2\times 2$ linear system forces $g(0) = g(T) = 0$, hence $h(0) = h(1) = 0$.

4. For any solution $u$ of $-u'' + V u = \lambda u$, direct differentiation of $p = u^2$ yields the Appell equation $p''' - 4 V p' - 2 V' p = -4\lambda p'$, i.e. $\mathcal{L}_V(p) = \lambda p'$. For $p = u_{\ell, n}^2$, we have $p(0) = p'(0) = p(T) = p'(T) = 0$. Integrating $\int_0^T F(s) \mathcal{L}_{V_\ell}(p(s))\,ds$ by parts three times (for $p'''$) and once (for $V_\ell p'$), every boundary term vanishes because $F(0) = F(T) = 0$ and $p(0) = p'(0) = p(T) = p'(T) = 0$. Hence
   $$
   \int_0^T (\mathcal{L}_{V_\ell} F) u_{\ell, n}^2\,ds = -\int_0^T F \mathcal{L}_{V_\ell}(u_{\ell, n}^2)\,ds = -\lambda_{\ell, n} \int_0^T F (u_{\ell, n}^2)'\,ds = \lambda_{\ell, n} \int_0^T g u_{\ell, n}^2\,ds = 0. \quad \square
   $$

---

## 4. Theorem 3: Exact Legendre Spectrum, Universal Spectral Gap, and Linear $L^2$-Stability of $\mathcal{T}_b$

Let $b \in C^1[0, 1]$ be odd about $1/2$ ($b(1-x) = -b(x)$) and strictly decreasing with
$$
-\bar\eta \le b'(t) \le -\eta < 0 \qquad \text{for all } t \in [0, 1], \qquad R := \frac{\bar\eta}{\eta} \ge 1.
\tag{15}
$$
Extend $b$ antiperiodically by $b(x+1) = -b(x)$ (even about $0$), let $B(x) = \int_0^x b(t)\,dt$, and define on $[0, 1/2]$ the symmetric positive kernel and folded positive-average operator from Section 5 of the proposer's analysis:
$$
K_b(x, y) := b(|x - y|) - b(x + y), \qquad (\mathcal{T}_b C)(x) := 2 B(x) C(x) - \int_0^{1/2} K_b(x, y) C(y)\,dy.
\tag{16}
$$
Note that $\int_0^{1/2} K_b(x, y)\,dy = 2 B(x)$ for all $x \in [0, 1/2]$, and for the linear profile $b_{\mathrm{lin}}(x) = \frac{1}{2} - x$ ($\eta = \bar\eta = 1$) we have $K_{b_{\mathrm{lin}}}(x, y) = 2\min(x, y)$ and $2 B_{\mathrm{lin}}(x) = x(1-x)$.

### Theorem 3
1. **(Exact Closed-Form Legendre Spectrum for $b_{\mathrm{lin}}$):** Let $w_0(x) := x(1-x)$ on $(0, 1/2)$. The functions $C_k(x) := P'_{2k-1}(1 - 2x)$ ($k = 1, 2, 3, \dots$), where $P_n$ is the $n$-th Legendre polynomial, form a complete orthogonal basis of $L^2((0, 1/2), w_0(x)\,dx)$ satisfying
   $$
   \int_0^{1/2} 2\min(x, y) C_k(y)\,dy = \frac{1}{k(2k - 1)} x(1 - x) C_k(x) \qquad (k \ge 1).
   \tag{17}
   $$
   Equivalently, the self-adjoint normalized operator $\mathcal{S}_{b_{\mathrm{lin}}} := I - w_0^{-1/2} K_{b_{\mathrm{lin}}} w_0^{-1/2}$ on $L^2(0, 1/2)$ has exact spectrum $\lambda_k = 1 - \frac{1}{k(2k-1)}$ ($k \ge 1$), with simple kernel $\lambda_1 = 0$ ($C_1 \equiv 1$) and sharp spectral gap $\lambda_2 = \frac{5}{6}$.

2. **(Universal Spectral Gap for All Strictly Decreasing $b$):** For every $b$ satisfying (15) and every $C \in C[0, 1/2]$,
   $$
   \langle C, \mathcal{T}_b C \rangle_{L^2(0, 1/2)} = \frac{1}{2}\int_0^{1/2}\!\!\int_0^{1/2} K_b(x, y)\big(C(x) - C(y)\big)^2\,dx\,dy \ge \frac{5}{6}\eta \int_0^{1/2} x(1-x)\big(C(x) - \bar C\big)^2\,dx,
   \tag{18}
   $$
   where $\bar C := 12 \int_0^{1/2} x(1-x) C(x)\,dx$.

3. **(Explicit Quantitative Linear $L^2$-Stability for $C(0) = 0$):** For every $C \in C^1[0, 1/2]$ with $C(0) = 0$ and $E := \mathcal{T}_b C$,
   $$
   \|C\|_{L^2(0, 1/2)} \le \frac{1}{\eta}\Big( |E'(0)| + (4 + 9 R + 5 R^2) \|E'\|_{L^2(0, 1/2)} \Big).
   \tag{19}
   $$

4. **(Elementary Cubic Sup-Norm Stability):** For every $C \in C^1[0, 1/2]$ with $C(0) = 0$ and $C \not\equiv 0$,
   $$
   \|\mathcal{T}_b C\|_{L^\infty(0, 1/2)} \ge \frac{\eta}{8 \|C'\|_{L^\infty(0, 1/2)}^2} \|C\|_{L^\infty(0, 1/2)}^3.
   \tag{20}
   $$

### Proof of Theorem 3
1. Set $u = 1 - 2x \in [0, 1]$ and $Q_k(u) := \int_u^1 P_{2k-1}(t)\,dt$. Since $P_{2k-1}$ is odd in $u$, $Q_k$ is an even polynomial in $u$ with $Q_k(1) = 0$ ($x = 0$) and $Q_k'(0) = -P_{2k-1}(0) = 0$ ($x = 1/2$). From Legendre's equation $\frac{d}{dt}((1-t^2) P'_{2k-1}(t)) = -(2k-1)(2k) P_{2k-1}(t)$, integrating from $u$ to $1$ gives
   $$
   (1 - u^2) P'_{2k-1}(u) = 2k(2k-1) Q_k(u).
   $$
   Since $1 - u^2 = 4 x(1-x)$, this says $Q_k(1-2x) = \frac{2}{k(2k-1)} x(1-x) C_k(x)$. Differentiating $Q_k(1-2x)$ twice in $x$ gives $\frac{d^2}{dx^2}[Q_k(1-2x)] = 4 Q_k''(1-2x) = -4 P'_{2k-1}(1-2x) = -4 C_k(x)$, so
   $$
   -\frac{1}{2}\frac{d^2}{dx^2}\big[ x(1-x) C_k(x) \big] = k(2k-1) C_k(x), \qquad \big[x(1-x) C_k(x)\big]_{x=0} = 0, \qquad \frac{d}{dx}\big[x(1-x) C_k(x)\big]_{x=1/2} = 0.
   $$
   The Green's function of $-\frac{1}{2}\frac{d^2}{dx^2}$ on $[0, 1/2]$ with Dirichlet condition at $0$ and Neumann condition at $1/2$ is precisely $2\min(x, y)$. Applying it yields (17). Because $\{P'_{2k-1}(u)\}_{k \ge 1}$ are the even-degree Gegenbauer polynomials $C_{2k-2}^{(3/2)}(u)$ (up to nonzero constants), they span all even polynomials in $u$ and form a complete orthogonal basis of $L^2((0, 1/2), x(1-x)\,dx)$. Hence $\sigma(\mathcal{S}_{b_{\mathrm{lin}}}) = \{1 - \frac{1}{k(2k-1)} : k \ge 1\}$, with $\lambda_1 = 0$ and $\lambda_2 = 5/6$.

2. Since $\int_0^{1/2} K_b(x, y)\,dy = 2 B(x)$ and $K_b$ is symmetric, the identity $\langle C, \mathcal{T}_b C \rangle = \frac{1}{2}\iint K_b(x, y)(C(x)-C(y))^2\,dx\,dy$ holds by expanding $(C(x)-C(y))^2$. By (15), for all $0 \le x, y \le 1/2$,
   $$
   2\eta \min(x, y) \le K_b(x, y) = \int_{|x-y|}^{x+y} (-b'(t))\,dt \le 2\bar\eta \min(x, y), \qquad \eta x(1-x) \le 2 B(x) \le \bar\eta x(1-x).
   \tag{21}
   $$
   Therefore $\langle C, \mathcal{T}_b C \rangle \ge \eta \langle C, \mathcal{T}_{b_{\mathrm{lin}}} C \rangle$. Expanding $C - \bar C$ in the orthogonal basis $\{C_k\}_{k \ge 2}$ (since $\int_0^{1/2} x(1-x)\,dx = 1/12$, $\bar C$ is the $C_1$-projection) and using $\lambda_k \ge \lambda_2 = 5/6$ for all $k \ge 2$ yields (18).

3. Write $C = \bar C + \tilde C$ with $\int_0^{1/2} x(1-x)\tilde C\,dx = 0$, and define the Markov averaging operator $(P_b u)(x) := \frac{1}{2B(x)}\int_0^{1/2} K_b(x, y) u(y)\,dy$, so $P_b 1 = 1$ and $C = P_b C + \frac{E}{2B}$.
   - *Step 1 (Controlling $\tilde C$):* Since $E(0) = 0$, $|E(x)| = |\int_0^x E'| \le \sqrt{x}\|E'\|_{L^2(0, 1/2)}$, so
     $$
     \int_0^{1/2} \frac{E(x)^2}{x(1-x)}\,dx \le \|E'\|_{L^2}^2 \int_0^{1/2} \frac{dx}{1-x} = (\ln 2)\|E'\|_{L^2}^2.
     $$
     By the 4-subinterval trapezoidal rule on the strictly convex function $1/t$ over $[1, 2]$, $\ln 2 < \frac{1171}{1680} < \frac{7}{10} < (\frac{9}{10})^2$. Since $\mathcal{T}_b 1 = 0$, (18) and Cauchy--Schwarz give
     $$
     \frac{5}{6}\eta \|\tilde C\|_{w_0}^2 \le \langle \tilde C, E \rangle \le \|\tilde C\|_{w_0} \sqrt{\ln 2}\|E'\|_{L^2} \implies \|\tilde C\|_{w_0} \le \frac{6}{5\eta}\cdot \frac{9}{10}\|E'\|_{L^2} = \frac{27}{25\eta}\|E'\|_{L^2}.
     $$
   - *Step 2 (Pointwise and $L^2$ smoothing of $P_b \tilde C$):* By Cauchy--Schwarz and (21), for $y \in (0, 1/2]$,
     $$
     |(P_b \tilde C)(y)|^2 \le \|\tilde C\|_{w_0}^2 \int_0^{1/2} \frac{4\bar\eta^2 \min(y, z)^2}{\eta^2 y^2 (1-y)^2 z(1-z)}\,dz.
     $$
     Using $(1-y)^2 \ge 1/4$ on $[0, 1/2]$, splitting at $z = y$, and using $1-z \ge 1/2$ on $[0, y]$:
     $$
     \int_0^y \frac{z}{y^2(1-z)}\,dz \le 1, \qquad \int_y^{1/2} \frac{dz}{z(1-z)} = \ln\frac{1-y}{y},
     $$
     so $|(P_b \tilde C)(y)| \le 4 R \sqrt{1 + \ln\frac{1-y}{y}}\,\|\tilde C\|_{w_0}$. Integrating the square over $y \in [0, 1/2]$ uses $\int_0^{1/2}(1 + \ln\frac{1-y}{y})\,dy = \frac{1}{2} + \ln 2 < \frac{6}{5} < (\frac{11}{10})^2$, giving
     $$
     \|P_b \tilde C\|_{L^2(0, 1/2)} \le 4 R \cdot \frac{11}{10} \cdot \frac{27}{25\eta}\|E'\|_{L^2} = \frac{594}{125\eta} R \|E'\|_{L^2} < \frac{5 R}{\eta}\|E'\|_{L^2}.
     $$
   - *Step 3 (Eliminating $\bar C$ via $C(0) = 0$):* Differentiating $E(x) = \mathcal{T}_b C(x)$ at $x = 0^+$ (using $B(0) = 0$ and $C(0) = 0$) gives
     $$
     E'(0) = -2\int_0^{1/2} (-b'(y)) C(y)\,dy = -2 b(0) \bar C - 2\int_0^{1/2} (-b'(y)) \tilde C(y)\,dy,
     $$
     since $\int_0^{1/2}(-b'(y))\,dy = b(0) - b(1/2) = b(0) \ge \eta/2$. Substituting $\tilde C = P_b \tilde C + \frac{E}{2B}$, using $\frac{\bar\eta}{b(0)} \le 2 R$, $\frac{1}{2B(y)} \le \frac{2}{\eta y}$, $|E(y)| \le \sqrt{y}\|E'\|_{L^2}$, $\int_0^{1/2} y^{-1/2}\,dy = \sqrt{2}$, and $\int_0^{1/2}|P_b \tilde C|\,dy \le \frac{1}{\sqrt{2}}\|P_b \tilde C\|_{L^2}$:
     $$
     |\bar C| \le \frac{|E'(0)|}{\eta} + \frac{4\sqrt{2}\,R}{\eta}\|E'\|_{L^2} + \frac{5\sqrt{2}\,R^2}{\eta}\|E'\|_{L^2}.
     $$
   - *Step 4 (Assembly via Hardy's inequality):* By Hardy's inequality $\int_0^{1/2} E(y)^2 y^{-2}\,dy \le 4\|E'\|_{L^2}^2$ (for $E(0) = 0$) and $2B(y) \ge \frac{\eta}{2} y$, we have $\|E/(2B)\|_{L^2(0, 1/2)} \le \frac{4}{\eta}\|E'\|_{L^2}$. Combining with $C = \bar C + P_b \tilde C + \frac{E}{2B}$ and $\|\bar C\|_{L^2(0, 1/2)} = |\bar C|/\sqrt{2}$ cancels every $\sqrt{2}$ factor and gives (19).

4. Let $M = \|C\|_{L^\infty(0, 1/2)} > 0$, attained at $x_* \in (0, 1/2]$ with WLOG $C(x_*) = M$, and let $L = \|C'\|_{L^\infty(0, 1/2)}$. Since $C(0) = 0$, $M = C(x_*) \le L x_*$, so $x_* \ge M/L$. Set $\delta = M/(2L) \le x_*/2$. For $y \in [0, \delta]$, we have $y < x_*$, $K_b(x_*, y) \ge 2\eta y$, and $M - C(y) \ge M - Ly \ge M/2$, hence
   $$
   (\mathcal{T}_b C)(x_*) = \int_0^{1/2} K_b(x_*, y)(M - C(y))\,dy \ge \int_0^\delta (2\eta y)\frac{M}{2}\,dy = \frac{\eta M \delta^2}{2} = \frac{\eta M^3}{8 L^2}. \quad \square
   $$

---

## 5. Theorem 4: Fixed-Pair Nonlinear Uniqueness and Quantitative Stability Near Any Uniform State

For $u \in C^2[0, 1]$, write $u_e(x) = \frac{1}{2}(u(x)+u(1-x))$, $u_o = u - u_e$, $U_o(x) = \int_0^x u_o(t)\,dt$, and $\|u\|_{C^2} := \|u\|_\infty + \|u'\|_\infty + \|u''\|_\infty$. Note that
$$
\|u\|_{\mathrm{mix}} := \|u_e\|_{L^2(0, 1)} + \|U_o\|_{L^2(0, 1/2)}
$$
is a genuine norm on $C^2[0, 1]$ (if $\|u\|_{\mathrm{mix}} = 0$, then $u_e = 0$ and $U_o = 0 \implies u_o = U_o' = 0 \implies u = 0$). Consequently, on any finite-dimensional subspace $V \subset C^2[0, 1]$ (in particular, the space $\mathcal{P}_d(\mathbb{R})$ of all real-coefficient polynomials of degree at most $d$, for any $d \ge 1$), there exists a finite constant $\Lambda(V) > 0$ such that $\|u\|_{C^2} \le \Lambda(V)\|u\|_{\mathrm{mix}}$ for all $u \in V$.

### Theorem 4
Fix $c > 0$, $M > 0$, $0 < \eta \le \bar\eta$ ($R = \bar\eta/\eta$), and $\Lambda > 0$. There exists an explicit threshold $\varepsilon_0(M, \eta, \bar\eta, \Lambda) > 0$ such that whenever $0 < \varepsilon \le \varepsilon_0$ and $\rho = c(1 + \varepsilon \tilde f)$, $\sigma = c(1 + \varepsilon \tilde g)$ are **two fixed** profiles in $\mathcal{A}$ satisfying:
1. $\|\tilde f\|_{C^2}, \|\tilde g\|_{C^2} \le M$ and $-\bar\eta \le \tilde f'(x), \tilde g'(x) \le -\eta < 0$ for all $x \in [0, 1]$;
2. $h := \tilde f - \tilde g$ lies in the Sobolev-ratio cone $\|h\|_{C^2} \le \Lambda \|h\|_{\mathrm{mix}}$;
3. $\Phi(\rho) = \Phi(\sigma)$ (identical $\ell = 1, 2$ spectra),

then $\rho \equiv \sigma$. Explicitly, for any positive integers $N_1$ and $K_2 = m^2$ ($N_2 = 2K_2$) with $\varepsilon \le \frac{1}{2M}$, $6\varepsilon M N_1 \le 1$, and $6\varepsilon M N_2 \le 1$, setting
$$
\alpha_e := 78\varepsilon M N_1^2 + \frac{1}{6 N_1}, \qquad \beta := 96\varepsilon M^2 N_2 + 8 M \alpha_e,
$$
$$
\Theta := \alpha_e + \frac{1}{\eta}\left[ \frac{22}{7} N_2 \beta + \frac{5 M}{2 m} + (4 + 9 R + 5 R^2)\left(\frac{3 m}{4}\beta + \frac{3 M}{2 m}\right) \right],
\tag{22}
$$
any $\varepsilon$ admitting $(N_1, m)$ with $\Lambda \Theta < 1$ enforces $\rho \equiv \sigma$ (for instance, choosing $N_1 \asymp (\varepsilon M)^{-1/3}$ and $m \asymp (\varepsilon M)^{-1/9}$ yields $\Theta = O((\varepsilon M)^{1/9}) \to 0$ as $\varepsilon \to 0^+$).

### Corollary 4A (Real-Coefficient Polynomials of Any Fixed Degree $d$)
For every integer $d \ge 1$ and every $c, M, \eta, \bar\eta > 0$, there exists an explicit $\varepsilon_0(d, M, \eta, \bar\eta) > 0$ such that any two fixed strictly decreasing real-coefficient polynomials $\rho = c(1 + \varepsilon \tilde f)$ and $\sigma = c(1 + \varepsilon \tilde g)$ of degree $\le d$ with $0 < \varepsilon \le \varepsilon_0$, $\|\tilde f\|_{C^2}, \|\tilde g\|_{C^2} \le M$, $-\bar\eta \le \tilde f', \tilde g' \le -\eta$, and identical $\ell = 1, 2$ spectra coincide. No algebraic-coefficient hypothesis and no one-parameter family/path hypothesis are required.

### Proof of Theorem 4
By rescaling $\lambda \mapsto c\lambda$, we may assume $c = 1$. Since $\varepsilon \le \frac{1}{2M}$, we have $\rho, \sigma \ge 1/2$. Let $b := \frac{1}{2}(\tilde f + \tilde g) = b_e + b_o$ (so $-\bar\eta \le b_o' \le -\eta < 0$ and $\|b\|_{C^2} \le M$), $h = \tilde f - \tilde g = h_e + h_o$, $H_o(x) = \int_0^x h_o(t)\,dt$, and $E := \mathcal{T}_{b_o} H_o$.

**Step 1 (Exact Volterra series at imaginary wavenumbers $k = i n \pi$).**
For any integer $n \ge 1$ and $\ell \in \{1, 2\}$, evaluate (1) at $\lambda_\ell := A_\ell + (n\pi)^2$. Rewriting (1) as $-y'' - (n\pi)^2 y = \lambda_\ell \varepsilon \tilde f y$, variation of constants with $S_n(x) := \frac{\sin(n\pi x)}{n\pi}$ (noting $S_n(1) = 0$ and $|S_n| \le (n\pi)^{-1}$) gives the absolutely convergent Volterra series
$$
D_{a_\ell}(\lambda_\ell; 1 + \varepsilon \tilde f) = \sum_{m=1}^\infty (-\lambda_\ell \varepsilon)^m I_n^{(m)}(\tilde f, \dots, \tilde f),
$$
where $I_n^{(m)}(u_1, \dots, u_m) := \int_{0 < t_1 < \dots < t_m < 1} S_n(t_1) S_n(t_2 - t_1) \cdots S_n(1 - t_m) u_1(t_1)\cdots u_m(t_m)\,dt_1\cdots dt_m$. Since the $m$-simplex has volume $1/m!$ and there are $m+1$ factors of $S_n$, telescoping gives
$$
|\Delta I_n^{(m)}| := \big|I_n^{(m)}(\tilde f^{\otimes m}) - I_n^{(m)}(\tilde g^{\otimes m})\big| \le \frac{m M^{m-1}}{m!\,(n\pi)^{m+1}}\|h\|_\infty = \frac{M^{m-1}}{(m-1)!\,(n\pi)^{m+1}}\|h\|_\infty.
\tag{23}
$$
Define $r_n := \frac{\lambda_2 \varepsilon M}{n\pi} = \varepsilon M (n\pi + \frac{25}{4 n\pi})$. Since $3 < \pi < 22/7$, we have $n\pi + \frac{25}{4n\pi} < 6n$ for all $n \ge 1$, so $r_n \le 6\varepsilon M n$.

**Step 2 (Bounding $\|h_e\|_\infty$).**
From $T(\rho) = T(\sigma)$, $0 = \int_0^1 (\sqrt{1+\varepsilon\tilde f} - \sqrt{1+\varepsilon\tilde g})\,dx = \varepsilon \int_0^1 \frac{h(x)}{\sqrt{1+\varepsilon\tilde f} + \sqrt{1+\varepsilon\tilde g}}\,dx$. For $|u|, |v| \le 1/2$, $\big|\frac{1}{\sqrt{1+u}+\sqrt{1+v}} - \frac{1}{2}\big| \le \frac{1}{\sqrt{2}+1}\max(|u|,|v|) < \max(|u|,|v|)$, so $|\int_0^1 h_e\,dx| = |\int_0^1 h\,dx| \le 2\varepsilon M \|h\|_\infty$.

From $D_{a_1}(\lambda_1; \rho) = D_{a_1}(\lambda_1; \sigma)$ divided by $\lambda_1 \varepsilon$, we have $I_n^{(1)}(h_e) = I_n^{(1)}(h) = \sum_{m=2}^\infty (-\lambda_1 \varepsilon)^{m-1} \Delta I_n^{(m)}$. Using $I_n^{(1)}(h_e) = \frac{(-1)^{n-1}}{2(n\pi)^2}\int_0^1 (1 - \cos(2n\pi x)) h_e(x)\,dx$, (23), and $e^{r_n} < 3$ for $r_n \le 1$:
$$
\left|\int_0^1 (1 - \cos(2n\pi x)) h_e(x)\,dx\right| \le 2 r_n e^{r_n} \|h\|_\infty \le 36\varepsilon M n \|h\|_\infty \qquad (1 \le n \le N_1).
$$
Hence the cosine coefficients $\hat h_{e, n} := 2\int_0^1 h_e(x)\cos(2n\pi x)\,dx$ satisfy $|\hat h_{e, n}| \le 76\varepsilon M n \|h\|_\infty$ for $1 \le n \le N_1$. For $n > N_1$, integrating by parts twice gives $|\hat h_{e, n}| \le \frac{2(|h_e'(1) - h_e'(0)| + \|h_e''\|_\infty)}{(2n\pi)^2} \le \frac{6\|h\|_{C^2}}{4\pi^2 n^2} < \frac{\|h\|_{C^2}}{6 n^2}$. Summing over $n \ge 1$ (using $\sum_{n > N_1} n^{-2} \le N_1^{-1}$) yields
$$
\|h_e\|_{L^2(0, 1)} \le \|h_e\|_\infty \le \left(2\varepsilon M + 38\varepsilon M N_1(N_1+1) + \frac{1}{6 N_1}\right)\|h\|_{C^2} \le \alpha_e \|h\|_{C^2}.
\tag{24}
$$

**Step 3 (Exact cancellation of $I_n^{(1)}$ and exact Fourier identity for $E'$).**
Dividing $D_{a_\ell}(\lambda_\ell; \rho) - D_{a_\ell}(\lambda_\ell; \sigma) = 0$ by $\lambda_\ell \varepsilon$, subtracting $\ell = 1$ from $\ell = 2$, and dividing by $(\lambda_2 - \lambda_1)\varepsilon = 4\varepsilon$ eliminates $I_n^{(1)}(h)$ identically and gives
$$
2 I_n^{(2)}(b, h) = -\sum_{m=3}^\infty (-1)^{m-1} \frac{\lambda_2^{m-1} - \lambda_1^{m-1}}{\lambda_2 - \lambda_1} \varepsilon^{m-2} \Delta I_n^{(m)}.
$$
Using $0 < \frac{\lambda_2^{m-1} - \lambda_1^{m-1}}{\lambda_2 - \lambda_1} \le (m-1)\lambda_2^{m-2}$, (23), and $e^{r_n} - 1 \le 2 r_n$ for $r_n \le 1$:
$$
|2(n\pi)^3 I_n^{(2)}(b, h)| \le M \|h\|_\infty (e^{r_n} - 1) \le 2 M r_n \|h\|_\infty \le 12\varepsilon M^2 n \|h\|_\infty \qquad (1 \le n \le N_2).
$$
By reflection symmetry $x \mapsto 1 - y, y \mapsto 1 - x$, cross-parity terms vanish: $I_n^{(2)}(b_e, h_o) = I_n^{(2)}(b_o, h_e) = 0$, so $I_n^{(2)}(b_o, h_o) = I_n^{(2)}(b, h) - I_n^{(2)}(b_e, h_e)$. Using the trigonometric identity
$$
4\sin(n\pi x)\sin(n\pi(y-x))\sin(n\pi(1-y)) = (-1)^{n-1}\big[\sin(2n\pi x) - \sin(2n\pi y) + \sin(2n\pi(y-x))\big],
$$
polarizing the proposer's correlation identity (equation (11) at $k = i n \pi$) gives the exact Fourier sine identity (independently verified in exact $\mathbb{Q}[\pi^{-1}]$ arithmetic in `verify_certificate.py`):
$$
\hat e_n := 4\int_0^{1/2} E'(x)\sin(2n\pi x)\,dx = (-1)^n \cdot 16 (n\pi)^3 I_n^{(2)}(b_o, h_o) \qquad (n \ge 1).
\tag{25}
$$
Since $|16(n\pi)^3 I_n^{(2)}(b_e, h_e)| \le 8\|b_e\|_\infty \|h_e\|_\infty \le 8 M \alpha_e \|h\|_{C^2}$ by (23)--(24), we obtain
$$
|\hat e_n| \le (96\varepsilon M^2 n + 8 M \alpha_e)\|h\|_{C^2} \le \beta \|h\|_{C^2} \qquad (1 \le n \le N_2).
\tag{26}
$$

**Step 4 (Bounding $\|E'\|_{L^2}$ and $|E'(0)|$, and closing the contraction).**
Differentiating $E'(x) = 2 b_o H_o + 2 B_o h_o - b_o * h_o$ gives $E''(x) = 2 b_o' H_o + 4 b_o h_o + 2 B_o h_o' - b_o' * h_o$, so $|E''(x)| \le 6 M \|h\|_{C^2}$ and $\|E''\|_{L^2(0, 1/2)} \le \frac{6M}{\sqrt{2}}\|h\|_{C^2} < 5 M \|h\|_{C^2}$, while $|E'(0)| \le M\|h\|_\infty$. Integrating $\hat e_n$ by parts once (using $E'(1/2) = 0$) gives
$$
\hat e_n = \frac{2 E'(0)}{n\pi} + \frac{2}{n\pi}\int_0^{1/2} E''(x)\cos(2n\pi x)\,dx,
\tag{27}
$$
so $|\hat e_n| \le \frac{8M}{n\pi}\|h\|_{C^2} < \frac{3M}{n}\|h\|_{C^2}$ for all $n \ge 1$.
1. By Parseval's identity $\|E'\|_{L^2(0, 1/2)} = \frac{1}{2}(\sum_{n=1}^\infty |\hat e_n|^2)^{1/2}$, splitting at $N_2 = 2 m^2$ (with $\sqrt{N_2} = \sqrt{2}\,m < \frac{3}{2} m$ and $\sum_{n > N_2} n^{-2} \le N_2^{-1} < m^{-2}$):
   $$
   \|E'\|_{L^2(0, 1/2)} \le \left(\frac{3 m}{4}\beta + \frac{3 M}{2 m}\right)\|h\|_{C^2}.
   $$
2. Multiplying (27) by $\frac{n\pi}{2}$, averaging over $n = K_2 + 1, \dots, 2 K_2$ ($K_2 = m^2$), and applying Cauchy--Schwarz and Bessel's inequality $\big(\sum_{n=K_2+1}^{2K_2} |\int_0^{1/2} E'' \cos(2n\pi x)\,dx|^2\big)^{1/2} \le \frac{1}{2}\|E''\|_{L^2(0, 1/2)}$ gives
   $$
   |E'(0)| \le \frac{22}{7} N_2 \beta \|h\|_{C^2} + \frac{\|E''\|_{L^2(0, 1/2)}}{2\sqrt{K_2}} \le \left(\frac{22}{7} N_2 \beta + \frac{5 M}{2 m}\right)\|h\|_{C^2}.
   $$

Applying Theorem 3 (equation (19)) to $C = H_o$ and adding (24) gives
$$
\|h\|_{\mathrm{mix}} = \|h_e\|_{L^2(0, 1)} + \|H_o\|_{L^2(0, 1/2)} \le \Theta \|h\|_{C^2} \le (\Lambda \Theta) \|h\|_{\mathrm{mix}}.
$$
Since $\Lambda \Theta < 1$, we conclude $\|h\|_{\mathrm{mix}} = 0$, hence $h \equiv 0$ and $\rho \equiv \sigma$. $\square$

*(Remark on quantitative stability.)* If $\Phi(\rho) \neq \Phi(\sigma)$ with determinant discrepancy $\delta_N := \max_{1 \le n \le \max(N_1, N_2),\, \ell \in \{1,2\}} |D_{a_\ell}(\lambda_\ell; \rho) - D_{a_\ell}(\lambda_\ell; \sigma)|$ and travel-time discrepancy $|T(\rho) - T(\sigma)|$, carrying those nonzero terms through Steps 2--4 yields an explicit linear stability bound $\|h\|_{\mathrm{mix}} \le \frac{C}{1 - \Lambda\Theta}(\delta_N + |T(\rho) - T(\sigma)|)$ whenever $\Lambda \Theta < 1$.

---

## 6. Open Gap

What remains open for a full global resolution of PC-91252 is:
1. Proving $\ker D\Phi(\rho_0) = \{0\}$ at **arbitrary** large-amplitude strictly decreasing $\rho_0 \in \mathcal{A}$ (beyond the small-amplitude regime of Theorem 4 and the universal endpoint/Appell--Lenard constraints of Theorem 2).
2. Passing from local/cone uniqueness (Theorem 4) and higher-order asymptotic invariants (Theorem 1) to global injectivity across all of $\mathcal{A}$ without small-amplitude or Sobolev-cone hypotheses (or constructing a smooth strictly decreasing global counterexample).
