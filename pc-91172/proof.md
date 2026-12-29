# Virial Identities, Surface-Dependent Helicity Bounds, Spectral Spiral Instability, and Sharpened Convex Estimates for Bipolar Power-Law Force-Free Coronae (PC-91172)

## 1. Problem Setup and Notation

Let $x = \cos\theta \in [-1, 1]$ and $D(x) = 1 - x^2$. For an integer $m \ge 3$ and a constant $c > 0$, an admissible bipolar power-law force-free coronal equilibrium is a function $A \in C^2([1, R] \times [-1, 1])$ (for every finite $R > 1$) satisfying:

1. **Equilibrium PDE:**
   $$
   A_{rr} + \frac{D}{r^2} A_{xx} + m c^2 A^{2m-1} = 0 \qquad (r > 1, \; -1 < x < 1). \tag{1.1}
   $$
2. **Symmetry, positivity, and decay:** $A(r, -x) = A(r, x)$, $A(r, \pm 1) = 0$, $A(r, x) > 0$ on $(1, \infty) \times (-1, 1)$, and $\sup_{x \in [-1, 1]} A(r, x) \to 0$ as $r \to \infty$.
3. **Normalized bipolar surface data:** $A(1, 0) = 1$ and $A_x(1, x) < 0$ for $0 < x < 1$, giving one-polarity flux $F_p = 2\pi \int_0^1 (-A_x(1, x))\,dx = 2\pi$.
4. **Finite magnetic energy and convergent relative helicity:**
   $$
   E_+(1) := \int_1^\infty \int_0^1 \left( \frac{A_x^2}{r^2} + \frac{A_r^2 + c^2 A^{2m}}{D} \right) dx\,dr < \infty, \qquad
   h := \frac{H}{F_p^2} = \frac{2c}{\pi} \int_1^\infty \int_0^1 \frac{A^{m+1}}{D}\,dx\,dr < \infty. \tag{1.2}
   $$

No separation of variables, radial convexity ($A_{rr} \ge 0$), or membership in a continuation branch is assumed unless explicitly stated (only in Theorem 4).

For any $R \ge 1$, define the one-hemisphere exterior energy and shell surface functionals:
$$
E_+(R) := \int_R^\infty \int_0^1 \left( \frac{A_x^2}{r^2} + \frac{A_r^2 + c^2 A^{2m}}{D} \right) dx\,dr,
$$
$$
S(R) := \int_0^1 A_x(R, x)^2\,dx, \qquad
B_r(R) := \int_0^1 \frac{A_r(R, x)^2}{D}\,dx, \qquad
B_c(R) := c^2 \int_0^1 \frac{A(R, x)^{2m}}{D}\,dx.
$$
By even symmetry and $A \in C^2([1, R_1] \times [-1, 1])$, we have $A_x(r, 0) = 0$ and $A(r, 1) = A_r(r, 1) = 0$ for all $r \ge 1$. By Taylor's theorem at $x = 1$, $|A(r, x)| \le C_{R_1}(1-x)$ and $|A_r(r, x)| \le C_{R_1}(1-x)$ on $[1, R_1] \times [0, 1]$, so $A_r^2/D$, $A^{2m}/D$, and $A^2/D$ extend continuously to $x = 1$ (vanishing there) on every finite strip $[1, R_1] \times [0, 1]$.

---

## 2. Theorem 1: Known Virial, Radial-Momentum, and Exterior-Shell Energy Identities

Theorem 1 is a known result; no novelty is claimed for it. In the following two paragraphs, $B_r$, $B_\theta$ and $B_\phi$ denote magnetic field components (not the surface functionals $B_r(R)$ and $B_c(R)$):
$$
B_r = -\frac{A_x}{r^2},\qquad B_\theta = -\frac{A_r}{r\sqrt{D}},\qquad B_\phi = \frac{c A^m}{r\sqrt{D}},\qquad B_t^2 := B_\theta^2 + B_\phi^2 .
$$
The case $f = 1$ is the virial theorem for a force-free field outside a sphere (Chandrasekhar 1961), as recorded in Eq. (3) of Zhang, Flyer and Low (2006, [arXiv:astro-ph/0603011v1](https://arxiv.org/abs/astro-ph/0603011v1)). The full family is Aly's generalized virial equation, quoted as Eq. (23) there:
$$
\int_{r>1}\Big[f(B_r^2+B_t^2)+r f'(B_t^2-B_r^2)\Big]dV
= f(r=1)\int_{r=1}(B_r^2-B_t^2)\,dS .
$$
With $f = r^{\alpha-1}$ and $dV = r^2\,dr\,dx\,d\phi$, dividing by $4\pi$ gives the integrands of (2.9). Thus $f = 1$, $f = 1/r$ and $f = r$ correspond to $\alpha = 1$, $\alpha = 0$ and $\alpha = 2$, respectively. In particular, combining the cases $f = 1$ and $f = r$ gives the weighted energy formula, Eq. (25) of the same paper:
$$
E_0 = \frac{1}{4\pi}\int_{r>1} r\left(B_\theta^2+B_\phi^2\right)dV .
$$
Here $E_0 = \int_{r>1} B^2/(8\pi)\,dV = E_+(1)/2$. Eq. (23) is written for the unit sphere; below, the same identities are written for every inner sphere $r = R \ge 1$ (where dimensional scaling inserts a factor $R$ into the surface term) and for every admissible surface profile.

**Theorem 1 (known; virial theorem and Aly's generalized virial equation).** *Let $A$ be any admissible solution of (1.1) for any integer $m \ge 3$ and $c > 0$ (without assuming $A_{rr} \ge 0$ or separation of variables). Then for every $R \ge 1$:*

1. *(Shell Virial Identity, $\alpha = 1$):*
   $$
   E_+(R) = \frac{S(R)}{R} - R\big(B_r(R) + B_c(R)\big). \tag{2.1}
   $$
2. *(Radial-Momentum Identity, $\alpha = 0$):*
   $$
   2 \int_R^\infty \int_0^1 \frac{A_x^2}{r^3}\,dx\,dr = \frac{S(R)}{R^2} - \big(B_r(R) + B_c(R)\big). \tag{2.2}
   $$
3. *(Boundary-Free Exterior Energy Identity and Dyadic Shell Control):*
   $$
   E_+(R) = 2R \int_R^\infty \int_0^1 \frac{A_x^2}{r^3}\,dx\,dr, \tag{2.3}
   $$
   *and equivalently,*
   $$
   \int_R^\infty \int_0^1 \frac{A_r^2 + c^2 A^{2m}}{D}\,dx\,dr
   + \int_{2R}^\infty \int_0^1 \left(1 - \frac{2R}{r}\right) \frac{A_x^2}{r^2}\,dx\,dr
   = \int_R^{2R} \int_0^1 \left(\frac{2R}{r} - 1\right) \frac{A_x^2}{r^2}\,dx\,dr. \tag{2.4}
   $$
   *In particular, the total exterior $(\theta, \phi)$-energy, including that of any detached tori, is bounded by the radial-field energy in $[R, 2R]$:*
   $$
   \int_R^\infty \int_0^1 \frac{A_r^2 + c^2 A^{2m}}{D}\,dx\,dr \le \int_R^{2R} \int_0^1 \frac{A_x^2}{r^2}\,dx\,dr. \tag{2.5}
   $$
   *Inequality (2.5) limits the tangential energy outside $R$; it does not exclude detached tori.*
4. *(Strict Monotonicity of $R E_+(R)$ and Weighted Exterior Energy Identity, $\alpha = 2$):*
   *The function $R \mapsto R E_+(R)$ is $C^1$ and strictly decreasing on $[1, \infty)$ with*
   $$
   \frac{d}{dR}\big(R E_+(R)\big) = -2R\big(B_r(R) + B_c(R)\big) < 0. \tag{2.6}
   $$
   *Hence $L_+ := \lim_{R \to \infty} R E_+(R) \ge 0$ exists, $E_+(R) \le E_+(1)/R$ for all $R \ge 1$, and*
   $$
   \int_R^\infty \int_0^1 r\,\frac{A_r^2 + c^2 A^{2m}}{D}\,dx\,dr
   = \frac{1}{2}\big(R E_+(R) - L_+\big)
   \le \frac{1}{2} R E_+(R)
   \le \frac{1}{2}\big(S(1) - B_r(1) - B_c(1)\big). \tag{2.7}
   $$
   *Moreover, $E_+(1) < S(1)$ and $S(1) \ge 1$.*

### Proof of Theorem 1

For any $\alpha \in \mathbb{R}$, direct differentiation yields the exact divergence identity on $(1, \infty) \times (0, 1)$:
$$
\frac{r^\alpha A_r}{D}\left(A_{rr} + \frac{D}{r^2} A_{xx} + m c^2 A^{2m-1}\right)
= \partial_r\!\left(\frac{r^\alpha(A_r^2 + c^2 A^{2m})}{2D} - \frac{r^{\alpha-2} A_x^2}{2}\right)
+ \partial_x\!\left(r^{\alpha-2} A_r A_x\right)
+ \frac{r^{\alpha-3}}{2}\left((\alpha - 2) A_x^2 - \alpha r^2 \frac{A_r^2 + c^2 A^{2m}}{D}\right). \tag{2.8}
$$
Expanding the $\partial_r$ and $\partial_x$ terms cancels all lower-order terms identically and recovers the left-hand side of (2.8), which vanishes by (1.1).

Fix $1 \le R < T < \infty$ and integrate (2.8) over $[R, T] \times [0, 1 - \delta]$. Since $A_x(r, 0) = 0$ and $A_r(r, 1) = 0$ with $A \in C^2([R, T] \times [-1, 1])$, the $x$-boundary term $r^{\alpha-2} A_r A_x|_{x=0}^{x=1-\delta}$ vanishes as $\delta \to 0^+$. Because every integrand is continuous and bounded on $[R, T] \times [0, 1]$, dominated convergence as $\delta \to 0^+$ yields:
$$
\int_R^T \int_0^1 r^{\alpha-3}\left(\alpha r^2 \frac{A_r^2 + c^2 A^{2m}}{D} + (2 - \alpha) A_x^2\right) dx\,dr
= \left[ r^{\alpha-2} S(r) - r^\alpha\big(B_r(r) + B_c(r)\big) \right]_{r=T}^{r=R}. \tag{2.9}
$$
Let $f(r) := r^{-2} S(r) + B_r(r) + B_c(r) \ge 0$. By finite magnetic energy, $\int_1^\infty f(r)\,dr = E_+(1) < \infty$. Since $\int_1^\infty r^{-1}\,dr = \infty$, we have $\liminf_{T \to \infty} T f(T) = 0$. Choose $T_k \to \infty$ with $T_k f(T_k) \to 0$ (hence also $f(T_k) \to 0$).

- **Setting $\alpha = 1$ in (2.9):** The $r = T_k$ boundary term is bounded in magnitude by $T_k f(T_k) \to 0$. Letting $k \to \infty$ gives (2.1).
- **Setting $\alpha = 0$ in (2.9):** The $r = T_k$ boundary term is bounded in magnitude by $f(T_k) \to 0$. Letting $k \to \infty$ gives (2.2).
- **Combining (2.1) and (2.2):** Comparing the right-hand sides gives $E_+(R) = R \cdot (S(R)/R^2 - B_r(R) - B_c(R)) = 2R \int_R^\infty \int_0^1 (A_x^2/r^3)\,dx\,dr$, proving (2.3). Subtracting $\int_R^\infty \int_0^1 (A_x^2/r^2)\,dx\,dr$ from both sides and splitting at $r = 2R$ yields (2.4). Dropping the nonnegative second term on the left and using $2R/r - 1 \le 1$ on $[R, 2R]$ gives (2.5).
   The inequality alone does not rule out magnetic islands. For a non-equilibrium illustration, take
   $$
   \widetilde{A}(r,x) = (1-x^2)\left(\frac{1}{r}+\frac{8}{r^2}\left(1-\frac{1}{r}\right)^2\right).
   $$
   It equals $1$ at $(1,0)$ and $86/81 > 1$ at $(3/2,0)$, while it tends to zero at infinity and at the poles, so it has an interior maximum, around which the poloidal field lines form closed loops. At $R = 1$ and without the toroidal term, the left and right sides of (2.5) are $26/189$ and $652/945$, respectively; the inequality at $R=1$ persists for sufficiently small $c > 0$. This test field is not asserted to solve (1.1); it only shows that (2.5) itself carries no topological obstruction. Zhang, Flyer and Low (2006) likewise discuss equilibrium configurations containing a detached flux rope anchored by a nonzero radial field.
- **Monotonicity and $\alpha = 2$:** Since $E_+'(R) = -f(R) = -R^{-2} S(R) - B_r(R) - B_c(R)$, substituting (2.1) yields $\frac{d}{dR}(R E_+(R)) = E_+(R) + R E_+'(R) = -2R(B_r(R) + B_c(R)) < 0$ (since $c > 0$ and $A > 0$ give $B_c(R) > 0$), proving (2.6). Integrating (2.6) from $R$ to $\infty$ gives (2.7). Finally, $E_+(1) = S(1) - B_r(1) - B_c(1) < S(1)$, and Cauchy-Schwarz on $1 = \int_0^1 (-A_x(1, x))\,dx \le S(1)^{1/2}$ gives $S(1) \ge 1$. $\square$

**Remark 1.1 (role of Theorem 1 here).** The derivation above rewrites the known virial identities in the variables of PC-91172, on a general exterior domain, and checks the boundary terms at infinity along a subsequence under the admissibility assumptions of Section 1. The identity (2.7) retains $L_+$; when $L_+ = 0$ and $R = 1$, it is Eq. (25) of Zhang, Flyer and Low (2006). Only the resulting upper bound in (2.7) is needed below. The dyadic identities (2.3)-(2.5) follow directly by combining these cases. No priority is claimed for any part of Theorem 1.

---

## 3. Theorem 2: $c$-Independent Relative Helicity Bound Without Radial Convexity

We first recall the sharp Hardy-Poincare inequality on $[0, 1]$: for every $f \in C^1([0, 1])$ with $f(1) = 0$,
$$
\int_0^1 f'(x)^2\,dx - 2 \int_0^1 \frac{f(x)^2}{1 - x^2}\,dx = \int_0^1 D(x)^2 \left(\left(\frac{f(x)}{D(x)}\right)'\right)^2 dx \ge 0, \tag{3.1}
$$
with equality if and only if $f(x) = C(1 - x^2)$. (Proof: expand $D^2((f/D)')^2 = f'^2 - (D' f^2 / D)' + (D''/D) f^2$; since $D'' = -2$ and $D' f^2 / D$ vanishes at $x = 0$ and $x = 1$, integrating over $[0, 1]$ gives (3.1).)

**Theorem 2.** *Let $A$ be any admissible solution of (1.1) for any integer $m \ge 3$ and any $c > 0$ (without assuming $A_{rr} \ge 0$, separation of variables, or membership in a continuation branch). Let $S := S(1) = \int_0^1 A_x(1, x)^2\,dx$. Then:*

1. *(Weighted Nehari Inequality):* Setting $Q(r) := \int_0^1 \frac{A(r, x)^2}{2D}\,dx$,
   $$
   \int_1^\infty \int_0^1 \frac{A_x^2}{r}\,dx\,dr + \int_1^\infty \int_0^1 r\,\frac{A_r^2}{D}\,dx\,dr
   \le m c^2 \int_1^\infty \int_0^1 r\,\frac{A^{2m}}{D}\,dx\,dr + Q(1) - \int_0^1 \frac{A(1, x) A_r(1, x)}{D}\,dx. \tag{3.2}
   $$
2. *($c$-Independent Relative Helicity Upper Bound for Admissible Equilibria):*
   $$
   h = \frac{H}{F_p^2} \le \frac{\sqrt{m + 1}}{\sqrt{2}\,\pi}\,S = \frac{\sqrt{m + 1}}{\sqrt{2}\,\pi} \int_0^1 A_x(1, x)^2\,dx. \tag{3.3}
   $$

### Proof of Theorem 2

**Step 1 (Weighted Nehari identity and $T \to \infty$ boundary term).** Multiply (1.1) by $r A / D$ and integrate over $[1, T] \times [0, 1]$. Integrating by parts in $r$ and $x$ (using $A_x(r, 0) = 0$, $A(r, 1) = 0$, and continuity of $A^2/D$ and $A A_r / D$ at $x = 1$) yields:
$$
\int_1^T \int_0^1 \left(\frac{A_x^2}{r} + r\,\frac{A_r^2}{D}\right) dx\,dr
= m c^2 \int_1^T \int_0^1 r\,\frac{A^{2m}}{D}\,dx\,dr
+ Q(1) - \int_0^1 \frac{A(1, x) A_r(1, x)}{D}\,dx
+ \big(T Q'(T) - Q(T)\big). \tag{3.4}
$$
By Cauchy-Schwarz, $|Q'(r)| \le \sqrt{2 Q(r)}\,\sqrt{B_r(r)}$, so $|\frac{d}{dr}\sqrt{2 Q(r)}| \le \sqrt{B_r(r)}$ (note $Q(r) > 0$ since $A > 0$). Integrating on $[1, T]$ and applying Cauchy-Schwarz with Theorem 1(4) ($I_r := \int_1^\infty r B_r(r)\,dr < \infty$):
$$
\sqrt{2 Q(T)} - \sqrt{2 Q(1)} \le \int_1^T \sqrt{B_r(r)}\,dr \le \sqrt{I_r \log T}.
$$
Hence $Q(T) = O(\log T)$, so $Q(T)/T \to 0$ as $T \to \infty$. By the exact identity
$$
T Q'(T) - Q(T) = T^2 \frac{d}{dT}\!\left(\frac{Q(T)}{T}\right), \tag{3.5}
$$
we cannot have $T Q'(T) - Q(T) \ge \varepsilon > 0$ for all $T \ge T_0$ (otherwise $Q(T)/T$ would be strictly increasing, contradicting $Q(T)/T \ge 0$ and $Q(T)/T \to 0$). Thus $\liminf_{T \to \infty}(T Q'(T) - Q(T)) \le 0$, and taking $\liminf_{T \to \infty}$ in (3.4) proves (3.2).

**Step 2 (Cauchy-Schwarz and exact algebraic optimization).** Let $I_c := c^2 \int_1^\infty \int_0^1 r \frac{A^{2m}}{D}\,dx\,dr$, $I_x := \int_1^\infty \int_0^1 \frac{A_x^2}{r}\,dx\,dr$, and $b := B_r(1)/S \in [0, 1)$. By Theorem 1(4), $I_c \le \frac{1 - b}{2} S$. By (3.1), $Q(1) \le \frac{1}{4} S$, and by Cauchy-Schwarz, $|\int_0^1 \frac{A(1, x) A_r(1, x)}{D}\,dx| \le \sqrt{2 Q(1) B_r(1)} \le S \sqrt{b/2}$. Hence $I_x \le m I_c + (\frac{1}{4} + \sqrt{b/2}) S$.

Applying Cauchy-Schwarz to $h$ with $\frac{c A^{m+1}}{D} = (\sqrt{r}\,\frac{c A^m}{\sqrt{D}})(\frac{1}{\sqrt{r}}\,\frac{A}{\sqrt{D}})$ and then (3.1) on each sphere gives
$$
h \le \frac{2}{\pi} I_c^{1/2} \left(\int_1^\infty \int_0^1 \frac{A^2}{r D}\,dx\,dr\right)^{1/2} \le \frac{\sqrt{2}}{\pi} I_c^{1/2} I_x^{1/2}.
$$
Using the AM-GM inequality $\sqrt{b/2} \le \frac{1}{4} + \frac{b}{2}$ (gap $(\frac{b}{2} - \frac{1}{4})^2 \ge 0$) and $I_c \le \frac{1-b}{2} S$:
$$
\left(\frac{h}{S}\right)^2 \le \frac{2}{\pi^2} \cdot \frac{1 - b}{2} \left(\frac{m(1 - b)}{2} + \frac{1}{2} + \frac{b}{2}\right) = \frac{1}{2\pi^2} (1 - b)\big((m + 1) - (m - 1) b\big) \le \frac{m + 1}{2\pi^2},
$$
since $(m + 1) - (1 - b)((m + 1) - (m - 1) b) = b(2m - (m - 1) b) \ge 0$ for $b \in [0, 1]$ and $m \ge 1$. This proves (3.3). $\square$


### Comparison with the earlier bound of Zhang, Flyer and Low (2006)

Zhang, Flyer and Low (2006, Section 3.3) derived an earlier helicity bound for the fixed dipole boundary condition $A|_{r=1} = \sin^2\theta$ (their Eq. (21)). They used the weighted energy formula (25) and Cauchy-Schwarz (their Eqs. (28)-(30)) to compare $E_0$ with an integral of $r B_\theta B_\phi$, and integrated that integral by parts. Their Eq. (35) is
$$
-8\pi\left[\frac{n+3}{2}E_0+\sqrt{\frac{2\gamma}{n+1}}\,c_0\right]
\le H_R \le
8\pi\left[\frac{n+3}{2}E_0-\sqrt{\frac{2\gamma}{n+1}}\,c_0\right],
$$
where
$$
c_0=\frac12\int_{-1}^{1}\frac{\left[A^{(n+3)/2}\right]_{r=1}}{1-\mu^2}\,d\mu > 0
$$
is given by their Eq. (33). The method of Theorem 2 is the same general type: a weighted energy identity controls the helicity through Cauchy-Schwarz. Both bounds hold without radial convexity.

In our notation, their Eqs. (18) and (20) give $Q^2 = \frac{2\gamma}{n+1}A^{n+1}$ and nonlinear term $\gamma A^n$, so
$$
n = 2m-1,\qquad \gamma = m c^2,\qquad \sqrt{\frac{2\gamma}{n+1}} = c,\qquad c_0=\int_0^1\frac{A(1,x)^{m+1}}{D}\,dx .
$$
Using $E_0 = E_+(1)/2$, $(n+3)/2 = m+1$ and $F_p^2 = 4\pi^2$, their upper bound becomes
$$
h \le \frac{m+1}{\pi}\,E_+(1)-\frac{2c}{\pi}\,c_0
< \frac{m+1}{\pi}\,S . \tag{3.6}
$$
This reduction uses the known virial inequality $E_+(1) < S$ from Eqs. (3)-(4) of that paper. Dropping the negative term therefore already gives a bound independent of $c$ and of the branch. We do not claim $c$-independence as a distinction of Theorem 2.

The difference in Theorem 2 is the way the helicity is estimated. Instead of integrating $r B_\theta B_\phi$ radially, it applies Cauchy-Schwarz directly to $A^{m+1}$ and controls $\int_1^\infty\int_0^1 A^2/(rD)\,dx\,dr$ with the weighted identity (3.4) and (3.1). The weighted multiplier identity used there is related to the multiplication of the equilibrium equation by $A$ in Section 3.5 of the same paper, here with the additional radial weight $r$. The result (3.3) depends only on $m$ and $S$ and is proved for every admissible bipolar surface profile. Compared with the surface-data bound $(m+1)S/\pi$ obtained from (3.6),
$$
\frac{(m+1)S/\pi}{\sqrt{m+1}\,S/(\sqrt{2}\,\pi)} = \sqrt{2(m+1)} > 1,
$$
so the growth in $m$ is reduced from linear to square-root order. For the dipole at $m=3$ ($S=4/3$), (3.6) gives $h < 16/(3\pi) < 1.6977$, whereas (3.3) gives $h < 0.6003$. This comparison concerns the two bounds written in terms of $S$ alone: the original upper bound in (35), which retains the energy $E_0$ of the solution and the negative term, may be smaller for a particular solution. Neither bound is uniform over arbitrary surface profiles, since $S$ can be arbitrarily large, and neither determines $C_*$.

---

## 4. Theorem 3: Autonomous Reduction, Complex-Conjugate Spiral Instability, and Heuristic Non-Optimality of Self-Similar Equilibria

Set $t = \log r \in [0, \infty)$, $p = \frac{1}{m - 1}$, $\lambda = p(p + 1) = \frac{m}{(m - 1)^2}$, and $A(r, x) = r^{-p} U(t, x) = e^{-pt} U(t, x)$.

Parts 1 and 2 below are proved as written. Part 3 is **not fully proved**: the existence of the perturbed family, and therefore the non-optimality conclusion, is not established in this package. It is separated below as a heuristic statement.

**Theorem 3.** *Let $m \ge 3$ be an integer.*

1. *(Exact Autonomous Reduction):* $A$ solves (1.1) on $r > 1$ if and only if $U(t, x)$ solves the autonomous elliptic PDE on $(0, \infty) \times (-1, 1)$:
   $$
   U_{tt} - (2p + 1) U_t + D U_{xx} + \lambda U + m c^2 U^{2m-1} = 0, \qquad U(0, x) = A(1, x), \quad U(t, \pm 1) = 0, \tag{4.1}
   $$
   *and the relative helicity is*
   $$
   h = \frac{2c}{\pi} \int_0^\infty e^{-2pt} \int_0^1 \frac{U(t, x)^{m+1}}{D}\,dx\,dt. \tag{4.2}
   $$
2. *(Universal Spectral Instability and Complex-Conjugate Spiral Criterion):* *Let $P_m(x)$ be any positive even self-similar profile solving $-D P_m'' = \lambda P_m + m c_{\mathrm{ss}}^2 P_m^{2m-1}$ with $P_m(0) = 1$, $P_m'(0) = P_m(1) = 0$, and let $-\mathcal{L}_m w := -D w'' - \lambda w - m(2m - 1) c_{\mathrm{ss}}^2 P_m^{2m-2} w$ be the linearized Sturm-Liouville operator on $L^2((0, 1), dx/D)$ with $w'(0) = w(1) = 0$, with simple eigenvalues $\mu_1 < \mu_2 < \cdots$. Then for every integer $m \ge 3$:*
   $$
   \mu_1 \le -\frac{2(2m - 1)(m - 2)}{m - 1} \le -5 < 0, \tag{4.3}
   $$
   *and the principal characteristic discriminant of $w_{tt} - (2p + 1) w_t + \mathcal{L}_m w = 0$ satisfies*
   $$
   \Delta_1 := (2p + 1)^2 + 4\mu_1 \le \frac{(m + 1)^2 - 8(m - 1)(2m - 1)(m - 2)}{(m - 1)^2} \le -16 < 0. \tag{4.4}
   $$
   *Consequently, for every $m \ge 3$, the principal characteristic exponents $\sigma_1^\pm = \frac{2p+1 \pm i\sqrt{-\Delta_1}}{2}$ form a complex-conjugate pair with $\operatorname{Re}(\sigma_1^\pm) = \frac{m + 1}{2(m - 1)} > 0$. Moreover, if $P_m$ is a variational ground-state minimizer (as in Zhang-Cui, Section 5), then $\mu_2 \ge 0$.*

**Heuristic statement 3.3 (former Theorem 3(3); not fully proved).** *(Non-Optimality of Self-Similar Equilibria at Fixed $m$.)* *The following is recorded as the statement originally claimed; it is not established here.* *Suppose $P_m$ is a nondegenerate ground-state self-similar profile ($\mu_2 > 0$). Then for every smooth even perturbation $\eta \in C^2([0, 1])$ with $\eta(0) = \eta'(0) = \eta(1) = 0$, there exists $\varepsilon_0 > 0$ and a $C^1$ family of non-separable admissible equilibria $(A_\varepsilon, c_\varepsilon)$ ($|\varepsilon| < \varepsilon_0$) with surface data $A_\varepsilon(1, x) = P_m(x) + \varepsilon \eta(x)$ and asymptotic amplitude $M(\varepsilon) = (c_{\mathrm{ss}}/c_\varepsilon)^p = 1 + \varepsilon\,\delta M + O(\varepsilon^2)$, where*
   $$
   \delta M = \frac{\langle \eta, \psi_1 \rangle_{1/D}}{\langle P_m, \psi_1 \rangle_{1/D}}, \qquad \langle u, v \rangle_{1/D} := \int_0^1 \frac{u(x) v(x)}{D}\,dx, \tag{4.5}
   $$
   *and $\psi_1 > 0$ is the principal eigenfunction of $-\mathcal{L}_m$. Choosing $\eta_\delta(x) = P_m(x) - g_\delta(x)$ for a smooth even bump $g_\delta$ with $g_\delta(0) = 1$, $0 \le g_\delta \le 1$, and $\operatorname{supp}(g_\delta) \subset [-\delta, \delta]$ yields*
   $$
   \lim_{\delta \to 0^+} \left.\frac{d h(A_\varepsilon)}{d\varepsilon}\right|_{\varepsilon = 0} = 2 h_{\mathrm{ss}}(m) > 0. \tag{4.6}
   $$
   *If such a family exists and the differentiation below is justified, then $A_{\mathrm{ss}}$ is not a local maximizer of $h = H/F_p^2$ at fixed $m$, even within the strictly radially convex subclass $A_{rr} > 0$.*

### Proof of Theorem 3

**Part 1.** Since $r = e^t$, $A_{rr} = e^{-2t}(A_{tt} - A_t) = e^{-(p+2)t}(U_{tt} - (2p+1)U_t + p(p+1)U)$. Since $(2m-1)p - 2 = p$ and $(m+1)p - 1 = 2p$, multiplying (1.1) by $e^{(p+2)t}$ yields (4.1), and substituting $dr = e^t dt$ into (1.2) yields (4.2).

**Part 2.** Since $-\mathcal{L}_m P_m = -(2m-2) m c_{\mathrm{ss}}^2 P_m^{2m-1}$ and testing the ODE against $P_m/D$ with Hardy-Poincare (3.1) gives $m c_{\mathrm{ss}}^2 \int_0^1 (P_m^{2m}/D)\,dx = \int_0^1 (P_m'^2 - \lambda P_m^2/D)\,dx \ge (2 - \lambda)\langle P_m, P_m \rangle_{1/D}$, Rayleigh-Ritz yields
$$
\mu_1 \le \frac{\langle P_m, -\mathcal{L}_m P_m \rangle_{1/D}}{\langle P_m, P_m \rangle_{1/D}} \le -(2m - 2)(2 - \lambda) = -\frac{2(2m - 1)(m - 2)}{m - 1} \le -5.
$$
With $2p + 1 = (m + 1)/(m - 1)$, $\Delta_1 \le N(m)/(m - 1)^2$ where $N(m) = (m + 1)^2 - 8(m - 1)(2m - 1)(m - 2) = -16 m^3 + 57 m^2 - 54 m + 17$. Substituting $m = k + 3$ ($k \ge 0$) gives
$$
-\big(N(k + 3) + 16(k + 2)^2\big) = 16 k^3 + 71 k^2 + 88 k \ge 0,
$$
with equality at $k = 0$ ($m = 3$), proving $\Delta_1 \le -16 < 0$ for all $m \ge 3$. For a variational ground-state minimizer $P_m$, the second variation $2\langle w, -\mathcal{L}_m w \rangle_{1/D}$ is nonnegative on the codimension-1 constraint tangent space $\{w : \int_0^1 (P_m^{2m-1} w/D)\,dx = 0\}$, so $\mu_2 \ge 0$ by Courant-Fischer.

**Part 3 (heuristic statement 3.3; incomplete).** Assume $\mu_2 > 0$. Writing $U(t, x) = M P_m(x) + \tilde{w}(t, x)$ with $M = (c_{\mathrm{ss}}/c)^p$, the linearization at $(M, \tilde{w}) = (1, 0)$ obeys $(\tilde{w}_1)_{tt} - (2p+1)(\tilde{w}_1)_t + \mathcal{L}_m \tilde{w}_1 = 0$ with $\tilde{w}_1(0, x) = \eta(x) - \delta M\,P_m(x)$. In the orthonormal eigenbasis $\{\psi_k\}$ of $-\mathcal{L}_m$ in $L^2((0, 1), dx/D)$, both roots $\sigma_1^\pm$ have $\operatorname{Re}(\sigma_1^\pm) > 0$, forcing $\langle \tilde{w}_1(0, \cdot), \psi_1 \rangle_{1/D} = 0$, which is (4.5). For every $k \ge 2$, $\mu_k \ge \mu_2 > 0$ gives a unique decaying root $\sigma_k^- \le \sigma_2^- < 0$.

The previous version inferred from these spectral observations, by an appeal to the Implicit Function Theorem, the existence of a $C^1$ family of admissible equilibria. That inference is withdrawn as a proved step. To make the gap explicit, the intended construction can be written after factoring out the polar degeneracy. Set $P_m = D v_0$ and $U = D(x)v(t,x)$ (that is, $A = r^{-p}(1-x^2)v$). Then
$$
D U_{xx} = D\left(D v_{xx} - 4x v_x - 2v\right),
$$
and dividing (4.1) by $D$ gives
$$
v_{tt} - (2p+1)v_t + D v_{xx} - 4x v_x + (\lambda-2)v + m c^2 D^{2m-2}v^{2m-1} = 0 . \tag{4.7}
$$
For unknowns $(w,M)$, with $M>0$, set $c = c_{\mathrm{ss}} M^{-(m-1)}$ and $v = M v_0+w$, where $w(t,\cdot)\to 0$ as $t\to\infty$. For a surface perturbation $\zeta=\eta/D$ scaled by $\varepsilon$, the natural map is
$$
\mathcal{F}\big((w,M),\zeta\big)
=
\begin{pmatrix}
v_{tt}-(2p+1)v_t+D v_{xx}-4x v_x+(\lambda-2)v+m c_{\mathrm{ss}}^2 M^{-2(m-1)}D^{2m-2}v^{2m-1}\\[2pt]
(M-1)v_0+w(0,\cdot)-\zeta
\end{pmatrix},
\qquad v=Mv_0+w .
$$
A plausible choice is an exponentially weighted space $\mathcal{X}_\beta$ of even functions with $e^{\beta t}w$ bounded in an appropriate differentiable norm, $0<\beta<|\sigma_2^-|$, with $\mathcal{F}:\mathcal{X}_\beta\times(0,\infty)$ mapping the equation and the boundary trace to a pair of weaker spaces $\mathcal{Y}_\beta\times\mathcal{Z}$. This is only a proposed setup: the precise regularity requirements needed to recover $A\in C^2$, the mapping and differentiability properties of $\mathcal{F}$, the regularity of $P_m/D$ at the poles, and the invertibility of the linearization of $\mathcal{F}$ jointly in $(w,M)$, equivalently in $(w,c)$, are not proved here. The spectral calculation above treats only the homogeneous linearization at the base state. Preservation of positivity, of $A_x(1,x)<0$ on $(0,1)$, and of strict radial convexity would also require uniform control of derivatives up to the poles.

The remaining calculation is retained only as a formal computation under the assumption that such a family exists and that differentiation of (4.2) under the integral is valid. Differentiating (4.2) at $\varepsilon = 0$ gives $\frac{dh}{d\varepsilon}|_{\varepsilon=0} = 2\,\delta M \cdot h_{\mathrm{ss}}(m) + \delta h_{\mathrm{trans}}$, where by Parseval's identity and $\sigma_k^- \le \sigma_2^- < 0$,
$$
|\delta h_{\mathrm{trans}}| \le \frac{2(m + 1) c_{\mathrm{ss}}}{\pi (2p - \sigma_2^-)} \|P_m^m\|_{L^2(1/D)} \|\tilde{w}_1(0, \cdot)\|_{L^2(1/D)}.
$$
For $\eta_\delta = P_m - g_\delta$ with smooth even $g_\delta$ satisfying $g_\delta(0) = 1$, $0 \le g_\delta \le 1$, $\operatorname{supp}(g_\delta) \subset [-\delta, \delta]$, we have $\delta M(\delta) = 1 - O(\delta) \to 1$ and $\|\tilde{w}_1(0, \cdot)\|_{L^2(1/D)} = O(\sqrt{\delta}) \to 0$ as $\delta \to 0^+$. Hence, under these assumptions, $\lim_{\delta \to 0^+} \frac{dh}{d\varepsilon}|_{\varepsilon=0} = 2 h_{\mathrm{ss}}(m) > 0$. This calculation does not establish that $A_{\mathrm{ss}}$ fails to be a local maximizer.

---

## 5. Theorem 4: Sharpened Radially-Convex Uniform Bound (Zero-Float Certified)

**Theorem 4.** *For every integer $m \ge 3$, every $c > 0$, and every admissible solution $A$ of (1.1) satisfying $A_{rr} \ge 0$,*
$$
h = \frac{H}{F_p^2} \le \frac{1}{2} + \frac{22}{m}. \tag{5.1}
$$

### Proof of Theorem 4

Adopting the shell variables of Zhang-Cui (Sections 9-13): $t = \log r$, $M(t) = A(r, 0) \le 1$, $P(x) = A(r, x)/M$, $s = c r M^{m-1} \le U_m := 1 + (\log 2)/m$, $b = m s$, $F(x) = r^2 A_{rr}/M \ge 0$, $w = 1 - e^{-t}$, $P(x)^m \le 2 e^{-bx}$, $d\nu(x) = \frac{F(x) + m s^2 P(x)^{2m-1}}{1 + x}\,dx$ with $F$-mass $\ell \ge 1 - s$ and polar moment $R = \int_0^1 \frac{F(x)}{(1+x)\sqrt{1-x}}\,dx$, satisfying $\int_0^\infty w M^2 \ell\,dt \le \log 2$, $\int_0^\infty w M^2 R\,dt \le 2$, and $2 \int_0^\infty M^2 \log(1/w)\,dt \le \pi^2/3$.

1. **Tighter polar-moment bound:** On $[0, 1/2]$, $(1-y)^{-1/2} \le \sqrt{2}$ and nonlinear mass $\le s \le U_3$; on $[1/2, 1]$, $(1+y)^{-1} \le 2/3$, $P^{2m-1} \le 2 e^{-b/2}$, and $\int_{1/2}^1 (1-y)^{-1/2}\,dy = \sqrt{2}$ give at most $\frac{4\sqrt{2}}{3m} b^2 e^{-b/2} \le \frac{64\sqrt{2}}{9 e^2}$ ($m \ge 3$). Exact rational certification in `verify_certificate.py` verifies $C_{\mathrm{nl}} \le \sqrt{2} U_3 + \frac{64\sqrt{2}}{9 e^2} < \frac{16}{5} =: C_p$. Using $\log(C_p + R) \le \log C_p + \log(1/w) + w R / C_p$ yields $J := \int_0^1 (P/D)\,dx \le J_0 + E(t)$ with $J_0 = 1 + 2\log C_p$ and $\int_0^\infty M^2 E(t)\,dt \le \frac{4}{C_p} + \frac{\pi^2}{3}$.
2. **Optimized rational splits:** Take $s_0 = \frac{5}{8}$ and $x_0 = \frac{7}{10}$, splitting $[0, \infty) = G \cup B$ with $G = \{s \ge s_0\}$, $B = \{s < s_0\}$. Then $\mu(B) \le \frac{\log 2}{1 - s_0} + 1 =: B_0$ and $\mu(G) \le \log(U_m/s_0) + \frac{m-1}{2} =: G_0(m)$, with $G_0(m)/m \le G_0(3)/3$ and $G_0(m)/m^2 \le G_0(3)/9$ for all $m \ge 3$. Splitting $K = s \int_0^1 (P^{m+1}/D)\,dx$ at $x_0 = 7/10$ and integrating over $G$ and $B$ yields:
   $$
   \frac{\pi m}{2}\left(h - \frac{1}{2}\right)
   \le \frac{\pi}{2}\left(\log\frac{U_3}{s_0} - \frac{1}{2}\right)
   + \frac{\pi B_0}{2(1 - x_0^2)}
   + \frac{4 G_0(3)}{9(1 - x_0^2) s_0^2}
   + \frac{8 J_0 G_0(3)}{3 e^2 x_0^2 s_0}
   + \frac{2 J_0 B_0}{e x_0}
   + \frac{2}{e x_0}\left(\frac{4}{C_p} + \frac{\pi^2}{3}\right).
   $$
   Multiplying by $2/\pi$ and evaluating via certified rational enclosures in `verify_certificate.py` gives $m(h - 1/2) \le 21.8245 < 22$, proving (5.1). $\square$

---

## 6. Open Frontier and Numerical Discovery (Not Claimed as a Proved Theorem)

Guided by Theorem 3's autonomous reduction (4.1), exploratory finite-difference damped Newton solves of the heteroclinic BVP connecting steep polynomial bipolar profiles $\phi_k(x) = 1 - x^{2k}$ at $t = 0$ to $M P_m(x)$ as $t \to \infty$ produce non-convex solutions ($A_{rr} < 0$, $A_{\max} > 1$) whose computed relative helicity exceeds $1/2$:
- $m = 5$, $\phi(x) = 1 - x^{40}$: $c \approx 0.37943$, $M \approx 1.27608$, $h \approx 0.51751 > 1/2$.
- $m = 6$, $\phi(x) = 1 - x^{40}$: $c \approx 0.34364$, $M \approx 1.24168$, $h \approx 0.53256 > 1/2$.
- $m = 8$, $\phi(x) = 1 - x^{10}$: grid-converged across $(N_t, N_x, T) = (50, 50, 6)$ ($h = 0.522463$) and $(70, 70, 8)$ ($h = 0.522561$, $c = 0.320176$, $M = 1.179781$, residual $2.0 \times 10^{-12}$).
- $m = 8$, $\phi(x) = 1 - x^{40}$: $c \approx 0.29268$, $M \approx 1.19503$, $h \approx 0.54478 > 1/2$.
- $m = 10$, $\phi(x) = 1 - x^{40}$: $c \approx 0.25794$, $M \approx 1.16485$, $h \approx 0.54789 > 1/2$.

In the large-$m$ boundary-layer scaling $(\tau, y) = (m t, m x)$, $U = 1 + \frac{1}{m} V(\tau, y)$, Eq. (4.1) formally reduces to the 2D Liouville equation $V_{\tau\tau} + V_{yy} + c^2 e^{2V} = 0$ with $V(0, y) = 0$ and $V(\tau, y) \to \mu - \log\cosh(e^\mu y)$, giving $h = \frac{1}{2} + \frac{\mu - (1/2 + \log 2)}{m} + O(m^{-2})$. Certifying a non-convex equilibrium with $h > 1/2$ and determining whether $C_*$ is finite or infinite remain the central open problems of PC-91172. The existence step needed for heuristic statement 3.3 is also open.

---

## References

1. M. Zhang, N. Flyer, and B. C. Low, *Magnetic Field Confinement in the Corona: The Role of Magnetic Helicity Accumulation*, ApJ 644 (2006) 575, [arXiv:astro-ph/0603011v1](https://arxiv.org/abs/astro-ph/0603011v1). Equation numbers refer to this arXiv version.
2. J. J. Aly, A&A 203 (1988) 183, generalized virial equation, as quoted in Eq. (23) of Zhang, Flyer and Low (2006).
3. S. Chandrasekhar (1961), virial theorem, as cited in Zhang, Flyer and Low (2006).
