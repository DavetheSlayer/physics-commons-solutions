# Partial Progress on PC-91210: Exact Infinite-Strip Certificate for Rebane's Stability Result, Certified Antidiagonal Stability, and Gridnev-Greiner Non-Binding Bounds for Four Unit Coulomb Charges

## 1. Problem Setup and Notation

Consider four distinguishable particles in $\mathbb{R}^3$ with unit Coulomb charges $q = (+1, -1, +1, -1)$ and inverse masses $(1, 1, t, s)$ satisfying $1 \le t \le s < \infty$. In atomic units, after removing center-of-mass motion, let $H(t, s)$ denote the internal Coulomb Hamiltonian
$$
H(t, s) = -\frac{1}{2}\bigl(\Delta_1 + \Delta_2 + t\Delta_3 + s\Delta_4\bigr) + \sum_{1 \le i < j \le 4} \frac{q_i q_j}{|r_i - r_j|},
$$
defined as a self-adjoint operator via its closed quadratic form on $H^1(\mathbb{R}^9)$, and let $E(t, s) := \inf \sigma(H(t, s))$ be its spectral bottom. Set
$$
T(t, s) := -\frac{1}{4} - \frac{1}{2(t + s)},
$$
the lower neutral two-atom dissociation energy $(12)+(34)$. As established in Section 3 of the problem note (Zhang and Cui, 2026), strict binding below the essential spectrum is equivalent to $E(t, s) < T(t, s)$. Lemma 5.0 below (Revision 3) gives a self-contained proof of this equivalence. It does not use an equality between $T(t, s)$ and the bottom of the essential spectrum, which fails when a three-body ion threshold lies below $T(t, s)$.

**PC-91210 Question.** Does the single-mass monotonicity implication
$$
E(t, s_2) < T(t, s_2) \quad \Longrightarrow \quad E(t, s_1) < T(t, s_1) \tag{1.1}
$$
hold for all $1 \le t \le s_1 < s_2 < \infty$?

### Summary of Results

Prior work (Zhang and Cui, 2026) established: (i) the One-Cut Theorem at fixed $b = t + s$; (ii) an asymptotic edge law $t_*(\mu) = t_c + D \mu^{3/2} + o(\mu^{3/2})$ as $\mu = (t+s)^{-1} \to 0$ (without explicit $\mu_0$ or derivative control); and (iii) a finite certified binding region $t + s \le 14/5 = 2.80$ using a fully symmetric ($S_2 \times S_2 \times \mathbb{Z}_2$) trial function (which is fundamentally capped at $t + s \approx 2.855$ even with the exact $\mathrm{Ps}_2$ ground state).

Together with the cited prior results, the following four theorems (Theorem 1 a known result, and Theorem 3 an exact certificate for part of a published statement of Rebane (2009)) give (1.1) on both unbounded ends of the half-plane $\{1 \le t \le s < \infty\}$, certify binding on an antidiagonal triangle beyond the range accessible to the proposers' fully symmetric trial functions, and give a differential/transport criterion for the remaining intermediate window:

1. **Theorem 1 (Known Non-Binding Region, Gridnev and Greiner 2005):** For all $(t, s)$ with $1 \le t \le s$ whose inter-pair Jacobi reduced mass $\mu_R(t, s) = \frac{2(t+s)}{t+s+2ts}$ satisfies $432 \mu_R^2 - 104 \mu_R + 3 \ge 0$ and $\mu_R < 1/12$ (equivalently $\mu_R \le \frac{13 - \sqrt{88}}{108} \approx 0.0335108$; in particular whenever $2ts \ge 59(t+s)$, including **all $t \ge 59$ and all $s \ge t$**), we have the global form-domain lower bound $H(t, s) \ge T(t, s)$, hence $E(t, s) = T(t, s)$ (no bound state). This theorem is the previously known result of Gridnev and Greiner (2005), specialized to $\mu_x = \frac{1}{2}$; the non-binding region is not new. Our contribution is a variant proof that avoids Lieb-Simon monotonicity by using exact $P_0 W P_0 = 0$ oddness for equal heavy masses, an elementary bound $g(u) \le \frac{3}{4u^2}$, and kinetic-energy splitting.
2. **Theorem 2 (Certified Antidiagonal Binding Region):** Strict binding $E(t, s) < T(t, s)$ holds for **all $1 \le t \le s$ with $t + s \le 18/5 = 3.60$**, certified by two charge-conjugation-symmetric ($\mathbb{Z}_2$) correlated Gaussian witnesses via an exact convex quadratic $b$-interval criterion. This goes beyond the range ($\approx 2.855$) of the proposers' full-symmetry argument and certifies $t_{\mathrm{diag}} \ge 9/5 = 1.80$. Published numerical studies already report binding for the symmetric systems $(M^+, m^+, M^-, m^-)$ up to about $M/m = 2.2$ (Bressanini, Mella and Morosi (1997), Phys. Rev. A 55, 200; Armour, Richard and Varga, [arXiv:physics/0411204](https://arxiv.org/abs/physics/0411204), Eq. (95)). By the one-cut argument of Zhang and Cui (2026), this corresponds to $t + s$ up to about $4.4$, so the new content of Theorem 2 is an exact certificate for the part $t + s \le \frac{18}{5}$, rather than a newly found binding region.
3. **Theorem 3 (Exact Infinite-Strip Certificate for Part of Rebane's Stability Result):** Strict binding $E(t, s) < T(t, s)$ holds for all $1 \le t \le 6/5 = 1.20$ and all $s \in [t, \infty)$. This is not a new binding region. T. K. Rebane (Phys. At. Nucl. 72, 55 (2009), [doi:10.1134/S1063778809010074](https://doi.org/10.1134/S1063778809010074)) states in the abstract that a stable $m_1^+ m_2^+ m_3^-$ system stays stable when a negative particle of mass $m_4 \le m_3$ is added. In our notation the ion is $(1^+, 3^+, 2^-)$ with masses $(1, 1/t, 1)$ and the added particle is $4^-$ with mass $1/s \le 1$, so Rebane's statement already covers the strip and every larger $t$ at which this ion is bound. Theorem 3 is an exact certificate for part of this published statement, not a new binding region. The certificate combines: (a) a certified 3-body trimer witness at $t_0 = 6/5$ ($E_3(6/5) < -63/250 < -1/4$ and second moment $M_2 < 92$), which also certifies that the ion is bound for $1 \le t \le 6/5$; (b) an exact elementary product-state monopole-tail bound proving binding for all $s \in [32, \infty)$ at $t_0 = 6/5$; (c) a 7-witness overlapping 1D chain of 4-body rational Gaussian witnesses covering $s \in [12/5, 32]$ at $t_0 = 6/5$; and (d) the One-Cut Theorem at fixed $t + s$ together with Theorem 2. We could not obtain the full text of Rebane's paper, so we have not checked his argument and report no gap in it.
4. **Theorem 4 (Exact Feynman-Hellmann Kinetic Criterion, Global Transport Lemma, and Reduction):** Whenever $E(t, s) < T(t, s)$, Lemma 5.0 shows that $E(t, s)$ lies below every ion-plus-particle threshold and is an isolated eigenvalue, and the one-sided derivatives of $\Delta(t, s) = E(t, s) - T(t, s)$ in $s$ are governed by $\frac{1}{2}(\langle p_4^2 \rangle - (t+s)^{-2})$. Any trial state at $(t, s_2)$ with $\langle H(t, s_2) \rangle < T(t, s_2)$ and $\langle p_4^2 \rangle \ge \frac{1}{(t+s_1)(t+s_2)}$ transports strict binding directly to $(t, s_1)$. Together, Theorems 1-3 give (1.1), using the cited One-Cut Theorem and threshold reduction, on $\{1 \le t \le 6/5,\, s \ge t\} \cup \{t + s \le 18/5\} \cup \{2ts \ge 59(t+s)\}$, reducing the open problem to the residual window $6/5 < t < 59$ with $t + s > 18/5$ and $2ts < 59(t+s)$.

All numerical and algebraic inequalities in Theorems 1-4 are verified in pure Python standard library (`int`, `Fraction`, exact integer square roots, zero floats) by `verify_certificate.py`.

---

## 2. Theorem 1: Known Non-Binding Lower Bound (Gridnev and Greiner, 2005)

### Statement

**Theorem 1.** Let $1 \le t \le s < \infty$ and define the inter-pair Jacobi reduced mass
$$
\mu_R(t, s) := \frac{2(t + s)}{t + s + 2ts}.
$$
If $0 < \mu_R(t, s) < \frac{1}{12}$ and
$$
432\,\mu_R(t, s)^2 - 104\,\mu_R(t, s) + 3 \ge 0
$$
(equivalently, $\mu_R(t, s) \le \frac{13 - \sqrt{88}}{108} \approx 0.03351082$), then for every $\Psi \in H^1(\mathbb{R}^9)$,
$$
\langle \Psi, H(t, s) \Psi \rangle \ge T(t, s)\, \|\Psi\|^2,
$$
so $E(t, s) = T(t, s)$ and $H(t, s)$ has no bound state below $T(t, s)$. In particular, since $\mu_R(t, s) \le \frac{1}{30}$ is equivalent to $2ts \ge 59(t + s)$ and satisfies $432(1/30)^2 - 104(1/30) + 3 = 1/75 > 0$, non-binding holds for all $(t, s)$ with $2ts \ge 59(t + s)$, and hence for **all $t \ge 59$ and all $s \ge t$**.

**Attribution.** Theorem 1 is a known result. Gridnev and Greiner (2005, [arXiv:math-ph/0502029](https://arxiv.org/abs/math-ph/0502029)) proved, for four unit charges with general finite masses, that there is no bound state below the dissociation thresholds whenever $\mu_R \le \frac{(13 - 2\sqrt{22})\mu_x}{54}$ (arXiv v1, p. 5, the criterion following Eq. (15)). Here $\mu_x = \frac{1}{2}$, and $2\sqrt{22} = \sqrt{88}$, so this is exactly $\mu_R \le \frac{13 - \sqrt{88}}{108}$. The contribution here is a variant proof that avoids Lieb-Simon, specialized to $m_1 = m_2 = 1$; the non-binding region itself, including the subregion $2ts \ge 59(t+s)$, is not a new result.

### Proof

This argument follows the screening projection approach of Gridnev and Greiner (2005). They obtain their bound for the excited component using Lieb-Simon monotonicity (their Eq. (8)); Step 3 below instead splits the kinetic energy. The variant also keeps both the positive and negative parts of $W$, using the inversion symmetry of $\phi_0$.

With particle masses $m_1 = m_2 = 1$, $m_3 = 1/t$, $m_4 = 1/s$, introduce the neutral-pair Jacobi coordinates
$$
x = r_2 - r_1, \qquad y = r_4 - r_3, \qquad R = \frac{m_3 r_3 + m_4 r_4}{m_3 + m_4} - \frac{r_1 + r_2}{2}.
$$
The reduced masses are $\mu_x = \frac{1}{2}$, $\mu_y = \frac{1}{t+s}$, and
$$
\mu_R^{-1} = \frac{1}{m_1 + m_2} + \frac{1}{m_3 + m_4} = \frac{1}{2} + \frac{ts}{t + s} = \frac{t + s + 2ts}{2(t + s)},
$$
giving $\mu_R = \frac{2(t+s)}{t+s+2ts}$. Letting $b := \frac{m_4}{m_3 + m_4} = \frac{t}{t+s} \in (0, \frac{1}{2}]$, the inter-pair vectors are
$$
u_3 := R - b y = r_3 - \frac{r_1 + r_2}{2}, \qquad u_4 := R + (1 - b) y = r_4 - \frac{r_1 + r_2}{2}.
$$
In these coordinates the internal Hamiltonian splits cleanly as
$$
H(t, s) - T(t, s) = \Bigl(h_{12} + \frac{1}{4}\Bigr) + \Bigl(h_{34} + \frac{\mu_y}{2}\Bigr) + \frac{p_R^2}{2\mu_R} + W(x, y, R),
$$
where $h_{12} = p_x^2 - |x|^{-1}$ (ground state $\phi_0(x) = (8\pi)^{-1/2} e^{-|x|/2}$ with eigenvalue $-1/4$ and first excited eigenvalue $-1/16$), $h_{34} = \frac{1}{2\mu_y} p_y^2 - |y|^{-1} \ge -\frac{\mu_y}{2}$, and
$$
W(x, y, R) = w(x, u_3) - w(x, u_4), \qquad w(x, u) := \frac{1}{|u + x/2|} - \frac{1}{|u - x/2|}.
$$

**Step 1 (Exact ground-state cancellation $P_0 W P_0 = 0$).**
Let $P_0 f(x, y, R) := \phi_0(x) \int_{\mathbb{R}^3} \phi_0(x') f(x', y, R)\, dx'$, and decompose any $\Psi \in H^1(\mathbb{R}^9)$ as $\Psi = \eta + \xi$ with $\eta = P_0 \Psi$ and $\xi = (1 - P_0)\Psi$. Since $\phi_0(|x|)$ is even in $x$ while $w(-x, u) = -w(x, u)$ is odd in $x$, we have $W(-x, y, R) = -W(x, y, R)$. Consequently:
$$
\langle \eta, W \eta \rangle = 0, \qquad \langle \eta, W_+ \eta \rangle = \langle \eta, W_- \eta \rangle =: \alpha^2,
$$
where $W = W_+ - W_-$ with $W_\pm := \frac{1}{2}(|W| \pm W) \ge 0$. Note also that $P_0$ commutes with $h_{34}$ and $p_R^2$, and $h_{12} + \frac{1}{4} = 0$ on $\operatorname{ran}(P_0)$ while $h_{12} + \frac{1}{4} \ge \frac{3}{16}$ on $\operatorname{ran}(1 - P_0)$. Dropping the nonnegative terms $\langle \eta, (h_{34} + \mu_y/2)\eta \rangle \ge 0$ and $\langle \xi, (h_{34} + \mu_y/2)\xi \rangle \ge 0$, we obtain
$$
\langle \Psi, (H - T)\Psi \rangle \ge \left\langle \eta, \frac{p_R^2}{2\mu_R} \eta \right\rangle + 2\operatorname{Re}\langle \eta, (W_+ - W_-)\xi \rangle + \frac{3}{16}\|\xi\|^2 + \left\langle \xi, \Bigl(\frac{p_R^2}{2\mu_R} + W_+ - W_-\Bigr)\xi \right\rangle.
$$
If $\|\xi\| = 0$, the right-hand side is $\langle \eta, \frac{p_R^2}{2\mu_R}\eta \rangle \ge 0$ immediately. Otherwise, by scaling we may assume $\|\xi\| = 1$.

**Step 2 (Elementary bound on $\alpha^2 = \langle \eta, W_- \eta \rangle$).**
Since $|W| = |w(x, u_3) - w(x, u_4)| \le |w(x, u_3)| + |w(x, u_4)|$,
$$
\alpha^2 = \frac{1}{2}\langle \eta, |W| \eta \rangle \le \langle \eta, (g(u_3) + g(u_4)) \eta \rangle, \qquad g(u) := \frac{1}{2} \int_{\mathbb{R}^3} |\phi_0(x)|^2 |w(x, u)|\, dx.
$$
Changing variables to $v = x/2$ ($|\phi_0(2v)|^2\, dx = \pi^{-1} e^{-2|v|}\, dv$) and integrating in spherical coordinates $r = |v|$, $\tau = \cos\theta$:
$$
g(u) = 2 \int_0^\infty r^2 e^{-2r} \int_0^1 \left(\frac{1}{\sqrt{u^2 + r^2 - 2ur\tau}} - \frac{1}{\sqrt{u^2 + r^2 + 2ur\tau}}\right) d\tau\, dr.
$$
The inner integral evaluates in closed form:
$$
\int_0^1 \left(\frac{1}{\sqrt{u^2 + r^2 - 2ur\tau}} - \frac{1}{\sqrt{u^2 + r^2 + 2ur\tau}}\right) d\tau = \frac{2\bigl(\sqrt{u^2 + r^2} - \max(u, r)\bigr)}{ur}.
$$
Now for every $u > 0$ and $r > 0$, we claim
$$
\sqrt{u^2 + r^2} - \max(u, r) \le \frac{r^2}{2u}.
$$
Indeed, if $r \le u$ then $\sqrt{u^2+r^2} - u = \frac{r^2}{\sqrt{u^2+r^2} + u} \le \frac{r^2}{2u}$; if $r > u$ then $\sqrt{u^2+r^2} - r = \frac{u^2}{\sqrt{u^2+r^2} + r} \le \frac{u^2}{2r} < \frac{r^2}{2u}$. Substituting this into $g(u)$ gives, for every $u > 0$,
$$
g(u) = \frac{4}{u} \int_0^\infty r e^{-2r}\bigl(\sqrt{u^2+r^2} - \max(u, r)\bigr)\, dr \le \frac{2}{u^2} \int_0^\infty r^3 e^{-2r}\, dr = \frac{2}{u^2} \cdot \frac{3!}{2^4} = \frac{3}{4 u^2}.
$$
Applying Hardy's inequality in $\mathbb{R}^3$ ($\int |f(R)|^2 |R - z|^{-2}\, dR \le 4 \int |\nabla_R f(R)|^2\, dR$ for fixed $y$ and shift $z = by$ or $z = -(1-b)y$) yields
$$
\alpha^2 \le \frac{3}{4} \langle \eta, (|u_3|^{-2} + |u_4|^{-2})\eta \rangle \le \frac{3}{4}(4 + 4)\langle \eta, p_R^2 \eta \rangle = 6\langle \eta, p_R^2 \eta \rangle,
$$
and therefore
$$
\left\langle \eta, \frac{p_R^2}{2\mu_R} \eta \right\rangle \ge \frac{\alpha^2}{12\mu_R}.
$$

**Step 3 (Elementary lower bound on the $\xi$ block without Lieb-Simon).**
Set $\beta_\pm := \sqrt{\langle \xi, W_\pm \xi \rangle}$. By Cauchy-Schwarz,
$$
2\operatorname{Re}\langle \eta, (W_+ - W_-)\xi \rangle \ge -2\alpha\beta_+ - 2\alpha\beta_-.
$$
Notice that $-W_- = \min(0, W) \ge V_{14} + V_{23} = -|u_4 + x/2|^{-1} - |u_3 - x/2|^{-1}$ pointwise. For any $A \ge 0$ and fixed $(x, y)$, splitting the $R$-kinetic energy into two halves gives
$$
\frac{p_R^2}{2\mu_R} - A W_- \ge \left(\frac{p_R^2}{4\mu_R} - \frac{A}{|R + (1-b)y + x/2|}\right) + \left(\frac{p_R^2}{4\mu_R} - \frac{A}{|R - by - x/2|}\right).
$$
Each term is a shifted hydrogen Hamiltonian with mass $2\mu_R$ and coupling $A$, whose ground-state energy is $-\frac{1}{2}(2\mu_R) A^2 = -A^2 \mu_R$. Summing both terms gives the exact operator inequality
$$
\frac{p_R^2}{2\mu_R} - A W_- \ge -2 A^2 \mu_R \qquad (\forall A \ge 0).
$$
Hence, for any $\lambda > 0$ (putting $A = \lambda + 1$),
$$
\left\langle \xi, \Bigl(\frac{p_R^2}{2\mu_R} - W_-\Bigr)\xi \right\rangle = \left\langle \xi, \Bigl(\frac{p_R^2}{2\mu_R} - (\lambda + 1)W_-\Bigr)\xi \right\rangle + \lambda\beta_-^2 \ge -2(\lambda + 1)^2 \mu_R + \lambda\beta_-^2.
$$

**Step 4 (Closing the quadratic form).**
Combining Steps 1-3 (with $\|\xi\| = 1$) and completing the squares in $\beta_+ \ge 0$ ($\beta_+^2 - 2\alpha\beta_+ \ge -\alpha^2$) and $\beta_- \ge 0$ ($\lambda\beta_-^2 - 2\alpha\beta_- \ge -\alpha^2/\lambda$):
$$
\langle \Psi, (H - T)\Psi \rangle \ge \alpha^2\left(\frac{1}{12\mu_R} - 1 - \frac{1}{\lambda}\right) + \left(\frac{3}{16} - 2(\lambda + 1)^2 \mu_R\right).
$$
For $0 < \mu_R < \frac{1}{12}$, choose $\lambda = \frac{12\mu_R}{1 - 12\mu_R} > 0$, so that $1 + \frac{1}{\lambda} = \frac{1}{12\mu_R}$ and $\lambda + 1 = \frac{1}{1 - 12\mu_R}$. The $\alpha^2$ coefficient vanishes identically, and the constant term is nonnegative if and only if
$$
\frac{2\mu_R}{(1 - 12\mu_R)^2} \le \frac{3}{16} \iff 432\mu_R^2 - 104\mu_R + 3 \ge 0.
$$
The smaller root of $432\mu^2 - 104\mu + 3 = 0$ is $\mu_* = \frac{13 - \sqrt{88}}{108} \approx 0.03351082 < \frac{1}{12}$. For $\mu_R = \frac{1}{30} < \mu_*$, the condition $\frac{2(t+s)}{t+s+2ts} \le \frac{1}{30}$ simplifies to $2ts \ge 59(t+s)$. Since $s \ge t \ge 59$ implies $2ts \ge 2 \cdot 59 \cdot s \ge 59(t + s)$, non-binding holds for all $t \ge 59$ and all $s \ge t$. $\square$

---

## 3. Theorem 2: Certified Antidiagonal Binding Region $t + s \le 18/5$

### Statement

**Theorem 2.** For every $(t, s)$ satisfying $1 \le t \le s$ and $t + s \le \frac{18}{5} = 3.60$, we have strict binding $E(t, s) < T(t, s)$. In particular, the diagonal critical inverse mass satisfies $t_{\mathrm{diag}} \ge \frac{9}{5} = 1.80$.

Published numerical studies already report binding for the symmetric systems $(M^+, m^+, M^-, m^-)$ up to about $M/m = 2.2$ (Bressanini, Mella and Morosi (1997), Phys. Rev. A 55, 200; Armour, Richard and Varga, [arXiv:physics/0411204](https://arxiv.org/abs/physics/0411204), Eq. (95)). By the one-cut argument of Zhang and Cui (2026), this corresponds to $t + s$ up to about $4.4$, so the new content of Theorem 2 is an exact certificate for the part $t + s \le \frac{18}{5}$, rather than a newly found binding region.

**Correspondence with the earlier numerical results.** Set the heavy masses to $M = m_1 = m_2 = 1$ and give particles 3 and 4 the same mass $m$. Then $t = s = M/m$. For $M/m$ from 1 to about 2.2, the diagonal values are $b = t + s = 2M/m$, from 2 to about 4.4. For fixed $b$, $f_b(\tau) = E(\tau, b - \tau)$ on $[1, b-1]$ is concave, as an infimum of affine functions, and is symmetric about $b/2$. Hence it is nondecreasing on $[1, b/2]$, while $T$ depends only on $b$. Thus reported binding at $(b/2, b/2)$ carries to every $1 \le t \le s$ with $t + s = b$. Since $\frac{18}{5} = 3.60 < 4.4$, the whole region of Theorem 2 lies within the range indicated by those numerical studies; its diagonal bound $t_{\mathrm{diag}} \ge 1.80$ is likewise below the reported value of about 2.2. Armour, Richard and Varga describe these Monte Carlo results as accurate but not rigorous, and Bressanini, Mella and Morosi themselves place the transition near 2.1 to 2.2, so the endpoint 4.4 is only approximate. None of the proofs below uses these numerical values.

### Proof

Use the internal coordinates $X = r_1 - r_3$, $Y = r_2 - r_4$, $Z = \frac{1}{2}(r_1 + r_3 - r_2 - r_4)$ (Zhang and Cui, 2026, Section 25). By the chain rule,
$$
p_1 = p_X + \tfrac{1}{2} p_Z, \quad p_2 = p_Y - \tfrac{1}{2} p_Z, \quad p_3 = -p_X + \tfrac{1}{2} p_Z, \quad p_4 = -p_Y - \tfrac{1}{2} p_Z,
$$
so the internal kinetic operator is $K(t, s) = \frac{1}{2} p^T D(t, s) p$ with $D(t, s) = D_H + t D_t + s D_s$, where
$$
4 D_H = \begin{pmatrix} 4 & 0 & 2 \\ 0 & 4 & -2 \\ 2 & -2 & 2 \end{pmatrix}, \quad
4 D_t = \begin{pmatrix} 4 & 0 & -2 \\ 0 & 0 & 0 \\ -2 & 0 & 1 \end{pmatrix}, \quad
4 D_s = \begin{pmatrix} 0 & 0 & 0 \\ 0 & 4 & 2 \\ 0 & 2 & 1 \end{pmatrix}, \quad
D_L := D_t + D_s.
$$
Charge conjugation $C: (1, 3) \leftrightarrow (2, 4)$ acts on $R = (X, Y, Z)$ by $P_C = \begin{pmatrix} 0 & 1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & -1 \end{pmatrix}$, leaving $D_H$ and the Coulomb potential $V$ invariant while interchanging $D_t \leftrightarrow D_s$.

**Lemma 2.1 (Quadratic $b$-Interval Criterion).** Let $\psi \in H^1(\mathbb{R}^9)$ be any nonzero $C$-invariant trial function ($\psi(P_C R) = \psi(R)$) with unnormalized expectations $N = \langle \psi, \psi \rangle > 0$, $K_H = \langle \psi, \frac{1}{2} p^T D_H p \,\psi \rangle > 0$, $K_L = \langle \psi, \frac{1}{2} p^T D_L p \,\psi \rangle > 0$, and $U = \langle \psi, V \psi \rangle < 0$. Define the strictly convex quadratic polynomial
$$
Q_{\psi}(b) := N K_L\, b^2 + 2\bigl(N(K_H + K_L) - U^2\bigr) b + 4 N K_H.
$$
If $Q_{\psi}(b_-) < 0$ and $Q_{\psi}(b_+) < 0$ for $2 \le b_- < b_+$, then $E(t, s) < T(t, s)$ for every $1 \le t \le s$ with $b = t + s \in [b_-, b_+]$.

*Proof of Lemma 2.1.* By $C$-invariance, $\langle \psi, \frac{1}{2} p^T D_t p\,\psi \rangle = \langle \psi, \frac{1}{2} p^T D_s p\,\psi \rangle = \frac{1}{2} K_L$, so at any $(t, s)$ with $t + s = b$, $\langle \psi, K(t, s)\psi \rangle = K_H + \frac{b}{2} K_L$. Optimizing over global dilations $\psi_\lambda(R) = \lambda^{9/2} \psi(\lambda R)$ gives
$$
E(t, s) \le \inf_{\lambda > 0} \frac{\lambda^2(K_H + \frac{b}{2}K_L) + \lambda U}{N} = -\frac{U^2}{4 N (K_H + \frac{b}{2} K_L)}.
$$
Comparing against $T(t, s) = -\frac{b + 2}{4b}$ and multiplying by $8 N^2 b (K_H + \frac{b}{2} K_L) > 0$, the strict inequality $E(t, s) < T(t, s)$ follows from
$$
2 b U^2 > (b + 2) N (2 K_H + b K_L) \iff Q_{\psi}(b) < 0.
$$
Since $N K_L > 0$, $Q_{\psi}$ is strictly convex in $b$, so $Q_{\psi}(b_-) < 0$ and $Q_{\psi}(b_+) < 0$ imply $Q_{\psi}(b) < 0$ for all $b \in [b_-, b_+]$. $\square$

**Exact Rational Verification.** In `verify_certificate.py`, we exhibit two $C$-symmetrized correlated Gaussian trial states $D_1$ and $D_2$, each a linear combination of $24$ rational SPD $3 \times 3$ Gaussian seeds $\psi(R) = \sum_{i=1}^{24} c_i (e^{-\frac{1}{2} R^T A_i R} + e^{-\frac{1}{2} R^T (P_C A_i P_C) R})$ with exact integer entries scaled by $10^{-6}$:
- Witness $D_1$ certifies $Q_{D_1}(2) < 0$ and $Q_{D_1}(3) < 0$, hence strict binding for all $b = t + s \in [2, 3]$.
- Witness $D_2$ certifies $Q_{D_2}(3) < 0$ and $Q_{D_2}(18/5) < 0$, hence strict binding for all $b = t + s \in [3, 18/5]$.

Every seed matrix is verified strictly positive definite by exact integer Sylvester leading principal minors, and all matrix elements are evaluated in outward-rounded $2^{-128}$ integer interval arithmetic (with $\pi$ certified from Machin's formula). Their union covers $[2, 18/5]$, completing the proof of Theorem 2. $\square$

---

## 4. Theorem 3: Exact Infinite-Strip Certificate ($1 \le t \le 6/5$, All $s \ge t$) for Part of Rebane's Stability Result

### Statement

**Theorem 3.** For every $t \in [1, \frac{6}{5}]$ and every $s \in [t, \infty)$, we have strict binding $E(t, s) < T(t, s)$. Consequently, within this model and using the One-Cut Theorem, the PC-91210 monotonicity implication (1.1) holds for all $1 \le t \le \frac{6}{5}$ and all $t \le s_1 < s_2 < \infty$.

**Remark 4.0 (Relation to Rebane 2009; Revision 3).** T. K. Rebane, *Stability of Coulomb systems*, Phys. At. Nucl. 72, 55-58 (2009), doi:10.1134/S1063778809010074, states in its abstract that, from the stability of an $m_1^+ m_2^+ m_3^-$ three-particle system, it follows that the $m_1^+ m_2^+ m_3^- m_4^-$ four-particle system with an additional particle of mass $m_4 \le m_3$ is stable. In our notation take the ion $(1^+, 3^+, 2^-)$, with masses $m_1 = 1$, $m_3 = 1/t$ and $m_2 = 1$, and the added particle $4^-$ with mass $1/s$. The mass condition reads $1/s \le 1$ and holds for every $s \ge t \ge 1$. The ion is bound exactly when $E_{123}(t) < -\frac{1}{4}$, its lowest two-body threshold for $t \ge 1$. Since $H_3(t)$ is affine and nondecreasing in $t$ in the form sense, $E_{123}(t)$ is nondecreasing in $t$, so the set of $t \ge 1$ where the ion is bound is an interval $[1, t_{\mathrm{ion}})$. Our certified trimer bound $E_{123}(6/5) < -\frac{63}{250}$ gives $t_{\mathrm{ion}} > \frac{6}{5}$. Rebane's published statement therefore already covers the strip $1 \le t \le \frac{6}{5}$, $s \ge t$, and every larger $t < t_{\mathrm{ion}}$. (We read "stable against dissociation" in the abstract as $E(t, s)$ lying below every dissociation threshold, which includes $T(t, s)$.) Theorem 3 is an exact certificate for part of this published statement, not a new binding region. What it adds is an independent proof on the strip that does not rely on Rebane's argument: exact rational witnesses checked in integer interval arithmetic by `verify_certificate.py`. We opened the abstract (OSTI record 21406049 and the Crossref metadata of the DOI) but could not obtain the full text, so we have not checked Rebane's argument and report no gap in it. We do not certify $t_{\mathrm{ion}}$ beyond $\frac{6}{5}$.

### Proof

Fix $t_0 = \frac{6}{5}$. We first prove strict binding along the entire vertical ray $\{(t_0, s) : s \ge \frac{12}{5}\}$ in two overlapping pieces, and then propagate to the full 2D strip via the One-Cut Theorem.

#### Step 1: Exact Product-State Monopole-Tail Bound for All $s \ge 32$

Consider the three-body trimer $(1^+, 2^-, 3^+)$ with inverse masses $(1, 1, t_0)$ in relative coordinates $u = r_1 - r_2$, $v = r_3 - r_2$. Its internal Hamiltonian is
$$
H_3(t_0) = \frac{1}{2} p^T D_3(t_0) p - \frac{1}{|u|} - \frac{1}{|v|} + \frac{1}{|u - v|}, \qquad D_3(t_0) = \begin{pmatrix} 2 & 1 \\ 1 & 1 + t_0 \end{pmatrix}.
$$
Let $R := r_4 - R_{\mathrm{CM}}(1, 2, 3)$ be the Jacobi vector from the center of mass of $(1, 2, 3)$ to particle $4^-$, and let $c_k := r_k - R_{\mathrm{CM}}(1, 2, 3)$ ($k = 1, 2, 3$). Since $m_1 = m_2 = 1$ and $m_3 = 1/t_0$, the total mass of $(1, 2, 3)$ is $M_{123} = \frac{2t_0 + 1}{t_0}$, so the reduced mass $\mu_{4, 123}$ of particle $4$ relative to $(1, 2, 3)$ satisfies
$$
\mu_{4, 123}^{-1} = s + \frac{t_0}{2 t_0 + 1} < s + t_0,
$$
and $c_1 = \frac{(t_0 + 1)u - v}{2 t_0 + 1}$, $c_2 = -\frac{t_0 u + v}{2 t_0 + 1}$, $c_3 = \frac{-t_0 u + 2 t_0 v}{2 t_0 + 1}$. In $(u, v, R)$ coordinates the four-body Hamiltonian separates cleanly as
$$
H(t_0, s) = H_3(t_0) + \frac{1}{2\mu_{4, 123}} p_R^2 + W_{4, 123}(u, v, R), \qquad W_{4, 123} = -\frac{1}{|R - c_1|} + \frac{1}{|R - c_2|} - \frac{1}{|R - c_3|}.
$$

**Lemma 3.1 (Elementary Monopole-Tail Bound).** Let $\phi_3 \in H^1(\mathbb{R}^6)$ be any normalized trial state for $H_3(t_0)$ with energy $e_3 := \langle \phi_3, H_3(t_0) \phi_3 \rangle < -\frac{1}{4}$ and second moment $M_2 := \langle \phi_3, (|c_1|^2 + |c_3|^2)\phi_3 \rangle < \infty$. Then for every $s \ge t_0$,
$$
E(t_0, s) - T(t_0, s) \le \Bigl(e_3 + \frac{1}{4}\Bigr) - \frac{t_0^2}{(2t_0 + 1)(s + t_0)\bigl(s + \frac{t_0}{2t_0 + 1}\bigr)} + \frac{2 M_2}{3\bigl(s + \frac{t_0}{2t_0 + 1}\bigr)^3}.
$$

*Proof of Lemma 3.1.* Test $H(t_0, s)$ on the normalized product state $\Psi(u, v, R) = \phi_3(u, v)\,\chi_\alpha(R)$ where $\chi_\alpha(R) = (\alpha^3/\pi)^{1/2} e^{-\alpha |R|}$ with $\alpha > 0$. By Newton's shell theorem, for any vector $c \in \mathbb{R}^3$,
$$
\int_{\mathbb{R}^3} \frac{\alpha^3}{\pi} e^{-2\alpha |R|} \frac{1}{|R - c|}\, dR = \frac{h(\alpha |c|)}{|c|}, \qquad h(x) := 1 - (1 + x)e^{-2x}.
$$
We claim that for all $x \ge 0$,
$$
x - \frac{2}{3} x^3 \le h(x) \le x.
$$
Indeed, $h(0) = 0$ and $h'(x) = (1 + 2x)e^{-2x} \le 1$ (since $e^{2x} \ge 1 + 2x$), giving $h(x) \le x$. Moreover, $h''(x) = -4x e^{-2x} \ge -4x$ for all $x \ge 0$; integrating twice from $0$ yields $h'(x) \ge 1 - 2x^2$ and $h(x) \ge x - \frac{2}{3} x^3$. Applying the lower bound to $-|R - c_1|^{-1}$ and $-|R - c_3|^{-1}$ and the upper bound to $+|R - c_2|^{-1}$ gives
$$
\langle \chi_\alpha, W_{4, 123} \chi_\alpha \rangle_R \le -\alpha + \frac{2}{3}\alpha^3\bigl(|c_1|^2 + |c_3|^2\bigr).
$$
Taking the expectation over $\phi_3$ and adding $\langle \chi_\alpha, \frac{1}{2\mu_{4, 123}} p_R^2 \chi_\alpha \rangle = \frac{\alpha^2}{2\mu_{4, 123}}$ yields
$$
E(t_0, s) \le e_3 + \frac{\alpha^2}{2\mu_{4, 123}} - \alpha + \frac{2}{3} M_2 \alpha^3.
$$
Setting $\alpha = \mu_{4, 123} = \bigl(s + \frac{t_0}{2t_0 + 1}\bigr)^{-1}$ and subtracting $T(t_0, s) = -\frac{1}{4} - \frac{1}{2(s + t_0)}$ gives the claimed inequality, since
$$
-\frac{1}{2\bigl(s + \frac{t_0}{2t_0+1}\bigr)} + \frac{1}{2(s + t_0)} = -\frac{t_0^2}{(2t_0 + 1)(s + t_0)\bigl(s + \frac{t_0}{2t_0 + 1}\bigr)}. \qquad \square
$$

In `verify_certificate.py`, our 16-Gaussian rational trimer witness $T_{120}$ at $t_0 = \frac{6}{5}$ is certified in exact integer interval arithmetic to satisfy
$$
e_3 < -\frac{63}{250} = -0.252 < -\frac{1}{4}, \qquad M_2 < 92.
$$
Dropping the strictly negative $O(s^{-2})$ term in Lemma 3.1, the right-hand side is strictly negative whenever $\frac{2 M_2}{3(s + 6/17)^3} < -(e_3 + \frac{1}{4})$. Since $s \mapsto (s + \frac{6}{17})^{-3}$ is strictly decreasing on $[32, \infty)$ and
$$
\frac{2 \cdot 92}{3\bigl(32 + \frac{6}{17}\bigr)^3} < \frac{1}{500} = -\Bigl(-\frac{63}{250} + \frac{1}{4}\Bigr)
$$
(verified in exact `Fraction` arithmetic), we obtain **$E(6/5, s) < T(6/5, s)$ for all $s \in [32, \infty)$**.

#### Step 2: Overlapping 1D Vertical Chain for $s \in [12/5, 32]$ at $t_0 = 6/5$

For any nonzero (not necessarily symmetric) four-body trial state $\psi \in H^1(\mathbb{R}^9)$ at fixed $t_0$, write $N = \langle \psi, \psi \rangle > 0$, $K_f = \langle \psi, \frac{1}{2} p^T (D_H + t_0 D_t) p\,\psi \rangle > 0$, $K_s = \langle \psi, \frac{1}{2} p^T D_s p\,\psi \rangle > 0$, and $U = \langle \psi, V \psi \rangle < 0$. Optimizing over global dilations gives $E(t_0, s) \le -\frac{U^2}{4 N (K_f + s K_s)} < -\frac{t_0 + s + 2}{4(t_0 + s)} = T(t_0, s)$ if and only if
$$
R_{\psi}(s) := N K_s\, s^2 + \bigl(N K_f + (t_0 + 2) N K_s - U^2\bigr) s + \bigl((t_0 + 2) N K_f - t_0 U^2\bigr) < 0.
$$
Because $N K_s > 0$, $R_{\psi}$ is strictly convex in $s$, so $R_{\psi}(s_-) < 0$ and $R_{\psi}(s_+) < 0$ certify strict binding on the entire closed interval $[s_-, s_+]$.

In `verify_certificate.py`, seven 24-Gaussian rational witnesses $V_1, \dots, V_7$ certify strict binding at $t_0 = \frac{6}{5}$ on the contiguous overlapping intervals
$$
\Bigl[\frac{12}{5}, \frac{17}{5}\Bigr],\quad
\Bigl[\frac{17}{5}, \frac{51}{10}\Bigr],\quad
\Bigl[\frac{51}{10}, \frac{15}{2}\Bigr],\quad
\Bigl[\frac{15}{2}, 11\Bigr],\quad
[11, 16],\quad
[16, 25],\quad
[25, 32].
$$
Combined with Step 1, this proves **$E(6/5, s) < T(6/5, s)$ for all $s \in [12/5, \infty)$**.

#### Step 3: Propagation to the Full 2D Infinite Strip via the One-Cut Theorem

Take any $(t, s)$ with $1 \le t \le \frac{6}{5}$ and $t \le s < \infty$, and put $b := t + s$.
- **Case 1 ($b \le \frac{18}{5}$):** Strict binding $E(t, s) < T(t, s)$ holds directly by Theorem 2.
- **Case 2 ($b > \frac{18}{5}$):** Set $s' := b - \frac{6}{5} > \frac{18}{5} - \frac{6}{5} = \frac{12}{5} > \frac{6}{5}$. By Steps 1 and 2, $E(\frac{6}{5}, s') < T(\frac{6}{5}, s') = T(t, s)$. Now consider the function $f_b(\tau) := E(\tau, b - \tau)$ on $[1, b - 1]$. As the infimum of affine functions of $\tau$, $f_b$ is concave; by charge conjugation $(1,3) \leftrightarrow (2,4)$ and relabeling $3 \leftrightarrow 4$, $f_b(\tau) = f_b(b - \tau)$ is symmetric about $\tau = b/2$. Therefore $f_b$ is nondecreasing on $[1, b/2]$. Since $1 \le t \le \frac{6}{5} < \frac{9}{5} < \frac{b}{2}$, we conclude
$$
E(t, s) = f_b(t) \le f_b\Bigl(\frac{6}{5}\Bigr) = E\Bigl(\frac{6}{5}, s'\Bigr) < T\Bigl(\frac{6}{5}, s'\Bigr) = T(t, s).
$$
This completes the proof of Theorem 3. $\square$

---

## 5. Theorem 4: Feynman-Hellmann Kinetic Criterion, Global Transport Lemma, and Reduction

### Statement

**Theorem 4.**
1. *(Exact Feynman-Hellmann Criterion)* Let $(t, s)$ satisfy $1 \le t \le s$ and $E(t, s) < T(t, s)$, and let $\mathcal{G}(t, s)$ denote the (nonempty, compact) unit sphere of ground states of $H(t, s)$. Then the right and left derivatives of $\Delta(t, s) := E(t, s) - T(t, s)$ with respect to $s$ exist and satisfy
$$
\partial_s^+ \Delta(t, s) = \frac{1}{2}\left(\inf_{\psi \in \mathcal{G}(t, s)} \langle \psi, p_4^2 \psi \rangle - \frac{1}{(t + s)^2}\right), \qquad
\partial_s^- \Delta(t, s) = \frac{1}{2}\left(\sup_{\psi \in \mathcal{G}(t, s)} \langle \psi, p_4^2 \psi \rangle - \frac{1}{(t + s)^2}\right),
$$
where $p_4 = -i\nabla_z$ in the internal coordinates $x = r_1 - r_2$, $y = r_3 - (r_1+r_2)/2$, $z = r_4 - r_3$.
2. *(Global Transport Lemma)* Let $1 \le t \le s_1 < s_2 < \infty$. If there exists a normalized trial state $\psi \in H^1(\mathbb{R}^9)$ such that $\langle \psi, H(t, s_2)\psi \rangle < T(t, s_2)$ and
$$
\langle \psi, p_4^2 \psi \rangle \ge \frac{1}{(t + s_1)(t + s_2)},
$$
then $E(t, s_1) < T(t, s_1)$.
3. *(Reduction of PC-91210)* Combining Theorems 1, 2, and 3, the implication (1.1) holds unless $t \in (\frac{6}{5}, 59)$ and $(t, s_1), (t, s_2)$ lie in the residual region $\{t + s > \frac{18}{5},\, 2ts < 59(t+s)\}$ (in particular, $s_1 > \frac{18}{5} - t$, and for $t > \frac{59}{2}$ also $s_2 < \frac{59t}{2t - 59}$).

### Lemma 5.0 (Threshold Structure; Revision 3)

For a three-particle subsystem $I \subset \{1, 2, 3, 4\}$ let $H_I$ be its internal Hamiltonian, $E_I := \inf \sigma(H_I)$, and $\Sigma_I$ its lowest two-body-plus-particle threshold. For $1 \le t \le s$ the two-body energies are $-\frac{1}{4}$ for $(12)$, $-\frac{1}{2(1+s)}$ for $(14)$, $-\frac{1}{2(1+t)}$ for $(23)$, $-\frac{1}{2(t+s)}$ for $(34)$, and $0$ for the repulsive pairs $(13)$ and $(24)$, so
$$
\Sigma_{123} = \Sigma_{124} = -\frac{1}{4}, \qquad \Sigma_{134} = -\frac{1}{2(1+s)}, \qquad \Sigma_{234} = -\frac{1}{2(1+t)}.
$$

**Lemma 5.0.** Let $1 \le t \le s < \infty$.
1. *(HVZ)* $\inf \sigma_{\mathrm{ess}}(H(t, s)) = \Sigma(t, s) := \min\{T(t, s), E_{123}, E_{124}, E_{134}, E_{234}\}$.
2. *(Ion-plus-particle thresholds)* For each three-particle subsystem $I$: if $E_I < \Sigma_I$, then $E(t, s) < E_I$; if $E_I = \Sigma_I$, then $E_I > T(t, s)$.
3. Consequently $E(t, s) < T(t, s)$ holds if and only if $E(t, s) < \inf \sigma_{\mathrm{ess}}(H(t, s))$. In that case $E(t, s)$ lies below every ion-plus-particle threshold and is an isolated eigenvalue of finite multiplicity.

*Proof.* (1) By the HVZ theorem, $\inf \sigma_{\mathrm{ess}}(H(t, s))$ is the minimum, over all decompositions of $\{1, 2, 3, 4\}$ into at least two clusters, of the sum of the cluster ground-state energies. The $3+1$ decompositions give $E_{123}, E_{124}, E_{134}, E_{234}$. The $2+2$ decompositions give $T(t, s)$ for $(12)(34)$, $T'(t, s) := -\frac{1}{2(1+s)} - \frac{1}{2(1+t)}$ for $(14)(23)$, and $0$ for $(13)(24)$. The exact identity
$$
T'(t, s) - T(t, s) = \frac{(2 + t + s)(t - 1)(s - 1)}{4(t + s)(1 + t)(1 + s)} \ge 0
$$
shows $T' \ge T$. Each $2+1+1$ decomposition gives one two-body energy, and each of these is strictly above $T$: $-\frac{1}{4} - T = \frac{1}{2(t+s)}$, $-\frac{1}{2(t+s)} - T = \frac{1}{4}$, $-\frac{1}{2(1+s)} - T = \frac{s - 1}{4(1+s)} + \frac{1}{2(t+s)}$, $-\frac{1}{2(1+t)} - T = \frac{t - 1}{4(1+t)} + \frac{1}{2(t+s)}$, and $0 - T > 0$. The four-cluster decomposition gives $0$. This proves (1).

(2) Suppose first $E_I = \Sigma_I$. The identities just listed give $\Sigma_I > T(t, s)$ for each of the four values of $\Sigma_I$, so $E_I > T(t, s)$.

Now suppose $E_I < \Sigma_I$. By the HVZ theorem for $H_I$, $E_I$ is an eigenvalue of $H_I$. Let $\phi$ be a normalized eigenfunction. By O'Connor (1973), $\phi$ decays exponentially in the $L^2$ sense, so $M_I := \sum_{j \in I,\, q_j q_k = -1} \langle \phi, |c_j|^2 \phi \rangle < \infty$, where $k$ is the fourth particle and $c_j = r_j - R_{\mathrm{CM}}(I)$. Every subsystem $I$ has net charge $Q_I = \pm 1$ and the fourth particle has charge $q_k = -Q_I$: two of the three particles of $I$ attract particle $k$ and one repels it. In Jacobi coordinates (internal coordinates of $I$ and $R = r_k - R_{\mathrm{CM}}(I)$),
$$
H(t, s) = H_I + \frac{1}{2\mu_k} p_R^2 + W_I, \qquad W_I = \sum_{j \in I} \frac{q_j q_k}{|R - c_j|},
$$
with $\mu_k > 0$ the reduced mass of $k$ relative to $I$. Test on $\Psi = \phi \otimes \chi_\alpha$, $\chi_\alpha(R) = (\alpha^3/\pi)^{1/2} e^{-\alpha |R|}$. The shell-theorem bounds $x - \frac{2}{3}x^3 \le h(x) \le x$ of Lemma 3.1, applied to the two attractive terms (lower bound) and the repulsive term (upper bound), give $\langle \chi_\alpha, W_I \chi_\alpha \rangle_R \le -2\alpha + \alpha + \frac{2}{3}\alpha^3 \sum_{\mathrm{attr}} |c_j|^2$, hence
$$
E(t, s) \le E_I + g(\alpha), \qquad g(\alpha) := \frac{\alpha^2}{2\mu_k} - \alpha + \frac{2}{3} M_I \alpha^3.
$$
For $\alpha_* := \min\{\mu_k, \frac{1}{2(1 + M_I)}\}$ we have $\frac{\alpha_*}{2\mu_k} \le \frac{1}{2}$ and $\frac{2}{3} M_I \alpha_*^2 \le \frac{2}{3}\cdot\frac{M_I}{4(1+M_I)^2} \le \frac{1}{24}$, so $g(\alpha_*) \le -\frac{11}{24}\alpha_* < 0$ and $E(t, s) < E_I$. This proves (2).

(3) If $E(t, s) < T(t, s)$, then $E(t, s) < T'(t, s)$ and $E(t, s)$ is below every $2+1+1$ and four-cluster threshold by (1). By (2), each $E_I$ is either strictly above $E(t, s)$ (bound ion) or strictly above $T(t, s) > E(t, s)$ (unbound ion). Hence $E(t, s) < \Sigma(t, s) = \inf \sigma_{\mathrm{ess}}(H(t, s))$, and $E(t, s) = \inf \sigma(H(t, s))$ is an isolated eigenvalue of finite multiplicity. Conversely $\Sigma(t, s) \le T(t, s)$. $\square$

*Remark (the maintainer's example).* At $t = \frac{6}{5}$ the certified bound $E_{123} < -\frac{63}{250}$ lies below $T(\frac{6}{5}, s)$ for every $s \ge \frac{1244}{5}$, in particular for all $s \ge 249$. There $\inf \sigma_{\mathrm{ess}}(H(t, s)) \le E_{123} < T(t, s)$, so $T(t, s) \ne \inf\sigma_{\mathrm{ess}}$, and the Revision 2 proof of Theorem 4(1) was wrong at such points. Lemma 5.0(2) still gives $E(t, s) < E_{123}$ there, so $E(t, s)$ is an isolated eigenvalue. The checks for this lemma in `verify_certificate.py` are exact (Revision 3 section).

### Proof

1. In the internal coordinates $(x, y, z)$, particle $4$ appears only in $z = r_4 - r_3$, so $H(t, s) = H_0(t) + \frac{s}{2} p_z^2$ is affine in $s$ with form derivative $\partial_s H(t, s) = \frac{1}{2} p_z^2 = \frac{1}{2} p_4^2$. Since $E(t, s) < T(t, s)$, Lemma 5.0 gives $E(t, s) < \inf \sigma_{\mathrm{ess}}(H(t, s))$: $E(t, s)$ lies below every ion-plus-particle threshold as well as below $T(t, s)$, so it is an isolated eigenvalue of finite multiplicity. The same holds for all $s'$ near $s$, since $E(t, \cdot)$ is continuous and $E(t, s') < T(t, s')$ persists. (Revision 2 wrote here that $T(t, s)$ equals the bottom of the essential spectrum; that equality fails when an ion threshold lies below $T(t, s)$, and it is not used any more.) By standard concave perturbation theory (Rellich / Kato), the right and left derivatives of $s \mapsto E(t, s)$ are $\frac{1}{2}\inf_{\psi \in \mathcal{G}(t,s)} \langle \psi, p_4^2 \psi \rangle$ and $\frac{1}{2}\sup_{\psi \in \mathcal{G}(t,s)} \langle \psi, p_4^2 \psi \rangle$. Subtracting $\partial_s T(t, s) = \frac{1}{2(t+s)^2}$ gives (1).
2. Testing $H(t, s_1) = H(t, s_2) - \frac{s_2 - s_1}{2} p_4^2$ on $\psi$ gives
$$
E(t, s_1) \le \langle \psi, H(t, s_2)\psi \rangle - \frac{s_2 - s_1}{2}\langle \psi, p_4^2 \psi \rangle < T(t, s_2) - \frac{s_2 - s_1}{2(t + s_1)(t + s_2)} = T(t, s_1),
$$
using the identity $T(t, s_2) - T(t, s_1) = \frac{1}{2(t+s_1)} - \frac{1}{2(t+s_2)} = \frac{s_2 - s_1}{2(t+s_1)(t+s_2)}$.
3. Immediate from Theorems 1, 2, and 3: for $t \le \frac{6}{5}$ (or $t + s_1 \le \frac{18}{5}$), the conclusion $E(t, s_1) < T(t, s_1)$ holds directly; for $t \ge 59$ (or $2 t s_2 \ge 59(t + s_2)$), the hypothesis $E(t, s_2) < T(t, s_2)$ is vacuous. $\square$

---

## 6. What Remains Open

Using only the results proved or certified in this package (Theorems 1-3), the full PC-91210 conjecture (1.1) remains open in the intermediate window $t \in (\frac{6}{5}, 59)$ outside the certified binding triangle $t + s \le \frac{18}{5}$ and outside the non-binding hyperbola $2ts \ge 59(t+s)$, which is part of the known Gridnev-Greiner region.

Taking Rebane's (2009) published statement into account (Remark 4.0), binding holds for all $s \ge t$ whenever the ion $(1^+, 3^+, 2^-)$ is bound, that is for $1 \le t < t_{\mathrm{ion}}$, and then (1.1) holds trivially at that $t$. The open part then shrinks to $t_{\mathrm{ion}} \le t < 59$ with $t + s > \frac{18}{5}$ and outside the Gridnev-Greiner region, where the ion is not bound and binding, if any, must come from the four-body correlation. We certify $t_{\mathrm{ion}} > \frac{6}{5}$ only. (Physically, the transition window is $t_c < t < t_{\mathrm{diag}}$ with $t_c \approx 1.38$ and $t_{\mathrm{diag}} \approx 2.20$; these are numerical estimates, not certified values.) By Theorem 4(1), proving the global kinetic lower bound $\langle \psi, p_4^2 \psi \rangle \ge (t + s)^{-2}$ for every ground state $\psi \in \mathcal{G}(t, s)$ in this window would prove (1.1) in full.

---

## 7. References Added or Clarified in Revision 2

- D. K. Gridnev and C. Greiner, *Proof that the Hydrogen-antihydrogen Molecule is Unstable*, [arXiv:math-ph/0502029v1](https://arxiv.org/abs/math-ph/0502029) (2005), p. 5.
- D. Bressanini, M. Mella and G. Morosi, *Stability of four-unit-charge systems: A quantum Monte Carlo study*, Phys. Rev. A 55, 200 (1997), [doi:10.1103/PhysRevA.55.200](https://doi.org/10.1103/PhysRevA.55.200).
- E. A. G. Armour, J.-M. Richard and K. Varga, *Stability of few-charge systems in quantum mechanics*, Physics Reports 413 (2005) 1-90, [arXiv:physics/0411204](https://arxiv.org/abs/physics/0411204), Eq. (95) in the arXiv HTML version; the same relation is Eq. (6.27) in the arXiv PDF.

---

## 8. References Added in Revision 3

- T. K. Rebane, *Stability of Coulomb systems*, Phys. At. Nucl. 72, 55-58 (2009), [doi:10.1134/S1063778809010074](https://doi.org/10.1134/S1063778809010074). Abstract opened (OSTI record [21406049](https://www.osti.gov/biblio/21406049)); full text not obtained.
- A. J. O'Connor, *Exponential decay of bound state wave functions*, Commun. Math. Phys. 32, 319-340 (1973), [doi:10.1007/BF01645613](https://doi.org/10.1007/BF01645613).
- The HVZ theorem (Hunziker, van Winter, Zhislin) for the essential spectrum of $N$-body Schrodinger operators, as used in Lemma 5.0; see, e.g., M. Reed and B. Simon, *Methods of Modern Mathematical Physics IV: Analysis of Operators* (Academic Press, 1978).
