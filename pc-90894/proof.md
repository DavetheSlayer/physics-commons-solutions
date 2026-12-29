# Bareket's Conjecture for Planar Simply Connected Domains Above $\beta_c$ and Convex Domains in All Dimensions: Parallel-Coordinates Thresholds, the Second Variation of the Ball, Known Global Classes, and a Certified 3D Shell Crossing Bound

**Problem:** Physics Commons PC-90894 (OpenRSI-Foundation/physics-commons#7740; Krejčiřík 2026, Open Problem 3).  
**Status:** **Partial progress**, Revision 2 (2026-12-28). Earlier versions claimed "five unconditional theorems and an exact conditional reduction"; that description is withdrawn (see the Revision 2 note below and [REVISIONS.md](REVISIONS.md)). Verifier: 24 positive checks and 16 negative controls, exact rational/integer arithmetic only.

### Revision 2 note (2026-12-28)

This revision answers the maintainer review of 2026-12-26 on OpenRSI-Foundation/physics-commons#8592.
- **Theorem 1** is no longer called a local-maximality theorem. Local maximality of the ball for every negative Robin parameter in every dimension, in a stronger (Hausdorff-type) neighbourhood sense, is due to Ferone, Nitsch and Trombetti [9, Theorem 1.1 and Corollary 1.1]. Theorem 1 here computes only the second shape variation and its explicit uniform negativity; without a uniform remainder estimate it does not by itself give strict local maximality.
- **Theorem 3(1)**: the statement that the cube maximizes $lambda_1$ among boxes of given volume for $alpha < 0$ is Laugesen [10, Theorem 3.1(ii)]. Our addition is the comparison $lambda_1^{-eta}(Q_{mathrm{cube}}) < lambda_1^{-eta}(B_1)$.
- **Theorem 3(3)** is due to Pankrashkin and Popoff [11, Theorems 1 and 2 and Corollary 3]; we add nothing to it, and its smoothness hypothesis is corrected to $C^3$ as in [11].
- **Theorem 4**: the three-dimensional ball-to-shell transition value was already reported numerically (Freitas-Laugesen [12, Section 1]); only the certified bound $eta_c(3) < 3.9553$ and the elementary crossing functional are new.
- **Theorem 5** is replaced by Proposition 5. The "if and only if" statement is withdrawn: as the maintainer notes, if the conjecture holds, the ground state itself is such a trial function, so it is a restatement, not a reduction. The displayed deficit inequality of old Theorem 5(2), which was stated without proof, is also withdrawn.
- **Theorem 2(3)**: failure of the shell comparison is claimed only where $q_d(k) > 0$. Uniqueness of the root of $q_d$ (hence failure for every coupling above $eta_{mathrm{dist}}(d)$) is proved only for $d = 3$.

---

## 1. Setup, Scaling, and Elementary Riccati Enclosures for the Ball

Let $d \ge 2$, let $\Omega \subset \mathbb{R}^d$ be a bounded open connected set with Lipschitz boundary, and let $\alpha = -\beta < 0$ ($\beta > 0$). The lowest eigenvalue of the attractive Robin Laplacian $-\Delta_{-\beta}^\Omega$ on $L^2(\Omega)$ is given variationally by
$$\lambda_1^{-\beta}(\Omega) = \inf_{u \in H^1(\Omega) \setminus \{0\}} \frac{\int_\Omega |\nabla u|^2\,dx - \beta \int_{\partial\Omega} |u|^2\,d\mathcal{H}^{d-1}}{\int_\Omega |u|^2\,dx} < 0.$$
Under dilation $\ell \Omega$ ($\ell > 0$), we have the exact scaling identity
$$\lambda_1^{-\beta}(\ell\Omega) = \ell^{-2}\,\lambda_1^{-\ell\beta}(\Omega).$$
Hence, without loss of generality, we normalize every competitor $\Omega \subset \mathbb{R}^d$ to have the same Lebesgue measure as the open unit Euclidean ball $B_1 \subset \mathbb{R}^d$:
$$|\Omega| = |B_1| = \omega_d = \frac{\pi^{d/2}}{\Gamma(d/2 + 1)}, \qquad |\partial B_1| = d\omega_d.$$

Write $\lambda_1^{-\beta}(B_1) = -k^2$ with $k > 0$. The positive radial ground state of $B_1$ is $\phi(r) = g_\nu(kr)$ (normalized by $\phi(0) = 1$), where $\nu = \frac{d}{2} - 1 \ge 0$ and
$$g_\nu(x) := \Gamma(\nu + 1)\left(\frac{x}{2}\right)^{-\nu} I_\nu(x) = \sum_{m=0}^{\infty} \frac{(x^2/4)^m}{m!\,(\nu+1)_m},$$
with $(\nu+1)_m = \prod_{j=0}^{m-1}(\nu+1+j)$. Because $\phi'(r) = \frac{k^2 r}{d}\,g_{\nu+1}(kr)$ (equivalently $\frac{d}{dz}(z^{-\nu} I_\nu(z)) = z^{-\nu} I_{\nu+1}(z)$), the Robin boundary condition $\phi'(1) = \beta\phi(1)$ determines the strictly increasing bijection $k \mapsto \beta_{B,d}(k)$ from $(0, \infty)$ onto $(0, \infty)$:
$$\beta_{B,d}(k) = k\,\frac{I_{d/2}(k)}{I_{d/2 - 1}(k)} = \frac{k^2}{d}\,\frac{g_{d/2}(k)}{g_{d/2 - 1}(k)}.$$
In $d = 3$ ($\nu = 1/2$), this reduces to elementary hyperbolic functions:
$$g_{1/2}(k) = \frac{\sinh k}{k}, \qquad \beta_{B,3}(k) = k\coth k - 1.$$

### Lemma 1.1 (Riccati ODE and Universal Elementary Enclosures for $\beta_{B,d}(k)$)
For every $d \ge 2$ and every $k > 0$, $\beta(k) := \beta_{B,d}(k)$ satisfies the Riccati differential equation
$$k\beta'(k) = k^2 - (d - 2)\beta(k) - \beta(k)^2, \qquad \beta(k) = \frac{k^2}{d} - \frac{k^4}{d^2(d+2)} + O(k^6) \quad (k \to 0^+),$$
the exact continued-fraction recurrence $\beta_d(k) = \frac{k^2}{d + \beta_{d+2}(k)}$, and the universal elementary enclosures
$$\sqrt{k^2 + \frac{d^2}{4}} - \frac{d}{2} < \beta_{B,d}(k) < \sqrt{k^2 + \frac{(d-1)^2}{4}} - \frac{d-1}{2}, \qquad \beta_{B,d}(k) > \frac{k^2}{\frac{d-1}{2} + \sqrt{k^2 + \frac{(d+1)^2}{4}}}.$$
In particular, for every $d \ge 2$ and every $\beta > 0$, the ball eigenvalue $\lambda_1^{-\beta}(B_1) = -k^2$ satisfies
$$k^2 < \beta^2 + d\beta, \qquad \text{i.e.} \qquad \lambda_1^{-\beta}(B_1) > -(\beta^2 + d\beta).$$

**Proof.** Let $y(r) = \phi'(r)/\phi(r) = k I_{\nu+1}(kr)/I_\nu(kr)$. From $-(r^{d-1}\phi')' = -k^2 r^{d-1}\phi$ we obtain $y'(r) + \frac{d-1}{r} y(r) + y(r)^2 = k^2$. Since $y(r) = k R_\nu(kr)$ where $R_\nu(z) = I_{\nu+1}(z)/I_\nu(z)$ and $\beta(k) = k R_\nu(k)$, differentiating gives
$$k\beta'(k) = \beta(k) + k^2 R_\nu'(k) = \beta(k) + k^2 - (d-1)\beta(k) - \beta(k)^2 = k^2 - (d-2)\beta(k) - \beta(k)^2.$$
The Bessel recurrence $I_\nu(k) = \frac{2(\nu+1)}{k} I_{\nu+1}(k) + I_{\nu+2}(k) = \frac{d}{k} I_{\nu+1}(k) + I_{\nu+2}(k)$ divides through by $I_{\nu+1}(k)$ to give $k/\beta_d(k) = d/k + \beta_{d+2}(k)/k$, i.e. $\beta_d(k) = k^2/(d + \beta_{d+2}(k))$.

For the lower bound, set $L(k) := \sqrt{k^2 + d^2/4} - d/2$. Then $L^2 + d L = k^2$, so
$$\bigl(k^2 - (d-2)L - L^2\bigr) - k L'(k) = 2L - \frac{k^2}{\sqrt{k^2 + d^2/4}} = \frac{(k^2 + d^2/2) - d\sqrt{k^2+d^2/4}}{\sqrt{k^2+d^2/4}} > 0,$$
because $(k^2 + d^2/2)^2 - d^2(k^2 + d^2/4) = k^4 > 0$. As $k \to 0^+$, $L(k) = \frac{k^2}{d} - \frac{k^4}{d^3} + O(k^6) < \frac{k^2}{d} - \frac{k^4}{d^2(d+2)} + O(k^6) = \beta(k)$. Hence $L$ is a strict subsolution on $(0, \infty)$, so $\beta(k) > L(k)$ for all $k > 0$. Rearranging $\beta + d/2 > \sqrt{k^2 + d^2/4}$ yields $k^2 < \beta^2 + d\beta$.

For the upper bound, set $U_d(k) := \sqrt{k^2 + (d-1)^2/4} - (d-1)/2$. Then $U_d^2 + (d-1)U_d = k^2$, so
$$\bigl(k^2 - (d-2)U_d - U_d^2\bigr) - k U_d'(k) = U_d - \frac{k^2}{\sqrt{k^2 + (d-1)^2/4}} = \frac{\frac{(d-1)^2}{4} - \frac{d-1}{2}\sqrt{k^2 + \frac{(d-1)^2}{4}}}{\sqrt{k^2 + \frac{(d-1)^2}{4}}} < 0.$$
As $k \to 0^+$, $U_d(k) = \frac{k^2}{d-1} + O(k^4) > \frac{k^2}{d} + O(k^4) = \beta_d(k)$. Hence $U_d$ is a strict supersolution, so $\beta_d(k) < U_d(k)$ for all $k > 0$. Finally, applying $\beta_{d+2}(k) < U_{d+2}(k)$ inside $\beta_d(k) = k^2/(d + \beta_{d+2}(k))$ yields $\beta_d(k) > k^2/((d-1)/2 + \sqrt{k^2 + (d+1)^2/4})$. $\square$

---

## 2. Theorem 1: The Second Shape Variation of the Ball for All Couplings in All Dimensions $d \ge 2$

Bareket (1977) treated nearly circular planar domains for small $\beta > 0$. Ferone, Nitsch and Trombetti [9, Theorem 1.1 and Corollary 1.1] proved that for every $\alpha < 0$ and every dimension $n \ge 2$ the ball maximizes the first Robin eigenvalue among bounded Lipschitz sets of the same measure that lie, up to translation, between the inner and outer $\delta$-parallel sets of the ball, with $\delta$ depending only on the measure, $n$ and $\alpha$, and with equality only for the ball. This is local maximality in a stronger neighbourhood sense than the smooth perturbations used below, and it is their result, not ours.

Theorem 1 computes only the second shape variation of $\lambda_1^{-\beta}$ at $B_1$ along smooth volume-preserving perturbations and shows that it is negative definite on the complement of translations, with explicit uniform bounds. On its own this does **not** prove strict local maximality: we give no uniform estimate of the third-order remainder in the expansion of $\lambda_1^{-\beta}(\Omega_\varepsilon)$, and in infinite dimensions a uniformly negative second variation does not imply a local maximum without one (check `NEG-15` gives an exact toy example). We make no priority claim for the second-variation computation itself; what we add is the closed form of $S_\ell(d, k)$ below and the explicit bounds $S_\ell < -\beta$ ($d \ge 3$) and $S_\ell < -\beta/6$ ($d = 2$) for all $\ell \ge 2$ and all $\beta > 0$.

### Theorem 1 (Second Shape Variation of $B_1$ and Its Explicit Negativity, All Couplings)
Let $d \ge 2$, $\beta > 0$, and $\lambda_1^{-\beta}(B_1) = -k^2$. Consider a smooth volume-preserving perturbation $\Omega_\varepsilon = \{x \in \mathbb{R}^d : |x| < 1 + \varepsilon h(x/|x|) + \varepsilon^2 c\}$ with $h \in C^{2,\gamma}(\mathbb{S}^{d-1})$, $\int_{\mathbb{S}^{d-1}} h\,d\mathcal{H}^{d-1} = 0$, and $c = -\frac{d-1}{2|\mathbb{S}^{d-1}|}\int_{\mathbb{S}^{d-1}} h^2\,d\mathcal{H}^{d-1}$ (preserving $|\Omega_\varepsilon| = |B_1| + O(\varepsilon^3)$). Expand $h = \sum_{\ell=1}^{\infty} h_\ell$ in spherical harmonics $-\Delta_{\mathbb{S}^{d-1}} h_\ell = \ell(\ell + d - 2) h_\ell$. Then $\left.\frac{d}{d\varepsilon}\lambda_1^{-\beta}(\Omega_\varepsilon)\right|_{\varepsilon=0} = 0$ and
$$\left.\frac{1}{2}\frac{d^2}{d\varepsilon^2}\lambda_1^{-\beta}(\Omega_\varepsilon)\right|_{\varepsilon=0} = \frac{u_0(1)^2}{\int_{B_1} u_0^2\,dx} \sum_{\ell=1}^{\infty} S_\ell(d, k) \int_{\mathbb{S}^{d-1}} h_\ell^2\,d\mathcal{H}^{d-1},$$
where $u_0$ is the radial ground state of $B_1$, $A(d, k) := k^2 - (d - 1)\beta - \beta^2 > 0$, $D_\ell(d, k) := \ell + k\,\frac{I_{\nu+\ell+1}(k)}{I_{\nu+\ell}(k)} > \beta$, and
$$S_\ell(d, k) = -\frac{\beta}{2}(\ell - 1)(\ell + d - 1) + A(d, k)\beta - \frac{A(d, k)^2}{D_\ell(d, k) - \beta}.$$
Moreover:
1. *(Translation invariance)* $S_1(d, k) = 0$ identically for all $d \ge 2$ and all $k > 0$.
2. *(Uniform strict negativity for all $\ell \ge 2$ and all $\beta > 0$)*
   - For all $d \ge 3$ and all $k > 0$: $0 < A(d, k) < \frac{d-1}{2}$, hence for every $\ell \ge 2$,
     $$S_\ell(d, k) < -\frac{\beta}{2}\bigl(\ell(\ell + d - 2) - 2(d - 1)\bigr) \le -\beta < 0.$$
   - For $d = 2$ and all $k > 0$: $0 < A(2, k) < \frac{4}{3}$, hence for every $\ell \ge 2$,
     $$S_\ell(2, k) < -\beta\left(\frac{(\ell - 1)(\ell + 1)}{2} - \frac{4}{3}\right) \le -\frac{\beta}{6} < 0.$$

**Proof.** Normalize $u_0$ by $u_0(1) = 1$, so $u_0'(1) = \beta$ and $u_0''(1) = k^2 - (d-1)\beta$. Extend $u_0(r)$ radially to all of $\mathbb{R}^d$ via $(-\Delta + k^2) u_0 = 0$. Write the perturbed eigenfunction as $u_\varepsilon = u_0 + \varepsilon v + O(\varepsilon^2)$. Since $\lambda_1^{-\beta}(B_1) = -k^2$ is stationary at $B_1$ (by rotational symmetry and $\int_{\mathbb{S}^{d-1}} h = 0$), the shifted Robin quadratic form $\mathcal{E}_\varepsilon[u] := \int_{\Omega_\varepsilon}(|\nabla u|^2 + k^2 u^2)\,dx - \beta \int_{\partial\Omega_\varepsilon} u^2\,d\mathcal{H}^{d-1}$ satisfies $\lambda_1^{-\beta}(\Omega_\varepsilon) + k^2 = \inf_{u \neq 0} \mathcal{E}_\varepsilon[u]/\|u\|_{L^2(\Omega_\varepsilon)}^2$, and to order $\varepsilon^2$,
$$\left.\frac{1}{2}\frac{d^2}{d\varepsilon^2}\lambda_1^{-\beta}(\Omega_\varepsilon)\right|_{\varepsilon=0} \int_{B_1} u_0^2\,dx = \lim_{\varepsilon \to 0} \varepsilon^{-2} \inf_v \mathcal{E}_\varepsilon[u_0 + \varepsilon v].$$

First compute $F(\varepsilon) := \mathcal{E}_\varepsilon[u_0]$. By Green's identity and $(-\Delta + k^2)u_0 = 0$,
$$F(\varepsilon) = \int_{\partial\Omega_\varepsilon} u_0 \bigl(\nabla u_0 \cdot n_\varepsilon - \beta u_0\bigr)\,d\mathcal{H}^{d-1}.$$
On the radial graph $r(\theta) = 1 + \varepsilon h(\theta) + \varepsilon^2 c$, the outward surface vector is $n_\varepsilon\,d\mathcal{H}^{d-1} = (r^{d-1} e_r - \varepsilon r^{d-2} \nabla_{\mathbb{S}^{d-1}} h + O(\varepsilon^2))\,d\theta$ and $d\mathcal{H}^{d-1} = r^{d-1}\bigl(1 + \frac{1}{2}\varepsilon^2 |\nabla_{\mathbb{S}^{d-1}} h|^2 + O(\varepsilon^3)\bigr)\,d\theta$. Because $\nabla u_0 = u_0'(r) e_r$ is purely radial, $(\nabla u_0 \cdot n_\varepsilon)\,d\mathcal{H}^{d-1} = r^{d-1} u_0'(r)\,d\theta$ has no tangential-gradient term. Letting $g(r) := r^{d-1} u_0(r)\bigl(u_0'(r) - \beta u_0(r)\bigr)$, we have $g(1) = 0$,
$$g'(1) = u_0(1)\bigl(u_0''(1) - \beta u_0'(1)\bigr) = k^2 - (d-1)\beta - \beta^2 = A(d, k),$$
and differentiating $g'(r) = k^2 r^{d-1} u_0^2 + r^{d-1}(u_0')^2 - \beta(d-1)r^{d-2}u_0^2 - 2\beta r^{d-1} u_0 u_0'$ at $r = 1$ yields
$$g''(1) = (d-1)k^2 + 2k^2\beta - 3(d-1)\beta^2 - (d-1)(d-2)\beta - 2\beta^3.$$
Hence, using $c = -\frac{d-1}{2|\mathbb{S}^{d-1}|}\int h^2$ and $\int |\nabla_{\mathbb{S}^{d-1}} h_\ell|^2 = \ell(\ell+d-2)\int h_\ell^2$,
$$\lim_{\varepsilon \to 0} \varepsilon^{-2} F(\varepsilon) = \sum_{\ell \ge 1} \left(\frac{1}{2}g''(1) - \frac{d-1}{2}A - \frac{\beta}{2}\ell(\ell+d-2)\right)\int_{\mathbb{S}^{d-1}} h_\ell^2\,d\theta.$$

Next, minimizing $\mathcal{E}_\varepsilon[u_0 + \varepsilon v]$ over $v \in H^1(B_1)$ to order $\varepsilon^2$ gives the Euler-Lagrange problem $(-\Delta + k^2)v = 0$ in $B_1$ with boundary condition $\partial_r v - \beta v = -A h$ on $\mathbb{S}^{d-1}$. On each spherical harmonic subspace $\ell \ge 1$, the unique solution of $(-\Delta + k^2)w = 0$ in $B_1$ with $w|_{\mathbb{S}^{d-1}} = h_\ell$ is $w_\ell(r, \theta) = r^{-\nu}\frac{I_{\nu+\ell}(kr)}{I_{\nu+\ell}(k)} h_\ell(\theta)$, whose radial normal derivative at $r = 1$ is $D_\ell(d, k) h_\ell$, where $D_\ell(d, k) = \ell + k\frac{I_{\nu+\ell+1}(k)}{I_{\nu+\ell}(k)}$. Because $\int_{\mathbb{S}^{d-1}} h_\ell = 0$, $w_\ell$ is $L^2(B_1)$-orthogonal to the simple positive ground state $u_0$ of $-\Delta_{-\beta}^{B_1}$; therefore the Rayleigh quotient of $w_\ell$ strictly exceeds $-k^2$, i.e.,
$$0 < \int_{B_1}(|\nabla w_\ell|^2 + k^2 w_\ell^2)\,dx - \beta \int_{\mathbb{S}^{d-1}} w_\ell^2\,d\theta = \bigl(D_\ell(d, k) - \beta\bigr) \int_{\mathbb{S}^{d-1}} h_\ell^2\,d\theta \implies D_\ell(d, k) > \beta.$$
Minimizing the quadratic form $\sum_{\ell \ge 1}\bigl[(D_\ell - \beta)\hat v_\ell^2 + 2 A \hat v_\ell \bigr]\int h_\ell^2$ gives $\hat v_\ell = -A/(D_\ell - \beta)$ and subtracts $\frac{A^2}{D_\ell(d, k) - \beta}$ from each mode $\ell$.

For $\ell = 1$, $h_1$ is an infinitesimal translation, so $S_1(d, k) = 0$ identically. (Directly, the Bessel recurrence gives $D_1(d, k) = -(d-1) + k^2/\beta$, hence $D_1(d, k) - \beta = A/\beta$, and direct algebra confirms $\frac{1}{2}g''(1) - \frac{d-1}{2}A - \frac{d-1}{2}\beta = A\beta = \frac{A^2}{D_1 - \beta}$.) Subtracting $S_1(d, k) = 0$ from $S_\ell(d, k)$ eliminates $g''(1)$ completely and yields the exact closed form
$$S_\ell(d, k) = -\frac{\beta}{2}\bigl(\ell(\ell+d-2) - (d-1)\bigr) + A\beta - \frac{A^2}{D_\ell(d, k) - \beta} = -\frac{\beta}{2}(\ell-1)(\ell+d-1) + A\beta - \frac{A^2}{D_\ell(d, k) - \beta}.$$

Finally, we bound $A(d, k) = k^2 - (d-1)\beta - \beta^2$. From Lemma 1.1, $k\beta' = A + \beta$, and since $A = \beta(D_1 - \beta) > 0$, we have $A(d, k) > 0$ for all $k > 0$. Differentiating $A(k) = k^2 - (d-1)\beta - \beta^2$ and substituting $k\beta' = A + \beta$ and $k^2 = A + (d-1)\beta + \beta^2$ yields the exact linear ODE
$$k A'(k) = 2k^2 - (d-1+2\beta)(A+\beta) = (d-1)\beta - (2\beta + d - 3)A(k).$$
- **Case $d \ge 3$:** Here $d - 3 \ge 0$. At any critical point $k_0 > 0$ of $A$, $A'(k_0) = 0$ gives $A(k_0) = \frac{(d-1)\beta}{2\beta + d - 3} \le \frac{d-1}{2}$ (with strict inequality for $d \ge 4$, and for $d = 3$ the ODE is $k A' = 2\beta(1 - A)$, which with $A(0^+) = 0$ implies $A(k) < 1 = (d-1)/2$ for all $k > 0$). Since $A(0^+) = 0$ and $\lim_{k\to\infty} A(k) = (d-1)/2$, we have $0 < A(d, k) < \frac{d-1}{2}$ for all $k > 0$. Dropping $-\frac{A^2}{D_\ell - \beta} < 0$ gives
  $$S_\ell(d, k) < -\frac{\beta}{2}\bigl((\ell-1)(\ell+d-1) - (d-1)\bigr) = -\frac{\beta}{2}\bigl(\ell(\ell+d-2) - 2(d-1)\bigr) \le -\beta < 0 \qquad (\forall \ell \ge 2).$$
- **Case $d = 2$:** Here $k A'(k) = \beta - (2\beta - 1)A(k)$.
  - For $\beta \ge 4/5$, any critical point satisfies $A = \frac{\beta}{2\beta - 1} \le \frac{4/5}{3/5} = \frac{4}{3}$ (and $\lim_{k\to\infty} A(2, k) = 1/2 < 4/3$).
  - For $0 < \beta \le 4/5$, since $g_{\nu+1}(k) < g_\nu(k)$ term-by-term, $\beta_4(k) = \frac{k^2}{4}\frac{g_2(k)}{g_1(k)} < \frac{k^2}{4}$. By Lemma 1.1, $\beta = \beta_2(k) = \frac{k^2}{2 + \beta_4(k)} > \frac{k^2}{2 + k^2/4}$, which rearranges to $k^2 < \frac{2\beta}{1 - \beta/4}$. Hence
    $$A(2, k) = k^2 - \beta - \beta^2 < \beta\left(\frac{2}{1 - \beta/4} - 1 - \beta\right).$$
    On $[0, 4/5]$, the derivative of $\frac{2}{1 - \beta/4} - 1 - \beta$ is $\frac{1/2}{(1 - \beta/4)^2} - 1 \le \frac{1/2}{(4/5)^2} - 1 = -\frac{7}{32} < 0$, so the bracket is at most its value $1$ at $\beta = 0$, giving $A(2, k) < \beta \le \frac{4}{5} < \frac{4}{3}$.
  Combining both regimes, $0 < A(2, k) < \frac{4}{3}$ for all $k > 0$. Dropping $-\frac{A^2}{D_\ell - \beta} < 0$ yields $S_\ell(2, k) < -\beta\bigl(\frac{(\ell-1)(\ell+1)}{2} - \frac{4}{3}\bigr) \le -\frac{\beta}{6} < 0$ for all $\ell \ge 2$. $\square$

---

## 3. Theorem 2: Parallel-Coordinates Threshold $\beta_{\mathrm{dist}}(d)$ and an Explicit 3D Convex Bareket Theorem

For any bounded convex domain $\Omega \subset \mathbb{R}^d$ ($d \ge 2$) with $|\Omega| = |B_1|$, let $A_{R_1, R_2} := B_{R_2} \setminus \overline{B_{R_1}}$ be the spherical shell with $|A_{R_1, R_2}| = |B_1|$ and $|\partial B_{R_2}| = |\partial\Omega|$. Writing $z := R_1^d \ge 0$, we have $R_1 = z^{1/d}$ and $R_2 = (1 + z)^{1/d}$. By Gavitone-Krejčiřík-Paoli (2026, Lemma 1, arXiv:2606.24341), for every $\beta > 0$,
$$\lambda_1^{-\beta}(\Omega) \le \mu_1^{-\beta}(A_{R_1, R_2}),$$
where $\mu_1^{-\beta}(A_{R_1, R_2})$ is the lowest eigenvalue of the mixed Robin-Neumann Laplacian on $A_{R_1, R_2}$ (Neumann on $\partial B_{R_1}$, attractive Robin $\partial_n u = \beta u$ on $\partial B_{R_2}$).

Fix $k > 0$ (so $\lambda_1^{-\beta}(B_1) = -k^2$ at $\beta = \beta_{B,d}(k)$), and let $R_k^{(d)}(z) := y_z(R_2)$, where $y_z$ solves the radial Riccati initial-value problem on $[R_1, R_2]$:
$$y_z'(r) = k^2 - \frac{d-1}{r} y_z(r) - y_z(r)^2, \qquad y_z(R_1) = 0.$$
Equivalently, $y_z = \psi_z'/\psi_z$ where $-(r^{d-1}\psi_z')' = -k^2 r^{d-1}\psi_z$, $\psi_z'(R_1) = 0$, $\psi_z(R_2) = 1$. Since $\mu_1^{-\beta}(A_{R_1, R_2})$ is strictly decreasing in $\beta$, we have the exact equivalence
$$\mu_1^{-\beta}(A_{R_1, R_2}) \le \lambda_1^{-\beta}(B_1) = -k^2 \iff R_k^{(d)}(z) \le \beta_{B,d}(k).$$

### Lemma 3.1 (Exact Global Riccati Perturbation Law in All Dimensions $d \ge 2$)
For every $d \ge 2$, every $k > 0$, and every $z = R_1^d > 0$ ($R_2 = (1 + z)^{1/d}$),
$$\frac{d}{dz} R_k^{(d)}(z) = \frac{1}{d R_2^{d-1}}\,Q_d(k, z), \qquad Q_d(k, z) := k^2\left(1 - \frac{\psi_z(R_1)^2}{\psi_z(R_2)^2}\right) - \frac{d-1}{R_2} R_k^{(d)}(z) - R_k^{(d)}(z)^2.$$
At the ball endpoint $z \to 0^+$, $R_k^{(d)}(0^+) = \beta_{B,d}(k)$ and
$$\left.\frac{d}{dz} R_k^{(d)}(z)\right|_{z=0^+} = \frac{q_d(k)}{d}, \qquad q_d(k) := k^2\left(1 - \frac{1}{g_{d/2-1}(k)^2}\right) - (d-1)\beta_{B,d}(k) - \beta_{B,d}(k)^2.$$

**Proof.** Let $w(r) := \frac{\partial y_z}{\partial R_1}(r)$. Differentiating the Riccati ODE with respect to $R_1$ gives $w'(r) = -\left(\frac{d-1}{r} + 2 y_z(r)\right)w(r)$, so $\frac{d}{dr}\bigl(r^{d-1}\psi_z(r)^2 w(r)\bigr) = 0$. Differentiating $y_z(R_1; R_1) \equiv 0$ gives $w(R_1) = -y_z'(R_1) = -k^2$, hence
$$w(R_2) = -k^2\,\frac{R_1^{d-1}\psi_z(R_1)^2}{R_2^{d-1}\psi_z(R_2)^2}.$$
Since $\frac{d R_1}{dz} = \frac{1}{d R_1^{d-1}}$ and $\frac{d R_2}{dz} = \frac{1}{d R_2^{d-1}}$, the chain rule yields
$$\frac{d}{dz} R_k^{(d)}(z) = y_z'(R_2)\frac{dR_2}{dz} + w(R_2)\frac{dR_1}{dz} = \frac{1}{d R_2^{d-1}}\left[k^2 - \frac{d-1}{R_2} y_z(R_2) - y_z(R_2)^2 - k^2\frac{\psi_z(R_1)^2}{\psi_z(R_2)^2}\right] = \frac{Q_d(k, z)}{d R_2^{d-1}}.$$
Letting $z \to 0^+$ gives $R_1 \to 0$, $R_2 \to 1$, $\psi_z(R_1)/\psi_z(R_2) \to \phi(0)/\phi(1) = g_{d/2-1}(k)^{-1}$, and $R_k^{(d)}(0^+) = \beta_{B,d}(k)$, yielding $Q_d(k, 0^+) = q_d(k)$. $\square$

### Theorem 2 (Exact 3D Parallel-Coordinates Threshold $\beta_{\mathrm{dist}}(3)$ and Failure of the Shell Comparison Where $q_d > 0$)
1. *(Exact 3D endpoint equation and uniqueness)* In $d = 3$,
   $$q_3(k) = 1 - \frac{k^2 + k^4}{\sinh^2 k},$$
   which has a unique positive root $k_{\mathrm{dist}}(3) \in (2.8476389, 2.8476390)$, with corresponding Robin parameter
   $$\beta_{\mathrm{dist}}(3) = k_{\mathrm{dist}}(3)\coth k_{\mathrm{dist}}(3) - 1 \in (1.8668498, 1.8668500).$$
2. *(3D convex Bareket theorem up to $\beta_{\mathrm{dist}}(3)$; this is the limit of the parallel-coordinates method of [3])* For every $k \in (0, k_{\mathrm{dist}}(3)]$ and every $z > 0$, we have $Q_3(k, z) < 0$ and hence $R_k^{(3)}(z) < \beta_{B,3}(k)$. Consequently, for **every** bounded convex domain $\Omega \subset \mathbb{R}^3$ of volume $|B_1| = \frac{4\pi}{3}$ and **every** $\alpha \in [-\beta_{\mathrm{dist}}(3), 0)$,
   $$\lambda_1^\alpha(\Omega) \le \lambda_1^\alpha(B_1),$$
   with equality if and only if $\Omega$ is a translate of $B_1$. (Equivalently, for general volume $|\Omega|$, this holds for all $\alpha \in \bigl[-\beta_{\mathrm{dist}}(3)\bigl(\frac{4\pi}{3|\Omega|}\bigr)^{1/3}, 0\bigr)$.)
3. *(Failure of the shell comparison where $q_d(k) > 0$)* In every dimension $d \ge 2$, for every $k > 0$ with $q_d(k) > 0$, there exists $z_0 > 0$ such that $R_k^{(d)}(z) > \beta_{B,d}(k)$ -- i.e., $\mu_1^{-\beta}(A_{R_1, R_2}) > \lambda_1^{-\beta}(B_1)$ -- for all $z \in (0, z_0)$. In $d = 3$, Part 1 shows $q_3(k) > 0$ exactly for $k > k_{\mathrm{dist}}(3)$, so the shell comparison fails for every $\beta > \beta_{\mathrm{dist}}(3)$. For $d \ne 3$ we have proved neither that the root of $q_d$ is unique nor that $q_d > 0$ above it, so we do **not** claim failure for every coupling above $\beta_{\mathrm{dist}}(d)$; failure is established only at those $k$ where $q_d(k) > 0$ is known (for example $k = 23/10, 34/10, 39/10$ for $d = 2, 4, 5$, checks `NEG-02`--`NEG-04`). Certified sign changes of $q_d$, i.e. enclosures of a root $k_{\mathrm{dist}}(d)$ and of the corresponding $\beta_{\mathrm{dist}}(d) = \beta_{B,d}(k_{\mathrm{dist}}(d))$, for $d = 2, 3, 4, 5$ are:
   - $d = 2$: $k_{\mathrm{dist}}(2) \in (2.2621424, 2.2621426)$, $\beta_{\mathrm{dist}}(2) \in (1.6659600, 1.6659603)$ (matching Dai-Sun-Zhang 2026);
   - $d = 3$: $k_{\mathrm{dist}}(3) \in (2.8476389, 2.8476390)$, $\beta_{\mathrm{dist}}(3) \in (1.8668498, 1.8668500)$;
   - $d = 4$: $k_{\mathrm{dist}}(4) \in (3.3564752, 3.3564754)$, $\beta_{\mathrm{dist}}(4) \in (2.0282197, 2.0282200)$;
   - $d = 5$: $k_{\mathrm{dist}}(5) \in (3.8151992, 3.8151994)$, $\beta_{\mathrm{dist}}(5) \in (2.1636161, 2.1636164)$.

**Proof.**
*Part 1.* In $d = 3$, $g_{1/2}(k) = \sinh(k)/k$ and $\beta = k\coth k - 1$, so $2\beta + \beta^2 = (\beta + 1)^2 - 1 = k^2\coth^2 k - 1$. Using $\coth^2 k - 1 = \sinh^{-2} k$,
$$q_3(k) = k^2\left(1 - \frac{k^2}{\sinh^2 k}\right) - (k^2\coth^2 k - 1) = 1 - \frac{k^2 + k^4}{\sinh^2 k}.$$
Expanding $\sinh^2 k = \frac{\cosh(2k) - 1}{2} = \sum_{n=1}^{\infty} \frac{2^{2n-1}}{(2n)!} k^{2n} = k^2 + \frac{1}{3}k^4 + \sum_{n=3}^{\infty} \frac{2^{2n-1}}{(2n)!} k^{2n}$ yields
$$\frac{\sinh^2 k - k^2 - k^4}{k^4} = -\frac{2}{3} + \sum_{n=3}^{\infty} \frac{2^{2n-1}}{(2n)!} k^{2n-4},$$
which is strictly increasing on $(0, \infty)$ from $-2/3$ to $+\infty$. Hence $q_3(k)$ has a unique positive root $k_{\mathrm{dist}}(3)$, certified in `POS-02` to lie in $(2.8476389, 2.8476390)$ with $\beta_{\mathrm{dist}}(3) \in (1.8668498, 1.8668500)$.

*Part 2.* In $d = 3$, $u(r) := r\psi_z(r)$ satisfies $u'' = k^2 u$ on $[R_1, R_2]$ with $u'(R_1) = u(R_1)/R_1$. Setting $\Delta := R_2 - R_1 = (1 + z)^{1/3} - z^{1/3} \in (0, 1)$, we obtain the exact elementary solution
$$u(r) = \cosh(k(r - R_1)) + \frac{\sinh(k(r - R_1))}{k R_1}, \qquad R_k^{(3)}(z) = \frac{u'(R_2)}{u(R_2)} - \frac{1}{R_2} = k\frac{N}{D} - \frac{1}{R_2},$$
where $D := k R_1\cosh(k\Delta) + \sinh(k\Delta) > 0$ and $N := k R_1\sinh(k\Delta) + \cosh(k\Delta) > 0$. Notice the exact identity $D^2 - N^2 = k^2 R_1^2 - 1$, and $\psi_z(R_1)/\psi_z(R_2) = R_2/(R_1 u(R_2)) = k R_2 / D$. Substituting into Lemma 3.1 gives
$$Q_3(k, z) = k^2\left(1 - \frac{k^2 R_2^2}{D^2}\right) - \left(k^2\frac{N^2}{D^2} - \frac{1}{R_2^2}\right) = \frac{D^2 - k^2 R_2^2\bigl(1 + k^2(R_2^2 - R_1^2)\bigr)}{R_2^2 D^2}.$$
Set $u := R_1 / \Delta > 0$ and $t := k\Delta \in (0, k)$. From $R_2 = R_1 + \Delta$ and $R_2^3 - R_1^3 = 1$, we have $\Delta^3(1 + 3u + 3u^2) = 1$, so $t = k(1 + 3u + 3u^2)^{-1/3}$. Dividing the numerator of $-Q_3(k, z)$ by $k^2 \Delta^2 > 0$, we obtain the exact equivalence
$$Q_3(k, z) < 0 \iff P(u, t) := 2 t^2 u^3 + c_2(t) u^2 + c_1(t) u + c_0(t) > 0,$$
where
$$c_2(t) = 5t^2 - \sinh^2 t, \qquad c_1(t) = 2 + 4t^2 - \frac{\sinh(2t)}{t}, \qquad c_0(t) = 1 + t^2 - \frac{\sinh^2 t}{t^2}.$$
We now prove $P(u, t) > 0$ for all $k \in (0, k_{\mathrm{dist}}(3)]$ and all $u > 0$:
- **Regime 1 ($0 < t \le 23/10$, covering all $u \ge 1/4$ and all $k \le 23/10$):**
  - $c_0(t) > 0$ for all $t \in (0, k_{\mathrm{dist}}(3))$ by Part 1.
  - $c_2(t)/t^2 = 5 - (\sinh t / t)^2$ is strictly decreasing on $(0, \infty)$; `POS-06` certifies $c_2(23/10) > 0$, hence $c_2(t) > 0$ on $(0, 23/10]$.
  - $c_1(t)/t^2 = \frac{8}{3} - \sum_{n=2}^{\infty} \frac{2^{2n+1}}{(2n+1)!} t^{2n-2}$ is strictly decreasing on $(0, \infty)$; `POS-06` certifies $c_1(23/10) > 0$, hence $c_1(t) > 0$ on $(0, 23/10]$.
  - Moreover, at $u = 1/4$ and $k \le k_{\mathrm{dist}}(3)$, `POS-06` certifies $t(1/4) = k(31/16)^{-1/3} < 23/10$.
  Since $2t^2 u^3 > 0$ and $c_0, c_1, c_2 > 0$, we have $P(u, t) > 0$ for all $t \in (0, 23/10]$ (in particular, all $u \ge 1/4$).
- **Regime 2 ($u \in (0, 1/4]$ and $t \in (23/10, k_{\mathrm{dist}}(3))$):**
  On $[23/10, k_{\mathrm{dist}}(3)]$, $c_0(t)$, $c_1(t)$, and $c_2(t)$ are all strictly decreasing in $t$ (since $c_2'(t) = 10t - \sinh(2t) < 0$, $c_1'(t) = 8t - (2t\cosh(2t) - \sinh(2t))/t^2 < 0$, and $c_0'(t) = 2t - (t\sinh(2t) - 2\sinh^2 t)/t^3 < 0$ on $[2.3, 2.85]$). Dropping $2t^2 u^3 > 0$ and replacing $t \le t_{\max}(u) := k_{\mathrm{dist}}(3)(1 + 3u + 3u^2)^{-1/3}$ yields
  $$P(u, t) > g(u) := c_2(t_{\max}(u)) u^2 + c_1(t_{\max}(u)) u + c_0(t_{\max}(u)).$$
  At $u = 0$, $t_{\max}(0) = k_{\mathrm{dist}}(3)$ gives $g(0) = c_0(k_{\mathrm{dist}}(3)) = 0$, and $t_{\max}'(0) = -k_{\mathrm{dist}}(3)$ gives $g'(0) = c_1(k_{\mathrm{dist}}(3)) - k_{\mathrm{dist}}(3) c_0'(k_{\mathrm{dist}}(3)) = 0$ (identically, since $\sinh^2 k_{\mathrm{dist}}(3) = k_{\mathrm{dist}}(3)^2(1 + k_{\mathrm{dist}}(3)^2)$).
  - On $[0, 1/20]$, `POS-07` certifies via exact rational interval arithmetic on 10 subintervals that $g''(u) > 50 > 0$. By Taylor's theorem, $g(u) > 25 u^2 > 0$ for all $u \in (0, 1/20]$.
  - On $[1/20, 1/4]$, `POS-08` certifies via exact rational centered-form interval arithmetic on 20 subintervals that $g(u) > 0$.

Thus $Q_3(k, z) < 0$ for all $z > 0$ and all $k \in (0, k_{\mathrm{dist}}(3)]$, so $R_k^{(3)}(z) < R_k^{(3)}(0^+) = \beta_{B,3}(k)$ for all $z > 0$. By Gavitone-Krejčiřík-Paoli (2026, Lemma 1), $\lambda_1^{-\beta}(\Omega) \le \mu_1^{-\beta}(A_{R_1, R_2}) \le \lambda_1^{-\beta}(B_1)$, with strict inequality whenever $|\partial\Omega| > |\partial B_1|$ (i.e. $z > 0$); equality implies $|\partial\Omega| = |\partial B_1|$, hence $\Omega$ is a translate of $B_1$ by the classical isoperimetric inequality.

*Part 3.* (Revision 2: the conclusion is stated only where $q_d(k) > 0$; root uniqueness is proved only for $d = 3$, in Part 1.) Whenever $q_d(k) > 0$, Lemma 3.1 gives $\left.\frac{d}{dz} R_k^{(d)}(z)\right|_{z=0^+} = q_d(k)/d > 0$, so $R_k^{(d)}(z) > \beta_{B,d}(k)$ for all sufficiently small $z > 0$ (explicitly certified at $k = 3, z = 1/1000$ in $d = 3$ by `POS-09`). The sign changes of $q_d$ for $d = 2, 3, 4, 5$ are certified by `POS-01`--`POS-04` (and their ordering by `POS-05`). $\square$

---

## 4. Theorem 3: Global Classes (Rectangular Boxes, Large-Perimeter Domains, Star-Shaped Domains at Strong Coupling), with Attribution

**Attribution (Revision 2).** The first inequality in Part 1, that among rectangular boxes of given volume the cube and only the cube maximizes $\lambda_1$ for every negative Robin parameter, is Theorem 3.1(ii) of Laugesen [10]. Our log-convexity proof below is a different argument for the same statement and is kept only for completeness of the package. What we add in Part 1 is the second inequality, $\lambda_1^{-\beta}(Q_{\mathrm{cube}}) < \lambda_1^{-\beta}(B_1)$ for every $\beta > 0$ and every $d \ge 2$. Part 3 is due to Pankrashkin and Popoff [11]: their Theorem 2 is the bound $H_{\max}(\Omega) \ge (|B_1|/|\Omega|)^{1/d}$ for bounded star-shaped $C^2$ domains, with equality only for balls, proved by the same Minkowski-formula argument as below; their Theorem 1 is the strong-coupling asymptotics $E_j = -\alpha^2 - (d-1)H_{\max}\alpha + O(\alpha^{2/3})$ for $C^3$ domains; and their Corollary 3 is the resulting statement that a smooth star-shaped domain other than a ball has a smaller first eigenvalue than the ball of the same volume for large coupling. We add nothing to Part 3; it is kept, with attribution, because Proposition 5 uses it. Part 2 is an elementary consequence of the constant trial function and of Gavitone-Krejčiřík-Paoli [3, Lemma 1]; we claim only the explicit shell-refined cutoff.

### Theorem 3 (Bareket Inequalities on Three Classes for All $\beta > 0$ and All $d \ge 2$; Part 1, First Inequality, and Part 3 Are Known)
Let $d \ge 2$ and $\beta > 0$, with $\lambda_1^{-\beta}(B_1) = -k^2$.
1. *(All rectangular boxes, all $\beta > 0$, all $d \ge 2$)* For every rectangular box $Q = \prod_{i=1}^d (0, L_i) \subset \mathbb{R}^d$ of volume $|Q| = |B_1| = \omega_d$,
   $$\lambda_1^{-\beta}(Q) \le \lambda_1^{-\beta}(Q_{\mathrm{cube}}) < \lambda_1^{-\beta}(B_1),$$
   where $Q_{\mathrm{cube}} = (0, \omega_d^{1/d})^d$ is the equal-volume cube.
2. *(Universal and shell-refined large-perimeter cutoffs, all $\beta > 0$, all $d \ge 2$)*
   - *(Constant-trial cutoff, all Lipschitz domains)* Every bounded Lipschitz domain $\Omega \subset \mathbb{R}^d$ with $|\Omega| = |B_1|$ and
     $$\frac{|\partial\Omega|}{|\partial B_1|} \ge P_{\mathrm{const}}(d, \beta) := \frac{k^2}{d\,\beta}$$
     satisfies $\lambda_1^{-\beta}(\Omega) \le \lambda_1^{-\beta}(B_1)$.
   - *(Shell-refined Riccati cutoff, all convex domains)* Every bounded convex domain $\Omega \subset \mathbb{R}^d$ with $|\Omega| = |B_1|$ and $|\partial\Omega|/|\partial B_1| = R_2^{d-1} = (1 + z)^{(d-1)/d}$ satisfies the constant-curvature Riccati upper bound
     $$R_k^{(d)}(z) \le y_{\mathrm{upper}}(R_2) := \frac{k^2 \tanh(\omega\Delta)}{\omega + \gamma\tanh(\omega\Delta)}, \qquad \Delta = R_2 - R_1, \quad \gamma = \frac{d-1}{2 R_2}, \quad \omega = \sqrt{k^2 + \gamma^2}.$$
     Hence whenever $y_{\mathrm{upper}}(R_2) \le \beta$ (defining a cutoff $P_{\mathrm{shell}}(d, \beta) < P_{\mathrm{const}}(d, \beta)$), we have $\lambda_1^{-\beta}(\Omega) \le \mu_1^{-\beta}(A_{R_1, R_2}) \le \lambda_1^{-\beta}(B_1)$.
3. *(Pankrashkin-Popoff [11, Theorem 2 and Corollary 3]: star-shaped maximal mean curvature and strong-coupling optimality, all $d \ge 2$)* Every $C^2$ star-shaped (in particular, every $C^2$ convex) domain $\Omega \subset \mathbb{R}^d$ with $|\Omega| = |B_1|$ satisfies
   $$H_{\max}(\partial\Omega) \ge \frac{|\partial\Omega|}{d|\Omega|} \ge 1,$$
   with equality if and only if $\Omega$ is a translate of $B_1$. Consequently, for every fixed $C^3$ star-shaped (or $C^3$ convex) domain $\Omega \neq B_1$ of volume $|B_1|$, there exists $\beta_{\mathrm{asym}}(\Omega) < \infty$ such that $\lambda_1^{-\beta}(\Omega) < \lambda_1^{-\beta}(B_1)$ for all $\beta \ge \beta_{\mathrm{asym}}(\Omega)$.

**Proof.**
*Part 1.* By separation of variables, $\lambda_1^{-\beta}(Q) = \sum_{i=1}^d \lambda_1^{-\beta}(0, L_i) = -\sum_{i=1}^d \kappa(L_i)^2$, where $\kappa(L) > 0$ is the unique root of $\kappa \tanh(\kappa L / 2) = \beta$. Setting $x := \kappa L / 2 > 0$ gives $L = \frac{2}{\beta} x\tanh x$ and $\kappa^2 = \beta^2 \coth^2 x$. Writing $s := \ln L$, we have $\frac{ds}{dx} = \frac{1}{x} + \frac{1}{\sinh x\cosh x} > 0$ and $\frac{d(\coth^2 x)}{dx} = -\frac{2\coth x}{\sinh^2 x}$, so
$$\frac{d(\coth^2 x)}{ds} = -\frac{2}{\frac{\sinh^2 x}{x}\tanh x + \tanh^2 x}.$$
Since both $\frac{\sinh^2 x}{x} = \sinh x \cdot \frac{\sinh x}{x}$ and $\tanh x$ are strictly increasing on $(0, \infty)$, $\frac{d(\coth^2 x)}{ds}$ is strictly increasing in $x$ (hence in $s$). Thus $s \mapsto \kappa(e^s)^2$ is strictly convex, so Jensen's inequality gives $\sum_{i=1}^d \kappa(L_i)^2 \ge d\,\kappa(L)^2$ with $L := \omega_d^{1/d}$, proving $\lambda_1^{-\beta}(Q) \le \lambda_1^{-\beta}(Q_{\mathrm{cube}})$.

Next, by Lemma 1.1, $k^2 < \beta^2 + d\beta$, so to prove $d\,\kappa(L)^2 > k^2$ it suffices to show $d\,\kappa(L)^2 > \beta^2 + d\beta$. Substituting $\beta = \frac{2}{L} x\tanh x$ and $\kappa^2 = \frac{4}{L^2} x^2$ (with $x = \kappa(L)L/2 > 0$) reduces $d\,\kappa(L)^2 > \beta^2 + d\beta$ to
$$\psi_d(x) := \frac{(d - \tanh^2 x)\,x}{\tanh x} > \frac{d L}{2} = \frac{d\,\omega_d^{1/d}}{2}.$$
- For **$d \ge 3$:** Set $f(x) := 3(x - \tanh x) - x\tanh^2 x$. Then $f(0) = 0$ and $f'(x) = 2\tanh x\operatorname{sech}^2 x(\sinh x\cosh x - x) > 0$ for all $x > 0$, so $f(x) > 0$, i.e. $\psi_3(x) > 3$. Hence $\psi_d(x) = \psi_3(x) + (d - 3)\frac{x}{\tanh x} > d$ for all $x > 0$. Since $B_1 \subset (-1, 1)^d$ implies $\omega_d < 2^d$, we have $L < 2$ and $\frac{dL}{2} < d < \psi_d(x)$.
- For **$d = 2$:** Here $\frac{dL}{2} = \sqrt{\pi} < 1.78$. For $x \ge 9/5$, $\psi_2(x) = (2 - \tanh^2 x)\frac{x}{\tanh x} > x \ge 9/5 = 1.8 > 1.78$. For $x \in (0, 9/5]$, $\psi_2(x) = x\coth x + \frac{2x}{\sinh(2x)}$, where $x\coth x$ is strictly increasing and $2x/\sinh(2x)$ is strictly decreasing; `POS-14` certifies $\psi_2(x) > 178/100 > \sqrt{\pi}$ on all 18 subintervals of $[0, 9/5]$.

*Part 2.* Testing the Rayleigh quotient of $\lambda_1^{-\beta}(\Omega)$ with the constant function $u \equiv 1$ gives $\lambda_1^{-\beta}(\Omega) \le -\beta |\partial\Omega|/|\Omega| = -d\beta |\partial\Omega|/|\partial B_1|$, which is $\le -k^2$ whenever $|\partial\Omega|/|\partial B_1| \ge k^2/(d\beta)$. For convex domains, on $[R_1, R_2]$ we have $\frac{d-1}{r} \ge \frac{d-1}{R_2} = 2\gamma$, so the Riccati solution $y_z$ satisfies $y_z'(r) = k^2 - \frac{d-1}{r} y_z - y_z^2 \le k^2 - 2\gamma y_z - y_z^2 = \omega^2 - (y_z + \gamma)^2$ with $y_z(R_1) = 0$. Integrating this constant-coefficient Riccati supersolution yields $R_k^{(d)}(z) = y_z(R_2) \le y_{\mathrm{upper}}(R_2) = \frac{k^2\tanh(\omega\Delta)}{\omega + \gamma\tanh(\omega\Delta)}$. Whenever $y_{\mathrm{upper}}(R_2) \le \beta$, Gavitone-Krejčiřík-Paoli (2026, Lemma 1) yields $\lambda_1^{-\beta}(\Omega) \le \mu_1^{-\beta}(A_{R_1, R_2}) \le \lambda_1^{-\beta}(B_1)$. (Strict improvement over $P_{\mathrm{const}}$ is certified in `POS-16`.)

*Part 3.* Translate $\Omega$ so that it is star-shaped with respect to the origin, meaning $\langle x, n(x)\rangle \ge 0$ for all $x \in \partial\Omega$. By the divergence theorem and the classical first Minkowski integral formula,
$$\int_{\partial\Omega} \langle x, n\rangle\,d\mathcal{H}^{d-1} = d|\Omega|, \qquad \int_{\partial\Omega} H\,\langle x, n\rangle\,d\mathcal{H}^{d-1} = |\partial\Omega|,$$
where $H = \frac{1}{d-1}\sum_{i=1}^{d-1} \kappa_i$ is the normalized mean curvature ($H \equiv 1$ on $\partial B_1$). Since $\langle x, n\rangle \ge 0$ everywhere on $\partial\Omega$,
$$|\partial\Omega| = \int_{\partial\Omega} H\,\langle x, n\rangle\,d\mathcal{H}^{d-1} \le H_{\max}(\partial\Omega) \int_{\partial\Omega} \langle x, n\rangle\,d\mathcal{H}^{d-1} = d|\Omega|\,H_{\max}(\partial\Omega).$$
Dividing by $d|\Omega| = d\omega_d$ and applying the isoperimetric inequality $|\partial\Omega| \ge d\omega_d$ yields $H_{\max}(\partial\Omega) \ge |\partial\Omega|/(d|\Omega|) \ge 1$, with equality iff $|\partial\Omega| = d\omega_d$, i.e. $\Omega$ is a translate of $B_1$. By the strong-coupling asymptotics $\lambda_1^{-\beta}(\Omega) = -\beta^2 - (d-1)H_{\max}(\partial\Omega)\beta + O(\beta^{2/3})$ as $\beta \to +\infty$ for $C^3$ boundaries (Pankrashkin-Popoff [11, Theorem 1]; Revision 2 corrects the earlier citation and the earlier $C^2$ hypothesis), every fixed $C^3$ star-shaped $\Omega \neq B_1$ satisfies $\lambda_1^{-\beta}(\Omega) < \lambda_1^{-\beta}(B_1)$ for all sufficiently large $\beta$. $\square$

---

## 5. Theorem 4: 3D Full-Robin Spherical Shell Crossing: a Certified Upper Bound on $\beta_c(3)$

In $d = 2$, Dai-Sun-Zhang (2026, Theorem 1.1, arXiv:2612.09325) proved that the sharp unrestricted threshold over all bounded planar Lipschitz domains of area $\pi$ is the first disk-annulus crossing $\beta_c(2) \approx 4.111530371727139$ (at inner radius $a_c(2) \approx 0.12538906221062042$). We give an exact elementary hyperbolic criterion for the analogous 3D full-Robin spherical shell to beat the ball and use it to certify a rigorous upper bound on the 3D threshold.

**Attribution (Revision 2).** The three-dimensional ball-to-shell transition value is not new. Freitas and Laugesen [12, Section 1] report that for domains of unit volume the transition from the ball to a shell is expected at $\alpha_3^* \approx -6.3757$ (correcting a misprint in Antunes-Freitas-Krejčiřík [6]), and they quote the planar value $\alpha_2^* \approx -7.2875$ for unit area from [6, Section 5]. With the scaling $\lambda_1^{\alpha}(\ell\Omega) = \ell^{-2}\lambda_1^{\ell\alpha}(\Omega)$, normalizing to $|\Omega| = |B_1|$ multiplies the parameter by the radius of the unit-volume (unit-area) ball, giving $6.3757\,(3/(4\pi))^{1/3} \approx 3.9552$ and $7.2875/\sqrt{\pi} \approx 4.1115$ (checks `POS-23`, `POS-24`). These agree with the values below, so the crossing value and the drop from $d = 2$ to $d = 3$ were already known numerically. What we add is the elementary crossing functional $F_3$ and the certified rational witness giving the rigorous bound $\beta_c(3) < 3.9553$.

### Theorem 4 (3D Full-Robin Shell Criterion and the Certified Bound $\beta_c(3) < 3.9553$)
Consider the 3D spherical shell $A_{a, R_2} = B_{R_2} \setminus \overline{B_a} \subset \mathbb{R}^3$ of volume $|B_1| = \frac{4\pi}{3}$, where $a > 0$, $R_2 = (1 + a^3)^{1/3}$, $\Delta = R_2 - a$, with attractive Robin condition $\partial_n u = \beta u$ on **both** $\partial B_a$ and $\partial B_{R_2}$. Let $\beta = \beta_{B,3}(k) = k\coth k - 1$ and define the elementary crossing functional
$$F_3(k, a) := \left(k^2 - \left(\frac{1}{a} - \beta\right)\left(\frac{1}{R_2} + \beta\right)\right)\sinh(k\Delta) + k\left(\frac{1}{a} - \frac{1}{R_2} - 2\beta\right)\cosh(k\Delta).$$
Whenever $\frac{1}{a} - \beta > 0$ and $F_3(k, a) > 0$, the first eigenvalue of the full-Robin shell strictly exceeds that of the unit ball: $\lambda_1^{-\beta}(A_{a, R_2}) > \lambda_1^{-\beta}(B_1)$. In particular:
1. At $k = 49547/10000$ ($\beta \in (3.9551, 3.9553)$) and $a = 1532/10000$, we have $\frac{1}{a} - \beta > 2.5 > 0$ and $F_3(k, a) > 0$, proving $\beta_c(3) < 3.9553$. (Numerically, the shell-ball crossing is at $\beta \approx 3.955153204279$, $a \approx 0.153243467578$, consistent with [12]; whether $\beta_c(3)$ equals this shell crossing value is not proved.)
2. Combined with Dai-Sun-Zhang (2026, Theorem 1.1, $\beta_c(2) > 4.1115$, quoted, not certified here), the unrestricted-domain threshold is strictly smaller in $d = 3$ than in $d = 2$ (a rigorous form of a drop already visible in the numerical values of [12]):
   $$\beta_c(3) < 3.9553 < 4.1115 < \beta_c(2).$$

**Proof.** On $A_{a, R_2} \subset \mathbb{R}^3$, a radial solution of $-\Delta\psi = -k^2\psi$ has the form $\psi(r) = u(r)/r$ with $u'' = k^2 u$. The inner Robin condition $-\psi'(a) = \beta\psi(a)$ is equivalent to $u'(a) = (\frac{1}{a} - \beta) u(a)$, so normalizing $u(a) = 1$ gives
$$u(r) = \cosh(k(r - a)) + \frac{\frac{1}{a} - \beta}{k}\sinh(k(r - a)).$$
When $\frac{1}{a} - \beta > 0$, both terms are strictly positive for all $r \in [a, R_2]$, so $\psi(r) > 0$ has no interior zeros; hence $-k^2$ is the **first** (ground-state) eigenvalue of the problem with inner Robin parameter $\beta$ and outer Robin parameter $\beta_{\mathrm{out}} := \psi'(R_2)/\psi(R_2) = u'(R_2)/u(R_2) - 1/R_2$. Direct algebra gives
$$\beta_{\mathrm{out}} - \beta = \frac{F_3(k, a)}{k\cosh(k\Delta) + (\frac{1}{a} - \beta)\sinh(k\Delta)}.$$
Since the denominator is strictly positive, $F_3(k, a) > 0$ implies $\beta_{\mathrm{out}} > \beta$. By strict monotonicity of the lowest Robin eigenvalue in the outer boundary parameter, decreasing the outer parameter from $\beta_{\mathrm{out}}$ to $\beta$ strictly raises the lowest eigenvalue above $-k^2 = \lambda_1^{-\beta}(B_1)$, proving $\lambda_1^{-\beta}(A_{a, R_2}) > \lambda_1^{-\beta}(B_1)$. Certificates `POS-18`, `POS-19`, and `POS-20` verify the exact rational signs at $a = 1532/10000$, $k = 49547/10000$, and $k = 49545/10000$, establishing $\beta_c(3) < 3.9553 < 4.1115 < \beta_c(2)$. $\square$

---

## 6. Proposition 5: Where a Counterexample Could Lie (Revision 2; replaces the old Theorem 5)

Revision 2 withdraws the old "Theorem 5 (Exact Conditional Reduction)". Its Part 2 asserted that Bareket's conjecture for convex domains above $\beta_{\mathrm{dist}}(d)$ holds *if and only if* every convex domain in the window satisfies a deficit inequality *or* admits a trial function with Rayleigh quotient $\le -k^2$. As the maintainer points out, this is a restatement of the conjecture, not a reduction: if the conjecture holds, the ground state of $\Omega$ is itself such a trial function (check `NEG-16` illustrates this on a Robin box factor). The displayed upper bound for $\lambda_1^{-\beta}(\Omega) - \lambda_1^{-\beta}(B_1)$ in terms of the deficit functional $\mathcal{D}_{\mathrm{curv}}$ was stated without proof in earlier versions and is withdrawn as well. What remains is the following bookkeeping statement, which only collects the excluded regions proved or cited elsewhere.

### Proposition 5 (Excluded regions)
Let $\Omega \subset \mathbb{R}^d$ be a bounded Lipschitz domain with $|\Omega| = |B_1|$, let $\beta > 0$ with $\lambda_1^{-\beta}(B_1) = -k^2$, and suppose $\lambda_1^{-\beta}(\Omega) > \lambda_1^{-\beta}(B_1)$ (a counterexample to Open Problem 3(a) for $d = 2$ and simply connected $\Omega$, or to 3(b) for convex $\Omega$). Then:
- $\beta > \beta_c(2) \approx 4.111530371727139$ in case (a) (Dai-Sun-Zhang [2, Theorem 1.1]);
- $\beta > \beta_{\mathrm{dist}}(3) \in (1.8668498, 1.8668500)$ in case (b) for $d = 3$ (Theorem 2(2)); for other $d$, only the non-explicit small-coupling range of Gavitone-Krejčiřík-Paoli [3, Theorem 1] is excluded;
- $\Omega$ is not in the neighbourhood of $B_1$ (up to translation) in which Ferone-Nitsch-Trombetti [9, Corollary 1.1] prove that the ball is a maximizer (the size $\delta$ of that neighbourhood depends on $d$ and $\beta$ and is not explicit). Theorem 1 of this package adds no exclusion beyond second order;
- $1 < \frac{|\partial\Omega|}{|\partial B_1|} < P_{\mathrm{const}}(d, \beta) = \frac{k^2}{d\beta}$ in case (a), and in case (b) the ratio also lies below the shell-refined cutoff $P_{\mathrm{shell}}(d, \beta)$ of Theorem 3(2);
- if $\Omega$ is a rectangular box, no counterexample exists (Theorem 3(1)); if $\Omega$ is $C^3$ and star-shaped, it is not a counterexample for $\beta$ beyond a domain-dependent value (Pankrashkin-Popoff [11, Corollary 3]).

**Proof.** Each item is a restatement of the cited result or theorem. $\square$

No reduction of the conjecture to a simpler condition is claimed. In particular, the parallel-coordinates trial function of [3] loses information exactly where the shell excess $\mu_1^{-\beta}(A_{R_1, R_2}) - \lambda_1^{-\beta}(B_1)$ is positive (Theorem 2(3)), and closing that gap is left open.

---

## 7. Sources Used

All sources below were directly opened and verified against primary arXiv/Crossref records:

1. D. Krejčiřík, *Spectral geometry: old questions and new answers*, arXiv:2609.28602v1 (23 Sep 2026), https://arxiv.org/abs/2609.28602 (Section 5.4, Open Problem 3).
2. G. Dai, Y. Sun, Y. Zhang, *The sharp planar threshold in Bareket's conjecture*, arXiv:2612.09325v1 (6 Dec 2026), https://arxiv.org/abs/2612.09325 (Theorem 1.1, Section 2.1).
3. N. Gavitone, D. Krejčiřík, G. Paoli, *A reverse Faber-Krahn inequality for the Robin Laplacian with negative boundary parameter: small coupling in all dimensions*, arXiv:2606.24341v1 (23 Jun 2026), https://arxiv.org/abs/2606.24341 (Theorem 1, Lemma 1).
4. P. Freitas, D. Krejčiřík, *The first Robin eigenvalue with negative boundary parameter*, Adv. Math. **280**, 322--339 (2015), https://doi.org/10.1016/j.aim.2015.04.023 (arXiv:1403.6666).
5. V. Ferone, C. Nitsch, C. Trombetti, *On the maximal mean curvature of a smooth surface*, C. R. Math. Acad. Sci. Paris **354**, 891--895 (2016), https://doi.org/10.1016/j.crma.2016.05.018.
6. P. R. S. Antunes, P. Freitas, D. Krejčiřík, *Bounds and extremal domains for Robin eigenvalues with negative boundary parameter*, Adv. Calc. Var. **10**, 357--380 (2017), https://doi.org/10.1515/acv-2015-0045 (arXiv:1605.08161).
7. D. Bucur, V. Ferone, C. Nitsch, C. Trombetti, *A sharp estimate for the first Robin-Laplacian eigenvalue with negative boundary parameter*, Atti Accad. Naz. Lincei Rend. Lincei Mat. Appl. **30**, 665--676 (2019), arXiv:1810.06108, https://arxiv.org/abs/1810.06108.
8. M. Bareket, *On an isoperimetric inequality for the first eigenvalue of a boundary value problem*, SIAM J. Math. Anal. **8**, 280--287 (1977), https://doi.org/10.1137/0508020.

Added in Revision 2 (each opened on arXiv on 2026-12-28 and checked at the cited theorem):

9. V. Ferone, C. Nitsch, C. Trombetti, *On a conjectured reverse Faber-Krahn inequality for a Steklov-type Laplacian eigenvalue*, arXiv:1307.3788v2 (2014), https://arxiv.org/abs/1307.3788 (Theorem 1.1 and Corollary 1.1: local maximality of the ball for every $\alpha < 0$ and every $n \ge 2$, among Lipschitz sets between the inner and outer $\delta$-parallel sets of the ball).
10. R. S. Laugesen, *The Robin Laplacian -- spectral conjectures, rectangular theorems*, arXiv:1905.07658v1 (2019), https://arxiv.org/abs/1905.07658 (Theorem 3.1(ii): for $\alpha < 0$ the cube and only the cube maximizes $\lambda_1$ among rectangular boxes of given volume).
11. K. Pankrashkin, N. Popoff, *Mean curvature bounds and eigenvalues of Robin Laplacians*, arXiv:1407.3087v1 (2014), https://arxiv.org/abs/1407.3087 (Theorem 1: strong-coupling asymptotics for $C^3$ domains; Theorem 2: $H_{\max} \ge (\mathrm{Vol}\,B/\mathrm{Vol}\,\Omega)^{1/\nu}$ for star-shaped $C^2$ domains; Corollary 3: large-coupling reverse Faber-Krahn for star-shaped smooth domains).
12. P. Freitas, R. S. Laugesen, *From Neumann to Steklov and beyond, via Robin: the Weinberger way*, arXiv:1810.07461v1 (2018), https://arxiv.org/abs/1810.07461 (Section 1: numerical ball-to-shell transition at $\alpha_3^* \approx -6.3757$ for unit volume and $\alpha_2^* \approx -7.2875$ for unit area).
