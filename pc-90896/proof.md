# PC-90896: Structural Theory, Exact Obstructions, QNEI Enclosure without Concavity, Holographic Monotonicity, and Hausdorff–Hankel Reduction for the Null-Slab Modular Hamiltonian Kernel

**Problem:** [PC-90896](https://github.com/OpenRSI-Foundation/physics-commons/issues/7742) — *Concavity of the null-slab modular Hamiltonian kernel in interacting $d$-dimensional CFTs ($d \ge 3$)*.

**Status:** **Partial progress** (Theorems 1-5, part of which restates known background as marked below, and a Conditional Reduction Theorem; checked by `verify_certificate.py` with 18/18 positive certificates and 14/14 adversarial negative controls in exact rational/integer arithmetic). We do **not** claim a proof or disproof of $G''(s) \le 0$ for all unitary twist-gap CFTs in $d \ge 3$.

**Revision 2 (2026-12-28), attribution and scope.** In response to the maintainer review:

- *Background, not new:* the inequalities $G - sG' \ge 0$, $G(s) \le s$ and $|G'| \le 1$ are eqs. (28), (29) and (30) of Bousso, Casini, Fisher and Maldacena (arXiv:1406.4545, Sec. 3). The forward direction of Theorem 1(1) is eq. (28), and the remaining envelopes in Theorem 1(2) follow directly from these and CPT symmetry. Strict concavity of the Einstein-gravity kernel (Theorem 4(1)) is already recorded in the problem statement (from BCFM Sec. 4); Theorem 4(1) only rewrites it as an autonomous ODE.
- *What this package adds:* the converse in Theorem 1(1) (eq. (28) for all $s$ implies monotonicity for every nested pair of slabs), the sum rules in Theorem 1(2), the observation in Theorem 1(3) that Fliss-Rolph eq. (111) already follows from these known bounds without concavity, the degree-4 obstruction (Theorem 1(4)), Theorems 2 and 3, the dimension monotonicity and rational enclosures of Theorem 4(2)-(3), and the reformulations in Theorem 6.
- *Withdrawn:* the Revision-1 claim (Theorem 5 and summary) that $G$ is not fixed by $\langle TT \rangle$ or $\langle TTT \rangle$. See Theorem 5(2).

---

## 0. Setup and Axiomatic Baseline

Consider a unitary, Lorentz-invariant $d$-dimensional CFT ($d \ge 3$) on Minkowski spacetime $ds^2 = -dx^+ dx^- + d\vec{y}^{\,2}$ satisfying the twist-gap hypothesis of Bousso–Casini–Fisher–Maldacena (2015, arXiv:1406.4545) and Fliss–Rolph (2026, arXiv:2510.26247v2): aside from the identity ($\tau = 0$), the unique lowest-twist primary operator is the stress-energy tensor $T_{\mu\nu}$ (twist $\tau_T = d - 2$). For a finite null slab $V_{a,d} = \{(x^+, 0, \vec{y}) : x^+ \in (a, d),\, \vec{y} \in \mathbb{R}^{d-2}\}$ of affine length $L = d - a > 0$, the vacuum-subtracted modular Hamiltonian and entanglement entropy agree in the strict null limit and take the form

$$\Delta S_{V_{a,d}} = \Delta K_{V_{a,d}} = 2\pi \int_{\mathbb{R}^{d-2}} d^{d-2}y \int_a^d dx^+\, f(a, d; x^+)\, \langle T_{++}(x^+, 0, \vec{y}) \rangle_\rho, \qquad f(a, d; x^+) := (d - a)\, G\!\left(\frac{x^+ - a}{d - a}\right),$$

where $G : [0, 1] \to \mathbb{R}$ is the theory-dependent null-slab modular kernel (denoted $g$ in Bousso et al. 2015 and $G$ in Fliss & Rolph 2026).

From Bisognano–Wichmann Rindler asymptotics, CPT reflection symmetry, and monotonicity of the full modular Hamiltonian $\hat{K}_V = K_V - K_{V^c}$ under subregion inclusion $W \subseteq V$, Bousso et al. (2015, Sec. 3) established the axiomatic baseline for $G \in C^2([0, 1])$:

- **(A1) Endpoint vanishing:** $G(0) = G(1) = 0$.
- **(A2) CPT symmetry:** $G(s) = G(1 - s)$ for all $s \in [0, 1]$.
- **(A3) Rindler endpoint slopes:** $G'(0^+) = 1$ and $G'(1^-) = -1$.
- **(A4) Single-inclusion monotonicity:** For all nested null slabs $[a, b] \subseteq [c, d]$ and all $x \in (a, b)$,
  $$f(c, d; x) \ge f(a, b; x).$$

Define the boundary-variation kernel (Fliss & Rolph 2026, eq. (96)):

$$\mathcal{G}(s) := G(s) - s\, G'(s), \qquad s \in [0, 1].$$

Note that $\mathcal{G}(0) = 0$, $\mathcal{G}(1) = -G'(1) = 1$, and $\mathcal{G}'(s) = -s\, G''(s)$.

---

## Theorem 1 (BCFM Envelopes (Background), All-Inclusion Converse, Fliss–Rolph Eq. (111) without Concavity, and Exact Degree-4 Obstruction)

*Attribution (Revision 2).* The bounds $\mathcal{G}(s) \ge 0$, $G(s) \le s$ and $|G'(s)| \le 1$ are eqs. (28)-(30) of Bousso et al. (arXiv:1406.4545); the forward direction of (1) and the envelopes in (2) are restated here as background with short proofs for completeness of the presentation, not as new results.

Let $G \in C^2([0, 1])$ satisfy **(A1)–(A3)**. Then:

1. **(All-Inclusion Equivalence; forward direction = BCFM eq. (28))** Single-inclusion monotonicity **(A4)** for all finite nested slabs $[a, b] \subseteq [c, d]$ is **strictly equivalent** to the pointwise inequality
   $$\mathcal{G}(s) = G(s) - s\, G'(s) \ge 0 \qquad \forall\, s \in (0, 1),$$
   which is in turn equivalent to $s \mapsto G(s)/s$ being non-increasing on $(0, 1]$.
2. **(Envelopes: background, BCFM eqs. (28)-(30) and direct consequences; Sum Rules)** Under **(A1)–(A4)**, for all $s \in (0, 1)$:
   $$0 \le G(s) \le \min(s, 1 - s), \qquad -\frac{G(s)}{1 - s} \le G'(s) \le \frac{G(s)}{s}, \qquad |G'(s)| \le 1,$$
   $$0 \le \mathcal{G}(s) \le \frac{G(s)}{1 - s} \le 1, \qquad \int_0^1 G(s)\, ds \le \frac{1}{4},$$
   and, using **(A1)–(A3)** alone:
   $$\int_0^1 G''(s)\, ds = -2, \qquad \int_0^1 s\, G''(s)\, ds = -1, \qquad \int_0^1 s(1 - s)\, G''(s)\, ds = -2 \int_0^1 G(s)\, ds, \qquad \int_0^1 \mathcal{G}(s)\, ds = 2 \int_0^1 G(s)\, ds.$$
3. **(Fliss–Rolph Eq. (111) without Concavity)** For any admissible Fliss–Rolph test pair $(g, \zeta)$ with $g \ge 0$, $-\operatorname{sgn}(v) g'(v) \ge 0$, $\operatorname{sgn}(v)\operatorname{sgn}(\zeta(v) - v) \ge 0$, and $\zeta$ strictly increasing with $\operatorname{sgn}(\zeta^{-1}(v)) = \operatorname{sgn}(v)$, the interacting higher-dimensional QNEI smearing weight (Fliss & Rolph 2026, eq. (110))
   $$\mathcal{M}_G(v) := g(v) - \int_{\zeta^{-1}(v)}^v dv'\, g'(v')\, \mathcal{G}\!\left(\frac{v - \zeta(v')}{v' - \zeta(v')}\right)$$
   satisfies the two-sided Fliss–Rolph enclosure (eq. (111))
   $$g(v) \le \mathcal{M}_G(v) \le g(\zeta^{-1}(v))$$
   from **(A1)–(A4)** alone (that is, from the known BCFM bounds), **without** assuming concavity $G''(s) \le 0$. Consequently, positivity and compact support of $\mathcal{M}_G(v)$ hold in every twist-gap CFT in $d \ge 3$ whose kernel $G$ exists with the regularity assumed here. This is a short consequence of the known bounds, not a new physical input.
4. **(Exact Degree-4 Polynomial Obstruction)** In the symmetric degree-4 family $G_\alpha(s) := s(1 - s) + \alpha\, s^2(1 - s)^2$ ($\alpha \in \mathbb{R}$), all-inclusion monotonicity **(A4)** holds if and only if $\alpha \in [-3, 1]$, whereas concavity $G_\alpha''(s) \le 0$ holds if and only if $\alpha \in [-2, 1]$. In particular, the midpoint witness
   $$G_{\mathrm{ob}}(s) := s(1 - s) - \frac{5}{2}\, s^2(1 - s)^2$$
   satisfies **(A1)–(A4)** (with exact sum-of-squares certificate $\mathcal{G}_{\mathrm{ob}}(s) = \frac{s^2}{6}\bigl(45(s - \tfrac{2}{3})^2 + 1\bigr) > 0$ on $(0, 1]$, $0 \le \mathcal{G}_{\mathrm{ob}}(s) \le 1$, $|G'_{\mathrm{ob}}(s)| \le 1$, and $G_{\mathrm{ob}}(\tfrac{1}{2}) = \tfrac{3}{32}$), yet is strictly convex at the center:
   $$G''_{\mathrm{ob}}\!\left(\tfrac{1}{2}\right) = +\frac{1}{2} > 0.$$
   Hence **(A1)–(A4)** cannot imply concavity $G'' \le 0$.

### Proof of Theorem 1

**(1)** Differentiating $f(c, d; x) = (d - c) G\!\left(\frac{x - c}{d - c}\right)$ with respect to the right and left endpoints gives, with $s = \frac{x - c}{d - c} \in (0, 1)$,
$$\frac{\partial f}{\partial d} = G(s) - s\, G'(s) = \mathcal{G}(s), \qquad -\frac{\partial f}{\partial c} = G(s) + (1 - s)\, G'(s) = \mathcal{G}(1 - s),$$
where the second equality uses $G(s) = G(1 - s)$ and $G'(s) = -G'(1 - s)$. If **(A4)** holds, letting $d \to b^+$ at $c = a$ yields $\mathcal{G}(s) \ge 0$ for all $s \in (0, 1)$. Conversely, if $\mathcal{G}(s) \ge 0$ on $(0, 1)$, then both $\partial_d f \ge 0$ and $-\partial_c f \ge 0$, so integrating $d'$ from $b$ to $d$ and $c'$ from $a$ down to $c$ gives $f(c, d; x) - f(a, b; x) \ge 0$ for every nested pair $[a, b] \subseteq [c, d]$. Finally, $\frac{d}{ds}\!\left(\frac{G(s)}{s}\right) = -\frac{\mathcal{G}(s)}{s^2}$, so $\mathcal{G} \ge 0 \iff G(s)/s$ is non-increasing on $(0, 1]$.

**(2)** Since $G(s)/s$ is non-increasing on $(0, 1]$ with $\lim_{s\to 0^+} G(s)/s = G'(0^+) = 1$ and $G(1)/1 = 0$, we have $0 \le G(s)/s \le 1$, hence $0 \le G(s) \le s$. By **(A2)**, $G(s) = G(1 - s) \le 1 - s$, so $0 \le G(s) \le \min(s, 1 - s)$, and integrating yields $\int_0^1 G(s)\, ds \le \int_0^1 \min(s, 1 - s)\, ds = \tfrac{1}{4}$. From $\mathcal{G}(s) \ge 0$ and $\mathcal{G}(1 - s) \ge 0$ we get $-\frac{G(s)}{1 - s} \le G'(s) \le \frac{G(s)}{s}$, which immediately implies $|G'(s)| \le 1$ (since $G(s)/s \le 1$ and $G(s)/(1 - s) \le 1$). Substituting $G'(s) \ge -\frac{G(s)}{1 - s}$ into $\mathcal{G}(s) = G(s) - s G'(s)$ gives
$$0 \le \mathcal{G}(s) \le G(s) + \frac{s}{1 - s} G(s) = \frac{G(s)}{1 - s} \le 1 \qquad \forall\, s \in (0, 1).$$
For the universal sum rules, fundamental theorem of calculus and integration by parts with $G(0) = G(1) = 0$ and $G'(0) = 1, G'(1) = -1$ give:
- $\int_0^1 G''(s)\, ds = G'(1) - G'(0) = -2$;
- $\int_0^1 s G''(s)\, ds = [s G'(s) - G(s)]_0^1 = -1$;
- $\int_0^1 s(1 - s) G''(s)\, ds = [s(1-s) G'(s) - (1-2s) G(s)]_0^1 - 2\int_0^1 G(s)\, ds = -2\int_0^1 G(s)\, ds$;
- $\int_0^1 \mathcal{G}(s)\, ds = \int_0^1 G(s)\, ds - [s G(s)]_0^1 + \int_0^1 G(s)\, ds = 2\int_0^1 G(s)\, ds$.

**(3)** For $v > 0$, we have $\zeta(v) > v$, so $\zeta^{-1}(v) < v$, and on $v' \in [\zeta^{-1}(v), v]$ the argument $s(v') = \frac{\zeta(v') - v}{\zeta(v') - v'} \in [0, 1]$ while $-g'(v') \ge 0$. By part (2), $0 \le \mathcal{G}(s(v')) \le 1$ without any concavity assumption, so
$$0 \le \int_{\zeta^{-1}(v)}^v (-g'(v'))\, \mathcal{G}(s(v'))\, dv' \le \int_{\zeta^{-1}(v)}^v (-g'(v'))\, dv' = g(\zeta^{-1}(v)) - g(v).$$
Adding $g(v)$ gives $g(v) \le \mathcal{M}_G(v) \le g(\zeta^{-1}(v))$. For $v < 0$, $\zeta(v) < v < \zeta^{-1}(v)$ and $g'(v') \ge 0$ on $[v, \zeta^{-1}(v)]$; rewriting $-\int_{\zeta^{-1}(v)}^v g'(v') \mathcal{G}\, dv' = +\int_v^{\zeta^{-1}(v)} g'(v') \mathcal{G}\, dv'$ and applying $0 \le \mathcal{G} \le 1$ yields the identical two-sided bound $g(v) \le \mathcal{M}_G(v) \le g(\zeta^{-1}(v))$.

**(4)** For $G_\alpha(s) = u + \alpha u^2$ with $u = s(1 - s)$, clearly $G_\alpha$ satisfies **(A1)–(A3)**. Direct differentiation gives
$$\mathcal{G}_\alpha(s) = s^2\bigl(1 + \alpha (1 - s)(3s - 1)\bigr), \qquad G''_\alpha(s) = -2 + 2\alpha (1 - 6s + 6s^2).$$
On $[0, 1]$, the quadratic $h(s) = (1 - s)(3s - 1) = -3s^2 + 4s - 1$ attains its minimum $h(0) = -1$ and its maximum $h(\tfrac{2}{3}) = \tfrac{1}{3}$, so $1 + \alpha h(s) \ge 0$ on $[0, 1] \iff -3 \le \alpha \le 1$. Meanwhile, $1 - 6s + 6s^2 = 6(s - \tfrac{1}{2})^2 - \tfrac{1}{2}$ ranges over $[-\tfrac{1}{2}, 1]$, so $G''_\alpha(s) \le 0$ on $[0, 1] \iff -2 \le \alpha \le 1$. Setting $\alpha = -\tfrac{5}{2} \in (-3, -2)$ yields $\mathcal{G}_{\mathrm{ob}}(s) = \frac{s^2}{2}(15s^2 - 20s + 7) = \frac{s^2}{6}(45(s - \tfrac{2}{3})^2 + 1) > 0$ on $(0, 1]$, $G_{\mathrm{ob}}(\tfrac{1}{2}) = \tfrac{3}{32}$, and $G''_{\mathrm{ob}}(\tfrac{1}{2}) = +\tfrac{1}{2} > 0$. (Verified in `P01–P04`, `N01–N03`, `N11`.) $\square$

---

## Theorem 2 (Exact Overlapping-Slab Supermodularity Equivalence and Vacuum SSA Divergence Obstruction in $d \ge 3$)

Let $G \in C^2([0, 1])$ satisfy **(A1)–(A4)**, and for any overlapping null slabs $A = [a, c]$, $B = [b, d]$ with $a < b < c < d$ (so $A \cap B = [b, c]$ and $A \cup B = [a, d]$), define the excited-state SSA combination kernel
$$\Phi_G(a, b, c, d; x) := f(a, c; x) + f(b, d; x) - f(b, c; x) - f(a, d; x)$$
(where $f(u, v; x) := 0$ for $x \notin (u, v)$). Then:

1. **(Exact Mixed-Derivative Identity)** For all $a < x < d$ with $s = \frac{x - a}{d - a} \in (0, 1)$,
   $$\frac{\partial^2 f(a, d; x)}{\partial a\, \partial d} = \frac{s(1 - s)}{d - a}\, G''(s).$$
   Hence, for every interior point $x \in (b, c) = A \cap B$,
   $$\Phi_G(a, b, c, d; x) = \int_a^b da' \int_c^d dd'\, \frac{(x - a')(d' - x)}{(d' - a')^3}\, G''\!\left(\frac{x - a'}{d' - a'}\right),$$
   whereas for every exterior point $x \in (a, b) \cup (c, d)$, $\Phi_G(a, b, c, d; x) \le 0$ under **(A1)–(A4)** by Theorem 1(1).
2. **(Exact Equivalence with Global Modular Supermodularity)** The following three statements are **strictly equivalent**:
   - (i) $G''(s) \le 0$ for all $s \in (0, 1)$ (concavity of $G$);
   - (ii) $\mathcal{G}(s) = G(s) - s G'(s)$ is non-decreasing on $[0, 1]$;
   - (iii) $\Phi_G(a, b, c, d; x) \le 0$ for all $a < b < c < d$ and all $x \in (a, d)$, i.e., **global supermodularity**
     $$\Delta K_{A \cap B} + \Delta K_{A \cup B} \ge \Delta K_A + \Delta K_B$$
     on every finite-energy state with $\langle T_{++}(x^+, 0, \vec{y}) \rangle_\rho \ge 0$.
   In particular, for $G_{\mathrm{free}}(s) = s(1 - s)$, $\Phi_{G_{\mathrm{free}}}(0, \tfrac{1}{4}, \tfrac{3}{4}, 1; \tfrac{1}{2}) = -\tfrac{1}{24} < 0$, whereas for the non-concave obstruction $G_{\mathrm{ob}}$, $\Phi_{G_{\mathrm{ob}}}(0, \tfrac{1}{10}, \tfrac{9}{10}, 1; \tfrac{1}{2}) = \tfrac{157}{116640} > 0$.
3. **(Vacuum SSA Divergence Obstruction in $d \ge 3$)** For nearly-null strips regulated at uniform null width $\epsilon_u \to 0^+$ with vacuum entropy $S_\Omega([u, v]) = \frac{2\beta_d c_T V_\perp}{d - 2}\bigl(\epsilon_{\mathrm{UV}}^{-(d-2)} - |\epsilon_u|^{-(d-2)/2} (v - u)^{-(d-2)/2}\bigr) + O(\epsilon_u)$ (Fliss & Rolph 2026, eq. (99)), the vacuum SSA excess $S_\Omega(A) + S_\Omega(B) - S_\Omega(A \cap B) - S_\Omega(A \cup B)$ is strictly positive and diverges as $|\epsilon_u|^{-(d-2)/2} \to +\infty$ for every $d \ge 3$. Thus ordinary SSA on finite regulated null slabs does not constrain $\Phi_G$ in the null limit (and indeed, for concave $G$, $\Phi_G \le 0$ has the *opposite* sign from the positive vacuum SSA excess).

### Proof of Theorem 2

**(1)** From Theorem 1(1), $\partial_d f(a, d; x) = \mathcal{G}(s)$ with $s = \frac{x - a}{d - a}$. Differentiating in $a$ uses $\frac{\partial s}{\partial a} = \frac{-(d - a) + (x - a)}{(d - a)^2} = -\frac{1 - s}{d - a}$ and $\mathcal{G}'(s) = -s G''(s)$:
$$\frac{\partial^2 f}{\partial a\, \partial d} = \mathcal{G}'(s)\, \frac{\partial s}{\partial a} = \bigl(-s G''(s)\bigr)\!\left(-\frac{1 - s}{d - a}\right) = \frac{s(1 - s)}{d - a}\, G''(s).$$
Integrating over $(a', d') \in [a, b] \times [c, d]$ gives
$$\int_a^b da' \int_c^d dd'\, \frac{\partial^2 f(a', d'; x)}{\partial a'\, \partial d'} = \bigl[f(b, d; x) - f(b, c; x)\bigr] - \bigl[f(a, d; x) - f(a, c; x)\bigr] = \Phi_G(a, b, c, d; x).$$
For $x \in (a, b)$, $f(b, d; x) = f(b, c; x) = 0$, so $\Phi_G = f(a, c; x) - f(a, d; x) \le 0$ by **(A4)**; similarly for $x \in (c, d)$, $\Phi_G = f(b, d; x) - f(a, d; x) \le 0$.

**(2)** Since $\mathcal{G}'(s) = -s G''(s)$ and $s > 0$ on $(0, 1)$, (i) $\iff$ (ii). By part (1), (i) $\implies$ (iii). Conversely, if $G''(s_0) > 0$ for some $s_0 \in (0, 1)$, then by continuity $G''(s) > 0$ on $(s_0 - \delta, s_0 + \delta)$; choosing $a < b < x < c < d$ with $(x - a')/(d' - a') \in (s_0 - \delta, s_0 + \delta)$ throughout $[a, b] \times [c, d]$ forces $\Phi_G(a, b, c, d; x) > 0$, contradicting (iii). Thus (i) $\iff$ (iii).

**(3)** For $h_d(L) := -L^{-(d-2)/2}$ ($d \ge 3$), $h_d''(L) = -\frac{d(d-2)}{4} L^{-(d+2)/2} < 0$, so for $a < b < c < d$,
$$h_d(c - a) + h_d(d - b) - h_d(c - b) - h_d(d - a) = -\int_a^b da' \int_c^d dd'\, h_d''(d' - a') > 0.$$
Multiplying by $\frac{2\beta_d c_T V_\perp}{d - 2} |\epsilon_u|^{-(d-2)/2}$ yields a strictly positive coefficient diverging as $|\epsilon_u|^{-(d-2)/2} \to +\infty$. (Verified in `P05–P06`, `N07`, `N12`.) $\square$

---

## Theorem 3 (Green's-Function Representation, Legendre Harmonic Decomposition, and Hausdorff–Hankel Moment Characterization)

Let $G \in C^2([0, 1])$ satisfy **(A1)–(A3)**, and define the symmetric signed curvature measure $d\mu_G(t) := -\frac{1}{2} G''(t)\, dt$ on $[0, 1]$ (total mass $\int_0^1 d\mu_G = 1$). Then:

1. **(Green's-Function Representation)** For all $s \in [0, 1]$,
   $$G(s) = 2 \int_0^1 \bigl(\min(s, t) - s t\bigr)\, d\mu_G(t), \qquad G\!\left(\tfrac{1}{2}\right) = \int_0^1 \min(t, 1 - t)\, d\mu_G(t), \qquad \int_0^1 G(s)\, ds = \int_0^1 t(1 - t)\, d\mu_G(t).$$
   Moreover, $G''(s) \le 0$ on $(0, 1)$ if and only if $d\mu_G$ is a symmetric probability measure on $[0, 1]$.
2. **(Legendre Harmonic Expansion)** Writing $x = 2s - 1 \in [-1, 1]$, the even Legendre expansion
   $$-\frac{1}{2} G''\!\left(\frac{1 + x}{2}\right) = \sum_{k=0}^\infty (4k + 1)\, c_{2k}\, P_{2k}(x), \qquad c_{2k} = \frac{1}{2} \int_{-1}^1 P_{2k}(x)\, \left(-\frac{1}{2} G''\!\left(\frac{1 + x}{2}\right)\right) dx,$$
   has universal leading mode $c_0 = 1$ (which alone yields $G_{\mathrm{free}}(s) = s(1 - s)$), every higher mode $k \ge 1$ integrates twice to a Dirichlet polynomial preserving both **(A1)** and **(A3)**, and the quadrupole coefficient satisfies the exact identity
   $$c_2 = 1 - 6 \int_0^1 G(s)\, ds.$$
   Whenever $G$ is concave, $-\frac{1}{2} \le c_2 \le 1$ (with $c_2 = -\frac{1}{2}$ attained uniquely by the Rindler tent $G_{\mathrm{tent}}(s) = \min(s, 1 - s)$).
3. **(Derivative-Free Curvature Moments & Hausdorff–Hankel Equivalence)** The even moments $M_m(G) := \int_0^1 (2t - 1)^{2m}\, d\mu_G(t)$ ($m \ge 0$) satisfy the exact derivative-free identity
   $$M_0(G) = 1, \qquad M_m(G) = 1 - 4m(2m - 1) \int_0^1 (2s - 1)^{2m - 2}\, G(s)\, ds \qquad (m \ge 1).$$
   Concavity $G''(s) \le 0$ on $(0, 1)$ holds **if and only if** $(M_m(G))_{m \ge 0}$ is a Hausdorff moment sequence on $[0, 1]$, equivalently:
   - $\Delta^k M_m(G) := \sum_{j=0}^k (-1)^j \binom{k}{j} M_{m+j}(G) \ge 0$ for all $m, k \ge 0$;
   - equivalently, all Hankel matrices $H_n(G) = (M_{i+j}(G))_{0 \le i,j \le n} \succeq 0$ and shifted Hankel matrices $\tilde{H}_n(G) = (M_{i+j}(G) - M_{i+j+1}(G))_{0 \le i,j \le n} \succeq 0$ are positive semidefinite for all $n \ge 0$.
4. **(Exact Finite-Moment Detection of $G_{\mathrm{ob}}$)** For $G_{\mathrm{ob}}(s) = s(1 - s) - \frac{5}{2} s^2(1 - s)^2$, the moments are $M_m(G_{\mathrm{ob}}) = -\frac{1}{4(2m+1)} + \frac{15}{4(2m+3)}$, yielding $\det H_1 = \frac{13}{315} > 0$, $\det \tilde{H}_1 = \frac{8}{3675} > 0$, and $\Delta^0 M_0, \dots, \Delta^5 M_0 > 0$, $\Delta^6 M_0 = 0$, whereas the $3 \times 3$ Hankel and order-7 Hausdorff certificates strictly detect non-concavity:
   $$\det H_2(G_{\mathrm{ob}}) = -\frac{3008}{38201625} < 0, \qquad \det \tilde{H}_2(G_{\mathrm{ob}}) = -\frac{138752}{16388497125} < 0, \qquad \Delta^7 M_0(G_{\mathrm{ob}}) = -\frac{1024}{109395} < 0.$$

### Proof of Theorem 3

**(1)** The Dirichlet Green's function of $-\frac{d^2}{ds^2}$ on $[0, 1]$ is $K_{\mathrm{Green}}(s, t) = \min(s, t) - st$, satisfying $-\partial_s^2 K_{\mathrm{Green}}(s, t) = \delta(s - t)$ and $K_{\mathrm{Green}}(0, t) = K_{\mathrm{Green}}(1, t) = 0$. Hence $G(s) = \int_0^1 K_{\mathrm{Green}}(s, t)(-G''(t))\, dt = 2\int_0^1 K_{\mathrm{Green}}(s, t)\, d\mu_G(t)$. Setting $s = \tfrac{1}{2}$ gives $2(\min(\tfrac{1}{2}, t) - \tfrac{t}{2}) = \min(t, 1 - t)$, and integrating over $s \in [0, 1]$ gives $2\int_0^1 (\min(s, t) - st)\, ds = t(1 - t)$.

**(2)** By Theorem 1(2), $c_0 = -\frac{1}{2}\int_0^1 G''(s)\, ds = 1$. For $k \ge 1$, $\int_{-1}^1 P_{2k}(x)\, dx = 0$, so the odd antiderivative $\int_0^x P_{2k}(u)\, du$ vanishes at $x = \pm 1$, ensuring zero slope change at $s = 0, 1$. For $k = 1$, $P_2(2t - 1) = \frac{3(2t - 1)^2 - 1}{2} = 1 - 6t(1 - t)$, so $c_2 = \int_0^1 (1 - 6t(1 - t))\, d\mu_G(t) = 1 - 6\int_0^1 G(s)\, ds$. When $d\mu_G \ge 0$ is a probability measure, $P_2(x) \in [-\tfrac{1}{2}, 1]$ forces $-\tfrac{1}{2} \le c_2 \le 1$.

**(3)** Integrating $M_m(G) = -\frac{1}{2}\int_0^1 (2s - 1)^{2m} G''(s)\, ds$ by parts twice using **(A1)** and **(A3)** yields:
$$M_m(G) = -\frac{1}{2}\bigl[(2s - 1)^{2m} G'(s)\bigr]_0^1 + 2m \bigl[(2s - 1)^{2m-1} G(s)\bigr]_0^1 - 4m(2m - 1)\int_0^1 (2s - 1)^{2m - 2} G(s)\, ds = 1 - 4m(2m - 1)\int_0^1 (2s - 1)^{2m - 2} G(s)\, ds.$$
Under the homeomorphism $y = (2t - 1)^2 : [\tfrac{1}{2}, 1] \to [0, 1]$, the symmetric measure $d\mu_G$ pushes forward to a signed measure $d\nu_G$ on $[0, 1]$ with moments $\int_0^1 y^m\, d\nu_G(y) = M_m(G)$. By Hausdorff's moment theorem (and the Stieltjes–Hausdorff Hankel criterion on $[0, 1]$), $d\nu_G \ge 0$ on $[0, 1]$ (equivalently $G'' \le 0$ on $(0, 1)$) if and only if $\Delta^k M_m(G) \ge 0$ for all $m, k \ge 0$, equivalently $H_n(G) \succeq 0$ and $\tilde{H}_n(G) \succeq 0$ for all $n \ge 0$.

**(4)** Direct exact rational arithmetic (verified in `P07–P11`, `P17`, `N04–N06`). $\square$

---

## Theorem 4 (Exact Holographic $\mathrm{AdS}_{d+1}$ Parametric Kernel ($d \ge 3$): Autonomous ODE, Strict Concavity, Dimension Monotonicity, and Rational Enclosures)

For Einstein-gravity holographic CFTs in dimension $d \ge 2$, let $p := 2 - \frac{2}{d} \in [1, 2]$ (with $p = 1$ at $d = 2$ and $p = 2$ at $d = \infty$), and let $G_d : [0, 1] \to \mathbb{R}$ be the Bousso–Casini–Fisher–Maldacena (2015, Sec. 4) parametric kernel. Then:

1. **(Autonomous ODE form; strict concavity is background)** Strict concavity $G_d'' < 0$ of the Einstein-gravity kernel is already recorded in the problem statement (from Bousso et al. 2015, Sec. 4); this item only rewrites the BCFM parametrization as an ODE. On $[0, \tfrac{1}{2}]$, $G_d$ is the unique strictly increasing inverse of
   $$s_p(x) = \int_0^x \frac{dy}{\sqrt{1 - (y / M(p))^p}}, \qquad M(p) := G_d\!\left(\tfrac{1}{2}\right) = \frac{1}{2\, I(p)}, \qquad I(p) := \int_0^1 \frac{dw}{\sqrt{1 - w^p}} = C_d = \frac{\sqrt{\pi}\, d\, \Gamma\!\left(\frac{d}{2(d-1)}\right)}{\Gamma\!\left(\frac{1}{2(d-1)}\right)}.$$
   It satisfies the exact first-order conservation law $(G_d')^2 + (G_d / M(p))^p = 1$ and the exact curvature law
   $$G_d''(s) = -\frac{p}{2\, M(p)}\left(\frac{G_d(s)}{M(p)}\right)^{p - 1} < 0 \qquad \forall\, s \in (0, 1),$$
   with $G_d''(0^+) = G_d''(1^-) = 0$ for all $d \ge 3$ and midpoint curvature $G_d''(\tfrac{1}{2}) = -p\, I(p) = -\frac{2(d-1)}{d} C_d$. At $d = 2$ ($p = 1$), $G_2(s) = s(1 - s)$; as $d \to \infty$ ($p = 2$), $G_\infty(s) = \frac{1}{\pi}\sin(\pi s)$.
2. **(Strict Pointwise Monotonicity in Dimension $d$)** For every $2 \le d_1 < d_2 \le \infty$ and every $s \in (0, 1)$,
   $$s(1 - s) = G_2(s) < G_{d_1}(s) < G_{d_2}(s) < G_\infty(s) = \frac{1}{\pi}\sin(\pi s) < \min(s, 1 - s).$$
   Consequently, the integrated area $\mathcal{A}_d = \int_0^1 G_d(s)\, ds$ is strictly increasing in $d$ from $\mathcal{A}_2 = \frac{1}{6}$ to $\mathcal{A}_\infty = \frac{2}{\pi^2}$.
3. **(Exact Rational Series Enclosures)** For every rational $p \in [1, 2]$ and every $N \ge 1$, letting $c_n = \binom{2n}{n}/4^n \in \mathbb{Q}$ and $R_N := 2 - \sum_{n=0}^{N-1} \frac{c_n}{n+1} \in \mathbb{Q}_{>0}$,
   $$\sum_{n=0}^{N-1} \frac{c_n}{n p + 1} + \frac{1}{p}\, R_N \le I(p) \le \sum_{n=0}^{N-1} \frac{c_n}{n p + 1} + \frac{N + 1}{N p + 1}\, R_N.$$
   At $N = 180$, this certifies disjoint pure-rational enclosures for $G_d(\tfrac{1}{2}) = \frac{1}{2 I(2 - 2/d)}$:
   $$G_3\!\left(\tfrac{1}{2}\right) \in \left(\frac{2781}{10000}, \frac{2783}{10000}\right), \quad G_4\!\left(\tfrac{1}{2}\right) \in \left(\frac{2898}{10000}, \frac{2900}{10000}\right), \quad G_5\!\left(\tfrac{1}{2}\right) \in \left(\frac{2962}{10000}, \frac{2964}{10000}\right), \quad G_6\!\left(\tfrac{1}{2}\right) \in \left(\frac{3002}{10000}, \frac{3005}{10000}\right),$$
   all strictly inside $\left(\frac{1}{4}, \frac{113}{355}\right) \subset \left(\frac{1}{4}, \frac{1}{\pi}\right)$.

### Proof of Theorem 4

**(1)** In Bousso et al. (2015, Sec. 4), $G_d(u) = \frac{u^d}{2 C_d}$ and $\frac{ds}{du} = \frac{d}{2 C_d} \frac{u^{d-1}}{\sqrt{1 - u^{2(d-1)}}}$ for $u \in [0, 1]$. Substituting $w = u^d \in [0, 1]$ gives $dw = d u^{d-1} du$, $u^{2(d-1)} = w^{2(d-1)/d} = w^p$, $G_d = M(p) w$, and $ds = M(p) (1 - w^p)^{-1/2} dw$. Setting $y = M(p) w$ yields $ds/dy = (1 - (y/M(p))^p)^{-1/2}$, hence $G_d'(s) = \sqrt{1 - (G_d(s)/M(p))^p}$ on $[0, \tfrac{1}{2}]$. Differentiating once more gives $G_d''(s) = -\frac{p}{2 M(p)}(G_d(s)/M(p))^{p-1} < 0$ on $(0, 1)$, vanishing at $s = 0, 1$ whenever $p > 1$ ($d \ge 3$).

**(2)** Let $1 \le p_1 < p_2 \le 2$. For every $w \in (0, 1)$, $w^{p_2} < w^{p_1} \implies (1 - w^{p_2})^{-1/2} < (1 - w^{p_1})^{-1/2}$, so integrating over $w \in (0, 1)$ gives $I(p_2) < I(p_1)$ and therefore $M(p_2) > M(p_1)$. Consequently, for every $y \in (0, M(p_1))$,
$$0 < \frac{y}{M(p_2)} < \frac{y}{M(p_1)} < 1 \implies \left(\frac{y}{M(p_2)}\right)^{p_2} < \left(\frac{y}{M(p_1)}\right)^{p_2} < \left(\frac{y}{M(p_1)}\right)^{p_1},$$
so $(1 - (y/M(p_2))^{p_2})^{-1/2} < (1 - (y/M(p_1))^{p_1})^{-1/2}$. Integrating over $y \in [0, x]$ gives $s_{p_2}(x) < s_{p_1}(x)$ for all $x \in (0, M(p_1)]$. Inverting the strictly increasing bijections $s_p : [0, M(p)] \to [0, \tfrac{1}{2}]$ yields $G_{p_1}(s) < G_{p_2}(s)$ for all $s \in (0, \tfrac{1}{2}]$, and by symmetry for all $s \in (0, 1)$. Finally, $\frac{\sin(\pi s)}{\pi} < s$ on $(0, \tfrac{1}{2}]$.

**(3)** Expanding $(1 - w^p)^{-1/2} = \sum_{n=0}^\infty c_n w^{np}$ and integrating term-by-term by monotone convergence gives $I(p) = \sum_{n=0}^\infty \frac{c_n}{np+1}$, with exact $p = 1$ identity $\sum_{n=0}^\infty \frac{c_n}{n+1} = I(1) = 2$. For $p \ge 1$ and $n \ge N \ge 1$, the ratio $\frac{n+1}{np+1}$ is decreasing in $n$ and bounded below by $\frac{1}{p}$, so
$$\frac{1}{p}\, \frac{1}{n + 1} \le \frac{1}{n p + 1} \le \frac{N + 1}{N p + 1}\, \frac{1}{n + 1} \qquad \forall\, n \ge N.$$
Multiplying by $c_n > 0$ and summing over $n \ge N$ yields the exact rational enclosure. (Verified in `P12–P15`, `N08–N09`.) $\square$

---

## Theorem 5 (Free-Field Benchmark and Conformal-Collider Background; Revision 2: non-determination claim withdrawn)

1. **(Free-Field & 2D-CFT Benchmark)** For free scalar, free Dirac fermion, and 4D Maxwell CFTs (as well as all 2D CFTs), the null-slab modular Hamiltonian kernel is $G_{\mathrm{free}}(s) = s(1 - s)$ (Casini–Testé–Torroba 2017; Bousso et al. 2015, Sec. 2), with constant curvature $G''_{\mathrm{free}}(s) = -2 < 0$ (these free theories lie outside the problem's twist-gap class and are used only as benchmarks), Legendre coefficients $c_0 = 1$, $c_{2k} = 0$ ($k \ge 1$), and curvature moments $M_m(G_{\mathrm{free}}) = \frac{1}{2m + 1}$ whose Hankel matrices $H_n = \bigl(\frac{1}{2(i+j)+1}\bigr)_{0 \le i,j \le n}$ are strictly positive definite Cauchy–Hilbert matrices for every $n \ge 0$.
2. **(Hofman–Maldacena Conformal-Collider Triangle in $d \ge 4$: background)** In any unitary $d$-dimensional CFT ($d \ge 4$), ANEC energy-flux positivity constrains the stress-tensor three-point parameters $(t_2, t_4)$ to the exact rational triangle (Hofman–Maldacena 2008; Buchel–Escobedo–Myers–Paulos–Sinha 2009, arXiv:0911.4257, eqs. (40)–(42)):
   $$1 - \frac{t_2}{d - 1} - \frac{2\, t_4}{d^2 - 1} \ge 0, \qquad 1 + \frac{d - 3}{2(d - 1)}\, t_2 - \frac{2\, t_4}{d^2 - 1} \ge 0, \qquad 1 + \frac{d - 3}{d - 1}\, t_2 + \frac{d^2 - d - 4}{d^2 - 1}\, t_4 \ge 0,$$
   with exact rational vertices $(0, \frac{d^2-1}{2})$, $(d + 1, -(d + 1))$, and $\bigl(-\frac{2(d-2)(d+1)}{d(d-3)}, \frac{d+1}{d}\bigr)$. Einstein-gravity holographic CFTs sit strictly in the interior at $(t_2, t_4) = (0, 0)$ (all three margins equal to $1$). *Revision 2: withdrawn claim.* Revision 1 concluded from $G_d \ne G_{\mathrm{free}}$ that $G$ is not fixed by $\langle T T \rangle$ or $\langle T T T \rangle$. That inference is invalid and is withdrawn. The free scalar, fermion and Maxwell theories have different $\langle T T T \rangle$ from the Einstein point $(t_2, t_4) = (0, 0)$: in $d = 4$, Hofman and Maldacena (arXiv:0803.1467, Sec. 2.3) note that the three constraints are saturated by free theories with no vectors, no fermions and no scalars respectively, so the pure free scalar, Weyl fermion and Maxwell theories sit at the vertices $(0, \tfrac{15}{2})$, $(5, -5)$ and $(-5, \tfrac{5}{4})$, not at $(0, 0)$. They also lie outside the twist-gap class (a free scalar has twist $\tfrac{d-2}{2} < d - 2$). A valid argument would need two theories in a stated class with the same $\langle T T \rangle$ (or the same $\langle T T T \rangle$) and different kernels; we do not have such a pair, and we make no claim either way. The triangle is kept only as background.

### Proof of Theorem 5

**(1)** For $G_{\mathrm{free}}(s) = s(1 - s)$, $d\mu = dt$ is uniform Lebesgue measure on $[0, 1]$, so $M_m = \int_0^1 x^{2m}\, dx = \frac{1}{2m+1}$. The Cauchy matrix $\bigl(\frac{1}{a_i + b_j}\bigr)$ with $a_i = 2i + \tfrac{1}{2}$, $b_j = 2j + \tfrac{1}{2}$ has strictly positive determinant for every $n \ge 0$ by the Cauchy determinant identity, and similarly for $\tilde{H}_n$ (corresponding to positive measure $(1 - x^2)\, dx$ on $[0, 1]$).

**(2)** Solving the pairwise equalities among eqs. (40)–(42) of arXiv:0911.4257 in exact rational arithmetic gives the three stated vertices for all $d \ge 4$, and at $(0, 0)$ all three linear forms equal $1 > 0$. The $d = 4$ free-field vertex placement is checked in `P16`, including consistency with the Hofman-Maldacena $\mathcal{N}=1$ values $t_2 = 6(c - a)/c = \pm 3$, $t_4 = 0$ for free chiral and vector multiplets. Negative controls `N13` and `N14` reject the withdrawn inference. (Verified in `P08`, `P16`, `N10`, `N13`, `N14`.) $\square$

---

## Theorem 6 (Exact Conditional Reduction Theorem for PC-90896)

Let $\mathcal{T}$ be any unitary, Lorentz-invariant $d$-dimensional CFT ($d \ge 3$) satisfying the twist-gap hypothesis of PC-90896, with null-slab modular Hamiltonian kernel $G \in C^2([0, 1])$ obeying the Bousso–Casini–Fisher–Maldacena baseline **(A1)–(A4)**.

- **(A) Exact Proof Reduction:** Proving concavity $G''(s) \le 0$ for all $s \in (0, 1)$ is **strictly equivalent** to proving **any one** of the following three minimal conditions:
  1. *(Global Modular Supermodularity)* $\Delta K_{A \cap B} + \Delta K_{A \cup B} \ge \Delta K_A + \Delta K_B$ on all localized positive-energy stress-tensor pulses for all overlapping null slabs $A = [a, c]$, $B = [b, d]$ ($a < b < c < d$);
  2. *(Hausdorff–Hankel Positivity of Observable Curvature Moments)* The derivative-free modular-energy moments $M_0(G) = 1$, $M_m(G) = 1 - 4m(2m - 1)\int_0^1 (2s - 1)^{2m - 2} G(s)\, ds$ ($m \ge 1$) satisfy $\Delta^k M_m(G) \ge 0$ for all $m, k \ge 0$ (equivalently $H_n(G) \succeq 0$ and $\tilde{H}_n(G) \succeq 0$ for all $n \ge 0$);
  3. *(Monotonicity of the Boundary-Variation Kernel)* $\mathcal{G}(s) = G(s) - s G'(s)$ is non-decreasing on $[0, 1]$.
- **(B) Exact Finite-Moment Disproof Reduction:** Conversely, disproving concavity of $G$ in a candidate unitary twist-gap CFT $\mathcal{T}$ ($d \ge 3$) is **strictly equivalent** to exhibiting a single finite-order violation: either $\Phi_G(a, b, c, d; x) > 0$ for some $a < b < x < c < d$, or $\Delta^k M_m(G) < 0$ for some $m, k \ge 0$, or $\det H_n(G) < 0$ or $\det \tilde{H}_n(G) < 0$ for some $n \ge 1$.

### Proof of Theorem 6

Immediate from the equivalences proved in Theorem 2(2) and Theorem 3(3). Round-trip verification on concave ($\alpha = -1$) and non-concave ($\alpha = -\tfrac{5}{2}$) witnesses is certified in `P18`. $\square$
