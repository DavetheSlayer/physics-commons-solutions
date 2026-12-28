# PC-91258: Exact Support-Function Rigidity, Complete Near-Threshold Exclusion ($a \to 1^-$), Flat-Table Exclusion ($b/a \to 0$), and Pure-Rational Finite-Amplitude Certificates for Coexisting $1/4$ and $3/4$ Magnetic Billiard Families

## 1. Problem Setup and Notation

Following M. Bialy (arXiv:2610.33782v2, Section 14, Question 1) and the problem formulation of PC-91258, let $\gamma \subset \mathbb{R}^2$ be a smooth ($C^\infty$) strictly convex closed curve in a uniform magnetic field with Larmor radius normalized to $R = 1$, satisfying the weak-field condition that its radius of curvature obeys $0 < \rho(\alpha) < 1$ everywhere. We investigate whether $\gamma$ can simultaneously admit invariant curves of $4$-periodic magnetic billiard orbits of rotation numbers $1/4$ and $3/4$ without $\gamma$ being a circle.

### 1.1. Exact Structural Constraints from Coexistence

By Bialy's characterization of invariant $1/4$ and $3/4$ four-impact curves (arXiv:2610.33782v2, Sections 4-7) and the proposer's reduction:

1. Coexistence of the $1/4$ and $3/4$ families forces $\gamma$ to be centrally symmetric around a center $O$, and the orbits on both invariant curves have antipodal pairs of flight centers.
2. In polar coordinates $r(\theta)$ around $O$, let $a := \max_\theta r(\theta)$ and $b := \min_\theta r(\theta)$, with $0 < b \le a < 1$. A circle corresponds to $a = b$. For a noncircular table ($0 < b < a < 1$), the tangent-disk admissibility condition gives the sharp domain
   $$a^2 + (1 - b)^2 < 1 \iff a^2 + b^2 < 2b.$$
3. Let the magnetic chord-action function on $u \in [0, 4]$ be
   $$H(u) := \arcsin\!\left(\frac{\sqrt{u}}{2}\right) + \frac{1}{4}\sqrt{u(4 - u)}, \qquad H'(u) = \frac{\sqrt{4 - u}}{4\sqrt{u}} > 0.$$
   For $x, y \in [b, a]$ and $z \in [0, \pi/2)$, define $s = x^2 + y^2$, $w = 2xy\sin z$, $D = xy\cos z$,
   $$F_\pm(x, y, z) := H(s + w) + H(s - w) \pm D, \qquad C_\pm(a, b) := F_\pm(a, b, 0) = 2H(a^2 + b^2) \pm ab.$$
4. **Envelope inequalities:** For any two angles $\theta_1, \theta_2$ connected by the invariant curve envelope with $z \in [0, \pi/2)$, the polar radii $x = r(\theta_1), y = r(\theta_2)$ satisfy the dual action-envelope bounds $F_-(x, y, z) \le C_-(a, b)$ and $F_+(x, y, z) \le C_+(a, b)$. Along any monotone partition $b = v_0 < v_1 < \dots < v_K = a$ with first-passage angles $0 = \theta_0 < \theta_1 < \dots < \theta_K = \pi/2$, if for every $k = 0, \dots, K - 1$ the dual envelope excludes $\theta_{k+1} - \theta_k \le d_k$ (via $F_- > C_-$ or $F_+ > C_+$), then $\sum_{k=0}^{K-1} d_k \ge \pi/2$ yields a contradiction.

---

## 2. Theorem 1: Exact Support-Function System, Unconditional Elimination of Flat Extrema, Field-Independent Curvature Rigidity, and Third-Order Symmetry

**Theorem 1.** *Let $\gamma$ be any $C^\infty$ ($C^2$ for parts (a)-(c), $C^3$ for part (d)) strictly convex noncircular magnetic billiard table with $0 < \rho < 1$ admitting both $1/4$ and $3/4$ invariant four-impact families, with $\pi$-periodic support function $h(\alpha)$ and extrema $0 < b < a < 1$. Then:*

*(a) **(Exact support-function system and branch-common elimination identity).** Write $A(\alpha) = h(\alpha)n(\alpha) + h'(\alpha)v(\alpha)$ with outward unit normal $n(\alpha) = (\cos\alpha, \sin\alpha)$ and unit tangent $v(\alpha) = (-\sin\alpha, \cos\alpha)$. For the $1/4$ branch with consecutive impact angle $\beta_+(\alpha)$ ($\phi_+ = \beta_+ - \alpha \in (0, \pi)$) and half-flight angles $(d_+, e_+)$, and for the $3/4$ branch with reflected impact angle $\tilde\beta_-(\alpha) = \beta_-(\alpha) - \pi$ ($\tilde\phi_- = \tilde\beta_- - \alpha \in (0, \pi)$) and half-flight angles $(d_-, e_-)$:*
$$h(\alpha) = \cos d_+ - \sin e_+\sin\phi_+, \quad h'(\alpha) = \sin e_+\cos\phi_+, \quad h(\beta_+) = \cos e_+ - \sin d_+\sin\phi_+, \quad h'(\beta_+) = -\sin d_+\cos\phi_+,$$
$$h(\alpha) = \cos d_- + \sin e_-\sin\tilde\phi_-, \quad h'(\alpha) = -\sin e_-\cos\tilde\phi_-, \quad h(\tilde\beta_-) = \cos e_- + \sin d_-\sin\tilde\phi_-, \quad h'(\tilde\beta_-) = \sin d_-\cos\tilde\phi_-.$$
*Eliminating $(d, e)$ from either branch yields the exact branch-common algebraic identity*
$$\bigl(h(\alpha)^2 - h'(\alpha)^2 - h(\beta)^2 + h'(\beta)^2\bigr)\cos\phi + 2\bigl(h(\alpha)h'(\alpha) + h(\beta)h'(\beta)\bigr)\sin\phi = 0,$$
*holding simultaneously for $(\beta, \phi) = (\beta_+, \phi_+)$ and $(\beta, \phi) = (\tilde\beta_-, \tilde\phi_-)$.*

*(b) **(Exact critical-point duality and unconditional elimination of flat extrema).** At every critical point $\alpha_0$ where $h(\alpha_0) = b$ and $h(\alpha_0 + \pi/2) = a$, set $Q := \sqrt{\frac{4 - a^2 - b^2}{a^2 + b^2}} > 0$. Then*
$$\sin d_+ = \frac{bQ - a}{2}, \quad \cos d_+ = \frac{aQ + b}{2}, \quad \sin e_+ = \frac{aQ - b}{2}, \quad \cos e_+ = \frac{bQ + a}{2},$$
*and the $3/4$ branch satisfies the exact duality $\sin d_- = \cos e_+$, $\cos d_- = -\sin e_+$, $\sin e_- = \cos d_+$, $\cos e_- = -\sin d_+$. Moreover, $h''(\alpha_0) \neq 0$ and $h''(\alpha_0 + \pi/2) \neq 0$ unconditionally for every $C^2$ table (no real-analyticity assumption needed).*

*(c) **(Field-independent critical-point curvature rigidity).** At every critical point $\alpha_0$ with $h(\alpha_0) = b$ and $h(\alpha_0 + \pi/2) = a$, the magnetic field parameter $Q$ cancels identically:*
$$h''(\alpha_0) = \frac{a^2 - b^2}{2b}, \qquad h''(\alpha_0 + \pi/2) = -\frac{a^2 - b^2}{2a}, \qquad \rho(\alpha_0) = \frac{a^2 + b^2}{2b}, \qquad \rho(\alpha_0 + \pi/2) = \frac{a^2 + b^2}{2a},$$
*and in polar coordinates $r''(\theta_0) = b\frac{a^2 - b^2}{a^2 + b^2}$, $r''(\theta_0 + \pi/2) = -a\frac{a^2 - b^2}{a^2 + b^2}$. Furthermore, $0 < \beta_+'(\alpha_0) = 1 - \frac{a^2 - b^2}{2b\sin e_+} < 1 < \tilde\beta_-'(\alpha_0) = 1 + \frac{a^2 - b^2}{2b\cos d_+}$, with $\beta_+'(\alpha_0) > 0 \iff \rho(\alpha_0) < 1 \iff a^2 + (1 - b)^2 < 1$.*

*(d) **(Third-order symmetry and finiteness of extrema).** At every critical point $\alpha_0$, $h^{(3)}(\alpha_0) = h^{(3)}(\alpha_0 + \pi/2) = 0$ and $\beta_+''(\alpha_0) = \tilde\beta_-''(\alpha_0) = 0$. Hence every extremum is isolated and nondegenerate, and $\gamma$ has exactly $4m$ extrema for some odd integer $m \ge 1$.*

### Proof of Theorem 1

**Part (a).** Projecting the antipodal flight-center equations $A - \cos d_+ n_A = \sin e_+ v_Q$ and $Q - \cos e_+ n_Q = -\sin d_+ v_A$ onto $(n_A, v_A)$ and $(n_Q, v_Q)$ yields the four $1/4$ equations; replacing $\beta_+$ by $\tilde\beta_- = \beta_- - \pi$ reverses $(n_Q, v_Q)$ and arc orientation to yield the four $3/4$ equations. For $\cos\phi_+ \neq 0$, solving for $\sin e_+ = h'(\alpha)/\cos\phi_+$, $\sin d_+ = -h'(\beta_+)/\cos\phi_+$, $\cos d_+ = h(\alpha) + h'(\alpha)\tan\phi_+$, $\cos e_+ = h(\beta_+) - h'(\beta_+)\tan\phi_+$, subtracting $\cos^2 d_+ + \sin^2 d_+ = 1$ and $\cos^2 e_+ + \sin^2 e_+ = 1$, multiplying by $\cos^2\phi_+$, and using $\sin^2\phi_+ - 1 = -\cos^2\phi_+$ factors out $\cos\phi_+$ identically to give the stated elimination identity. The $3/4$ branch follows by the same algebra.

**Part (b).** Evaluating at $\alpha_0$ ($\phi_+ = \tilde\phi_- = \pi/2$, $h'(\alpha_0) = h'(\alpha_0 + \pi/2) = 0$) and solving $a^2 + b^2 = 2 - 2\sin(d_+ + e_+)$ yields the exact $Q$-formulas and branch duality. If $h''(\alpha_0) = 0$, let $[\alpha_0, \alpha_*]$ be the maximal interval on which $h \equiv b$; since $\gamma$ is noncircular, $\alpha_*$ is finite, $h''(\alpha_*) = h''(\alpha_* + \pi/2) = 0$, and there exists $\alpha_n \downarrow \alpha_*$ with $h'(\alpha_n) > 0$. The $h'$ equations give
$$\frac{h'(\beta_+(\alpha_n)) - h'(\tilde\beta_-(\alpha_n))}{h'(\alpha_n)} \to \frac{\sin d_-}{\sin e_-} - \frac{\sin d_+}{\sin e_+} = \frac{2Q(a^2 - b^2)}{a^2 Q^2 - b^2} > 0,$$
since $a^2 Q^2 - b^2 = \frac{4a^2 - (a^2 + b^2)^2}{a^2 + b^2} > 0$. Yet $|\beta_+(\alpha_n) - \tilde\beta_-(\alpha_n)| = O(h'(\alpha_n))$, so the Mean Value Theorem gives $|h'(\beta_+(\alpha_n)) - h'(\tilde\beta_-(\alpha_n))| = o(h'(\alpha_n))$, a contradiction. Thus $h''(\alpha_0) \neq 0$ unconditionally.

**Part (c).** Differentiating the $h'$ equations at $\alpha_0$ with $K := h''(\alpha_0) > 0$ gives $\beta_+'(\alpha_0) = 1 - K/\sin e_+$ and $\tilde\beta_-'(\alpha_0) = 1 + K/\sin e_-$. Equating the two expressions for $h''(\alpha_0 + \pi/2)$ and dividing by $-K \neq 0$ (Part (b)) yields
$$K = \frac{\sin d_-\sin e_+ - \sin d_+\sin e_-}{\sin d_+ + \sin d_-} = \frac{\frac{1}{2}Q(a^2 - b^2)}{bQ} = \frac{a^2 - b^2}{2b},$$
with $Q$ canceling identically. Substituting back gives $h''(\alpha_0 + \pi/2) = -\frac{a^2 - b^2}{2a}$, $\rho(\alpha_0) = \frac{a^2 + b^2}{2b}$, $\rho(\alpha_0 + \pi/2) = \frac{a^2 + b^2}{2a}$, and $r'' = r - r^2/\rho$ yields the polar formulas. Also $\beta_+'(\alpha_0) > 0 \iff \sin e_+ > K \iff a^2 + b^2 < 2b \iff \rho(\alpha_0) < 1$.

**Part (d).** Shifting $\alpha_0 = 0$ and expanding the branch-common elimination identity to order $t^2$ with $\beta(t) = \frac{\pi}{2} + s_1 t + \frac{1}{2}s_2 t^2 + O(t^3)$, the coefficient of $s_2$ is $(a^2 - b^2) + 2a h''(\pi/2) = 0$ identically, leaving $b h^{(3)}(0) + a s_1^2 h^{(3)}(\pi/2) = 0$ for both $s_1 = \beta_+'(0)$ and $s_1 = \tilde\beta_-'(0)$. Since $\tilde\beta_-'(0)^2 - \beta_+'(0)^2 > 0$, we obtain $h^{(3)}(0) = h^{(3)}(\pi/2) = 0$, and differentiating the $h'$ equations twice gives $\beta_+''(0) = \tilde\beta_-''(0) = 0$. Isolation and nondegeneracy of all extrema with central symmetry and $\pi/2$-pairing imply $4m$ extrema ($m \ge 1$ odd). $\square$

---

## 3. Theorem 2: Exact Near-Threshold Collapse at $a = 1$ and Complete Uniform Exclusion of the $a \to 1^-$ Regime

**Theorem 2.** *(a) **(Exact collapse identities at $a = 1$).** For every $u \in [0, \pi/2)$ and $\xi, \eta \in \mathbb{R}$,*
$$F_-(1, 1, u) \equiv \frac{\pi}{2}, \qquad \partial_\lambda\Big|_{\lambda=0} F_-(1 - \lambda\xi, 1 - \lambda\eta, u) \equiv 0, \qquad \frac{1}{2}\partial_\lambda^2\Big|_{\lambda=0} F_- = -\frac{2\xi\eta}{\cos u},$$
$$\frac{1}{6}\partial_\lambda^3\Big|_{\lambda=0} F_- = \frac{(\xi + \eta)\bigl((\xi + \eta)^2 - 3\cos^2 u\,\xi\eta\bigr)}{3\cos^3 u} > 0 \qquad (\xi, \eta > 0).$$

*(b) **(Complete uniform near-threshold exclusion).** There exists an absolute constant $\varepsilon_0 > 0$ such that no $C^\infty$ noncircular strictly convex magnetic billiard table with $0 < \rho < 1$ and $a \in (1 - \varepsilon_0, 1)$ admits both $1/4$ and $3/4$ invariant four-impact families, for **any** admissible $b \in (1 - \sqrt{1 - a^2}, a)$.*

**Corollary (All-Field Uniform Near-Disk Rigidity).** *Combining Theorem 2(b) with near-disk rigidity on every compact $a \le a_0 < 1$ yields a single universal constant $\eta > 0$ such that $a/b < 1 + \eta$ forces $\gamma$ to be a circle uniformly for **all** $a \in (0, 1)$.*

### Proof of Theorem 2

**Part (a).** At $(x, y) = (1, 1)$, $s \pm w = 2(1 \pm \sin u)$, so $\sqrt{s+w}/2 = \cos(\frac{\pi}{4} - \frac{u}{2})$ and $\sqrt{s-w}/2 = \sin(\frac{\pi}{4} - \frac{u}{2})$, giving $H(s+w) + H(s-w) = \frac{\pi}{2} + \cos u$ and $F_-(1, 1, u) \equiv \frac{\pi}{2}$. Differentiating up to order 3 at $\lambda = 0$ via $H'(u) = \frac{1}{4}\sqrt{(4-u)/u}$ gives the stated exact derivatives (verified algebraically in `verify_certificate.py`). Positivity follows from $(\xi + \eta)^2 - 3\cos^2 u\,\xi\eta \ge \xi^2 - \xi\eta + \eta^2 > 0$.

**Part (b).** Suppose noncircular coexisting tables exist with $a_n = 1 - \varepsilon_n \to 1^-$ and admissible $b_n = 1 - \beta_n$ ($\varepsilon_n < \beta_n < \sqrt{2\varepsilon_n - \varepsilon_n^2}$). Define $\lambda_n := \beta_n / \varepsilon_n \in (1, \infty)$ and $\sigma_n := \beta_n^2 / (2\varepsilon_n) \in (0, 1)$. Passing to a subsequence, $(\lambda_n, \sigma_n) \to (\lambda_*, \sigma_*) \in [1, \infty] \times [0, 1]$ with $\sigma_* > 0 \implies \lambda_* = \infty$. Write $\xi_n(\theta) := 1 - r_n(\theta) \in [\varepsilon_n, \beta_n]$ with $\xi_n(0) = \beta_n$, $\xi_n(\pi/2) = \varepsilon_n$.

- **Subcase 2(i) ($\lambda_* = \infty$, any $\sigma_* \in [0, 1]$):** At $\xi_n(\theta_*) = \beta_n / 2$, both steps force $g(1/2; x) := \frac{1}{2}x - \frac{\sigma_*}{24}x^3 \ge 1 - \frac{\sigma_*}{3}$ with $x = 1/\cos u$. On $x \in [1, \sqrt{2}]$, $g_x > 0$, while at $x = \sqrt{2}$ we have $\frac{\sqrt{2}}{2}(1 - \frac{\sigma_*}{6}) < 1 - \frac{\sigma_*}{3}$ for all $\sigma_* \in [0, 1]$ (exact rational endpoint checks: $1/2 < 1$ at $\sigma_* = 0$, $50/144 < 64/144$ at $\sigma_* = 1$). Hence $\theta_* > \pi/4$ and $\frac{\pi}{2} - \theta_* > \pi/4$, contradiction.
- **Subcase 2(ii) ($\lambda_* \in (1, \infty)$, $\sigma_* = 0$):** Rescaling $\Xi_n = \xi_n / \varepsilon_n \in [1, \lambda_n]$ yields the limiting inequality $\cos(\theta_2 - \theta_1) \le \frac{\Xi(\theta_2)(1 + \lambda_* - \Xi(\theta_1))}{\lambda_*}$. This is ruled out for $\lambda_* \ge 2.42 > \sqrt{2} + 1$ by the 2-step bound $\cos^2\theta_* + \sin^2\theta_* \le \frac{(\lambda_* + 1)^2}{2\lambda_*^2} < 1$; for $\lambda_* \in [1.10, 2.45]$ by 8 exact rational Chebyshev-node intervals ($y_k = \cos^2(k\pi/(2N))$ with $\arccos(1 - t) \ge \sqrt{2t}$, all certified $> \pi/2$ in `verify_certificate.py`); and for $\lambda_* \in (1, 1.10]$ by $N = \lceil\pi/(\lambda_* - 1)\rceil \ge 32$ using concavity of $\sqrt{\sin t}$ and an exact 40-point rational trapezoidal lower bound on $\frac{1}{2}\int_0^\pi \sqrt{\sin t}\,dt$.
- **Subcase 2(iii) ($\lambda_* = 1$, $\mu_n = \frac{\beta_n - \varepsilon_n}{2\varepsilon_n} \to 0^+$):** Setting $\xi_n = \varepsilon_n(1 + \mu_n(1 + X_n))$ and $G_\varepsilon(\tilde\xi, \tilde\eta, u) := \varepsilon^{-2}[F_-(1 - \varepsilon(1+\tilde\xi), 1 - \varepsilon(1+\tilde\eta), u) - F_-(1 - \varepsilon, 1 - \varepsilon(1+\tilde\xi+\tilde\eta), 0)]$, exact symmetry $G_\varepsilon(\tilde\xi, 0, 0) \equiv G_\varepsilon(0, \tilde\eta, 0) \equiv 0$ for all $\varepsilon \in (0, 1)$ forces uniform $O(\varepsilon\mu_n^2)$ scaling of all higher-order $\varepsilon$ terms. Dividing by $\mu_n^2$ gives $|X_*'|^2 \le 2(1 - X_*^2)$ in the limit, forcing angular span $\ge \int_{-1}^1 \frac{dX}{\sqrt{2(1 - X^2)}} = \frac{\pi}{\sqrt{2}} > \frac{\pi}{2}$, contradiction. $\square$

---

## 4. Theorem 3: Global Small-Eccentricity / Flat-Table Exclusion as $b/a \to 0$

**Theorem 3.** *There exists an absolute constant $\kappa_0 > 0$ such that no $C^\infty$ noncircular strictly convex magnetic billiard table with $0 < \rho < 1$ and $b/a \le \kappa_0$ admits both $1/4$ and $3/4$ invariant four-impact families.*

### Proof of Theorem 3

Let $\kappa := b/a \in (0, 1)$. Admissibility $a^2 + (1 - b)^2 < 1$ is equivalent to $0 < a < \frac{2\kappa}{1 + \kappa^2}$, so $\kappa \to 0^+$ forces $a = \gamma\kappa \to 0^+$ with $\gamma \in (0, 2)$.
1. Integrating $H'(u) - \frac{1}{2\sqrt{u}} = \frac{-\sqrt{u}}{4(\sqrt{4-u}+2)}$ over $[0, u]$ gives the exact global two-sided bound $-\frac{u^{3/2}}{12} \le H(u) - \sqrt{u} \le -\frac{u^{3/2}}{24}$ for all $u \in [0, 4]$.
2. Scaling $x = ca, y = \hat y a$, squaring twice yields the exact chord-sum equivalence $\hat S(c, \hat y, z) \le 2\sqrt{1 + \kappa^2} \iff c^2\hat y^2\cos^2 z \le (1 + \kappa^2 - c^2)(1 + \kappa^2 - \hat y^2)$.
3. Dividing $F_-(ca, \hat y a, z) - C_-$ by $a = \gamma\kappa$, the combined $O(a\kappa) + O(a^2)$ magnetic-plus-curvature term satisfies $\kappa^2(\gamma - c^2\gamma^2/4) > \frac{\gamma}{2}\kappa^2 > 0$, strictly tightening both steps. Choosing $r_* = \frac{4}{5}a$ yields $d_1 + d_2 > \pi/2$ for all $\kappa \le \kappa_0$ (41 exact rational checks in `verify_certificate.py`). $\square$

---

## 5. Theorem 4: Standalone Pure-Python Exact Rational Finite-Amplitude Exclusion Certificates

**Theorem 4.** *No $C^\infty$ noncircular strictly convex magnetic billiard table with $0 < \rho < 1$ admitting both $1/4$ and $3/4$ invariant four-impact families exists in any of the following three finite-amplitude parameter boxes:*
1. ***Near-threshold Box 1:*** $a \in [19/20, 4751/5000] = [0.9500, 0.9502]$, $b \in [3/4, 3751/5000] = [0.7500, 0.7502]$ (2 steps, $\sum d = 8/5 = 1.60 > \pi/2$, 331 interval leaves).
2. ***Upper-intermediate Box 2:*** $a \in [4/5, 1601/2000] = [0.8000, 0.8005]$, $b \in [9/20, 901/2000] = [0.4500, 0.4505]$ (2 steps, $\sum d = 81/50 = 1.62 > \pi/2$, 142 interval leaves).
3. ***Mid-field Box 3:*** $a \in [3/5, 1201/2000] = [0.6000, 0.6005]$, $b \in [1/4, 501/2000] = [0.2500, 0.2505]$ (2 steps, $\sum d = 8/5 = 1.60 > \pi/2$, 105 interval leaves).

### Proof of Theorem 4

On every admissible box ($a_{\text{hi}}^2 + b_{\text{lo}}^2 < 2b_{\text{lo}}$), exact differentiation shows $\partial_a C_\pm > 0$ and $\partial_b C_\pm > 0$ ($\partial_b C_- > 0 \iff a^2 + b^2 < 2b$), so $C_\pm$ are bounded tightly by corner evaluation without dependency blowup. Using pure-Python `fractions.Fraction` interval arithmetic (`verify_certificate.py`, zero floats, zero third-party packages, Machin-certified $\pi$, Newton/secant certified $\sqrt{\cdot}$, alternating Taylor enclosures for $\sin, \cos, \arcsin$), adaptive 2D branch-and-bound certifies $F_- > C_-$ or $F_+ > C_+$ on every $(y, z)$ leaf of each step, forcing $\sum d_k > \pi/2$ on all three boxes. $\square$

---

## 6. Remaining Open Part

A global negative answer to Bialy's Question 1 across the entire compact interior of the admissible $(a, b)$-triangle $\{(a, b) : 0 < b < a < 1,\, a^2 + (1 - b)^2 < 1\}$ remains open.
