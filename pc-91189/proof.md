# Global Finite-Elongation Geometry, Pre-$t_0$ Two-Scale Tightness, and Conditional Reduction for PC-91189

**Problem:** Physics Commons PC-91189 (Issue #10688, *Do two different angular constraints set the last adsorption time for nearly circular ellipses?*).
**Classification:** Partial progress (unconditional global finite-$\epsilon$ geometry, exact Jacobian factorizations, universal rate lower bounds, resolution of the $\epsilon V^3$ vs. $\epsilon^4 V^3$ discrepancy, global integrability of the full-process intensity densities, unconditional two-scale tightness upper bound for all pre-$t_0$ openings without window or guard restrictions, and an Exact Conditional Reduction Theorem for the full conjecture).

---

## 1. Setup and Summary of Results

On a flat square torus $\mathbb{T}_V$ of area $V$, a Poisson point process of intensity $dx\,dt\,d\beta/\pi$ on $\mathbb{T}_V \times (0,\infty) \times [0,\pi)$ proposes ellipses with semiaxes $(1+\epsilon)/2$ and $1/2$, where $\epsilon = \lambda V^{-1/7}$ ($\lambda > 0$ fixed). A proposal $(x,t,\beta)$ is accepted permanently if its interior misses all previously accepted interiors. Let $T_V$ be the time of the last acceptance. PC-91189 asks whether there exist finite constants $A, B > 0$, independent of $\lambda$ and $z$, such that for every fixed $\lambda, z > 0$,
$$
\lim_{V\to\infty} \Pr\bigl(T_V \le z V^{17/7}\bigr) = \exp\bigl[-A\lambda^{1/5} z^{-2/5} - B\lambda^{4/3} z^{-1/3}\bigr].
\tag{1}
$$

In the accompanying note (*The last ellipse to land*, Zhang and Cui, commit `ee7272b473a12b5e328f2e50a6a22c363a5b3c99`), the proposers proved a one-sided bound (an upper bound on $\limsup \Pr(T_V \le z V^{17/7})$) by constructing two explicitly protected families of 3- and 4-blocker openings created by time $t=1$ inside small fixed windows around two reference configurations. As noted in the problem statement, that construction left open: (i) all degenerate and non-window geometries, (ii) shared-blocker and extra-blocker interference, (iii) whether Talbot et al.'s $\epsilon V^3$ extrapolation could be realized by some 4- or $m$-blocker configuration, (iv) whether the full-process constants $A, B$ could diverge at degenerate boundaries, and (v) late-time creation and spatial mixing.

We resolve items (i)–(iv) completely and unconditionally for all finite $\epsilon > 0$, prove an unconditional two-scale tightness upper bound for all openings formed by any fixed time $t_0 > 0$, and reduce the full conjecture (1) to two explicit probabilistic hypotheses on late-time contact intensities and spatial decorrelation:

- **Theorem 1 (Exact Global Finite-$\epsilon$ Support-Function Bounds):** For every $\epsilon > 0$, $\max |\partial_\phi h_\phi| = \epsilon/2$ (exact, zero $O(\epsilon^2)$ error), $-\frac{\epsilon(2+\epsilon)}{2(1+\epsilon)} \le \partial_\phi^2 h_\phi \le \frac{\epsilon(2+\epsilon)}{2}$, $\max |\partial_\phi p_\phi| = \epsilon(1+\epsilon/2)$, and $\rho_\phi(\alpha) = \frac{(1+\epsilon)^2}{2(1+k\cos^2(\alpha-\phi))^{3/2}} \in [\frac{1}{2(1+\epsilon)}, \frac{(1+\epsilon)^2}{2}]$.
- **Theorem 2 (Exact Jacobian Factorizations & Resolution of the $\epsilon V^3$ Paradox):** Exact closed-form finite-$\epsilon$ factorizations of $\mathcal{D}_4$ and $\mathcal{D}_3$; sharp global bound $\mathcal{D}_4 \le 4\epsilon((1+\epsilon)^2+s)^4$ (sharp at the orthogonal 4-contact configuration where $J_4 = 4$), proving that no 4-blocker geometry can eliminate the $\epsilon$ Jacobian factor or achieve the $\epsilon V^3$ scale.
- **Theorem 3 (KKT Classification, Complex-Variable Identities & Universal Rate Lower Bounds):** Every feasible opening's maximum-clearance pose has $|I_0| \in \{3,4\}$ minimal active blockers (never $1$ or $2$). Every opening of clearance $s$ satisfies the universal double-cone bound $R(\mathcal{O}) \ge \frac{4}{3} s^3/\epsilon$ ($0 < s \le \pi\epsilon/4$) and $R(\mathcal{O}) \ge \frac{\pi}{3} s^2$ ($s > \pi\epsilon/4$), giving $K_4 \ge 4/3$ globally. For every positively spanning triple $z_k = e^{i\alpha_k}$, $\sum w_k z_k^2 = -e_2$ gives the exact curvature $\kappa = \frac{1}{2}|n_1+n_2+n_3| < \frac{1}{2}$, exact shift $-2i\bar{q} = e_1 - \bar{e}_3$ with $|q| \le \frac{1}{2}+\kappa < 1$, uniform finite-$\epsilon$ shift bounds $|a'(\tau)| \le 3\epsilon$, $|a''(\tau)| \le 12\epsilon$ ($\epsilon \le 1/8$), and the universal 3-blocker rate bound $K_3 \ge \frac{16\sqrt{6}}{5\pi} > \frac{249}{100}$.
- **Theorem 4 (Global Boundedness & Integrability of Full-Process Densities):** $J_3 K_3^{-2/5} < 2$ globally on $\Omega_3$ and $J_4 K_4^{-1/3} \le 48^{1/3} < \frac{37}{10}$ globally on $\Omega_4$, vanishing continuously at all degenerate boundaries.
- **Theorem 5 (Unconditional Two-Scale Tightness for Pre-$t_0$ Openings):** For every fixed $t_0 > 0$, combining exact 6D centroid-polar dilation coarea ($r\,\partial_r S_\epsilon \ge 1$, $\mathrm{Vol}_6(\{0 < S_\epsilon \le s\}) \le \frac{16875\pi^2}{128} V s$), the 4-blocker Area Formula, a deterministic disjoint-packing bound for $s > \epsilon/16$ ($\le \frac{3072 V}{\epsilon^2} e^{-c V^{15/7}}$), and a 5-blocker bound for two-sided extra-blocker cuts ($O(V^{-6/7})$) proves that the survival probability of all 4-contact openings and all generic (and global-max) 3-contact openings formed by time $t_0$ is unconditionally bounded above by $C_3(t_0)\lambda^{1/5} z^{-2/5} + C_4(t_0)\lambda^{4/3} z^{-1/3} + o(1)$.
- **Theorem 6 (Exact Conditional Reduction Theorem):** Under two explicit probabilistic hypotheses (H1) uniform late-time contact-intensity convergence and (H2) spatial decorrelation, the full conjecture (1) holds with finite, strictly positive, $\lambda$-independent constants $A, B$.

Every algebraic identity, determinant, rational bracket, and inequality is certified in `verify_certificate.py` (24 positive certificates + 14 adversarial negative controls = 38/38 passed, pure `int`/`Fraction`, zero floats).

---

## 2. Theorem 1: Exact Global Finite-$\epsilon$ Support-Function Bounds

Let $E_\phi$ be the centered ellipse with semiaxes $(1+\epsilon)/2$ and $1/2$ and major-axis angle $\phi$. Set $k := (1+\epsilon)^2 - 1 = 2\epsilon + \epsilon^2 > 0$. The support function of $E_\phi$ in direction $n(\alpha) = (\cos\alpha, \sin\alpha)$ is
$$
h_\phi(\alpha) = \frac{1}{2}\sqrt{1 + k \cos^2(\alpha - \phi)},
$$
and the boundary contact point with outer unit normal $n(\alpha)$ is $p_\phi(\alpha) = h_\phi(\alpha) n(\alpha) + \partial_\alpha h_\phi(\alpha) n^\perp(\alpha)$, where $n^\perp(\alpha) = (-\sin\alpha, \cos\alpha)$. Writing $\psi := \alpha - \phi$, $c := \cos\psi$, $s := \sin\psi$, and $u := c^2 \in [0, 1]$, we have $h(\psi) = \frac{1}{2}(1+ku)^{1/2}$.

**Theorem 1.** *For every $\epsilon > 0$ and every $\alpha, \phi \in \mathbb{R}$:*
1. $|\partial_\phi h_\phi(\alpha)| \le \dfrac{\epsilon}{2}$, *with equality if and only if $\cos^2(\alpha - \phi) = \dfrac{1}{2+\epsilon}$.*
2. $-\dfrac{\epsilon(2+\epsilon)}{2(1+\epsilon)} \le \partial_\phi^2 h_\phi(\alpha) \le \dfrac{\epsilon(2+\epsilon)}{2}$, *with equality at $\alpha - \phi \equiv 0$ and $\alpha - \phi \equiv \pi/2 \pmod{\pi}$, respectively.*
3. $|\partial_\phi p_\phi(\alpha)| \le \epsilon\left(1 + \dfrac{\epsilon}{2}\right)$, *with equality at $\alpha - \phi \equiv \pi/2 \pmod{\pi}$.*
4. $\partial_\alpha p_\phi(\alpha) = \rho_\phi(\alpha) n^\perp(\alpha)$, *where the radius of curvature satisfies*
$$
\rho_\phi(\alpha) = h_\phi(\alpha) + \partial_\alpha^2 h_\phi(\alpha) = \frac{(1+\epsilon)^2}{2\bigl(1 + k\cos^2(\alpha - \phi)\bigr)^{3/2}} \in \left[\frac{1}{2(1+\epsilon)},\; \frac{(1+\epsilon)^2}{2}\right].
$$

*Proof.*
1. Differentiating $h(\psi) = \frac{1}{2}(1+k\cos^2\psi)^{1/2}$ gives $\partial_\phi h_\phi(\alpha) = -h'(\psi) = \frac{k c s}{2(1+ku)^{1/2}}$, so
$$
\bigl(\partial_\phi h_\phi(\alpha)\bigr)^2 = \frac{k^2 u(1-u)}{4(1+ku)}.
$$
Using $k = 2\epsilon + \epsilon^2$, we have $\epsilon^2 k - k^2 = k(\epsilon^2 - 2\epsilon - \epsilon^2) = -2\epsilon k$, whence the exact complete-the-square identity
$$
\frac{\epsilon^2}{4}(1+ku) - \frac{k^2}{4}u(1-u) = \frac{1}{4}(\epsilon^2 - 2\epsilon k u + k^2 u^2) = \frac{1}{4}(\epsilon - ku)^2 \ge 0.
$$
Dividing by $1+ku > 0$ yields $(\partial_\phi h_\phi)^2 \le \epsilon^2/4$, with equality iff $u = \epsilon/k = 1/(2+\epsilon) \in (0, 1/2)$.

2. Differentiating $h'(\psi) = -\frac{k cs}{2(1+ku)^{1/2}}$ gives
$$
\partial_\phi^2 h_\phi(\alpha) = h''(\psi) = -\frac{k}{2}\,\frac{k u^2 + 2u - 1}{(1+ku)^{3/2}} =: -\frac{k}{2} Q(u).
$$
For $u \in [0, 1]$ and $k > 0$,
$$
2(1+ku)^{5/2} Q'(u) = 2(2ku + 2)(1+ku) - 3k(ku^2 + 2u - 1) = k^2 u^2 + 2ku + 4 + 3k > 0.
$$
Thus $Q$ is strictly increasing on $[0, 1]$ from $Q(0) = -1$ to $Q(1) = \frac{1+k}{(1+k)^{3/2}} = \frac{1}{1+\epsilon}$. Multiplying by $-k/2 = -\epsilon(2+\epsilon)/2$ yields both sharp bounds.

3. In the orthonormal frame $(n(\alpha), n^\perp(\alpha))$, $\partial_\phi p_\phi(\alpha) = (-h'(\psi)) n + (-h''(\psi)) n^\perp$, so
$$
|\partial_\phi p_\phi(\alpha)|^2 = (h')^2 + (h'')^2 = \frac{k^2}{4(1+ku)^3}\Bigl[u(1-u)(1+ku)^2 + (ku^2 + 2u - 1)^2\Bigr].
$$
Direct polynomial expansion gives the exact identity
$$
(1+ku)^3 - \Bigl[u(1-u)(1+ku)^2 + (ku^2 + 2u - 1)^2\Bigr] = u\Bigl[3(1-u) + k(3 - 2u^2) + k^2 u(3-u) + k^3 u^2\Bigr] \ge 0
$$
for all $u \in [0, 1]$ and $k > 0$, with equality at $u = 0$ ($\psi \equiv \pi/2$). Hence $|\partial_\phi p_\phi(\alpha)| \le k/2 = \epsilon(1+\epsilon/2)$.

4. Since $\partial_\alpha n = n^\perp$ and $\partial_\alpha n^\perp = -n$, $\partial_\alpha p_\phi(\alpha) = (h + h'') n^\perp$. Using $h = \frac{(1+ku)^2}{2(1+ku)^{3/2}}$ and $h'' = -\frac{k(ku^2+2u-1)}{2(1+ku)^{3/2}}$, the numerator simplifies identically:
$$
(1+ku)^2 - k(ku^2 + 2u - 1) = 1 + 2ku + k^2 u^2 - k^2 u^2 - 2ku + k = 1 + k = (1+\epsilon)^2.
$$
Since $1 + ku \in [1, (1+\epsilon)^2]$, $\rho_\phi(\alpha) \in [\frac{1}{2(1+\epsilon)}, \frac{(1+\epsilon)^2}{2}]$. $\square$

---

## 3. Theorem 2: Exact Finite-$\epsilon$ Jacobian Factorizations and Resolution of the $\epsilon V^3$ Paradox

For $m \in \{3, 4\}$ blockers with orientations $\beta_1, \dots, \beta_m$ and separating normals $n_i = n(\alpha_i)$, the contact coordinate map is
$$
X_i = o + p_\theta(\alpha_i) + p_{\beta_i}(\alpha_i) + s n(\alpha_i) \qquad (i = 1, \dots, m).
\tag{2}
$$
Let $T_i := \rho_\theta(\alpha_i) + \rho_{\beta_i}(\alpha_i) + s > 0$. By Theorem 1(4),
$$
\partial_{\alpha_i} X_i = T_i n_i^\perp \qquad \text{and} \qquad T_i \le (1+\epsilon)^2 + s.
$$

**Theorem 2.**
1. *(Exact 4-Blocker Jacobian Factorization)* For every $\epsilon > 0$, $s > 0$, and every $(\theta, \alpha_1, \dots, \alpha_4, \beta_1, \dots, \beta_4)$, the absolute $8\times 8$ Jacobian $\mathcal{D}_4 = |\det \frac{\partial(X_1,\dots,X_4)}{\partial(o, s, \theta, \alpha_1,\dots,\alpha_4)}|$ factors **exactly** as
$$
\mathcal{D}_4(\epsilon, s, \theta, \alpha, \beta) = \left(\prod_{i=1}^4 T_i\right) \cdot \left|\det\bigl[n_i^T,\; 1,\; \partial_\theta h_\theta(\alpha_i)\bigr]_{i=1}^4\right|.
$$
2. *(Sharp Global 4-Blocker Jacobian Upper Bound)* For every $\epsilon > 0$, $s > 0$, and every 4-contact configuration,
$$
\mathcal{D}_4(\epsilon, s, \theta, \alpha, \beta) \le 4\epsilon\,\bigl((1+\epsilon)^2 + s\bigr)^4.
$$
The leading constant $4$ is **sharp**: as $\epsilon \downarrow 0$, $J_4 = |\det[n_i^T, 1, b_i]_{i=1}^4| \le 4$ with equality at $\alpha = (\frac{\pi}{4}, -\frac{\pi}{4}, -\frac{3\pi}{4}, \frac{3\pi}{4})$, $\theta = 0$ (whereas the proposers' reference configuration has $J_4 = \frac{2304}{625} = 3.6864$).
3. *(Exact 3-Blocker Jacobian Factorization)* For every 3-contact configuration with $H'(\theta) = \sum_{i=1}^3 w_i \partial_\theta h_\theta(\alpha_i) = 0$ and smooth $\theta = \theta(\alpha_1,\alpha_2,\alpha_3)$, there is a unique $q \in \mathbb{R}^2$ with $n_i \cdot q = \partial_\theta h_\theta(\alpha_i)$, and
$$
\mathcal{D}_3(\epsilon, s, \alpha, \beta) = \bigl|\det[n_i^T, 1]_{i=1}^3\bigr| \cdot \left(\prod_{i=1}^3 T_i\right) \cdot \left|1 + \sum_{i=1}^3 \frac{u_i}{T_i}\frac{\partial\theta}{\partial\alpha_i}\right|,
$$
where $u_i = \partial_\theta \partial_\alpha h_\theta(\alpha_i) - n_i^\perp \cdot q$. Moreover, $J_3 := |\det[n_i^T, 1]_{i=1}^3| \le \frac{3\sqrt{3}}{2}$ with equality at the equilateral triangle.
4. *(Resolution of Talbot et al.'s $\epsilon V^3$ Paradox)* Because $\mathcal{D}_4 \le 4\epsilon((1+\epsilon)^2+s)^4$ holds globally across the entire 4-contact manifold without exception, the $\epsilon$ placement-Jacobian factor cannot be bypassed by any 4-blocker geometry. Combined with Theorem 3(2), the expected number of surviving 4-blocker openings scales as $V\epsilon \cdot (\epsilon/t)^{1/3} = V\epsilon^{4/3} t^{-1/3}$, giving characteristic time $t_4 = \epsilon^4 V^3 = \lambda^4 V^{17/7}$ rather than $\epsilon V^3 = \lambda V^{20/7}$ (an exact factor $\epsilon^{-3} = \lambda^{-3} V^{3/7}$ discrepancy).

*Proof.*
1. Left-multiply the $8\times 8$ Jacobian by the orthogonal matrix $\mathrm{diag}(R_1, \dots, R_4)$ that resolves each $\mathbb{R}^2$ block into $(n_i, n_i^\perp)$, and permute rows into 4 radial rows followed by 4 tangential rows. Since $n_i \cdot \partial_{\alpha_j} X_i = T_i \delta_{ij} (n_i \cdot n_i^\perp) = 0$, the top-right $4\times 4$ block is identically zero. The bottom-right $4\times 4$ block is $\mathrm{diag}(T_1, T_2, T_3, T_4)$. In the top-left $4\times 4$ block, row $i$ is $[n_i^T, 1, n_i \cdot \partial_\theta p_\theta(\alpha_i)] = [n_i^T, 1, \partial_\theta h_\theta(\alpha_i)]$. Taking the determinant of this block-triangular matrix gives the exact factorization.

2. Apply Hadamard's inequality to $M_4 = [n_i^T, 1, \partial_\theta h_\theta(\alpha_i)]_{i=1}^4$. Its four columns $c_1, c_2, c_3, c_4$ satisfy $\|c_1\|^2 + \|c_2\|^2 = \sum_{i=1}^4 |n_i|^2 = 4$, so $\|c_1\|\|c_2\| \le 2$ by AM-GM; $\|c_3\| = 2$; and by Theorem 1(1), $|\partial_\theta h_\theta(\alpha_i)| \le \epsilon/2$, so $\|c_4\| \le \sqrt{4(\epsilon/2)^2} = \epsilon$. Hence $|\det M_4| \le 2 \cdot 2 \cdot \epsilon = 4\epsilon$. Combining with $T_i \le (1+\epsilon)^2 + s$ gives $\mathcal{D}_4 \le 4\epsilon((1+\epsilon)^2+s)^4$. At $\alpha = (\pm\pi/4, \pm 3\pi/4)$ and $\theta=0$, the columns of $[n_i^T, 1, b_i]$ are mutually orthogonal with $M^T M = \mathrm{diag}(2, 2, 4, 1)$, so $J_4^2 = \det(M^T M) = 16$, i.e. $J_4 = 4$.

3. In the same radial–tangential frame for $m=3$, $\partial_{\alpha_j} X_i = T_i \delta_{ij} n_i^\perp + (\partial_{\alpha_j} \theta)\,\partial_\theta p_\theta(\alpha_i)$, so the top-right $3\times 3$ radial block has entries $v_i (\partial_{\alpha_j} \theta)$ where $v_i = \partial_\theta h_\theta(\alpha_i)$. Since $\sum w_i v_i = H'(\theta) = 0$ and $w$ spans the unique left nullspace of $[n_i^T]_{i=1}^3$, there is a unique $q \in \mathbb{R}^2$ with $n_i \cdot q = v_i$. Subtracting $q_1(\partial_{\alpha_j}\theta)$ times the $o_1$-column and $q_2(\partial_{\alpha_j}\theta)$ times the $o_2$-column from the $\alpha_j$-column zeroes out the top-right $3\times 3$ block and shifts the bottom-right block to $\mathrm{diag}(T_1, T_2, T_3) + u(\nabla_\alpha \theta)^T$. The matrix determinant lemma gives the exact formula. Finally, $J_3 = 2\,\mathrm{Area}(\triangle n_1 n_2 n_3) \le 3\sqrt{3}/2$. $\square$

---

## 4. Theorem 3: KKT Classification, Complex-Variable Identities, and Universal Rate Lower Bounds

For any accepted blocker $(X_i, \beta_i)$ and trial pose $(x, \phi)$, the separating gap is
$$
g_i(x, \phi) := \max_{\gamma \in [0, 2\pi)} \bigl\{ (X_i - x)\cdot n(\gamma) - h_{\beta_i}(\gamma) - h_\phi(\gamma) \bigr\}.
$$
Since $E_{\beta_i} \oplus E_\phi$ is strictly convex and smooth, the maximizer $\alpha_i = \gamma_i(x, \phi)$ is unique whenever $X_i \neq x$, and by Danskin's envelope theorem $\nabla_{(x,\phi)} g_i(x, \phi) = (-n_i, -\partial_\phi h_\phi(\alpha_i))$. Testing the fixed normal $n_i$ immediately gives the **exact, error-free global lower bound**
$$
g_i(o + y, \theta + \tau) \ge g_i(o, \theta) - n_i \cdot y - D_i(\tau), \qquad D_i(\tau) := h_{\theta+\tau}(\alpha_i) - h_\theta(\alpha_i).
\tag{3}
$$

**Theorem 3.**
1. *(Exact KKT / Carathéodory Classification)* Let $\mathcal{O}$ be any connected component of the feasible set $\{(x,\phi) : \min_{1\le i\le M} g_i(x,\phi) > 0\}$, and let $(o, \theta) \in \mathcal{O}$ maximize $S(x,\phi) = \min_i g_i(x,\phi)$ on $\mathcal{O}$ with value $s > 0$. Then the active set $I = \{i : g_i(o,\theta) = s\}$ contains a minimal subset $I_0 \subseteq I$ with $0 \in \mathrm{conv}\{\nabla g_i(o,\theta) : i \in I_0\}$ of size $|I_0| \in \{3, 4\}$ (never $1$, never $2$; and a.s. no fifth independent blocker is active).
2. *(Universal Double-Cone Rate Lower Bound — All Openings, All Blocker Counts)* For every $\epsilon > 0$ and every feasible opening $\mathcal{O}$ of maximum clearance $s > 0$,
$$
R(\mathcal{O}) \ge \begin{cases} \dfrac{4 s^3}{3\epsilon}, & 0 < s \le \dfrac{\pi\epsilon}{4}, \\[8pt] \dfrac{4}{3\epsilon}\Bigl(s^3 - \bigl(s - \frac{\pi\epsilon}{4}\bigr)^3\Bigr) \ge \dfrac{\pi}{3} s^2, & s > \dfrac{\pi\epsilon}{4}. \end{cases}
$$
In particular, $K_4 \ge \frac{4}{3}$ globally over all 4-contact geometries.
3. *(Exact Complex-Variable Identities & Universal 3-Blocker Bounds)* Let $z_k = e^{i\alpha_k}$ ($k=1,2,3$) be any positively spanning triple on the unit circle with weights $w_1, w_2, w_3 > 0$ ($\sum w_k = 1$, $\sum w_k z_k = 0$) and elementary symmetric polynomials $e_1 = \sum z_k$, $e_2 = \sum_{j<k} z_j z_k$, $e_3 = z_1 z_2 z_3$. Then:
   - **(a) Exact curvature:** $\sum_{k=1}^3 w_k z_k^2 = -e_2$, so the leading angular curvature is
     $$
     \kappa = \frac{1}{2}\left|\sum_{k=1}^3 w_k z_k^2\right| = \frac{1}{2}|e_2| = \frac{1}{2}|e_1| = \frac{1}{2}|n_1 + n_2 + n_3| \in \left[0, \frac{1}{2}\right).
     $$
   - **(b) Exact first-order shift:** Rotating so $\theta_0 = 0$ ($e_2 = |e_2| > 0$), the shift $q = a'(0)/\epsilon$ satisfying $n_k \cdot q + \frac{1}{2}\sin(2\alpha_k) = 0$ is given **exactly** by $-2i\bar{q} = e_1 - \bar{e}_3$, hence
     $$
     |q| \le \frac{1}{2} + \kappa < 1 \qquad \text{for every positively spanning triple.}
     $$
   - **(c) Uniform finite-$\epsilon$ shift bounds:** For every $\epsilon \in (0, 1/8]$ and **every** positively spanning triple (including arbitrarily degenerate near-collinear and near-equilateral triples), the exact shift $a(\tau)$ solving $n_i \cdot a(\tau) = -D_i(\tau) + \bar{D}(\tau)$ satisfies
     $$
     |a'(\tau)| \le 3\epsilon, \qquad |a''(\tau)| \le 12\epsilon \qquad \forall \tau \in \mathbb{R}.
     $$
   - **(d) Universal 3-blocker rate lower bound:** For every $\epsilon > 0$ and every isolated 3-blocker opening of clearance $0 < s \le \frac{\pi^2}{16}\epsilon(2+\epsilon)$,
     $$
     R_3(\mathcal{O}) \ge \frac{32\sqrt{3}}{5\pi\sqrt{2+\epsilon}}\,\frac{s^{5/2}}{\sqrt{\epsilon}},
     $$
     and in the $\epsilon \downarrow 0$ limit, $K_3 \ge \frac{16\sqrt{6}}{5\pi} > \frac{249}{100}$ universally.

*Proof.*
1. By Clarke's first-order optimality condition for $\max \min_i g_i$ on $\mathbb{R}^2 \times S^1$ and Carathéodory's theorem in $\mathbb{R}^3$, there exists $I_0 \subseteq I$ with $1 \le |I_0| \le 4$ and $0 \in \mathrm{conv}\{\nabla g_i(o,\theta) : i \in I_0\}$. $|I_0| = 1$ is impossible since $|n_i| = 1$. If $|I_0| = 2$, then $n_1 + n_2 = 0$ (antipodal, $\alpha_2 = \alpha_1 + \pi$), which implies $\partial_\theta h_\theta(\alpha_2) = \partial_\theta h_\theta(\alpha_1)$ (same sign by $\pi$-periodicity of $h_\theta$). Moreover, shifting $o \mapsto o + t n_1^\perp$ strictly increases the distance to both strictly convex Minkowski sums $E_{\beta_1} \oplus E_\theta$ and $E_{\beta_2} \oplus E_\theta$, contradicting local maximality. Thus $|I_0| \in \{3, 4\}$.

2. By (3) and Theorem 1(1), $g_i(o+y, \theta+\tau) \ge s - |y| - \frac{\epsilon}{2}|\tau|$ for every $i = 1,\dots,M$. Thus the entire double cone $\{(y,\tau) : |y| + \frac{\epsilon}{2}|\tau| \le s,\; |\tau| \le \frac{\pi}{2}\}$ lies in $\mathcal{O}$. Integrating $\frac{1}{\pi} \cdot \pi (s - \frac{\epsilon}{2}|\tau|)^2$ over $|\tau| \le \min(\frac{2s}{\epsilon}, \frac{\pi}{2})$ gives $\frac{4 s^3}{3\epsilon}$ for $s \le \frac{\pi\epsilon}{4}$, and $\frac{4}{3\epsilon}(s^3 - (s-\frac{\pi\epsilon}{4})^3) = \frac{\pi s^2}{3}(3 - 3u + u^2) \ge \frac{\pi}{3} s^2$ (where $u = \frac{\pi\epsilon}{4s} \in (0, 1]$) for $s > \frac{\pi\epsilon}{4}$.

3. **(a)** Each $z_k$ is a root of $(z-z_1)(z-z_2)(z-z_3) = z^3 - e_1 z^2 + e_2 z - e_3 = 0$, so multiplying by $z_k^{-1} = \bar{z}_k$ gives $z_k^2 = e_1 z_k - e_2 + e_3 \bar{z}_k$. Taking the $w$-weighted sum and using $\sum w_k z_k = \sum w_k \bar{z}_k = 0$, $\sum w_k = 1$ gives $\sum w_k z_k^2 = -e_2$. Since $|z_k| = 1$, $|e_2| = |e_3 \bar{e}_1| = |e_1|$. Because $0 \in \mathrm{int}(\triangle z_1 z_2 z_3)$, the triangle is acute, so its orthocenter $e_1 = z_1+z_2+z_3$ lies strictly inside the unit disk: $|e_1| < 1$, hence $\kappa = |e_1|/2 < 1/2$.
   **(b)** With $\theta_0 = 0$ ($e_2 = |e_2| > 0$), $n_k \cdot q + \frac{1}{2}\sin(2\alpha_k) = \frac{1}{4i z_k^2}(z_k^4 + 2i\bar{q} z_k^3 + 2i q z_k - 1)$. Setting $z_4 = -\bar{e}_3 = -e_3^{-1}$ gives a quartic with roots $z_1, z_2, z_3, z_4$, product $-1$, vanishing $z^2$-coefficient $e_2 - \bar{e}_2 = 2i\,\mathrm{Im}(e_2) = 0$, and root sum $-2i\bar{q} = e_1 - \bar{e}_3$. Hence $2|q| = |e_1 - \bar{e}_3| \le |e_1| + 1 = 2\kappa + 1 < 2$.
   **(c)** By induction on $n \ge 2$ using $z_k^2 = e_1 z_k + e_3 \bar{z}_k - e_2$, write $z_k^n = A_n z_k + B_n \bar{z}_k + C_n$ with $A_2 = e_1, B_2 = e_3, C_2 = -e_2$ and
   $$
   A_{n+1} = A_n e_1 + C_n, \qquad B_{n+1} = A_n e_3, \qquad C_{n+1} = B_n - A_n e_2.
   $$
   Since $|e_1|, |e_2| < 1$ and $|e_3| = 1$, $M_n := \max(|A_n|, |B_n|, |C_n|)$ satisfies $M_{n+1} \le 2 M_n$ with $M_2 = 1$, so $M_n \le 2^{n-2}$ and $|A_{2m}| + |B_{2m}| \le 2^{2m-1} = \frac{1}{2}\cdot 4^m$ **uniformly over all positively spanning triples**. Now expand $h(\psi) = \frac{1}{2}\sqrt{1+k/2}\,(1 + r\cos 2\psi)^{1/2}$ where $r := \frac{k}{2+k} = \frac{2\epsilon+\epsilon^2}{2+2\epsilon+\epsilon^2}$ satisfies $\epsilon - r = \frac{\epsilon^2(1+\epsilon)}{2+2\epsilon+\epsilon^2} > 0$, so $r < \epsilon$. Using $|\binom{1/2}{j}| \le \frac{1}{2j}$ ($j \ge 1$), the $2m$-th cosine coefficient $c_m(\epsilon)$ satisfies $|c_1(\epsilon)| \le \frac{\sqrt{1+k/2}}{2}(\frac{r}{2} + \frac{r^3}{6(1-r^2)})$ and $|c_m(\epsilon)| \le \frac{\sqrt{1+k/2}}{4m(1-r)} r^m$ for $m \ge 2$. Summing $2m |c_m| (|A_{2m}|+|B_{2m}|)$ and $(2m)^2 |c_m| (|A_{2m}|+|B_{2m}|)$ for $\epsilon \le 1/8$ (where $4r < 1/2$ and $\sqrt{1+k/2} < 11/10$) yields $|a'(\tau)| \le 3\epsilon$ and $|a''(\tau)| \le 12\epsilon$ (certified in `P15_fourier_binomial_shift_bounds`).
   **(d)** By (3) and $n_i \cdot a(\tau) = -D_i(\tau) + \bar{D}(\tau)$, every pose $(o + a(\tau) + y', \theta + \tau)$ with $n_i \cdot y' \le s - \bar{D}(\tau)$ is feasible. By Theorem 1(2) and $H'(\theta) = 0$, $\bar{D}(\tau) \le \frac{\epsilon(2+\epsilon)}{4}\tau^2$. Every triangle circumscribed around the unit disk has area $\ge 3\sqrt{3}$. Integrating $\frac{3\sqrt{3}}{\pi}(s - \frac{\epsilon(2+\epsilon)}{4}\tau^2)^2$ over $|\tau| \le \sqrt{\frac{4s}{\epsilon(2+\epsilon)}}$ gives $\frac{32\sqrt{3}}{5\pi\sqrt{2+\epsilon}} s^{5/2}/\sqrt{\epsilon}$. $\square$

*Remark (Isosceles $K_3$ family).* For $n_1 = (1,0)$, $n_{2,3} = (-c, \pm\sqrt{1-c^2})$, $c \in (0,1)$, exact algebra gives $\sum w_i \cos(2\alpha_i) = 2c - 1$, $\kappa(c) = |2c-1|/2$, and $\mathrm{Area}(\Delta) = (1+c)^2/(c\sqrt{1-c^2})$. At $c = 4/5$, $K_3(4/5) < 4.185 < 5.740 < K_3(2/5)$ (proving the proposers' $c=2/5$ is not the global minimum of $K_3$).

---

## 5. Theorem 4: Global Boundedness and Integrability of Full-Process Intensity Densities

**Theorem 4.** *Over the entire parameter spaces $\Omega_3$ (all positively spanning 3-contact triples) and $\Omega_4$ (all positively spanning 4-contact quadruples):*
1. $0 \le J_3 K_3^{-2/5} \le \dfrac{3\sqrt{3}}{2}\left(\dfrac{16\sqrt{6}}{5\pi}\right)^{-2/5} < 2$, *vanishing continuously as $\kappa \to 0$ (equilateral) or $w_{\min} \to 0$ (collinear).*
2. $0 \le J_4 K_4^{-1/3} \le 4\left(\dfrac{4}{3}\right)^{-1/3} = 48^{1/3} < \dfrac{37}{10}$, *vanishing continuously as $J_4 \to 0$.*

*Proof.* Immediate from $J_3 \le 3\sqrt{3}/2$, $K_3 \ge 16\sqrt{6}/(5\pi) > 249/100$, $J_4 \le 4$, and $K_4 \ge 4/3$ (Theorems 2–3), with both rational inequalities certified in `P18_global_integrability_bounds`. Since $\Omega_3$ and $\Omega_4$ have finite measure, both integrands are globally bounded and integrable. $\square$

---

## 6. Theorem 5: Unconditional Two-Scale Tightness for All Pre-$t_0$ Openings

Fix any $t_0 > 0$, let $\mathcal{A}_{t_0}$ be the ellipses accepted in $[0, t_0]$, and let $\mathcal{U}_{t_0} = \{(x,\phi) : \min_{i \in \mathcal{A}_{t_0}} g_i(x,\phi) > 0\}$. For each connected component $\mathcal{O}$ of $\mathcal{U}_{t_0}$, let $\tau(\mathcal{O}) > t_0$ be the first arrival time of a Poisson proposal in $\mathcal{O}$ after $t_0$. Consider the set $\mathcal{C}_{t_0}$ of all connected components $\mathcal{O}$ of $\mathcal{U}_{t_0}$ whose maximum-clearance pose $(o,\theta)$ is either: (i) a large-$s$ opening ($s > \epsilon/16$), (ii) any 4-contact opening (all geometries, all degeneracies, all multiplicities), or (iii) any 3-contact opening that is either non-near-equilateral ($|e_2| \ge 20\epsilon$, where the local maximum is unique) or the global maximum of its 3-blocker cell. Let $\widetilde{T}_V^{(t_0)} := \max_{\mathcal{O} \in \mathcal{C}_{t_0}} \tau(\mathcal{O})$.

**Theorem 5.** *For every fixed $t_0 > 0$, $\lambda > 0$, and $z > 0$, with $\epsilon = \lambda V^{-1/7}$, there exist explicit constants $C_3(t_0), C_4(t_0) < \infty$ (independent of $\lambda, z, V$) such that*
$$
\limsup_{V\to\infty} \Pr\bigl(\widetilde{T}_V^{(t_0)} > z V^{17/7}\bigr) \le C_3(t_0)\lambda^{1/5} z^{-2/5} + C_4(t_0)\lambda^{4/3} z^{-1/3}.
$$

*Proof.* Set $t = z V^{17/7}$ and take $V$ large enough that $\epsilon \le 1/8$ and $t > 2 t_0$. By Theorem 3(1), every surviving $\mathcal{O} \in \mathcal{C}_{t_0}$ falls into one of four exhaustive classes:

1. **Large clearance ($s > \epsilon/16$):** By Theorem 3(2), every such component has 3D measure $R(\mathcal{O}) \ge \frac{4}{3\epsilon}(\frac{\epsilon}{16})^3 = \frac{\epsilon^2}{3072}$. Since components of $\mathcal{U}_{t_0}$ are pairwise disjoint inside $\mathbb{T}_V \times [0,\pi)$ of measure $V$, there are deterministically at most $\frac{3072 V}{\epsilon^2}$ such components. Conditioning on $\mathcal{A}_{t_0}$ and using independence of the Poisson rain on $(t_0, t]$, the union bound gives probability at most
$$
\frac{3072 V}{\epsilon^2} \exp\!\left(-(t-t_0)\frac{\epsilon^2}{3072}\right) = \frac{3072}{\lambda^2} V^{9/7} \exp\!\left(-\Omega(z\lambda^2 V^{15/7})\right) \longrightarrow 0.
$$

2. **4-contact openings ($0 < s \le \epsilon/16$):** Every 4-contact local maximum is formed by a 4-tuple of proposals in $[0, t_0]$. By the Mecke formula on $[0, t_0]$, the **Area Formula** for $\Phi_4 : (o, s, \theta, \alpha_1,\dots,\alpha_4) \mapsto (X_1,\dots,X_4)$ (which requires no injectivity for an upper bound), Theorem 2(2) ($\mathcal{D}_4 \le 4\epsilon((1+\epsilon)^2+s)^4 \le 4\epsilon(2)^4 = 64\epsilon$), and Theorem 3(2) ($R(\mathcal{O}) \ge \frac{4}{3} s^3/\epsilon$),
$$
\mathbb{E}\bigl[N_4^{(t_0)}(t)\bigr] \le \frac{t_0^4}{4!} V \cdot 16\pi^5 \cdot 64\epsilon \int_0^{\epsilon/16} \exp\!\left(-(t-t_0)\frac{4s^3}{3\epsilon}\right) ds \le C_4(t_0)\, V\epsilon^{4/3}(t-t_0)^{-1/3} \longrightarrow C_4(t_0)\lambda^{4/3} z^{-1/3}.
$$

3. **3-contact openings ($0 < s \le \epsilon/16$) via exact 6D centroid-polar dilation coarea:** For any triple $(X_1, X_2, X_3)$ with fixed $(\beta_1, \beta_2, \beta_3)$, change variables to centroid $\bar{X} = (X_1+X_2+X_3)/3 \in \mathbb{T}_V$ and orthonormal relative coordinates $(u_1, u_2) \in \mathbb{R}^4$ with $r^2 = |u_1|^2 + |u_2|^2 = \sum_{i=1}^3 |X_i - \bar{X}|^2$. The exact 2D Jacobian is $3$ (`P20_6D_centroid_polar_jacobian`), so $dX_1\,dX_2\,dX_3 = 3\,d\bar{X}\,r^3\,dr\,d\mathcal{H}^3(u)$. Under radial dilation $X_i(\mu) = \bar{X} + (1+\mu)(X_i - \bar{X})$, Danskin's theorem gives
$$
r\frac{\partial S_\epsilon}{\partial r} = \sum_{i=1}^3 w_i n_i \cdot (X_i - \bar{X}) = \sum_{i=1}^3 w_i n_i \cdot (X_i - o) = \sum_{i=1}^3 w_i\bigl(h_\theta(\alpha_i) + h_{\beta_i}(\alpha_i) + S_\epsilon\bigr) \ge 1 + S_\epsilon \ge 1.
$$
Since $|X_i - o| \le 1 + \epsilon + s \le 145/128 < 5/4$, we have $r^2 \le \sum |X_i - o|^2 \le 75/16$, so $R_{\max}^4 \le 5625/256$. Changing variables from $r$ to $S_\epsilon$ ($r^3\,dr \le r^4\,dS_\epsilon \le R_{\max}^4\,dS_\epsilon$) and integrating over $u \in S^3$ ($\mathcal{H}^3(S^3) = 2\pi^2$) yields the **singularity-free global measure bound**
$$
\mathrm{Vol}_6\bigl\{(X_1,X_2,X_3) : 0 < S_\epsilon \le s\bigr\} \le 6\pi^2 \cdot \frac{5625}{256} V s = \frac{16875\pi^2}{128} V s < 1302\,V s.
$$
Now let $\delta_j := g_j(o,\theta) - s \ge 0$ for extra blockers $j \notin \{1,2,3\}$, and set $\eta := 3\sqrt{\epsilon s}$:
   - **Subcase A1 (all $\delta_j \ge \eta$):** For $|\tau| \le \tau_0 := \sqrt{\frac{s}{\epsilon(2+\epsilon)}}$ and $|y'| \le s/2$, Theorem 3(3c) gives $|a(\tau)| + \frac{\epsilon}{2}|\tau| \le \frac{7}{2}\epsilon\tau_0 \le \frac{7}{2\sqrt{2}}\sqrt{\epsilon s} < 3\sqrt{\epsilon s} = \eta$ (since $49/8 < 9$), so $g_j \ge s/2 > 0$ and $g_1,g_2,g_3 \ge s/4 > 0$. Thus $R(\mathcal{O}) \ge \frac{s^{5/2}}{2\sqrt{\epsilon(2+\epsilon)}}$.
   - **Subcase A2(i) (exactly one extra blocker $j$ has $\delta_j < \eta$):** Set $L_j(\tau) := n_j \cdot a(\tau) + D_j(\tau)$. By Theorem 1(2) and Theorem 3(3c), $|L_j''(\tau)| \le (12 + 17/16)\epsilon < 14\epsilon$. Choosing $\sigma \in \{\pm 1\}$ with $\sigma L_j'(0) \le 0$, for $\tau = \sigma u$ with $0 \le u \le \sqrt{s/(28\epsilon)}$ and $|y'| \le s/4$, $L_j(\sigma u) \le 7\epsilon u^2 \le s/4$, so $g_j \ge s/2 > 0$ and $g_1,g_2,g_3 \ge s/4 > 0$. Thus a half-cylinder survives with $R(\mathcal{O}) \ge \frac{s^{5/2}}{16\sqrt{28\epsilon}}$.
   - Integrating $\exp(-(t-t_0) c_3' s^{5/2}/\sqrt{\epsilon})$ against $d\mathrm{Vol}_6 \le 1302 V\,ds$ gives $\mathbb{E}[N_{3,\mathrm{A1+A2(i)}}^{(t_0)}(t)] \le C_3(t_0) V \epsilon^{1/5} (t-t_0)^{-2/5} \to C_3(t_0)\lambda^{1/5} z^{-2/5}$.

4. **Subcase A2(ii) (at least two extra blockers $j_1, j_2$ have $\delta_{j_1}, \delta_{j_2} < \eta = 3\sqrt{\epsilon s}$):** Each extra blocker lies in the Steiner shell $\{X : s \le g(o,\theta; X) \le s + \eta\}$ of area $\le 2\pi(1+\epsilon)\eta + \pi(2s\eta + \eta^2) \le 8\pi\sqrt{\epsilon s}$. By the Mecke formula for 5-tuples in $[0, t_0]$ and Theorem 3(2) ($R(\mathcal{O}) \ge \frac{4}{3} s^3/\epsilon$),
$$
\mathbb{E}\bigl[N_{5,\mathrm{A2(ii)}}^{(t_0)}(t)\bigr] \le C_5(t_0) V\epsilon \int_0^{\epsilon/16} s \exp\!\left(-(t-t_0)\frac{4s^3}{3\epsilon}\right) ds = O\bigl(t_0^5 V\epsilon^{5/3} t^{-2/3}\bigr) = O\bigl(t_0^5 \lambda^{5/3} z^{-2/3} V^{-6/7}\bigr) \longrightarrow 0.
$$
Summing the four bounds proves Theorem 5. $\square$

---

## 7. Theorem 6: Exact Conditional Reduction Theorem for the Full Conjecture

To pass from Theorems 1–5 to the full limit (1) for $T_V$, exactly two probabilistic ingredients on the full RSA dynamics remain open:

- **(H1) Uniform Late-Time Contact-Intensity Convergence:** For $m \in \{3, 4\}$, the unconditional intensity measure $\mu_{m,V,\epsilon}(ds, d\xi)$ of accepted $m$-blocker openings of clearance $s$ (integrated over all arrival times $t_i \in (0,\infty)$) satisfies (i) a uniform bound $\mu_{m,V,\epsilon}(ds, d\xi) \le C_* V \epsilon^{m-3}\,ds\,d\xi$ on $0 < s \le \epsilon/16$, and (ii) weak convergence $V^{-1}\epsilon^{-(m-3)} \mu_{m,V,\epsilon}(ds, d\xi) \to \rho_m^\infty(\xi)\,ds\,d\xi$ to the infinite-volume jammed disk-RSA contact densities $\rho_3^\infty, \rho_4^\infty \in L^\infty$ (independent of $\lambda$).
- **(H2) Spatial Decorrelation / Chen–Stein Poisson Approximation:** The point process of openings surviving past $t = z V^{17/7}$ satisfies asymptotic Poissonity (vanishing covariance of distinct surviving openings on $\mathbb{T}_V$).

**Theorem 6 (Exact Conditional Reduction).** *Assume (H1) and (H2). Then the full PC-91189 conjecture (1) holds for every fixed $\lambda, z > 0$, with finite, strictly positive, $\lambda$-independent constants*
$$
A = \Gamma\!\left(\frac{7}{5}\right) \int_{\Omega_3} \rho_3^\infty(\xi)\,J_3(\xi)\,K_3(\xi)^{-2/5}\,d\xi, \qquad
B = \Gamma\!\left(\frac{4}{3}\right) \int_{\Omega_4} \rho_4^\infty(\xi)\,J_4(\xi)\,K_4(\xi)^{-1/3}\,d\xi.
$$
*Moreover, finiteness ($A, B < \infty$) is unconditionally guaranteed by Theorem 4 whenever $\rho_3^\infty, \rho_4^\infty \in L^\infty$, and strict positivity ($A \ge a > 0$, $B \ge b > 0$) is unconditionally guaranteed by the proposers' protected-patch theorem.*

*Proof.* By Theorems 1–3, the large-$s$ tail ($s > \epsilon/16$) and 5-blocker interference vanish as $V\to\infty$, while on $0 < s \le \epsilon/16$ the rescaled substitutions $s = x/V$ ($m=3$) and $s = x/(V\epsilon)$ ($m=4$) yield $(t-1)R_3 \to z K_3 x^{5/2}/\sqrt{\lambda}$ and $(t-1)R_4 \to z K_4 x^3/\lambda^4$. By (H1), Theorem 4, and dominated convergence, the expected number of surviving openings converges to $A\lambda^{1/5} z^{-2/5} + B\lambda^{4/3} z^{-1/3}$ with $A, B \in (0,\infty)$. By (H2), the void probability converges to $\exp(-A\lambda^{1/5} z^{-2/5} - B\lambda^{4/3} z^{-1/3})$. $\square$
