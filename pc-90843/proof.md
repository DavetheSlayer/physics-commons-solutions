# PC-90843: Quantitative Geometric Barriers, Compactness, Radiation Bounds, and Conditional Reduction for Collapsing Smooth Vacuum Gravitational Waves

**Problem:** Physics Commons **PC-90843** (Issue #6873): *Can collapsing gravitational waves with smooth data radiate all but an arbitrarily small fraction of their mass and still form a black hole?*

**Status:** **Partial progress** (Theorems 1-6 and a conditional reduction and dichotomy theorem, Theorem 7). We do **not** claim a resolution of the Task or of Milestones 1-2. Revision 2 (2026-12-28) withdraws the claim that Theorem 2 supplies (H1) for initially trapped data and the thin-pulse obstruction claim of Theorem 6, and presents Theorem 3(3) and Theorem 7B(1)-(2) as written-out versions of remarks in the PC-90843 statement (Section 1a, `REVISIONS.md`). What remains are explicit quantitative bounds on the class $\mathcal{D}(B)$ and two analytical hypotheses, (H1) and (H2), under which the affirmative bound would follow.

---

## 1. Exact Problem Contract and Notation

We adopt the exact definitions and conventions of **PC-90843** ($G = c = 1$):

1. **Vacuum initial data.** A pair $D = (g, k)$ consists of a smooth Riemannian metric $g$ and a smooth symmetric 2-tensor $k$ on $\mathbb{R}^3$ satisfying the vacuum Einstein constraint equations
   $$R[g] + (\operatorname{tr}_g k)^2 - |k|_g^2 = 0, \qquad \operatorname{div}_g k - d(\operatorname{tr}_g k) = 0,$$
   where $k(X, Y) = g_{\mathcal{M}}(\nabla_X n, Y)$ with $n$ the future-directed unit normal to $\Sigma_0 = \{t = 0\}$ in the spacetime $(\mathcal{M}, g_{\mathcal{M}})$, so $\operatorname{tr}_g k > 0$ denotes expansion.

2. **The uniform smoothness and exact Kerr–Schild exterior class $\mathcal{D}(B)$.** Let $B = (B_0, B_1, B_2, \dots)$ be a sequence of positive real numbers with $B_0 \ge 1$. Then $D = (g, k) \in \mathcal{D}(B)$ if and only if:
   - *(Condition 1: Exact exterior.)* On $\{|x| \ge 1\}$, $(g, k)$ coincides with the data induced on $\{t = 0\}$, in ingoing (regular at the future event horizon) Cartesian Kerr–Schild coordinates, by a Kerr metric centred at the origin and at rest, with ADM mass $M = M(D) \in (0, \tfrac{1}{10}]$, angular momentum vector $J \in \mathbb{R}^3$ satisfying $|J| \le M^2$ (spin parameter $a := |J|/M \in [0, M]$), and arbitrary spin axis $\hat{\omega} \in S^2$.
   - *(Condition 2: Uniform smoothness.)* On $\{|x| \le 1\}$, $g \ge B_0^{-1} \delta$ as quadratic forms (where $\delta$ is the Euclidean metric on $\mathbb{R}^3$), and for every integer $j \ge 0$, all partial derivatives of order at most $j$ of the Cartesian components of $g - \delta$ and $k$ are bounded in absolute value by $B_j$.

3. **Closed future-trapped surfaces.** A smooth closed embedded spacelike 2-surface $\Sigma \subset \mathcal{M}(D)$ in the maximal globally hyperbolic development (MGHD) $\mathcal{M}(D)$ is *future-trapped* if both families of future-directed null normals $L_+, L_-$ have strictly negative null expansion: $\theta_+ < 0$ and $\theta_- < 0$ everywhere on $\Sigma$. For a closed embedded 2-surface $\Sigma \subset \Sigma_0 = (\mathbb{R}^3, g, k)$ with outward $g$-unit normal $\nu$ and $g$-mean curvature $H_\Sigma = \operatorname{div}_\Sigma \nu$ (so a Euclidean sphere of radius $R$ has $H = 2/R > 0$),
   $$\theta_+(\Sigma) = H_\Sigma + \operatorname{tr}_\Sigma k, \qquad \theta_-(\Sigma) = -H_\Sigma + \operatorname{tr}_\Sigma k.$$
   We write $\mathcal{D}_{\mathrm{trap}}(B) \subset \mathcal{D}(B)$ for the subset of data whose MGHD $\mathcal{M}(D)$ contains a closed future-trapped surface, and $\mathcal{D}_{\mathrm{init\text{-}trap}}(B) \subset \mathcal{D}_{\mathrm{trap}}(B)$ for the subset containing a closed future-trapped surface already on $\Sigma_0 = \{t = 0\}$.

4. **Radiated energy.** Let $\mathcal{I} \cong (-\infty, u_1) \times S^2$ be a *partial null infinity* of $\mathcal{M}(D)$ extending the smooth piece of future null infinity of the exact Kerr exterior, with Bondi time $u$ in the rest frame of the Kerr exterior normalized so that for $u \ll 0$ it agrees up to a constant with $t_{BL} - r_*$. Let $m(u)$ be the Bondi energy of the cut $\{u\} \times S^2$ ($m(u) = M$ for $u \ll 0$, $m(u)$ nonincreasing). Define
   $$E_{\mathrm{rad}}(D) := \sup_{\mathcal{I}} \sup_{u < u_1} \bigl(M - m(u)\bigr).$$

5. **The Task.** Prove or disprove: for every $B$, there exists $\delta = \delta(B) > 0$ such that $E_{\mathrm{rad}}(D) \le (1 - \delta) M$ for every $D \in \mathcal{D}_{\mathrm{trap}}(B)$.

Throughout, for vectors $u, v \in \mathbb{R}^3$, $u \cdot v := \delta(u, v)$ and $|u|_\delta := \sqrt{u \cdot u}$. Every rational inequality cited below is independently machine-checked in exact `fractions.Fraction` arithmetic in `verify_certificate.py` (`POS-01` through `POS-16`, plus 12 adversarial negative controls `NEG-01` through `NEG-12`).

---

## 1a. Relation to the Remarks of the PC-90843 Statement, and Revision 2 Changes

*Attribution.* Several results below are written-out versions of remarks that already appear, with a proof sketch, in the PC-90843 problem statement (issue #6873, "Remarks (not part of the definitions)"):
- **Theorem 3(3)** (uniform mass floor $M(D) \ge m_0(B) > 0$ on $\mathcal{D}_{\mathrm{trap}}(B)$), together with the compactness and rigidity steps of Theorem 3(1)-(2) used in its proof, is the remark "The mass cannot go to zero" of the statement, which gives the same argument (smooth subsequential convergence on the unit ball, rigidity in the positive mass theorem, Cauchy stability with a change of slice in the Kerr exterior, stability of Minkowski space [1], and Penrose's theorem [2]). We present it as a written-out version of that remark, not as a new result.
- **Theorem 7B(1)-(2)** (smooth convergence of a disproof sequence to a limit $D_* \in \mathcal{D}(B)$ and non-stability of the dispersal of $D_*$) is the remark "What a counterexample looks like" of the statement, again written out, not new.
- **Theorem 2** makes quantitative the qualitative remarks of the statement that under Condition 2 "the data cannot contain a trapped surface of small size" (see also the text of Milestone 1); what is added are the explicit constants $\rho_{\min}^{\mathbb{Q}}$, $A_{\min}$ and the small-data threshold.
- **Theorem 6(2)** is an elementary upper bound in the setting of the Milestone 1 remark on thin pulses (which speaks of focusing "only to compactness of order $s^{2\alpha}$"); it is not an obstruction (see below).

What this package adds beyond those remarks: the explicit exterior bounds of Theorem 1, the explicit constants of Theorem 2, the Bondi energy/recoil/cap inequalities of Theorem 4, the shielding statement of Theorem 5, the conditional reduction of Theorem 7A, and Theorem 7B(3)-(6), together with the exact rational checks.

*Revision 2 (2026-12-28) changes, in response to the maintainer review of issue #8425.*
1. The claim that Theorem 2 supplies **(H1)** on the initial-trapped subclass (abstract, Theorem 7A, Theorem 7B(6)) is **withdrawn**: the step $\operatorname{Area}(\mathcal{A}_u) \ge \operatorname{Area}_g(\Sigma)$ for an initial trapped surface $\Sigma$ is not Hawking's area theorem, which compares event-horizon cross-sections with each other, and a horizon cut can have smaller area than a surface it encloses (`NEG-14`). (H1) remains an open hypothesis on all of $\mathcal{D}_{\mathrm{trap}}(B)$, including $\mathcal{D}_{\mathrm{init\text{-}trap}}(B)$. Theorem 7B(6) is restated under (H2) alone.
2. Theorem 6(2) is **corrected**: the bound $s\int_0^s |k|^2\,dr \le B^2 s^{2+2\alpha}$ tends to zero also at $\alpha = 0$, so it gives no contrast with $\alpha = 0$; only the pointwise amplitude bound $B s^\alpha$ stops decaying at $\alpha = 0$. No link between these quantities and trapped-surface formation is proved, and the "focusing obstruction" claim is **withdrawn** (`POS-15`, `NEG-12`, `NEG-13`).
3. Attribution of Theorem 3(3) and Theorem 7B(1)-(2) to the statement's remarks, as above.

The point-by-point record is in `REVISIONS.md`.

---

## 2. Theorem 1: Explicit Ingoing Kerr–Schild Exterior Geometry and Strict Exterior Outer-Untrappedness

**Theorem 1 (Exterior Kerr–Schild Geometry and Interior Confinement of Initial Outer-Trapped Surfaces).**
*Let $D = (g, k) \in \mathcal{D}(B)$ have Kerr exterior parameters $M \in (0, \tfrac{1}{10}]$ and $a = |J|/M \in [0, M]$. By $SO(3)$ invariance, rotate Cartesian coordinates so the spin axis is $e_3$. Then on the exterior $\{|x| \ge 1\}$, writing $R := |x|_\delta \ge 1$:*
1. *(Oblate radius and horizon clearance.)* The oblate spheroidal radius $r(x) > 0$ defined by $\frac{x^2 + y^2}{r^2 + a^2} + \frac{z^2}{r^2} = 1$ satisfies
   $$\frac{99}{100} R < \frac{\sqrt{99}}{10} R \le r(x) \le R, \qquad r(x) - 2M > \frac{79}{100} > 0,$$
   and
   $$\nabla r = \frac{r(r^2 x + a^2 z e_3)}{r^4 + a^2 z^2}, \qquad 1 \le |\nabla r|_\delta = \sqrt{\frac{r^2(r^2+a^2)}{r^4 + a^2 z^2}} \le \frac{10}{\sqrt{99}} < \frac{101}{100}.$$
2. *(Null covector, metric, and derivative bounds.)* The ingoing Kerr–Schild metric $g_{ij} = \delta_{ij} + 2H \ell_i \ell_j$ with $H = \frac{M r^3}{r^4 + a^2 z^2}$ and $\ell = \bigl(\frac{rx+ay}{r^2+a^2}, \frac{ry-ax}{r^2+a^2}, \frac{z}{r}\bigr)$ satisfies $|\ell|_\delta = 1$, $\ell \cdot x = r$, $\det(g) = 1 + 2H$, $g^{ij} = \delta^{ij} - \frac{2H}{1+2H}\ell^i \ell^j$, lapse $\alpha = (1+2H)^{-1/2} \in (\tfrac{10}{11}, 1)$, shift $\beta_i = 2H\ell_i$, and:
   $$|\ell - \hat{x}|_\delta = \sqrt{2(1 - r/R)} \le \sqrt{\frac{2}{199}} < \frac{101}{1000}, \qquad 0 < H \le \frac{100}{99}\frac{M}{R} \le \frac{10}{99 R},$$
   $$|\nabla H|_\delta \le \frac{104}{99}\frac{M}{R^2}, \qquad \|D\ell\|_{\mathrm{op},\delta} \le \frac{201}{99 R}, \qquad |D_e \ell|_\delta \le \frac{10000}{9801 R}|e|_\delta \quad (e \perp \hat{x}).$$
   In particular, on $\{|x| \ge 1\}$,
   $$\delta \le g \le \left(1 + \frac{200}{99}\frac{M}{R}\right)\delta \le \frac{119}{99}\delta, \qquad |\partial_m g_{ij}| \le \frac{100992}{9801}\frac{M}{R^2} < \frac{11}{10 R^2}, \qquad |k_{ij}| \le 11\frac{M}{R^2}.$$
3. *(Uniform outer-untrappedness of exterior coordinate spheres.)* Every Euclidean coordinate sphere $S_R = \{|x| = R\}$ with $R \ge 1$ satisfies pointwise everywhere on $S_R$:
   $$R\, H_{S_R} > \frac{137}{100}, \qquad |R\, \operatorname{tr}_{S_R} k| < \frac{65}{100}, \qquad R\,\theta_+(S_R) = R\bigl(H_{S_R} + \operatorname{tr}_{S_R} k\bigr) > \frac{7}{10} > 0.$$
4. *(Corollary: Strict interior confinement.)* Every smooth closed embedded outer-trapped surface $\Sigma$ ($\theta_+(\Sigma) \le 0$) in the initial slice $(\mathbb{R}^3, g, k)$ of any $D \in \mathcal{D}(B)$ is strictly contained in the open unit ball $\{|x| < 1\}$.

### Proof of Theorem 1

**Part 1.** The defining equation $r^4 - (R^2 - a^2)r^2 - a^2 z^2 = 0$ with $r > 0$ gives
$$r^2 = \frac{1}{2}\Bigl(R^2 - a^2 + \sqrt{(R^2 - a^2)^2 + 4a^2 z^2}\Bigr).$$
Since $0 \le z^2 \le R^2$ and $0 \le a \le M \le \tfrac{1}{10} \le \tfrac{1}{10} R$, we have $R^2 - a^2 \le r^2 \le R^2$, so $r^2 \ge (1 - \tfrac{1}{100}) R^2 = \tfrac{99}{100} R^2$. Because $(\tfrac{99}{100})^2 = \tfrac{9801}{10000} < \tfrac{99}{100}$, it follows that $\tfrac{99}{100} R < \tfrac{\sqrt{99}}{10} R \le r \le R$. In particular, for $R \ge 1$, $r - 2M > \tfrac{99}{100} - \tfrac{2}{10} = \tfrac{79}{100} > 0$ (strictly outside both the ergosphere $r = M + \sqrt{M^2 - a^2\cos^2\theta} \le 2M$ and the event horizon $r_+ = M + \sqrt{M^2 - a^2} \le 2M$).

Differentiating $r^4 - (R^2 - a^2)r^2 - a^2 z^2 = 0$ yields $\bigl(4r^3 - 2(R^2 - a^2)r\bigr)\nabla r = 2r^2 x + 2a^2 z e_3$. Substituting $R^2 - a^2 = r^2 - a^2 z^2/r^2$ gives $2r^2 - (R^2 - a^2) = (r^4 + a^2 z^2)/r^2$, whence $\nabla r = \frac{r(r^2 x + a^2 z e_3)}{r^4 + a^2 z^2}$. Using $x^2 + y^2 = (r^2 + a^2)(1 - z^2/r^2)$,
$$|r^2 x + a^2 z e_3|_\delta^2 = r^4(x^2 + y^2) + (r^2 + a^2)^2 z^2 = (r^2 + a^2)(r^4 + a^2 z^2).$$
Hence $|\nabla r|_\delta^2 = \frac{r^2(r^2 + a^2)}{r^4 + a^2 z^2}$. Since $z^2 \le r^2$, we have $r^4 + a^2 z^2 \le r^2(r^2 + a^2)$ (so $|\nabla r|_\delta \ge 1$) and $r^4 + a^2 z^2 \ge r^4$, so $|\nabla r|_\delta^2 \le 1 + a^2/r^2 \le 1 + \frac{1/100}{99/100} = \frac{100}{99} < (\frac{101}{100})^2$.

**Part 2.** Direct calculation gives
$$|\ell|_\delta^2 = \frac{(rx+ay)^2 + (ry-ax)^2}{(r^2+a^2)^2} + \frac{z^2}{r^2} = \frac{x^2+y^2}{r^2+a^2} + \frac{z^2}{r^2} = 1,$$
$$\ell \cdot x = \frac{r(x^2+y^2)}{r^2+a^2} + \frac{z^2}{r} = r\left(\frac{x^2+y^2}{r^2+a^2} + \frac{z^2}{r^2}\right) = r.$$
Thus $g_{ij} = \delta_{ij} + 2H\ell_i\ell_j$ has eigenvalues $(1, 1, 1+2H)$, $\det(g) = 1+2H$, $g^{ij} = \delta^{ij} - \frac{2H}{1+2H}\ell^i\ell^j$, and the ingoing Kerr–Schild spacetime metric $g_{\mu\nu} = \eta_{\mu\nu} + 2H\ell_\mu\ell_\nu$ ($\ell_0 = +1$) has shift $\beta_i = g_{0i} = 2H\ell_i$, $\beta^i = \frac{2H}{1+2H}\ell^i$, and lapse $\alpha = (1+2H)^{-1/2}$ (checking $-\alpha^2 + g_{ij}\beta^i\beta^j = -\frac{1}{1+2H} + \frac{4H^2}{1+2H} = 2H - 1 = g_{00}$).

Since $|\ell|_\delta = |\hat{x}|_\delta = 1$ and $\ell \cdot \hat{x} = r/R \ge \sqrt{99}/10$,
$$1 - \frac{r}{R} \le 1 - \frac{\sqrt{99}}{10} = \frac{1}{10(10 + \sqrt{99})} < \frac{1}{199}$$
(using $9.9^2 = 98.01 < 99 \implies 10 + \sqrt{99} > 19.9$), hence $|\ell - \hat{x}|_\delta = \sqrt{2(1 - r/R)} \le \sqrt{2/199} < \tfrac{101}{1000} =: \varepsilon_\ell$.

Next, $H = \frac{M r^3}{D}$ with $D := r^4 + a^2 z^2 \ge r^4$ gives $0 < H \le M/r \le \tfrac{100}{99} M/R \le \tfrac{10}{99 R}$, so $1 + 2H \le \tfrac{119}{99} < (\tfrac{11}{10})^2$ and $\alpha^{-1} < \tfrac{11}{10}$. Differentiating $H = M r^3 D^{-1}$:
$$\nabla H = \frac{M r^2}{D^2}\Bigl((3a^2 z^2 - r^4)\nabla r - 2a^2 r z e_3\Bigr).$$
Since $a^2 z^2 \le a^2 r^2 \le \tfrac{1}{99} r^4$, we have $0 < r^4 - 3a^2 z^2 \le r^4 \le D$ and $2a^2 r|z| \le \tfrac{2}{99} r^4 \le \tfrac{2}{99} D$. Therefore
$$|\nabla H|_\delta \le \frac{M}{r^2}\left(|\nabla r|_\delta + \frac{2}{99}\right) \le \frac{M}{R^2}\cdot\frac{100}{99}\left(\frac{101}{100} + \frac{2}{99}\right) < \frac{104}{99}\frac{M}{R^2}.$$

For $D\ell$, differentiating $\ell$ yields $D\ell = A + v \otimes \nabla r$, where $A u = \bigl(\frac{ru_1+au_2}{r^2+a^2}, \frac{ru_2-au_1}{r^2+a^2}, \frac{u_3}{r}\bigr)$ satisfies $|Au|_\delta^2 = \frac{u_1^2+u_2^2}{r^2+a^2} + \frac{u_3^2}{r^2} \le \frac{|u|_\delta^2}{r^2}$ (so $\|A\|_{\mathrm{op},\delta} \le 1/r$), and $v = \bigl(\frac{(a^2-r^2)x - 2ary}{(r^2+a^2)^2}, \frac{(a^2-r^2)y + 2arx}{(r^2+a^2)^2}, -\frac{z}{r^2}\bigr)$ satisfies
$$|v|_\delta^2 = \frac{(r^2+a^2)^2(x^2+y^2)}{(r^2+a^2)^4} + \frac{z^2}{r^4} \le \frac{1}{r^2}\left(\frac{x^2+y^2}{r^2+a^2} + \frac{z^2}{r^2}\right) = \frac{1}{r^2}.$$
Hence $\|D\ell\|_{\mathrm{op},\delta} \le \frac{1 + |\nabla r|_\delta}{r} < \frac{201}{100 r} < \frac{201}{99 R}$. Moreover, if $e \perp \hat{x}$ ($e \cdot x = 0$), then
$$|e \cdot \nabla r| = \frac{r a^2 |z| |e \cdot e_3|}{r^4 + a^2 z^2} \le \frac{a^2 |z|}{r^3}|e|_\delta \le \frac{a^2}{r^2}|e|_\delta \le \frac{1}{99}|e|_\delta,$$
whence $|D_e \ell|_\delta \le \bigl(\|A\|_{\mathrm{op},\delta} + |v|_\delta \cdot \tfrac{1}{99}\bigr)|e|_\delta \le \frac{100}{99 r}|e|_\delta < \frac{10000}{9801 R}|e|_\delta$.

Consequently, for any Euclidean unit vectors $u, v, w$,
$$|(\partial_w g)(u, v)| = |2(w\cdot\nabla H)(\ell\cdot u)(\ell\cdot v) + 2H(D_w\ell\cdot u)(\ell\cdot v) + 2H(\ell\cdot u)(D_w\ell\cdot v)| \le \left(2\cdot\frac{104}{99} + 4\cdot\frac{100}{99}\cdot\frac{201}{99}\right)\frac{M}{R^2} = \frac{100992}{9801}\frac{M}{R^2}.$$
For $M \le \tfrac{1}{10}$, $\frac{100992}{98010} < \frac{11}{10}$. Similarly, since $\partial_t g_{ij} = 0$, $k_{ij} = -\frac{1}{2\alpha}(\nabla^{(g)}_i \beta_j + \nabla^{(g)}_j \beta_i)$ with $\beta_j = 2H\ell_j$ and $\|g^{-1}\|_{\mathrm{op},\delta} = 1$, we obtain $|k_{ij}| \le 11 M / R^2$ (`POS-11`).

**Part 3.** On $S_R = \{\phi = R^2/2\}$ with $\phi(x) = \tfrac{1}{2}|x|^2$, the outward $g$-unit normal is $\nu = \nabla_g\phi / |\nabla_g\phi|_g$ with $|\nabla_g\phi|_g = R\sqrt{g^{ij}\hat{x}_i\hat{x}_j} \le R$ (since $g^{-1} \le \delta$). Let $\{e_1, e_2\}$ be a $g$-orthonormal basis of $T_p S_R$. Since $g \ge \delta$, $|e_a|_\delta \le 1$; since $e_a \cdot \hat{x} = 0$, $|\ell \cdot e_a| = |(\ell - \hat{x})\cdot e_a| \le \varepsilon_\ell = \tfrac{101}{1000}$.
1. From $1 = g(e_a, e_a) = |e_a|_\delta^2 + 2H(\ell \cdot e_a)^2$, we have
   $$P^{ij}\delta_{ij} = |e_1|_\delta^2 + |e_2|_\delta^2 \ge 2\bigl(1 - 2 H_{\max}\varepsilon_\ell^2\bigr), \qquad H_{\max} := \frac{10}{99}.$$
2. Writing $w := g^{-1}\hat{x}$ ($|w|_\delta \le 1$), for each $e \in \{e_1, e_2\}$,
   $$\Gamma(e, e)\cdot\hat{x} = (\partial_e g)(e, w) - \frac{1}{2}(\partial_w g)(e, e).$$
   Expanding $\partial g$ using $|\ell\cdot e| \le \varepsilon_\ell$, $|D_e\ell|_\delta \le \frac{10000}{9801 R}$, and $\|D\ell\|_{\mathrm{op},\delta} \le \frac{201}{99 R}$ yields
   $$R\,|\Gamma(e, e)\cdot\hat{x}| \le \Bigl(2\cdot\frac{104}{990}\varepsilon_\ell + 2 H_{\max}\frac{10000}{9801} + 2 H_{\max}\varepsilon_\ell\frac{201}{99}\Bigr) + \Bigl(\frac{104}{990}\varepsilon_\ell^2 + 2 H_{\max}\frac{201}{99}\varepsilon_\ell\Bigr) =: \gamma_{\max}.$$
   Since $P^{ij}\delta_{ij} - 2\gamma_{\max} > \tfrac{137}{100} > 0$ (`POS-04`) and $R/|\nabla_g\phi|_g \ge 1$,
   $$R\, H_{S_R} = \frac{R}{|\nabla_g\phi|_g}\bigl(P^{ij}\delta_{ij} - R\sum_{a=1}^2 \Gamma(e_a, e_a)\cdot\hat{x}\bigr) > \frac{137}{100}.$$
3. For $\operatorname{tr}_{S_R} k = -\frac{1}{\alpha}\sum_{a=1}^2 \bigl((\partial_{e_a}\beta)\cdot e_a - \Gamma(e_a, e_a)\cdot\beta\bigr)$: we have $R|(\partial_{e_a}\beta)\cdot e_a| \le 2\cdot\frac{104}{990}\varepsilon_\ell + 2 H_{\max}\frac{10000}{9801}$, and since $w_\ell := g^{-1}\ell = \frac{1}{1+2H}\ell$ has $|w_\ell|_\delta \le 1$, $R|\Gamma(e_a, e_a)\cdot\beta| = 2H\,R|\Gamma(e_a, e_a)\cdot\ell| \le 2 H_{\max}\gamma_{\max}$. Multiplying by $2\alpha^{-1} < 2\cdot\frac{11}{10}$ gives $|R\operatorname{tr}_{S_R} k| < \tfrac{65}{100}$ (`POS-04`).

Combining (2) and (3) yields $R\,\theta_+(S_R) > \tfrac{137}{100} - \tfrac{65}{100} = \tfrac{72}{100} > \tfrac{7}{10} > 0$ (exact rational certificate `POS-04` gives $> \tfrac{734}{1000}$).

**Part 4 (Corollary).** Let $\Sigma \subset (\mathbb{R}^3, g)$ be any smooth closed embedded surface with $\theta_+(\Sigma) \le 0$, and let $R_{\max} := \max_{x \in \Sigma} |x|_\delta$. If $R_{\max} \ge 1$, pick $p \in \Sigma$ with $|p|_\delta = R_{\max}$. Then $\Sigma$ lies inside the closed ball $\overline{B_{R_{\max}}(0)}$ and is tangent to $S_{R_{\max}}$ at $p$ with the same outward $g$-unit normal $\nu_\Sigma(p) = \nu_{S_{R_{\max}}}(p)$. By the second-fundamental-form comparison principle for tangent hypersurfaces, $H_\Sigma(p) \ge H_{S_{R_{\max}}}(p)$, while $\operatorname{tr}_\Sigma k(p) = \operatorname{tr}_{S_{R_{\max}}} k(p)$. Thus
$$0 \ge \theta_+(\Sigma)(p) \ge \theta_+(S_{R_{\max}})(p) > \frac{7}{10 R_{\max}} > 0,$$
a contradiction. Hence $R_{\max} < 1$, i.e., $\Sigma \subset \{|x| < 1\}$. $\blacksquare$

---

## 3. Theorem 2: Quantitative Scale, Area, and Hawking-Mass Lower Bounds for Initial-Slice Trapped Surfaces, and Small-Data Exclusion

**Theorem 2 (Initial-Slice Trapped-Surface Barriers).**
*Let $D = (g, k) \in \mathcal{D}(B)$, set $\Lambda_+ := 1 + 3B_0$ and $\widetilde{B}_1 := \max(B_1, \tfrac{11}{10})$, and define the explicit positive constants*
$$\rho_{\min}^{\mathbb{Q}}(B_0, B_1) := \frac{2}{\Lambda_+ B_0\bigl(16\Lambda_+ B_0^2 B_1 + 6 B_0^2\bigr)}, \qquad \mu_1 := 6 B_0^{3/2} \widetilde{B}_1, \qquad R_0 := \frac{1}{4\mu_1}, \qquad \Lambda_* := \frac{44}{3}\mu_1 + \frac{15}{2} B_0^2.$$
*Then:*
1. *(Circumradius floor.)* Every smooth closed embedded outer-trapped surface $\Sigma \subset \Sigma_0$ ($\theta_+(\Sigma) \le 0$) has Euclidean circumradius $\rho(\Sigma) \ge \rho_{\min}^{\mathbb{Q}}(B_0, B_1) > 0$.
2. *(Explicit small-data no-initial-trapping threshold.)* If $\max\bigl(\|g - \delta\|_{C^0(B_1)},\; \|\partial g\|_{C^0(B_1)},\; \|k\|_{C^0(B_1)}\bigr) \le \tfrac{1}{20}$, then $\Sigma_0$ contains **no** closed outer-trapped (hence no closed future-trapped) surface.
3. *(Mean-curvature bound and area floor.)* Every smooth closed embedded **future-trapped** surface $\Sigma \subset \Sigma_0$ ($\theta_+ < 0$ and $\theta_- < 0$) satisfies $|H_g(\Sigma)| < -\operatorname{tr}_\Sigma k \le 6 B_0^2$ everywhere on $\Sigma$, and its induced $g$-area satisfies
   $$\operatorname{Area}_g(\Sigma) \ge A_{\min}(B_0, B_1) := \pi R_0^2 e^{-\Lambda_* R_0} > 0.$$
4. *(Hawking-mass floor.)* Every smooth closed embedded future-trapped surface $\Sigma \subset \Sigma_0$ has Hawking mass
   $$m_H(\Sigma) := \sqrt{\frac{\operatorname{Area}_g(\Sigma)}{16\pi}}\left(1 + \frac{1}{16\pi}\int_\Sigma \theta_+ \theta_-\, dA_g\right) > \sqrt{\frac{A_{\min}(B_0, B_1)}{16\pi}} > 0.$$

*Remark.* Theorem 2 depends **only** on $B_0$ and $B_1$ (no second-derivative bound $B_2$ is used), so Parts 1, 3, and 4 also hold verbatim for the Hölder class $\|g - \delta\|_{C^{1,\alpha}(B_1)} + \|k\|_{C^{0,\alpha}(B_1)} \le B$ of Milestone 1.

*Scope and attribution (Revision 2).* Theorem 2 is a quantitative form of the statement's remark that under Condition 2 the data cannot contain a small trapped surface. It concerns surfaces in the initial slice $\Sigma_0$ only; by itself it gives **no** lower bound on the area of later horizon cross-sections (see the Revision 2 remark after Theorem 7A).

### Proof of Theorem 2

**Global bounds.** On $\{|x| \le 1\}$, $|g_{ij} - \delta_{ij}| \le B_0$ implies $g(v, v) \le |v|_\delta^2 + B_0(\sum_i |v^i|)^2 \le (1 + 3B_0)|v|_\delta^2 = \Lambda_+ |v|_\delta^2$, and by Theorem 1 on $\{|x| \ge 1\}$, $\delta \le g \le \tfrac{119}{99}\delta \le \Lambda_+\delta$ (since $B_0 \ge 1 \implies \Lambda_+ \ge 4$) and $|\partial_m g_{ij}| < \tfrac{11}{10}$. Thus $B_0^{-1}\delta \le g \le \Lambda_+\delta$ and $|\partial_m g_{ij}| \le \widetilde{B}_1$ hold on all of $\mathbb{R}^3$.

On $\{|x| \le 1\}$, for any Euclidean unit vectors $u, v, w$, $|(\partial_u g)(v, w)| \le B_1 (\sqrt{3})^3 = 3\sqrt{3} B_1$, so $|g(\Gamma(u, v), w)| \le \frac{9\sqrt{3}}{2} B_1$. Since $\|g^{-1}\|_{\mathrm{op},\delta} \le B_0$ and $(9\sqrt{3}/2)^2 = 243/4 < 64 = 8^2$ (`POS-07`), $|\Gamma(u, v)|_\delta \le 8 B_0 B_1$. For any $g$-unit vector $e$, $|e|_\delta \in [\Lambda_+^{-1/2}, B_0^{1/2}]$, whence $|\Gamma(e, e)|_\delta \le 8 B_0^2 B_1$ and $|k(e, e)| \le 3 B_0 |e|_\delta^2 \le 3 B_0^2$.

**Part 1.** By Theorem 1(4), $\Sigma \subset \{|x| < 1\}$. Let $\overline{B_{\mathrm{Euc}}(x_0, \rho)}$ be the minimal enclosing Euclidean ball of $\Sigma$; then $\rho < 1$, and there is $p \in \Sigma \cap \partial B_{\mathrm{Euc}}(x_0, \rho) \subset \{|x| < 1\}$ where $\Sigma$ is tangent from the inside to $S := S_{\mathrm{Euc}}(x_0, \rho)$. Applying the comparison principle with $\phi(x) = \tfrac{1}{2}|x - x_0|^2$ ($|\nabla_g\phi|_g \in [\Lambda_+^{-1/2}\rho, B_0^{1/2}\rho]$):
$$0 \ge \theta_+(\Sigma)(p) \ge H_S(p) + \operatorname{tr}_S k(p) \ge \frac{2}{\Lambda_+\sqrt{B_0}\,\rho} - 16\sqrt{\Lambda_+}\, B_0^2 B_1 - 6 B_0^2.$$
Since $B_0 \ge 1$ and $\Lambda_+ \ge 4$, $\sqrt{B_0} \le B_0$ and $\sqrt{\Lambda_+} \le \Lambda_+$, yielding $\rho \ge \rho_{\min}^{\mathbb{Q}}(B_0, B_1) > 0$ (`POS-07`).

**Part 2.** If $\max(\|g - \delta\|_{C^0(B_1)}, \|\partial g\|_{C^0(B_1)}, \|k\|_{C^0(B_1)}) \le \varepsilon = \tfrac{1}{20}$, then on $\{|x| \le 1\}$, $\lambda_{\mathrm{lo}}\delta \le g \le \lambda_{\mathrm{hi}}\delta$ with $\lambda_{\mathrm{lo}} = 1 - 3\varepsilon = \tfrac{17}{20}$ and $\lambda_{\mathrm{hi}} = 1 + 3\varepsilon = \tfrac{23}{20}$. Any closed outer-trapped surface $\Sigma$ lies in $\{|x| < 1\}$ by Theorem 1(4), so $\rho < 1$, and at $p \in \Sigma \cap S_{\mathrm{Euc}}(x_0, \rho)$:
$$\theta_+(\Sigma)(p) > \frac{2\sqrt{\lambda_{\mathrm{lo}}}}{\lambda_{\mathrm{hi}}} - \frac{16\sqrt{\lambda_{\mathrm{hi}}}}{\lambda_{\mathrm{lo}}^2}\varepsilon - \frac{6}{\lambda_{\mathrm{lo}}}\varepsilon > \frac{1}{20} > 0$$
(certified in exact rational arithmetic via `rat_sqrt_lower`/`rat_sqrt_upper` in `POS-08`), contradicting $\theta_+(\Sigma)(p) \le 0$.

**Part 3.** Since $\Sigma$ is future-trapped, $H_g + \operatorname{tr}_\Sigma k < 0$ and $-H_g + \operatorname{tr}_\Sigma k < 0$ everywhere on $\Sigma$. Hence $|H_g| < -\operatorname{tr}_\Sigma k \le 6 B_0^2 =: H_0$.

Fix $p \in \Sigma$ and let $A := g(p)^{1/2}$ (symmetric positive definite, $\|A^{-1}\|_{\mathrm{op},\delta} \le \sqrt{B_0}$). Introduce linear coordinates $y := A(x - p)$ with pullback metric $\tilde{g}_{ij}(y) := (A^{-1} g(p + A^{-1}y) A^{-1})_{ij}$; then $(\mathbb{R}^3, \tilde{g})$ is isometric to $(\mathbb{R}^3, g)$ (so area and mean curvature of $\Sigma$ are preserved) and $\tilde{g}(0) = \delta$. For all $y \in \mathbb{R}^3$,
$$\|\partial_k \tilde{g}(y)\|_{\mathrm{op},\delta} \le 3\sqrt{3}\, \widetilde{B}_1 \|A^{-1}\|_{\mathrm{op},\delta}^3 < 6 B_0^{3/2} \widetilde{B}_1 = \mu_1$$
(using $3\sqrt{3} = \sqrt{27} < 6$, `POS-09`). By the mean value theorem, $\|\tilde{g}(y) - \delta\|_{\mathrm{op},\delta} \le \mu_1 |y|_\delta$. On the ball $\{s(y) := |y|_\delta \le R_0 := \frac{1}{4\mu_1}\}$, we have $\tfrac{3}{4}\delta \le \tilde{g} \le \tfrac{5}{4}\delta$, $\|\tilde{g}^{-1}\|_{\mathrm{op},\delta} \le \tfrac{4}{3}$, and $\|\tilde{\Gamma}\|_{\mathrm{op},\delta} \le \tfrac{3}{2}\cdot\tfrac{4}{3}\mu_1 = 2\mu_1$.

Let $\Sigma_r := \Sigma \cap \{s < r\}$ and $A(r) := \operatorname{Area}_{\tilde{g}}(\Sigma_r)$ for $r \in (0, R_0)$. For any $\tilde{g}$-orthonormal basis $\{e_1, e_2\}$ of $T_y\Sigma$ ($|e_a|_\delta^2 \le \tfrac{4}{3}$):
1. $\operatorname{div}_{\Sigma, \tilde{g}}(y) = 2 + \sum_{a=1}^2 \tilde{g}(\tilde{\Gamma}(e_a, e_a), y) \ge 2 - 2\cdot\tfrac{5}{4}\cdot(2\mu_1\cdot\tfrac{4}{3}) s = 2 - \tfrac{20}{3}\mu_1 s$.
2. Writing $\hat{y} := y/s$ and applying Bessel's inequality in $(\mathbb{R}^3, \tilde{g})$ to $\tilde{g}^{-1}\hat{y}$,
   $$\sum_{a=1}^2 \delta(\hat{y}, e_a)^2 = \sum_{a=1}^2 \tilde{g}(\tilde{g}^{-1}\hat{y}, e_a)^2 \le \delta(\hat{y}, \tilde{g}^{-1}\hat{y}) \le 1 + \|\tilde{g}^{-1}\|_{\mathrm{op}}\|\tilde{g} - \delta\|_{\mathrm{op}} \le 1 + \frac{4}{3}\mu_1 s,$$
   and $\bigl|\sum_{a=1}^2 (\tilde{g} - \delta)(\hat{y}, e_a)\delta(\hat{y}, e_a)\bigr| \le 2\mu_1 s \cdot \tfrac{4}{3} = \tfrac{8}{3}\mu_1 s$, so
   $$\tilde{g}(y, \nabla_{\Sigma, \tilde{g}} s) = \sum_{a=1}^2 \tilde{g}(y, e_a) e_a(s) \le s\bigl(1 + 4\mu_1 s\bigr).$$

By Sard's theorem, for almost every $r \in (0, R_0)$, $\partial\Sigma_r = \Sigma \cap \{s = r\}$ is a smooth 1-manifold with $|\nabla_{\Sigma, \tilde{g}} s|_{\tilde{g}} > 0$ everywhere and outward unit conormal $\eta = \nabla_{\Sigma,\tilde{g}} s / |\nabla_{\Sigma,\tilde{g}} s|_{\tilde{g}}$. Applying the divergence theorem on $\Sigma_r$ to the tangential projection of $y$, using $|y|_{\tilde{g}} \le \tfrac{5}{4} s$ and $|H_{\tilde{g}}| \le H_0 = 6 B_0^2$, and the coarea formula $A'(r) \ge \int_{\partial\Sigma_r} |\nabla_{\Sigma,\tilde{g}} s|_{\tilde{g}}^{-1}\, dL_{\tilde{g}}$:
$$\left(2 - \frac{20}{3}\mu_1 r - \frac{5}{4} H_0 r\right) A(r) \le \int_{\partial\Sigma_r} \tilde{g}(y, \eta)\, dL_{\tilde{g}} \le r(1 + 4\mu_1 r)\, A'(r).$$
Dividing by $r^3(1 + 4\mu_1 r)$ and using the exact identity $\frac{2 - c r}{1 + 4\mu_1 r} - 2 = -\frac{(c + 8\mu_1) r}{1 + 4\mu_1 r}$ (`POS-09`) with $c = \tfrac{20}{3}\mu_1 + \tfrac{5}{4} H_0$ gives $c + 8\mu_1 = \tfrac{44}{3}\mu_1 + \tfrac{15}{2} B_0^2 = \Lambda_*$, whence
$$\frac{d}{dr}\!\left(e^{\Lambda_* r} \frac{A(r)}{r^2}\right) \ge 0 \qquad \text{for a.e. } r \in (0, R_0).$$
Since $A(r)$ is nondecreasing and $\Sigma$ is smooth at $p$ with $\tilde{g}(0) = \delta$, $\lim_{r \to 0^+} A(r)/r^2 = \pi$. Integrating from $0^+$ to $R_0$ yields $\operatorname{Area}_g(\Sigma) \ge A(R_0) \ge \pi R_0^2 e^{-\Lambda_* R_0} > 0$.

**Part 4.** Since $\theta_+ < 0$ and $\theta_- < 0$ everywhere on $\Sigma$, $\theta_+ \theta_- > 0$ pointwise on $\Sigma$, so $1 + \frac{1}{16\pi}\int_\Sigma \theta_+\theta_-\, dA_g > 1$ and $m_H(\Sigma) > \sqrt{\operatorname{Area}_g(\Sigma)/(16\pi)} \ge \sqrt{A_{\min}(B_0, B_1)/(16\pi)} > 0$ (`POS-10`). $\blacksquare$

---

## 4. Theorem 3: Compactness of $\overline{\mathcal{D}}(B)$ and Uniform Positive Mass Floor for Collapsing Data

Define the $M = 0$ boundary $\mathcal{D}_0(B)$ to be the set of smooth vacuum initial data $(g, k)$ on $\mathbb{R}^3$ equal to $(\delta, 0)$ on $\{|x| \ge 1\}$ and satisfying Condition 2 on $\{|x| \le 1\}$, and set $\overline{\mathcal{D}}(B) := \mathcal{D}(B) \cup \mathcal{D}_0(B)$.

**Theorem 3 (Sequential Compactness and Uniform Mass Gap $m_0(B) > 0$).**
*For every sequence $B = (B_0, B_1, \dots)$ with $B_0 \ge 1$:*
1. *(Smooth compactness.)* $\overline{\mathcal{D}}(B)$ is sequentially compact in $C^\infty(\mathbb{R}^3)$ (with uniform convergence of every derivative on $\mathbb{R}^3$). Moreover, if $D_n \in \mathcal{D}(B)$ has $M(D_n) \to 0$, then a subsequence converges to some $D_* \in \mathcal{D}_0(B)$ both in $C^\infty(\mathbb{R}^3)$ and in every ADM-weighted Sobolev space $H^s_\beta(\mathbb{R}^3) \times H^{s-1}_{\beta+1}(\mathbb{R}^3)$ ($\beta < -1/2$).
2. *(Rigidity of $\mathcal{D}_0(B)$.)* Every $D_* \in \mathcal{D}_0(B)$ embeds isometrically as a smooth spacelike hypersurface in Minkowski spacetime $(\mathbb{R}^{3,1}, \eta)$ coinciding with $\{t = 0\}$ on $\{|x| \ge 1\}$.
3. *(Uniform mass gap.)* There exists $m_0(B) > 0$ such that every $D \in \mathcal{D}_{\mathrm{trap}}(B)$ satisfies
   $$M(D) \ge m_0(B) > 0.$$

*Attribution (Revision 2).* Part 3, and the compactness and rigidity steps of Parts 1-2 used for it, are a written-out version of the remark "The mass cannot go to zero" in the PC-90843 statement (issue #6873), which already gives this argument as a proof sketch. They are not new results.

### Proof of Theorem 3

**Part 1.** Let $D_n = (g_n, k_n) \in \mathcal{D}(B)$ have Kerr exterior parameters $(M_n, J_n)$ with $M_n \in (0, \tfrac{1}{10}]$ and $|J_n| \le M_n^2$. On $\{|x| \le 1\}$, Condition 2 provides uniform $C^{j+1}$ bounds for every $j \ge 0$; by Arzelà–Ascoli and diagonal extraction, a subsequence converges in $C^\infty(\{|x| \le 1\})$ to smooth $(g_*, k_*)$ with $g_* \ge B_0^{-1}\delta$. Passing to a further subsequence, $(M_n, J_n) \to (M_*, J_*)$ with $M_* \in [0, \tfrac{1}{10}]$ and $|J_*| \le M_*^2$.

- If $M_* > 0$, then $a_n = J_n/M_n \to a_* = J_*/M_*$ with $|a_*| \le M_*$, and the explicit algebraic formulas of Theorem 1 for Kerr–Schild data on $\{|x| \ge 1\}$ converge in $C^\infty(\{|x| \ge 1\})$ to the Kerr–Schild data with parameters $(M_*, J_*)$. Since each $D_n$ is smooth across $\{|x| = 1\}$, the derivatives match on $\{|x| = 1\}$, so $D_* \in \mathcal{D}(B)$.
- If $M_* = 0$, then $|a_n| \le M_n \to 0$. By Theorem 1(2) (`POS-11`), on $\{|x| \ge 1\}$, $|g_n - \delta| \le \frac{200}{99}\frac{M_n}{|x|}$, $|\partial g_n| \le \frac{100992}{9801}\frac{M_n}{|x|^2}$, and $|k_n| \le 11\frac{M_n}{|x|^2}$ (and inductively $|\partial^\alpha(g_n - \delta)| \le C_\alpha M_n |x|^{-1-|\alpha|}$, $|\partial^\alpha k_n| \le C_\alpha M_n |x|^{-2-|\alpha|}$ for all multi-indices $\alpha$). Thus $(g_n, k_n) \to (\delta, 0)$ in $C^\infty(\{|x| \ge 1\})$ and in every weighted Sobolev space $H^s_\beta \times H^{s-1}_{\beta+1}$ with $\beta < -1/2$, so $D_* \in \mathcal{D}_0(B)$. Since the vacuum constraints are local differential equations, $D_*$ solves them.

**Part 2.** Any $D_* \in \mathcal{D}_0(B)$ is smooth asymptotically flat vacuum initial data (identically flat on $\{|x| \ge 1\}$) with ADM mass $M(D_*) = 0$. By the rigidity case of the spacetime Positive Mass Theorem (Witten 1981), $(g_*, k_*)$ embeds isometrically into Minkowski spacetime $(\mathbb{R}^{3,1}, \eta)$ as a smooth spacelike hypersurface coinciding with $\{t = 0\}$ on $\{|x| \ge 1\}$.

**Part 3.** Suppose for contradiction that there exists a sequence $D_n \in \mathcal{D}_{\mathrm{trap}}(B)$ with $M(D_n) \to 0$. By Part 1, after passing to a subsequence, $D_n \to D_* \in \mathcal{D}_0(B)$ in $C^\infty(\mathbb{R}^3)$ and in the weighted Sobolev spaces of the global nonlinear stability of Minkowski space (Christodoulou–Klainerman 1993). By Part 2, $D_*$ is a smooth compactly supported spacelike deformation of $\{t = 0\}$ in Minkowski space; by Cauchy stability (passing to a flat-asymptotic slice ${t = T_0}$ to the future of the compact deformation) and the Christodoulou–Klainerman global stability theorem, there is an open neighborhood $\mathcal{U}$ of $D_*$ in the weighted Sobolev topology such that every $D \in \mathcal{U}$ has a future causally geodesically complete MGHD $\mathcal{M}(D)$. For large $n$, $D_n \in \mathcal{U}$, so $\mathcal{M}(D_n)$ is future null geodesically complete. On the other hand, since $D_n \in \mathcal{D}_{\mathrm{trap}}(B)$ has noncompact Cauchy surface $\mathbb{R}^3$ and contains a closed future-trapped surface, Penrose's incompleteness theorem (Penrose 1965) implies $\mathcal{M}(D_n)$ is future null geodesically incomplete—a contradiction. Hence $m_0(B) := \inf_{D \in \mathcal{D}_{\mathrm{trap}}(B)} M(D) > 0$. $\blacksquare$

---

## 5. Theorem 4: Bondi Energy, Recoil, and Sharp Angular Radiation Cap Inequalities

**Theorem 4 (Bondi Energy, Invariant Mass, Recoil, and Non-Beaming Bounds).**
*Let $D \in \mathcal{D}(B)$ have ADM mass $M \in (0, \tfrac{1}{10}]$, and let $\mathcal{I} \cong (-\infty, u_1) \times S^2$ be any partial null infinity of $\mathcal{M}(D)$ with Bondi 4-momentum $P^\mu_{\mathrm{Bondi}}(u) = (m(u), \vec{P}_B(u))$ in the Kerr rest frame and Bondi news tensor $N(u, \omega)$.*
1. *(Positivity and bounds on $E_{\mathrm{rad}}(D)$.)* For every $u < u_1$, $P^\mu_{\mathrm{Bondi}}(u)$ is future-directed causal ($|\vec{P}_B(u)| \le m(u)$), $M_B(u) := \sqrt{m(u)^2 - |\vec{P}_B(u)|^2} \ge 0$, and
   $$0 \le E_{\mathrm{rad}}(D) \le M.$$
2. *(Invariant-mass and recoil coupling.)* For every $u < u_1$, $|\vec{P}_B(u)| \le \min\bigl(m(u),\; M - m(u)\bigr)$. In particular:
   - whenever $m(u) > M/2$, $M_B(u)^2 \ge M(2m(u) - M) > 0$;
   - whenever $M - m(u) \ge (1 - \varepsilon) M$ for some $\varepsilon \in (0, 1)$, both $M_B(u) \le m(u) \le \varepsilon M$ and $|\vec{P}_B(u)| \le \varepsilon M$.
3. *(Sharp angular radiation cap bound.)* Let $\eta(\omega) := \frac{1}{32\pi}\int_{-\infty}^u |N(u', \omega)|^2\, du' \ge 0$ be the radiated energy per steradian up to Bondi time $u$, and for any unit direction $e \in S^2$ and angle $\theta \in [0, \pi/2]$, let $C_\theta(e) := \{\omega \in S^2 : \hat{n}(\omega)\cdot e \ge \cos\theta\}$ and $E(C_\theta(e)) := \int_{C_\theta(e)} \eta(\omega)\, d\Omega$. Whenever $M - m(u) \ge (1 - \varepsilon)M$,
   $$E\bigl(C_\theta(e)\bigr) \le \frac{(M - m(u)) + \varepsilon M}{1 + \cos\theta} \le \frac{1 + \varepsilon}{1 + \cos\theta} M.$$
   In particular, as $\theta \to 0^+$ and $\varepsilon \to 0^+$, at most $\tfrac{1}{2} M$ can be radiated into any arbitrarily narrow cone, and this bound is sharp (saturated by equal antipodal beams).

### Proof of Theorem 4

**Part 1.** Since $m(u) = M$ for $u \ll 0$ and $\frac{dm}{du} = -\frac{1}{32\pi}\int_{S^2} |N(u, \omega)|^2\, d\Omega \le 0$, we have $M - m(u) \ge 0$ for all $u < u_1$, so $E_{\mathrm{rad}}(D) \ge 0$. By the positivity of Bondi energy-momentum (Schoen–Yau 1982), $P^\mu_{\mathrm{Bondi}}(u)$ is future-directed causal on every complete cut $\{u\} \times S^2$, so $m(u) \ge |\vec{P}_B(u)| \ge 0$ and $M_B(u) \ge 0$, whence $M - m(u) \le M$ and $E_{\mathrm{rad}}(D) \le M$.

**Part 2.** In the Kerr rest frame, $P^\mu_{\mathrm{ADM}} = (M, \vec{0})$. By the Bondi–Sachs flux balance laws,
$$E_{\mathrm{rad}}(u) := M - m(u) = \int_{S^2} \eta(\omega)\, d\Omega, \qquad \vec{P}_{\mathrm{rad}}(u) := -\vec{P}_B(u) = \int_{S^2} \eta(\omega)\,\hat{n}(\omega)\, d\Omega.$$
Since $|\hat{n}(\omega)| = 1$ and $\eta \ge 0$, $|\vec{P}_B(u)| = |\vec{P}_{\mathrm{rad}}(u)| \le \int_{S^2} \eta(\omega)\, d\Omega = M - m(u)$. Combined with $|\vec{P}_B(u)| \le m(u)$ from Part 1, we obtain $|\vec{P}_B(u)| \le \min(m(u), M - m(u))$. Thus if $m(u) > M/2$, $M_B(u)^2 = m(u)^2 - |\vec{P}_B(u)|^2 \ge m(u)^2 - (M - m(u))^2 = M(2m(u) - M) > 0$; and if $M - m(u) \ge (1 - \varepsilon)M$, then $m(u) \le \varepsilon M$, forcing $|\vec{P}_B(u)| \le \varepsilon M$ and $M_B(u) \le \varepsilon M$ (`POS-12`).

**Part 3.** Splitting $S^2 = C_\theta(e) \sqcup (S^2 \setminus C_\theta(e))$, on $C_\theta(e)$ we have $\hat{n}(\omega)\cdot e \ge \cos\theta$, while on $S^2 \setminus C_\theta(e)$ we have $\hat{n}(\omega)\cdot e \ge -1$. Hence
$$\varepsilon M \ge |\vec{P}_B(u)| \ge \vec{P}_{\mathrm{rad}}(u)\cdot e = \int_{S^2} \eta(\omega)(\hat{n}(\omega)\cdot e)\, d\Omega \ge \cos\theta\, E(C_\theta(e)) - \bigl(E_{\mathrm{rad}}(u) - E(C_\theta(e))\bigr).$$
Rearranging gives $(1 + \cos\theta)\, E(C_\theta(e)) \le E_{\mathrm{rad}}(u) + \varepsilon M \le (1 + \varepsilon) M$ (`POS-13`). Sharpness at $\theta \to 0^+$ is witnessed by $\eta = \tfrac{1}{2} E_{\mathrm{rad}}(\delta_e + \delta_{-e})$, for which $\vec{P}_{\mathrm{rad}} = 0$ and $E(C_\theta(e)) = \tfrac{1}{2} E_{\mathrm{rad}}$. (Note: an equatorial distribution $\eta$ supported on $\hat{n}\cdot e = 0$ has $\vec{P}_{\mathrm{rad}}\cdot e = 0$ yet puts zero energy in the open hemisphere $\{\hat{n}\cdot e < 0\}$, as verified in `NEG-10`.) $\blacksquare$

---

## 6. Theorem 5: Horizon Shielding of Closed Future-Trapped Surfaces for Partial Null Infinities

**Theorem 5 (Causal Shielding Behind $\partial J^-(\mathcal{I})$).**
*For every $D \in \mathcal{D}(B)$, every closed future-trapped surface $\Sigma \subset \mathcal{M}(D)$, and every partial null infinity $\mathcal{I} \cong (-\infty, u_1) \times S^2$ of $\mathcal{M}(D)$,*
$$\Sigma \cap J^-(\mathcal{I}) = \emptyset, \qquad \text{equivalently } \mathcal{I} \cap J^+(\Sigma) = \emptyset.$$
*In particular, every closed future-trapped surface $\Sigma \subset \mathcal{M}(D)$ lies strictly behind the event horizon $\mathcal{H}^+(\mathcal{I}) := \partial J^-(\mathcal{I})$.*

### Proof of Theorem 5

Since $\Sigma$ is a compact subset of the globally hyperbolic spacetime $\mathcal{M}(D)$ with Cauchy surface $\Sigma_0 = \mathbb{R}^3$, its causal past intersection $K_0 := J^-(\Sigma) \cap \Sigma_0$ is compact, hence contained in $\{|x| \le R_1\}$ for some $R_1 \ge 1$. On $\{|x| > R_1\}$, the data are exact Kerr–Schild, so by domain of dependence, for sufficiently negative Bondi time $u \ll 0$ the entire sphere $\{u\} \times S^2 \subset \mathcal{I}$ lies in the exterior Kerr domain of dependence $D^+(\{|x| > R_1\})$ and is therefore disjoint from $J^+(\Sigma)$.

Suppose for contradiction that $\mathcal{I} \cap J^+(\Sigma) \neq \emptyset$. Since $\mathcal{I} \cong (-\infty, u_1) \times S^2$ is connected, $\mathcal{I}$ must intersect the achronal boundary $\partial J^+(\Sigma)$ in the conformally compactified spacetime $\widetilde{\mathcal{M}} = \mathcal{M}(D) \cup \mathcal{I}$. Pick $q \in \mathcal{I} \cap \partial J^+(\Sigma)$; then $q$ is the future endpoint of an achronal future-directed null geodesic generator $\gamma : [0, \infty) \to \mathcal{M}(D)$ of $\partial J^+(\Sigma)$ starting orthogonally from $\Sigma$ with no focal point in $[0, \infty)$. Because $\mathcal{I}$ is a smooth conformal boundary (conformal factor $\Omega = 0$, $d\Omega \neq 0$ on $\mathcal{I}$), $\gamma$ has infinite physical affine length.

However, $\Sigma$ is compact and future-trapped, so $\theta_0 := -\max_\Sigma \max(\theta_+, \theta_-) > 0$. Along the orthogonal null geodesic congruence containing $\gamma$, the vacuum Raychaudhuri equation ($R_{\mu\nu} = 0$) gives
$$\frac{d\theta}{ds} = -\frac{1}{2}\theta^2 - |\hat{\chi}|^2 \le -\frac{1}{2}\theta^2, \qquad \theta(0) \le -\theta_0 < 0.$$
Setting $w(s) := -1/\theta(s) > 0$, we have $w'(s) = \theta'(s)/\theta(s)^2 \le -\tfrac{1}{2}$, so $w(s) \le \theta_0^{-1} - \tfrac{1}{2} s$ (`POS-14`). Thus $\theta(s) \to -\infty$ at a focal point at finite affine parameter $s_* \le 2/\theta_0 < \infty$, beyond which $\gamma$ ceases to be achronal and leaves $\partial J^+(\Sigma)$—contradicting $q \in \mathcal{I} \cap \partial J^+(\Sigma)$. Hence $\mathcal{I} \cap J^+(\Sigma) = \emptyset$, i.e., $\Sigma \cap J^-(\mathcal{I}) = \emptyset$. $\blacksquare$

*Remark (Revision 2).* The step from $\mathcal{I} \cap J^+(\Sigma) \ne \emptyset$ to a point $q \in \mathcal{I}$ on a null generator of $\partial J^+(\Sigma)$ emanating orthogonally from $\Sigma$ uses a limit-curve argument in $\mathcal{M}(D) \cup \mathcal{I}$ of the kind used in the textbook proof that trapped surfaces do not meet $J^-(\mathcal{I})$ (which assumes a form of asymptotic predictability). This revision did not re-audit that step; the word "unconditional" has been removed from the title of this section.

---

## 7. Theorem 6: Hölder / $C^{1,\alpha}$ Zoom-In Scaling Estimates (Revision 2: no obstruction claimed)

To clarify the analytical role of Condition 2 and of the Hölder regularity exponent $\alpha \in (0, 1)$ in **Milestone 1**, we record the exact vacuum scaling behavior under zoom-in at any point $x_0 \in B_1$.

**Theorem 6 (Subcritical Zoom-In Scaling for $C^{1,\alpha} \times C^{0,\alpha}$ Data).**
*Let $(g, k)$ satisfy $g \ge B^{-1}\delta$ and $\|g - \delta\|_{C^{1,\alpha}(B_1)} + \|k\|_{C^{0,\alpha}(B_1)} \le B$ for some $\alpha \in (0, 1)$ and $B \ge 1$ (which holds in particular for every $D \in \mathcal{D}(B)$ with every $\alpha \in (0, 1)$). Fix $x_0 \in B_1$ and scale $s \in (0, 1 - |x_0|)$, and pass to quadratic-normal coordinates at $x_0$ (where $\tilde{g}(0) = \delta$ and $\partial\tilde{g}(0) = 0$) followed by the vacuum Einstein rescaling $\tilde{g}_s(y) := \tilde{g}(sy)$, $\tilde{k}_s(y) := s\,\tilde{k}(sy)$ on $B_1$. Then:*
1. *(Subcritical decay of rescaled data.)* There exists $C = C(B) > 0$ independent of $s$ such that
   $$\|\tilde{g}_s - \delta\|_{C^{1,\alpha}(B_1)} \le C s^{1 + \alpha}, \qquad \|\tilde{k}_s\|_{C^0(B_1)} \le C s, \qquad [\tilde{k}_s]_{C^{0,\alpha}(B_1)} \le C s^{1 + \alpha}.$$
2. *(Thin-pulse amplitude and integral bounds; Revision 2.)* Let $\alpha \in [0, 1)$, where for $\alpha = 0$ the hypothesis on $k$ is read as $[k]_{C^{0,0}} := \sup_{x \ne y}|k(x) - k(y)| \le B$. For any pulse of width $s$ supported in a ball $B_s(x_0) \subset B_1$ ($k = 0$ on $\partial B_s(x_0)$), $|k(x)| \le B s^\alpha$ on $B_s(x_0)$, and along any segment of length $s$ in $B_s(x_0)$
   $$s \int_0^s |k|^2\, dr \le B^2 s^{2 + 2\alpha} \le B^2 s^2, \qquad \frac{1}{s}\int_0^s |k|^2\, dr \le B^2 s^{2\alpha}.$$
   The first bound tends to $0$ as $s \to 0^+$ for **every** $\alpha \in [0, 1)$, including $\alpha = 0$, so it does not distinguish $\alpha > 0$ from $\alpha = 0$. The only $\alpha$-dependent contrast is in the pointwise amplitude bound $B s^\alpha$ (equivalently the normalised bound $B^2 s^{2\alpha}$, the order $s^{2\alpha}$ of the Milestone 1 remark), which tends to $0$ for $\alpha > 0$ and is constant at $\alpha = 0$ (`POS-15`, `NEG-12`, `NEG-13`). These are upper bounds only: **no link between these quantities and the formation or non-formation of trapped surfaces is proved**, and the description of Part 2 as a focusing obstruction in Revision 1 is withdrawn.

### Proof of Theorem 6

Let $A = g(x_0)^{1/2}$ and apply the $C^{2,\alpha}$ quadratic coordinate change $x^i = x_0^i + (A^{-1} y)^i - \tfrac{1}{2}\hat{\Gamma}^i_{jk}(0)(A^{-1} y)^j (A^{-1} y)^k$ (where $\hat{\Gamma}$ are the Christoffel symbols of $g$ at $x_0$); in $y$-coordinates on a small ball around $0$, $\tilde{g}(0) = \delta$, $\partial\tilde{g}(0) = 0$, and $[\partial\tilde{g}]_{C^{0,\alpha}} \le C_1(B)$. Under $\tilde{g}_s(y) = \tilde{g}(sy)$, $\partial_y \tilde{g}_s(y) = s\,\partial\tilde{g}(sy)$ satisfies $|\partial_y\tilde{g}_s(y)| \le C_1(B) s^{1+\alpha}|y|^\alpha$, $|\tilde{g}_s(y) - \delta| \le C_1(B) s^{1+\alpha}|y|^{1+\alpha}$, and $[\partial_y\tilde{g}_s]_{C^{0,\alpha}(B_1)} = s^{1+\alpha}[\partial\tilde{g}]_{C^{0,\alpha}(B_s)} \le C_1(B) s^{1+\alpha}$. For $\tilde{k}_s(y) = s\,\tilde{k}(sy)$, $\|\tilde{k}_s\|_{C^0(B_1)} \le C_2(B) s$ and $[\tilde{k}_s]_{C^{0,\alpha}(B_1)} = s^{1+\alpha}[\tilde{k}]_{C^{0,\alpha}(B_s)} \le C_2(B) s^{1+\alpha}$.

For Part 2, if $k = 0$ on $\partial B_s(x_0)$, then for every $x \in B_s(x_0)$ picking $x' \in \partial B_s(x_0)$ with $|x - x'| \le s$ gives $|k(x)| = |k(x) - k(x')| \le B s^\alpha$, whence $s \int_0^s |k|^2\, dr \le s \cdot s \cdot (B s^\alpha)^2 = B^2 s^{2+2\alpha}$ and $\frac{1}{s}\int_0^s |k|^2\, dr \le B^2 s^{2\alpha}$; since $s^{2\alpha} \le 1$, the first is at most $B^2 s^2$ (`POS-15`). The same argument applies verbatim at $\alpha = 0$ with $[k]_{C^{0,0}} \le B$. $\blacksquare$

---

## 8. Theorem 7: Exact Conditional Reduction and Dichotomy Theorem for PC-90843

We now combine Theorems 1–6 into a conditional reduction isolating two analytical inputs, (H1) and (H2), under which the affirmative direction of the Task of **PC-90843** would follow.

**Analytical Hypotheses (for a given smoothness sequence $B = (B_0, B_1, \dots)$):**
- **(H1) Uniform Dynamical Horizon-Area Floor:** *There exists $A_*(B) > 0$ such that for every $D \in \mathcal{D}_{\mathrm{trap}}(B)$, every partial null infinity $\mathcal{I} \cong (-\infty, u_1) \times S^2$ of $\mathcal{M}(D)$, and every Bondi cut $\{u\} \times S^2$ ($u < u_1$), there exists a spacelike or asymptotically null hypersurface $\Sigma_u$ connecting an enclosing apparent horizon / event-horizon cross-section $\mathcal{A}_u \subset \mathcal{M}(D) \setminus J^-(\mathcal{I})$ to $\{u\} \times S^2$ with $\operatorname{Area}(\mathcal{A}_u) \ge A_*(B)$.*
- **(H2) Bondi–Penrose Inequality:** *On every such hypersurface $\Sigma_u$, the invariant Bondi mass satisfies $M_B(u) \ge \sqrt{\operatorname{Area}(\mathcal{A}_u)/(16\pi)}$.*

**Theorem 7 (Exact Conditional Reduction and Counterexample Dichotomy).**
*Fix any smoothness sequence $B = (B_0, B_1, \dots)$ with $B_0 \ge 1$.*

**Part A (Sufficient Reduction to (H1)+(H2)).**
*If **(H1)** and **(H2)** hold for $B$, then the affirmative bound of **PC-90843** holds for $B$ with the explicit constant*
$$\delta(B) := \frac{5\sqrt{A_*(B)}}{2\sqrt{\pi}} \in (0, 1], \qquad E_{\mathrm{rad}}(D) \le \bigl(1 - \delta(B)\bigr) M(D) \quad \forall\, D \in \mathcal{D}_{\mathrm{trap}}(B).$$
*Remark (Revision 2: claim withdrawn).* Revision 1 asserted here that on $\mathcal{D}_{\mathrm{init\text{-}trap}}(B)$ Theorem 2 supplies **(H1)** with $A_*(B) = A_{\min}(B_0, B_1)$, assuming (H2) and Hawking area monotonicity in the form $\operatorname{Area}(\mathcal{A}_u) \ge \operatorname{Area}_g(\Sigma_0)$. That claim is **withdrawn**. The inequality between a horizon cross-section $\mathcal{A}_u$ and an initial trapped surface $\Sigma$ that it encloses is not Hawking's area theorem [3], which compares cross-sections of the event horizon with each other; and a surface enclosing $\Sigma$ can have smaller area than $\Sigma$ (`NEG-14`). So (H1) remains an open hypothesis on $\mathcal{D}_{\mathrm{init\text{-}trap}}(B)$ as on all of $\mathcal{D}_{\mathrm{trap}}(B)$. A possible route, suggested in the review and **not verified here**: bound from below the area of the minimal-area enclosure of $\Sigma$ in $(\Sigma_0, g)$ (the monotonicity argument of Theorem 2(3) needs only $|H| \le 6B_0^2$ and enough regularity, which would have to be established for that enclosure), and then justify area monotonicity of the relevant horizon cross-sections when null infinity is not assumed complete.

**Part B (Exact Necessary Profile of Any Disproof Sequence).**
*Conversely, if the affirmative bound fails for $B$—that is, if there exists a sequence $D_n \in \mathcal{D}_{\mathrm{trap}}(B)$ with $E_{\mathrm{rad}}(D_n)/M(D_n) \to 1$—then there exists a subsequence $D_{n_k}$, partial null infinities $\mathcal{I}_k$, and Bondi times $u_k$ such that ALL SIX of the following hold simultaneously:*
1. *(Massive critical limit.)* $D_{n_k} \to D_* \in \mathcal{D}(B)$ in $C^\infty(\mathbb{R}^3)$, with $M(D_*) = \lim_{k\to\infty} M(D_{n_k}) \in [m_0(B), \tfrac{1}{10}]$ and $|J(D_*)| \le M(D_*)^2$.
2. *(Instability of dispersal.)* $D_*$ cannot lie in the open basin of global nonlinear stability of Minkowski space (its development cannot disperse stably under $C^\infty$ perturbations in $\mathcal{D}(B)$).
3. *(Simultaneous vanishing of Bondi energy and recoil.)* $m_k(u_k) \to 0$, $M_{B,k}(u_k) \to 0$, and $|\vec{P}_{B,k}(u_k)| \to 0$, while $E_{\mathrm{rad},k}(u_k) \to M(D_*) \ge m_0(B) > 0$.
4. *(Non-beamed radiation.)* For every $e \in S^2$ and every $\theta \in [0, \pi/2]$, $\limsup_{k\to\infty} E_k(C_\theta(e)) \le \frac{M(D_*)}{1 + \cos\theta}$.
5. *(Hidden trapping.)* For every $k$, every closed future-trapped surface $\Sigma_k \subset \mathcal{M}(D_{n_k})$ satisfies $\Sigma_k \cap J^-(\mathcal{I}_k) = \emptyset$.
6. *(Small horizon area under (H2).)* If **(H2)** holds, then $\operatorname{Area}(\mathcal{A}_{u_k}) \le 16\pi M_{B,k}(u_k)^2 \le 16\pi m_k(u_k)^2 \to 0$ (`POS-17`). *(Revision 2: the further conclusion of Revision 1 that $D_{n_k} \notin \mathcal{D}_{\mathrm{init\text{-}trap}}(B)$ for large $k$ is withdrawn, since it rested on the withdrawn step above. It would follow if (H1) were known on $\mathcal{D}_{\mathrm{init\text{-}trap}}(B)$ with some $A_* > 0$.)*

*Attribution (Revision 2).* Parts B(1)-(2) are a written-out version of the remark "What a counterexample looks like" in the PC-90843 statement (issue #6873), using the mass floor of Theorem 3(3), itself from the remark "The mass cannot go to zero". They are not new results. Parts B(3)-(6) combine them with Theorems 4 and 5.

### Proof of Theorem 7

**Part A.** Let $D \in \mathcal{D}_{\mathrm{trap}}(B)$, let $\mathcal{I} \cong (-\infty, u_1) \times S^2$ be any partial null infinity, and let $u < u_1$. By Theorem 4(1), **(H2)**, and **(H1)**,
$$m(u) \ge M_B(u) \ge \sqrt{\frac{\operatorname{Area}(\mathcal{A}_u)}{16\pi}} \ge \sqrt{\frac{A_*(B)}{16\pi}} = \frac{\sqrt{A_*(B)}}{4\sqrt{\pi}}.$$
Since $M(D) \le \tfrac{1}{10}$, we have $1 \ge 10 M(D)$, hence
$$m(u) \ge \frac{10\sqrt{A_*(B)}}{4\sqrt{\pi}}\, M(D) = \frac{5\sqrt{A_*(B)}}{2\sqrt{\pi}}\, M(D) = \delta(B)\, M(D).$$
Because $m(u) \le M(D)$, necessarily $\delta(B) \in (0, 1]$ (equivalently $A_*(B) \le 16\pi M(D)^2 \le \frac{4\pi}{25}$). Thus $M(D) - m(u) \le (1 - \delta(B)) M(D)$ for all $u < u_1$ and all $\mathcal{I}$; taking the supremum over $u$ and $\mathcal{I}$ yields $E_{\mathrm{rad}}(D) \le (1 - \delta(B)) M(D)$ (`POS-16`). (Revision 2: the sentence of Revision 1 deriving (H1) on $\mathcal{D}_{\mathrm{init\text{-}trap}}(B)$ from Theorem 2(3) is withdrawn; see the remark after Part A.)

**Part B.** Suppose $D_n \in \mathcal{D}_{\mathrm{trap}}(B)$ satisfies $E_{\mathrm{rad}}(D_n)/M(D_n) \to 1$. By Theorem 3(3), $M(D_n) \ge m_0(B) > 0$. By Theorem 3(1), a subsequence $D_{n_k}$ converges in $C^\infty(\mathbb{R}^3)$ to $D_* \in \overline{\mathcal{D}}(B)$ with $M(D_*) = \lim M(D_{n_k}) \in [m_0(B), \tfrac{1}{10}]$ (so $D_* \in \mathcal{D}(B)$) and $|J(D_*)| \le M(D_*)^2$, proving (1). If $D_*$ had a stably dispersing development, every nearby $D_{n_k}$ would be future null geodesically complete, contradicting Penrose's theorem and $D_{n_k} \in \mathcal{D}_{\mathrm{trap}}(B)$, proving (2). By definition of $E_{\mathrm{rad}}$, there exist $\mathcal{I}_k$ and $u_k$ with $M(D_{n_k}) - m_k(u_k) \ge (1 - \varepsilon_k) M(D_{n_k})$ where $\varepsilon_k \to 0^+$; Theorem 4(2)–(3) then immediately yield (3) and (4). Theorem 5 gives (5). Finally, under **(H2)**, Theorem 4(1) gives $\operatorname{Area}(\mathcal{A}_{u_k}) \le 16\pi M_{B,k}(u_k)^2 \le 16\pi m_k(u_k)^2 \to 0$, proving (6). $\blacksquare$

---

## 9. Summary of Exact Rational Verification

The rational bounds, algebraic identities, monotonicity constants and conditional implications used in Theorems 1-7 are checked in `verify_certificate.py` with exact rational arithmetic from the Python 3 standard library only (`fractions.Fraction`, `sys`; integer square roots by an integer Newton iteration; no floats, no timing). These checks cover the arithmetic steps, not the analytic arguments. Running `python3 verify_certificate.py` passes **17/17 positive certificates** and **14/14 adversarial negative controls** (**31/31 total**), exit code 0, recorded verbatim in `check_output.txt`; running under `python3 -O` exits with code 2. Revision 2 adds `POS-17` (Theorem 7B(6) under (H2)), rewrites `POS-15` (Theorem 6 without the obstruction claim), and adds `NEG-13` and `NEG-14`, which reject the two withdrawn Revision 1 claims.

---

## 10. References

1. D. Christodoulou, S. Klainerman, *The Global Nonlinear Stability of the Minkowski Space*, Princeton Mathematical Series 41, Princeton University Press (1993), doi:10.1515/9781400863174.
2. R. Penrose, "Gravitational Collapse and Space-Time Singularities", *Phys. Rev. Lett.* **14**, 57–59 (1965), doi:10.1103/PhysRevLett.14.57.
3. S. W. Hawking, "Gravitational Radiation from Colliding Black Holes", *Phys. Rev. Lett.* **26**, 1344–1346 (1971), doi:10.1103/PhysRevLett.26.1344.
4. E. Witten, "A new proof of the positive energy theorem", *Commun. Math. Phys.* **80**, 381–402 (1981), doi:10.1007/BF01208277.
5. R. Schoen, S.-T. Yau, "Proof That the Bondi Mass is Positive", *Phys. Rev. Lett.* **48**, 369–371 (1982), doi:10.1103/PhysRevLett.48.369.
6. I. Rodnianski, Y. Shlapentokh-Rothman, "Naked singularities for the Einstein vacuum equations: The exterior solution", *Ann. of Math.* **198**, 231–391 (2023), doi:10.4007/annals.2023.198.1.3, arXiv:1912.08478.
7. Y. Shlapentokh-Rothman, "Weak cosmic censorship, trapped surfaces, and naked singularities for the Einstein vacuum equations", *C. R. Mécanique* **353**, 379–410 (2025), doi:10.5802/crmeca.284.
8. PC-90843 problem statement, OpenRSI-Foundation/physics-commons issue #6873 (remarks "The mass cannot go to zero" and "What a counterexample looks like", and the text of Milestone 1), https://github.com/OpenRSI-Foundation/physics-commons/issues/6873.
