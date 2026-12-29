# PC-91203 Results Summary

**Problem:** Does a zero-temperature Ising disk have a Gaussian extinction time with the integrated interface mobility? (https://github.com/OpenRSI-Foundation/physics-commons/issues/10737)
**Classification:** **Partial progress**

---

## Theorems Proved

1. **Lemma 1 (Exact Initial Disk Perimeter):** For every integer $L \ge 1$, the discrete Euclidean disk $X_L(0) \subset (\mathbb{Z}+1/2)^2$ is interval-shaped, occupies exactly $2L$ rows and $2L$ columns, and has exact perimeter $P(X_L(0)) = 8L$.
2. **Theorem 1 (Exact Topological-Geometric Generator Identities for Actual Glauber Dynamics):** For EVERY finite subset $S \subset (\mathbb{Z}+1/2)^2$ (arbitrary topology, holes, splits, bridges, clefts, pinches):
   - Discrete Gauss-Bonnet with checkerboard pinch defects: $K_1(S) - K_3(S) = 4\chi(S_{\mathrm{closed}}) + 2 K_2^{\mathrm{diag}}(S)$.
   - Exact area drift: $\mathcal{G} A(S) = -2\chi(S_{\mathrm{closed}}) - K_2^{\mathrm{diag}}(S) - \frac{1}{2} N_{\mathrm{bridge}}(S) + \frac{1}{2} N_{\mathrm{cleft}}(S) + N_{\mathrm{sing}}(S) - N_{\mathrm{iso}+}(S)$.
   - Monotone perimeter ($\Delta P \in \{0, -2, -4\}$) and exact perimeter drift $\mathcal{G} P(S) = -2 N_{\mathrm{tip}} - 2 N_{\mathrm{bay}} - 4 N_{\mathrm{sing}} - 4 N_{\mathrm{iso}+} \le 0$.
   - Exact Lyapunov identity for $F_{1/4}(S) = A(S) + P(S)/4$ with exact singleton cancellation.
   - Exact quadratic variation rate $\Gamma(S) = \frac{1}{2}(K_1+K_3) + 2 K_2^{\mathrm{diag}} + \frac{1}{2}(N_{\mathrm{bridge}} + N_{\mathrm{cleft}}) - N_{\mathrm{sing}} - N_{\mathrm{iso}+} \le \frac{2}{3} P(S)$.
   - Exact positive acceleration bound: $\Delta(S) := -2 - \mathcal{G} A(S) \le \Delta_{\mathrm{acc}}(S) := 2(b_0(S_{\mathrm{closed}}) - 1) + K_2^{\mathrm{diag}}(S) + \frac{1}{2} N_{\mathrm{bridge}}(S)$, isolating the ONLY three microscopic mechanisms capable of accelerating extinction past rate $-2$.
3. **Theorem 2 (Exact Residual Decomposition & Uniform $L^2$ Martingale Tail Bound):** Directly on the actual process $X$ (without enclosing/pruned proxies for the defect split),
   $$
   R_{L,\delta} = \frac{1}{2 L^{3/2}} \int_{(T-\delta)L^2}^{\tau_L} \Delta(X_u)\, du - \frac{M_A(\tau_L) - M_A((T-\delta)L^2)}{2 L^{3/2}},
   $$
   with unconditional uniform Doob $L^2$ bound $\mathbb{E}[\sup_{s \le u \le (T+\delta)L^2} ((M_A(u)-M_A(s))/(2 L^{3/2}))^2] \le \frac{32}{3}\delta$, and exact expected extinction identity $\mathbb{E}[\tau_L] = \frac{A(0)}{2} - \frac{1}{2}\mathbb{E}[\int_0^{\tau_L} \Delta(X_u)\, du] \le \frac{A(0)}{2} + L$.
4. **Theorem 3 (Exact Conditional Reduction Theorem):** Given [1, Theorems 2.1--2.2] and [6, Sections 19--22], the full Gaussian extinction CLT (1) holds **if and only if** the integrated topological defect $\int_{(T-\delta)L^2}^{\tau_L} \Delta(X_u)\, du$ has vanishing positive tail at scale $L^{3/2}$ as $L \to \infty$ then $\delta \downarrow 0$. Two explicit sufficient criteria are proved: (i) an $L^1$ expectation bound on the three-defect functional $\Delta_{\mathrm{acc}}(X_u)$ directly on the actual process $X$, and (ii) uniform lower-tail tightness at the residual droplet's own scale $\tilde{L}^{3/2} = (\sqrt{\delta} L)^{3/2}$.
5. **Theorem 4 (Exact Analytical Properties & Certified Rational Enclosure for $V(T)$):** Proves $\frac{dA}{dt} = -2$, $B(0, \sqrt{1-t}) \subseteq D_t \subseteq B(0, \sqrt{1-t/2})$, the convex annulus mobility lower bound $\oint_{\partial D} \mu(\theta)\, d\ell \ge 4r - 2\sqrt{2}R$ (inequality only; Revision 2 withdraws the earlier claim that it is sharp and attained on symmetric octagons, and repairs its proof), the universal upper bound $\le \frac{1}{4} P_1(D) \le 2R$, and the certified pure-rational enclosure
   $$
   \frac{43}{100} < \frac{8}{3}\!\left(1 + \frac{1}{\sqrt{3}} - \sqrt{2}\right) \le V(T) \le \frac{8}{3}\!\left(1 - \left(1 - \frac{\pi}{4}\right)^{3/2}\right) < \frac{241}{100},
   \qquad
   \frac{43}{400} < \frac{V(T)}{4} < \frac{241}{400},
   $$
   together with the exact rational-series circle reference $V_{\mathrm{circ}} \in (\frac{157}{100}, \frac{158}{100})$.
6. **Theorem 5 (Exact Rational Finite-Size CTMC Solutions & Strict Acceleration Gap):** Exact perimeter-stratified rational linear solves yield $\mathbb{E}[\tau_1] = \frac{71}{28}$, $\mathrm{Var}(\tau_1) = \frac{215}{112}$ for the $L=1$ disk ($2\times 2$, $6$ orbits), exact rational moments for $2\times 3$ ($16$ orbits), $3\times 3$ ($45$ orbits), and $3\times 3$ hollow ring ($84$ orbits), exact occupation-time verification of $\mathbb{E}[\tau] = A(0)/2 - \mathbb{E}[\int_0^\tau \Delta]/2$, and the strict acceleration gap $\mathbb{E}[\tau_X] < \mathbb{E}[\tau_U]$ on $2\times 3$ and $3\times 3$.

---

## Remaining Open Obstruction

Controlling the integrated three-defect functional $\int_{(T-\delta)L^2}^{\tau_L} \Delta_{\mathrm{acc}}(X_u)\, du = o_{\Pr}(L^{3/2})$ (equivalently, ruling out mesoscopic fragmentation/pinching at area scale $\asymp L^{3/2}$, or proving uniform lower-tail tightness at scale $\tilde{L}^{3/2}$ for shrinking droplets of scale $\tilde{L} = \sqrt{\delta}L$) remains open.

---

## Verification Status

- Script: `verify_certificate.py` (pure Python 3 stdlib, `int`/`fractions.Fraction` only, zero floats, fails closed under `-O` with exit code `2`).
- Output: `check_output.txt` -- **21/21 positive certificates** and **17/17 adversarial negative controls** passed (**38/38**).

---

## Revision 2 (2026-12-28)

In response to the maintainer review on issue #11334 (point-by-point record in `REVISIONS.md`):

1. **Withdrawn:** the claim that the annulus bound $4r - 2\sqrt{2}R$ is sharp and attained on symmetric octagons. The proposed equality octagon has the vertex $(\sqrt{2}R - r, r)$ of squared norm $R^2 + (R - \sqrt{2}r)^2 > R^2$, so it is not admissible when $R < \sqrt{2}r$; at $R = r$ the only admissible body is the disk, with mobility about $1.507r$ against the bound of about $1.172r$. The inequality is kept, and the $V(T)$ enclosure, which uses only the inequality, is unchanged.
2. **Repaired:** the proof of the inequality no longer assumes that the first-quadrant arc from $(0, b)$ to $(a, 0)$ is monotone; the estimate now runs between a topmost point and the next rightmost point (and the three rotated arcs).
3. **Verifier:** old P17 (sharpness on octagons) replaced by an inequality check on 65 convex rational polygons; new P21 (repaired proof step, 260 arcs); new negative controls N15 (equality octagon not in $B(0,R)$), N16 (no attainment at $R = r$) and N17 (the old monotone-arc step fails on a tilted octagon).
