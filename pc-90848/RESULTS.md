# PC-90848 Results Summary

**Problem:** Physics Commons `PC-90848` (Issue `#6891`) — *Quantum chaos on the complete graph: prove or disprove that the spectrum of a single large graph with Kirchhoff vertex conditions has GOE level statistics.*

**Outcome:** Rigorous partial progress consisting of **5 unconditional theorems** directly on the exact Kirchhoff quantum graph $H_{V,\ell}$ on $K_V$ ($V \ge 4$, $B = V(V-1)/2$, admissible $\ell \in [1, 2]^B$), plus **1 Exact Conditional Reduction Theorem** isolating the exact remaining open analytic bridges to both the full Task and the two-level Milestone.

## Summary of Theorems (`proof.md`)

1. **Theorem 1 (Unconditional — Exact Bond-Scattering Operator, $\mathcal{T}^2 = +I$ Time-Reversal Symmetry, and Rational Vertex-Form Determinant Factorization):**
   - Proves $S = \frac{2}{v} E_{\mathrm{out}} E_{\mathrm{in}}^T - J$ ($v = V - 1$) satisfies $S^T S = S S^T = I_{2B}$, $(J S)^T = J S$, $J S J = S^T$, and $\mathcal{T} W(\theta) \mathcal{T}^{-1} = W(\theta)^{-1}$ with $\mathcal{T} = J\mathcal{K}$, $\mathcal{T}^2 = +I_{2B}$.
   - Proves via the Matrix Determinant Lemma the exact rational identity over $\mathbb{Q}(z_1,\dots,z_B)$:
     $$\det(I_{2B} - D(z) S) = \frac{1}{v^V} \left(\prod_{e \in \mathcal{E}} (1 - z_e^2)\right) \det \tilde{\Lambda}(z),$$
     giving $\det(I_{2B} - D(\theta) S) = (i/v)^V \bigl(\prod_e (1 - e^{2i\theta_e})\bigr) \det \Lambda(\theta)$ for $\theta_e \notin \pi\mathbb{Z}$ and establishing exact bond-form/vertex-form equivalence with multiplicity.

2. **Theorem 2 (Unconditional — Complete Spectrum of the Classical Markov Operator $M$, Sharp Two-Sided Gap Bounds, and Critical Slow-Mode Scaling):**
   - Proves $M = (1 - \frac{4}{v})J + \frac{4}{v^2} E_{\mathrm{out}} E_{\mathrm{in}}^T$ and factors $\det(\lambda I_{2B} - M)$ completely across all $2B$ dimensions for every $V \ge 4$, yielding an exact rational formula for $\operatorname{Tr}(M^n)$ ($n \ge 0$).
   - Identifies the exact low-$V$ anomalies: at $V = 4$ ($v = 3$), the quadratic block has complex-conjugate roots $\lambda_{\pm}^{(2)} = -\frac{2}{9} \pm i\frac{\sqrt{23}}{9}$ with $|\lambda_{\pm}^{(2)}| = 1/\sqrt{3}$ and $\Delta(4) = 1 - 1/\sqrt{3} \in (2/5, 3/7)$; at $V = 5$ ($v = 4$), $M$ is uniform-scattering of rank $5$ with eigenvalues $1^{(1)}, (-1/4)^{(4)}, 0^{(15)}$ and $\Delta(5) = 3/4$.
   - Proves the sharp two-sided rational gap inequality for **all** $V \ge 5$:
     $$\frac{2}{v} + \frac{4}{v^3} < \Delta(V) \le \frac{2}{v} + \frac{16}{v^3} \qquad (\text{equality iff } V = 5).$$
   - Proves $B^2 \Delta(V)^2 / (2B - 1) \to 1$ and $|\sigma_{bb}|^2 = (1 - 2/v)^2 \to 1$ (ruling out both Gnutzmann–Altland and Pluhař–Weidenmüller hypotheses), while $B \Delta(V) > V \to \infty$ (satisfying Tanner's criterion).

3. **Theorem 3 (Unconditional — Uniform Weyl Counting Law and Barra–Gaspard Torus Equidistribution):**
   - Proves via Hellmann–Feynman eigenphase speeds $\theta_j'(k) \in [\ell_{\min}, \ell_{\max}] \subset [1, 2]$ and $\sum_j \theta_j'(k) = 2\mathcal{L}$ that $|N(k_a, k_b] - \frac{\mathcal{L}}{\pi}(k_b - k_a)| < 2B$ uniformly for all $0 < k_a < k_b$ and $\ell \in [1, 2]^B$.
   - Proves that $\Phi_{V,\ell}(f) = \int_{\mathbb{T}^B} F_{V,\ell,f}(\phi)\, d\mu_{\mathrm{Haar}}(\phi)$ is continuous on $[1,2]^B$, depends only on $w = \ell / \mathcal{L}$, and specializes at $\ell = \mathbf{1}$ to the unfolded eigenphase functional of the unitary ensemble $U(\phi) = D(\phi) S$.

4. **Theorem 4 (Unconditional — Exact Rational Form Factor $K_V(1..4)$, Single-Bond Bounce Anomaly, and Exponential Diagonal-Approximation Convergence):**
   - Proves exact closed-form rational formulas for $K_V(1) = 0$, $K_V(2) = 2(1 - 2/v)^4$, $K_V(3) = 384(V-2)/v^6$, and the 3-class decomposition of $K_V(4)$ (verified by direct walk enumeration on $K_4, K_5$: $K_4(4) = 4354/6561$, $K_5(4) = 37/128$).
   - Proves $K_V^{\mathrm{1\text{-}bond}}(2m) = 2(1 - 2/v)^{4m} \to 2$ for every fixed $m \ge 1$, while its total unfolded spectral weight is the exact rational sum
     $$W_{\mathrm{1\text{-}bond}}(V) = \frac{(v-2)^4}{4 V v (v-1)(v^2 - 2v + 2)} = \frac{1}{4V} + O(V^{-2}) \xrightarrow{V \to \infty} 0,$$
     quantitatively explaining the $O(L^2/V)$ finite-size excess in $\Sigma^2(L)$.
   - Proves exponential convergence $|K_V^{\mathrm{diag}}(\lfloor 2B\tau \rfloor) - 2\tau| \le \frac{1}{B} + \frac{2\lfloor 2B\tau \rfloor}{B}(2B-1)(1 - 2/v)^{\lfloor 2B\tau \rfloor} = O(V^2 \tau e^{-2V\tau}) \to 0$ for every $\tau > 0$.

5. **Theorem 5 (Unconditional — Vertex-Form Strict Spectral Flow $\Lambda'(k) \prec 0$ and Coupled Heavy-Tailed Distribution):**
   - Proves $\langle c, -\Lambda'(k) c \rangle = \sum_{i < j} \frac{\ell_{ij}}{\sin^2(k\ell_{ij})} |c_i - c_j e^{ik\ell_{ij}}|^2 > 0$ on pole-free intervals, giving strict monotonicity of all $V$ eigenvalues of $\Lambda(k)$.
   - Proves exact Haar-measure laws: $\mathbb{P}(|\Lambda_{ij}| > t) = \frac{2}{\pi}\arcsin(1/t)$ with rational bracket $\frac{2}{\pi t} < \mathbb{P}(|\Lambda_{ij}| > t) < \frac{2}{\pi t}(1 + \frac{1}{2(t^2-1)})$, exact Cauchy diagonals $\Lambda_{ii} \sim \operatorname{Cauchy}(0, v)$, and exact edge hyperbolic coupling $\Lambda_{ij}^2 - \cot^2\theta_{ij} = 1$.

6. **Theorem 6 (Exact Conditional Reduction):**
   - Proves the full `PC-90848` Task is equivalent to **(A1)** equal-length unitary-ensemble convergence $\Phi_{V,\mathbf{1}}(f) \to \Phi_{\mathrm{GOE}}(f)$ plus **(A2)** uniform speed-perturbation stability on $[1,2]^B$ (and refuting **(A1)** for one $f$ immediately disproves the Task).
   - Reduces the two-level Milestone, given Theorems 2–4, to off-diagonal form-factor convergence and multi-bond microscopic tail control **(M1)**.

## Exact Rational Verification (`verify_certificate.py`)

- **Command:** `python3 -I -B verify_certificate.py > check_output.txt`
- **Arithmetic:** Pure Python 3 standard library (`fractions.Fraction` and exact integers; zero floats, zero `math` imports, zero external packages).
- **Result:** `16/16` positive checks passed, `12/12` negative controls passed, elapsed time `0.3207s`, final line `ALL_CHECKS_PASSED`.
- **`-O` guard:** `python3 -O -I -B verify_certificate.py` exits with code `2`.
