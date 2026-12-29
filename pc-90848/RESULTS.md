# PC-90848 Results Summary

**Problem:** Physics Commons `PC-90848` (Issue `#6891`) — *Quantum chaos on the complete graph: prove or disprove that the spectrum of a single large graph with Kirchhoff vertex conditions has GOE level statistics.*

**Outcome:** Partial progress: **5 unconditional theorems** on the Kirchhoff quantum graph $H_{V,\ell}$ on $K_V$ ($V \ge 4$, $B = V(V-1)/2$, admissible $\ell \in [1, 2]^B$), plus a **conditional reduction (Theorem 6)** stating the remaining analytic hypotheses for the full Task and the two-level Milestone.

**Revision 2 (2026-12-28).** After review by @Schuture: Theorem 6(2) is corrected (the old hypothesis (M1) missed a short-time term $\hat{h}(0)/16$ of the diagonal approximation, now Theorem 4(4); it is replaced by (M1')); the claim that single-bond bounces quantitatively explain the finite-size number-variance excess is withdrawn and the number-variance prefactor is corrected to $2/\pi^2$; the problem statement is credited for the spectrum of $M$. Details in `REVISIONS.md`.

**Revision 3 (2026-12-28).** After the second review by @Schuture: the rate in Theorem 4(3) is corrected. $K_V^{\mathrm{diag}}(\lfloor 2B\tau \rfloor) - 2\tau$ is $\frac{1}{B} + O(V^2\tau e^{-2V\tau})$, not $O(V^2\tau e^{-2V\tau})$; the exponential rate holds only for $K_V^{\mathrm{diag}}(n) - n/B$. New check `P20` and negative control `N16`.

## Summary of Theorems (`proof.md`)

1. **Theorem 1 (Unconditional — Exact Bond-Scattering Operator, $\mathcal{T}^2 = +I$ Time-Reversal Symmetry, and Rational Vertex-Form Determinant Factorization):**
   - Proves $S = \frac{2}{v} E_{\mathrm{out}} E_{\mathrm{in}}^T - J$ ($v = V - 1$) satisfies $S^T S = S S^T = I_{2B}$, $(J S)^T = J S$, $J S J = S^T$, and $\mathcal{T} W(\theta) \mathcal{T}^{-1} = W(\theta)^{-1}$ with $\mathcal{T} = J\mathcal{K}$, $\mathcal{T}^2 = +I_{2B}$.
   - Proves via the Matrix Determinant Lemma the exact rational identity over $\mathbb{Q}(z_1,\dots,z_B)$:
     $$\det(I_{2B} - D(z) S) = \frac{1}{v^V} \left(\prod_{e \in \mathcal{E}} (1 - z_e^2)\right) \det \tilde{\Lambda}(z),$$
     giving $\det(I_{2B} - D(\theta) S) = (i/v)^V \bigl(\prod_e (1 - e^{2i\theta_e})\bigr) \det \Lambda(\theta)$ for $\theta_e \notin \pi\mathbb{Z}$ and establishing exact bond-form/vertex-form equivalence with multiplicity.

2. **Theorem 2 (Unconditional — Complete Spectrum of the Classical Markov Operator $M$, Sharp Two-Sided Gap Bounds, and Critical Slow-Mode Scaling):**
   - *Credit:* the eigenvalues and multiplicities of $M$, the gap $\Delta \approx 2/V$ and the failure of the Gnutzmann–Altland and Pluhař–Weidenmüller conditions are stated in the problem statement (#6891, "Best known result"); Theorem 2 proves the factorization and adds the $V = 4, 5$ cases and the two-sided rational gap bounds.
   - Proves $M = (1 - \frac{4}{v})J + \frac{4}{v^2} E_{\mathrm{out}} E_{\mathrm{in}}^T$ and factors $\det(\lambda I_{2B} - M)$ completely across all $2B$ dimensions for every $V \ge 4$, yielding an exact rational formula for $\operatorname{Tr}(M^n)$ ($n \ge 0$).
   - Identifies the exact low-$V$ anomalies: at $V = 4$ ($v = 3$), the quadratic block has complex-conjugate roots $\lambda_{\pm}^{(2)} = -\frac{2}{9} \pm i\frac{\sqrt{23}}{9}$ with $|\lambda_{\pm}^{(2)}| = 1/\sqrt{3}$ and $\Delta(4) = 1 - 1/\sqrt{3} \in (2/5, 3/7)$; at $V = 5$ ($v = 4$), $M$ is uniform-scattering of rank $5$ with eigenvalues $1^{(1)}, (-1/4)^{(4)}, 0^{(15)}$ and $\Delta(5) = 3/4$.
   - Proves the sharp two-sided rational gap inequality for **all** $V \ge 5$:
     $$\frac{2}{v} + \frac{4}{v^3} < \Delta(V) \le \frac{2}{v} + \frac{16}{v^3} \qquad (\text{equality iff } V = 5).$$
   - Proves $B^2 \Delta(V)^2 / (2B - 1) \to 1$ and $|\sigma_{bb}|^2 = (1 - 2/v)^2 \to 1$ (ruling out both Gnutzmann–Altland and Pluhař–Weidenmüller hypotheses), while $B \Delta(V) > V \to \infty$ (satisfying Tanner's criterion).

3. **Theorem 3 (Unconditional — Uniform Weyl Counting Law and Barra–Gaspard Torus Equidistribution):**
   - Proves via Hellmann–Feynman eigenphase speeds $\theta_j'(k) \in [\ell_{\min}, \ell_{\max}] \subset [1, 2]$ and $\sum_j \theta_j'(k) = 2\mathcal{L}$ that $|N(k_a, k_b] - \frac{\mathcal{L}}{\pi}(k_b - k_a)| < 2B$ uniformly for all $0 < k_a < k_b$ and $\ell \in [1, 2]^B$.
   - Proves that $\Phi_{V,\ell}(f) = \int_{\mathbb{T}^B} F_{V,\ell,f}(\phi)\, d\mu_{\mathrm{Haar}}(\phi)$ is continuous on $[1,2]^B$, depends only on $w = \ell / \mathcal{L}$, and specializes at $\ell = \mathbf{1}$ to the unfolded eigenphase functional of the unitary ensemble $U(\phi) = D(\phi) S$.

4. **Theorem 4 (Unconditional — Exact Rational Form Factor $K_V(1..4)$, Single-Bond Bounce Anomaly, and Diagonal-Approximation Convergence Rate):**
   - Proves exact closed-form rational formulas for $K_V(1) = 0$, $K_V(2) = 2(1 - 2/v)^4$, $K_V(3) = 384(V-2)/v^6$, and the 3-class decomposition of $K_V(4)$ (verified by direct walk enumeration on $K_4, K_5$: $K_4(4) = 4354/6561$, $K_5(4) = 37/128$).
   - Proves $K_V^{\mathrm{1\text{-}bond}}(2m) = 2(1 - 2/v)^{4m} \to 2$ for every fixed $m \ge 1$, while its total unfolded spectral weight is the exact rational sum
     $$W_{\mathrm{1\text{-}bond}}(V) = \frac{(v-2)^4}{4 V v (v-1)(v^2 - 2v + 2)} = \frac{1}{4V} + O(V^{-2}) \xrightarrow{V \to \infty} 0,$$
     (Revision 2: the claim that this quantitatively explains the finite-size excess in $\Sigma^2(L)$ is withdrawn. With the correct prefactor $2/\pi^2$, the single-bond orbits give about $1.27$ and $0.19$ at $V = 32, 256$ for $L = 10$, against table excesses of about $1.56$ and $0.51$ in the problem statement.)
   - *(Rate corrected in Revision 3)* Proves $|K_V^{\mathrm{diag}}(\lfloor 2B\tau \rfloor) - 2\tau| \le \frac{1}{B} + \frac{2\lfloor 2B\tau \rfloor}{B}(2B-1)(1 - 2/v)^{\lfloor 2B\tau \rfloor} = \frac{1}{B} + O(V^2 \tau e^{-2V\tau}) \to 0$ for every $\tau > 0$ (pointwise, not uniform as $\tau \downarrow 0$). Only $K_V^{\mathrm{diag}}(n) - n/B$ with $n = \lfloor 2B\tau \rfloor$ decays exponentially, as $O(V^2 \tau e^{-2V\tau})$. The rounding term $n/B - 2\tau \in (-1/B, 0]$ does not: it equals $-2/(3B)$ at $\tau = 1/3$ for every $V \equiv 2 \pmod 3$ (about $-1.34 \times 10^{-3}$ at $V = 32$).
   - *(Revision 2, Theorem 4(4))* Proves the exact short-time mass of the diagonal approximation, $D(V) = \frac{1}{2B^2}\sum_n n(\operatorname{Tr}M^n - 1) = \frac{v^7 + v^6 - 59v^5 + 195v^4 - 178v^3 + 80v^2 - 104v + 32}{16v(v-2)^2(v+1)^4}$ with $|D(V) - \frac{1}{16}| < \frac{4}{v}$ ($V \ge 6$), so $\frac{1}{2B}\sum_n \hat{h}(\frac{n}{2B})K_V^{\mathrm{diag}}(n) \to \int_0^\infty 2\tau\hat{h} + \frac{\hat{h}(0)}{16}$. The excess comes from the eigenvalue $1 - 4/v$ at $n$ of order $V$, not from single-bond bounces.

5. **Theorem 5 (Unconditional — Vertex-Form Strict Spectral Flow $\Lambda'(k) \prec 0$ and Coupled Heavy-Tailed Distribution):**
   - Proves $\langle c, -\Lambda'(k) c \rangle = \sum_{i < j} \frac{\ell_{ij}}{\sin^2(k\ell_{ij})} |c_i - c_j e^{ik\ell_{ij}}|^2 > 0$ on pole-free intervals, giving strict monotonicity of all $V$ eigenvalues of $\Lambda(k)$.
   - Proves exact Haar-measure laws: $\mathbb{P}(|\Lambda_{ij}| > t) = \frac{2}{\pi}\arcsin(1/t)$ with rational bracket $\frac{2}{\pi t} < \mathbb{P}(|\Lambda_{ij}| > t) < \frac{2}{\pi t}(1 + \frac{1}{2(t^2-1)})$, exact Cauchy diagonals $\Lambda_{ii} \sim \operatorname{Cauchy}(0, v)$, and exact edge hyperbolic coupling $\Lambda_{ij}^2 - \cot^2\theta_{ij} = 1$.

6. **Theorem 6 (Conditional Reduction; Part 2 corrected in Revision 2):**
   - Proves the full `PC-90848` Task is equivalent to **(A1)** equal-length unitary-ensemble convergence $\Phi_{V,\mathbf{1}}(f) \to \Phi_{\mathrm{GOE}}(f)$ plus **(A2)** uniform speed-perturbation stability on $[1,2]^B$ (and refuting **(A1)** for one $f$ disproves the Task).
   - Revision 1's reduction of the Milestone to **(M1)** is withdrawn as stated: with Theorem 4(4), (M1) would give a pair correlation off from GOE by $\hat{h}(0)/8$ in the tested integral. It is replaced by **(M1')**: (a) the integrated form factor $\frac{1}{2B}\sum_n \hat{h}(\frac{n}{2B})K_V(n) \to \int_0^\infty \hat{h}K_{\mathrm{GOE}}$ (equivalently, the off-diagonal sum tends to $\int_0^\infty \hat{h}(K_{\mathrm{GOE}} - 2\tau) - \hat{h}(0)/16$), (b) speed-perturbation stability, (c) extension from band-limited to compactly supported test functions. (a) implies a consistent short-time condition: the full short-time mass of $K_V$ vanishes, so the off-diagonal short-time mass tends to $-1/16$. (M1') implies the Milestone.

## Exact Rational Verification (`verify_certificate.py`)

- **Command:** `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`
- **Arithmetic:** Pure Python 3 standard library (`fractions.Fraction` and exact integers; zero floats, zero `math` imports, zero external packages).
- **Result:** `20/20` positive checks passed, `16/16` negative controls passed (`12` original, `3` from Revision 2, `1` from Revision 3), final line `ALL_CHECKS_PASSED`; output is deterministic (timing line removed in Revision 2) and a rerun is byte-identical.
- **Revision 2 checks:** `P17` (Theorem 4(4) short-time mass), `P18` (number-variance prefactor $2/\pi^2$), `P19` (single-bond number-variance bound); `N13` (old (M1)), `N14` (old single-bond explanation), `N15` (old prefactor $1/\pi^2$).
- **Revision 3 checks:** `P20` (Theorem 4(3): exact split of $K_V^{\mathrm{diag}}(n) - 2\tau$ into the rounding term and the exponential part; rounding term $-2/(3B)$ at $\tau = 1/3$, $V \equiv 2 \pmod 3$), `N16` (old rate $O(V^2\tau e^{-2V\tau})$ for the total error rejected at $V = 32, 62, 122$); `P13` is now described as a bound on the exponential part $K_V^{\mathrm{diag}}(n) - n/B$ only.
- **`-O` guard:** `python3 -O verify_certificate.py` exits with code `2`.
