<!-- Proposed title: [Partial progress] PC-90848: Exact bond/vertex duality, classical Markov gap bounds, single-bond bounce weight, and conditional reduction for complete-graph Kirchhoff quantum graphs -->

### Problem
PC-90848 (Issue #6891): *Quantum chaos on the complete graph: prove or disprove that the spectrum of a single large graph with Kirchhoff vertex conditions has GOE level statistics.*

### Which open part does this address?
This submission provides **partial progress** toward both the full Task (convergence of the energy-averaged Laplace functional $\Phi_{V,\ell^{(V)}}(f) \to \Phi_{\mathrm{GOE}}(f)$ uniformly over admissible length vectors $\ell^{(V)} \in [1,2]^B$) and the Milestone (convergence of the two-level correlation function to $R_2$). We establish five unconditional theorems directly on the exact Kirchhoff complete graph $H_{V,\ell}$ ($V \ge 4$) — covering exact bond/vertex determinant duality, complete spectral decomposition and sharp rational gap bounds for the classical Markov chain $M$, uniform Weyl counting and Barra–Gaspard torus reduction, exact rational form-factor moments $K_V(1..4)$ with the exact $O(1/V)$ single-bond bounce spectral weight and the convergence rate of the diagonal approximation ($1/B$ plus an exponentially small term; corrected in Revision 3), and strict vertex-form spectral flow with coupled heavy-tailed Haar laws — together with a conditional reduction (Theorem 6, Part 2 corrected in Revision 2) that states the remaining analytic hypotheses. Revision 2 also adds the exact short-time mass of the diagonal approximation (Theorem 4(4)).

### Earlier submissions this builds on
None (zero prior solutions on PC-90848). The problem statement (#6891, "Best known result") already gives the eigenvalues and multiplicities of the Markov operator $M$, the gap scaling $\Delta \approx 2/V$ and the failure of the Gnutzmann–Altland and Pluhař–Weidenmüller conditions for $K_V$; our Theorem 2 proves the factorization and adds the $V = 4, 5$ cases and two-sided rational gap bounds. Builds on the foundational quantum-graph framework of Kottos–Smilansky (1999), Barra–Gaspard (2000), Tanner (2001), Berkolaiko–Schanz–Whitney (2003), Gnutzmann–Altland (2004, 2005), Gnutzmann–Smilansky (2006), Pluhař–Weidenmüller (2014, 2015), and Dietz et al. (2017).

### Result
Partial progress: 5 unconditional theorems (Theorems 1–5) and a conditional reduction (Theorem 6) proved in `proof.md`, with the finite-dimensional algebraic, spectral, combinatorial, and rational-inequality claims checked in pure rational arithmetic (`fractions.Fraction`, zero floats) in `verify_certificate.py`.

### Claim
For the Kirchhoff Laplacian $H_{V,\ell}$ on $K_V$ ($V \ge 4$, $v = V - 1$, $B = Vv/2$, admissible $\ell \in [1, 2]^B$), we prove (Theorems 1–5 unconditionally; Theorem 6 is a conditional reduction):

1. **Theorem 1 (Exact Bond-Scattering Operator, $\mathcal{T}^2 = +I$ Time-Reversal Symmetry, and Rational Determinant Factorization):**
   With $S = \frac{2}{v} E_{\mathrm{out}} E_{\mathrm{in}}^T - J$, we have $S^T S = S S^T = I_{2B}$, $(J S)^T = J S$, $J S J = S^T$, and $\mathcal{T} W(\theta) \mathcal{T}^{-1} = W(\theta)^{-1}$ for $\mathcal{T} = J\mathcal{K}$ ($\mathcal{T}^2 = +I_{2B}$). By the Matrix Determinant Lemma,
   $$\det(I_{2B} - D(z) S) = \frac{1}{v^V} \left(\prod_{e \in \mathcal{E}} (1 - z_e^2)\right) \det \tilde{\Lambda}(z)$$
   holds identically over $\mathbb{Q}(z_1,\dots,z_B)$, specializing at $z_e = e^{i\theta_e}$ ($\theta_e \notin \pi\mathbb{Z}$) to $\det(I_{2B} - D(\theta) S) = (i/v)^V \bigl(\prod_e (1 - e^{2i\theta_e})\bigr) \det \Lambda(\theta)$ and establishing exact bond-form/vertex-form equivalence with multiplicity.

2. **Theorem 2 (Complete Spectrum of $M$, Low-$V$ Anomalies, Sharp Rational Gap Bounds, and Critical Slow-Mode Scaling; spectrum and gap scaling as stated in #6891, proved here):**
   The doubly stochastic Markov operator $M = |S|^2 = (1 - \frac{4}{v})J + \frac{4}{v^2} E_{\mathrm{out}} E_{\mathrm{in}}^T$ has exact characteristic polynomial
   $$\det(\lambda I_{2B} - M) = (\lambda - 1)\left(\lambda - \left(1 - \frac{4}{v}\right)\right)^{\!\frac{V(V-3)}{2}} \left(\lambda + \left(1 - \frac{4}{v}\right)\right)^{\!\frac{(V-1)(V-2)}{2}} \left(\lambda^2 + \frac{4}{v^2}\lambda - \left(1 - \frac{4}{v}\right)\right)^{\!V-1}.$$
   At $V = 4$, the quadratic block has non-real complex-conjugate roots $\lambda_{\pm}^{(2)} = -\frac{2}{9} \pm i\frac{\sqrt{23}}{9}$ with $\Delta(4) = 1 - 1/\sqrt{3} \in (2/5, 3/7)$; at $V = 5$, $M$ is uniform-scattering of rank $5$ with $\Delta(5) = 3/4$. For **all** $V \ge 5$, all eigenvalues are real and
   $$\frac{2}{v} + \frac{4}{v^3} < \Delta(V) \le \frac{2}{v} + \frac{16}{v^3} \qquad (\text{equality iff } V = 5).$$
   Hence $B^2 \Delta(V)^2 / (2B - 1) \to 1$ and $|\sigma_{bb}|^2 = (1 - 2/v)^2 \to 1$ (placing $K_V$ strictly outside both the Gnutzmann–Altland and Pluhař–Weidenmüller regimes), while $B \Delta(V) > V \to \infty$ (inside Tanner's regime).

3. **Theorem 3 (Uniform Weyl Law and Barra–Gaspard Torus Equidistribution):**
   Every unwrapped eigenphase of $U(k) = D(k) S$ satisfies $\theta_j'(k) \in [\ell_{\min}, \ell_{\max}] \subset [1, 2]$ with $\sum_j \theta_j'(k) = 2\mathcal{L}$, giving $|N(k_a, k_b] - \frac{\mathcal{L}}{\pi}(k_b - k_a)| < 2B$ uniformly for all $0 < k_a < k_b$ and $\ell \in [1, 2]^B$. For every admissible $\ell$ and $f \in C_c(\mathbb{R}; [0, \infty))$, $\Phi_{V,\ell}(f) = \int_{\mathbb{T}^B} F_{V,\ell,f}(\phi)\, d\mu_{\mathrm{Haar}}(\phi)$ is continuous on $[1,2]^B$, depends only on $w = \ell / \mathcal{L}$, and specializes at $\ell = \mathbf{1}$ to the unfolded eigenphase functional of $U(\phi) = D(\phi) S$.

4. **Theorem 4 (Exact Rational Form Factor $K_V(1..4)$, Single-Bond Bounce Anomaly, and Diagonal Convergence Rate):**
   For $U(\phi) = D(\phi) S$ ($\phi \sim \mathrm{Unif}(\mathbb{T}^B)$), $K_V(1) = 0$, $K_V(2) = 2(1 - 2/v)^4$, $K_V(3) = 384(V-2)/v^6$, and $K_V(4) = 2(1 - 2/v)^8 + 8(V-2)(1 - 2/v)^4(2/v)^4 + 8(V-2)(V-3)(2/v)^8$ ($K_4(4) = 4354/6561$, $K_5(4) = 37/128$). Every single-bond $2m$-bounce contributes $K_V^{\mathrm{1\text{-}bond}}(2m) = 2(1 - 2/v)^{4m} \to 2$, while its total unfolded spectral weight is
   $$W_{\mathrm{1\text{-}bond}}(V) = \frac{(v-2)^4}{4 V v (v-1)(v^2 - 2v + 2)} = \frac{1}{4V} + O(V^{-2}) \to 0,$$
   but these orbits do not explain the finite-size number-variance excess (Revision 2: with the correct prefactor $2/\pi^2$ they give about $1.27$ and $0.19$ at $V = 32, 256$ for $L = 10$, against table excesses of about $1.56$ and $0.51$). For every fixed $\tau > 0$, $K_V^{\mathrm{diag}}(\lfloor 2B\tau \rfloor) = \frac{\lfloor 2B\tau \rfloor}{B}\operatorname{Tr}(M^{\lfloor 2B\tau \rfloor}) \to 2\tau$ with error $\frac{1}{B} + O(V^2 \tau e^{-2V\tau})$ (Revision 3: only $K_V^{\mathrm{diag}}(n) - n/B$ with $n = \lfloor 2B\tau \rfloor$ decays exponentially; the rounding term $n/B - 2\tau \in (-1/B, 0]$ does not, e.g. it is $-2/(3B)$ at $\tau = 1/3$, $V \equiv 2 \pmod 3$); this is pointwise, not uniform as $\tau \downarrow 0$. **(Theorem 4(4), Revision 2)** The short-time mass of the diagonal approximation is exactly
   $D(V) = \frac{1}{2B^2}\sum_{n \ge 1} n(\operatorname{Tr}M^n - 1) = \frac{v^7 + v^6 - 59v^5 + 195v^4 - 178v^3 + 80v^2 - 104v + 32}{16v(v-2)^2(v+1)^4}, \qquad \Bigl|D(V) - \frac{1}{16}\Bigr| < \frac{4}{v}\ (V \ge 6),$
   so $\frac{1}{2B}\sum_n \hat{h}(\frac{n}{2B})K_V^{\mathrm{diag}}(n) \to \int_0^\infty 2\tau\hat{h}(\tau)\,d\tau + \hat{h}(0)/16$; the term comes from the eigenvalue $1 - 4/v$ at $n$ of order $V$, not from single-bond bounces.

5. **Theorem 5 (Vertex-Form Strict Spectral Flow and Coupled Heavy-Tailed Distribution):**
   On every pole-free interval, $\langle c, -\Lambda'(k) c \rangle = \sum_{i<j} \frac{\ell_{ij}}{\sin^2(k\ell_{ij})}|c_i - c_j e^{ik\ell_{ij}}|^2 > 0$, so all $V$ eigenvalues of $\Lambda(k)$ are strictly decreasing. Under $\theta \sim \mathrm{Unif}(\mathbb{T}^B)$, off-diagonal entries satisfy $\mathbb{P}(|\Lambda_{ij}| > t) = \frac{2}{\pi}\arcsin(1/t)$ ($t \ge 1$), diagonal entries satisfy $\Lambda_{ii} \sim \operatorname{Cauchy}(0, v)$, and every edge obeys the exact hyperbolic coupling $\Lambda_{ij}^2 - \cot^2\theta_{ij} = 1$.

6. **Theorem 6 (Conditional Reduction; Part 2 corrected in Revision 2):**
   The full `PC-90848` Task is equivalent to **(A1)** equal-length unitary-ensemble convergence $\Phi_{V,\mathbf{1}}(f) \to \Phi_{\mathrm{GOE}}(f)$ plus **(A2)** uniform speed-perturbation stability on $[1,2]^B$ (and refuting **(A1)** for a single $f$ yields an admissible counterexample sequence). The Milestone follows from **(M1')**: (a) $\frac{1}{2B}\sum_n \hat{h}(\frac{n}{2B})K_V(n) \to \int_0^\infty \hat{h}(\tau)K_{\mathrm{GOE}}(\tau)\,d\tau$ for even $h$ with $\hat{h} \in C_c^\infty$ (equivalently, by Theorem 4(4), the off-diagonal sum tends to $\int_0^\infty \hat{h}(K_{\mathrm{GOE}} - 2\tau) - \hat{h}(0)/16$), (b) speed-perturbation stability, and (c) extension from band-limited to compactly supported test functions. By positivity of $K_V$, (a) implies that the short-time mass of $K_V$ vanishes, so the off-diagonal short-time mass must tend to $-1/16$. Revision 1's reduction with the old (M1), which missed the $\hat{h}(0)/16$ term, is withdrawn.

### Checker verdict
Executed `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` (pure Python 3 standard library, exact `fractions.Fraction` and integer arithmetic, zero floats, zero `math` imports):
- Positive checks passed: `20/20` (`P01`–`P20`)
- Negative controls passed: `16/16` (`N01`–`N16`)
- Output is deterministic (no timing line); a rerun is byte-identical to `check_output.txt`.
- Final verdict line: `ALL_CHECKS_PASSED`
- `-O` guard check (`python3 -O verify_certificate.py`): exits with code `2` as required.

### Revision 2
Changes after review by @Schuture (2026-12-28; details in [REVISIONS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90848/REVISIONS.md)):
1. **Theorem 6(2) corrected.** With the spectrum of $M$, the diagonal approximation carries a short-time mass $\hat{h}(0)/16$ from the eigenvalue $1 - 4/v$ at $n$ of order $V$ (new Theorem 4(4), exact closed form). The old (M1) is replaced by (M1'), which accounts for this term and has a consistent short-time condition; Theorem 6(2) is restated with (M1').
2. **Single-bond explanation of the number-variance excess withdrawn.** The prefactor is corrected to $2/\pi^2$; single-bond orbits give about $1.27$, $0.71$, $0.37$, $0.19$ at $V = 32, 64, 128, 256$ ($L = 10$) against table excesses of about $1.56$, $1.22$, $0.86$, $0.51$ (float scratch evidence; the verifier stays exact).
3. **Credit** to the problem statement for the spectrum of $M$ and the gap scaling.
4. Verifier: new checks `P17`–`P19` and negative controls `N13`–`N15`; timing line removed.

### Revision 3
Changes after the second review by @Schuture (2026-12-28; details in [REVISIONS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90848/REVISIONS.md), section "Revision 3"):
1. **Theorem 4(3) rate corrected.** $K_V^{\mathrm{diag}}(\lfloor 2B\tau \rfloor) - 2\tau$ is not $O(V^2\tau e^{-2V\tau})$: the rounding term $\lfloor 2B\tau \rfloor/B - 2\tau \in (-1/B, 0]$ is not exponentially small (it is $-2/(3B)$ at $\tau = 1/3$ for $V \equiv 2 \pmod 3$, about $-1.34 \times 10^{-3}$ at $V = 32$). The total error is now stated as $\frac{1}{B} + O(V^2\tau e^{-2V\tau})$, and the exponential rate is claimed only for $K_V^{\mathrm{diag}}(n) - n/B$. The "exponential convergence" wording is corrected in proof.md (statement, proof of Part 3, check table), RESULTS.md and this text.
2. Verifier: new check `P20` and negative control `N16`; `P13` is re-described as a bound on the exponential part only.

### Materials
- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90848/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90848/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90848/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90848/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90848/log.md)
- [REVISIONS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-90848/REVISIONS.md)

### Sources used
1. T. Kottos, U. Smilansky, "Periodic Orbit Theory and Spectral Statistics for Quantum Graphs", *Ann. Phys.* **274**, 76–124 (1999), arXiv:chao-dyn/9812005.
2. G. Berkolaiko, J. P. Keating, "Two-point spectral correlations for star graphs", *J. Phys. A: Math. Gen.* **32**, 7827–7841 (1999).
3. F. Barra, P. Gaspard, "On the Level Spacing Distribution in Quantum Graphs", *J. Stat. Phys.* **101**, 283–319 (2000), arXiv:quant-ph/0011099.
4. G. Tanner, "Unitary-stochastic matrix ensembles and spectral statistics", *J. Phys. A: Math. Gen.* **34**, 8485–8500 (2001), arXiv:nlin/0104014.
5. G. Berkolaiko, H. Schanz, R. S. Whitney, "Form factor for a family of quantum graphs: an expansion to third order", *J. Phys. A: Math. Gen.* **36**, 8373–8392 (2003), arXiv:nlin/0205014.
6. S. Gnutzmann, A. Altland, "Universal Spectral Statistics in Quantum Graphs", *Phys. Rev. Lett.* **93**, 194101 (2004), arXiv:nlin/0402029.
7. S. Gnutzmann, A. Altland, "Spectral correlations of individual quantum graphs", *Phys. Rev. E* **72**, 056215 (2005), arXiv:nlin/0508009.
8. S. Gnutzmann, U. Smilansky, "Quantum graphs: Applications to quantum chaos and universal spectral statistics", *Adv. Phys.* **55**, 527–625 (2006), arXiv:nlin/0605028.
9. Z. Pluhař, H. A. Weidenmüller, "Universal Quantum Graphs", *Phys. Rev. Lett.* **112**, 144102 (2014), arXiv:1312.2349.
10. Z. Pluhař, H. A. Weidenmüller, "Quantum graphs and random-matrix theory", *J. Phys. A: Math. Theor.* **48**, 275102 (2015), arXiv:1407.1148.
11. B. Dietz, V. Yunko, M. Białous, S. Bauch, M. Ławniczak, L. Sirko, "Non-universality in the spectral properties of time-reversal invariant microwave networks and quantum graphs", *Phys. Rev. E* **95**, 052202 (2017), arXiv:1704.05049.

### Tools used
- Python 3 standard library (`fractions.Fraction`, exact integer arithmetic) for `verify_certificate.py`.
- RMPR `4.0.0-alpha.5` mathematical research workflow for theorem contract discipline, counterexample/negative-control auditing, and proof verification.

### AI trajectory
Grok Bot assisted throughout the research workflow under the RMPR 4.0.0-alpha.5 discipline: (1) reading the `PC-90848` statement and directly opening/verifying the cited quantum-graph literature; (2) deriving the rank-$V$ decomposition of $S$ and $M$, the Weinstein–Aronszajn rational determinant factorization, the exact low-$V$ ($V = 4, 5$) Markov spectral anomalies, and the sharp two-sided rational gap inequality; (3) computing exact closed-form rational expressions for $K_V(1..4)$ and the single-bond total spectral weight $W_{\mathrm{1\text{-}bond}}(V)$ via direct walk enumeration; (4) proving strict vertex-form spectral flow, coupled Cauchy/arcsin Haar distributions, and the conditional reduction to Hypotheses (A1), (A2), and (M1) (replaced by (M1') in Revision 2); and (5) implementing and running the pure-rational certificate `verify_certificate.py` (`16/16` positive checks, `12/12` negative controls, catching and fixing an omitted factor of $v$ in $W_{\mathrm{1\text{-}bond}}(V)$ during verification). Revision 2 (2026-12-28): re-derived both review points, added Theorem 4(4) and (M1'), withdrew the single-bond explanation, and extended the certificate to `19/19` positive checks and `15/15` negative controls. Revision 3 (2026-12-28): corrected the Theorem 4(3) rate (the $1/B$ rounding term is not exponentially small) and extended the certificate to `20/20` positive checks and `16/16` negative controls.

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
