# Research Log for PC-91210 (#10843)

## 1. Problem Audit and Landscape Mapping
- Read the problem statement (`pc-91210_problem.md`) and the proposers' full 28-page note (`DelicateNorman/light-charge-binding-edge`, commit `2a793f66a8febb2c11f693239a182cbb513c20d0`).
- Identified the exact ceiling of the proposers' full-symmetry ($S_2 \times S_2 \times \mathbb{Z}_2$) argument in Section 24: even with the exact $\mathrm{Ps}_2$ ground-state energy $E(1, 1) \approx -0.51600379$, the inequality $E_0 < -(b+2)^2/(16b)$ cannot pass $b = t + s \approx 2.855$ (they certified $14/5 = 2.80$).
- Analyzed the exact $s$-derivative of $H(t, s)$ in Jacobi coordinates $(x, y, z)$: $\partial_s H(t, s) = \frac{1}{2} p_z^2 = \frac{1}{2} p_4^2$, yielding $\partial_s(E - T) = \frac{1}{2}(\langle p_4^2 \rangle - (t+s)^{-2})$. Numerical probes at $t = 1$ gave $\langle p_4^2 \rangle / \mu^2 \approx 1.0205, 1.0112, 1.0050 > 1$ at $s = 1.0, 1.5, 2.5$, consistent with the conjecture being true, while proving $\langle p_4^2 \rangle \ge \mu^2$ universally remains open because excited states of $Z_\mu$ have lower kinetic energy $\mu^2 / n^2$.

## 2. Non-Binding Lower Bound (Theorem 1)
- Consulted Gridnev and Greiner (2005, `math-ph/0502029`), who proved $\mu_R \le 0.067 \mu_x \implies$ instability using Lieb-Simon monotonicity and cutting off $W_+$.
- Attempt 1 (Bargmann bound with $P_0 W P_0 = 0$ and $W^2$): proved the exact closed-form integral $I_B = \int_0^\infty u f(u)\, du = 2 \ln 2$ (where $f(u) = \langle \phi_0 | w(x, u)^2 | \phi_0 \rangle$), which gave $\mu_R \le 0.01432$ ($t \ge 139$). Clean, but looser than Gridnev-Greiner because bounding $(h_{12}+1/4)^{-1} \le 16/3$ and splitting $p_R^2$ lost a factor of ~4.
- Pivot (Attempt 2, successful): combined exact $P_0 W P_0 = 0$ oddness for $m_1 = m_2 = 1$ with linear $W = W_+ - W_-$ splitting, the elementary 2-line bound $\sqrt{u^2+r^2} - \max(u,r) \le r^2/(2u) \implies g(u) \le \frac{3}{4u^2}$, Hardy's inequality ($\alpha^2 \le 6 \langle \eta, p_R^2 \eta \rangle$), and 1-line kinetic-energy splitting $\frac{p_R^2}{2\mu_R} = \frac{p_R^2}{4\mu_R} + \frac{p_R^2}{4\mu_R}$ (eliminating Lieb-Simon completely). This closed-formed the sharp polynomial $432\mu_R^2 - 104\mu_R + 3 \ge 0$ ($\mu_R \le \frac{13 - \sqrt{88}}{108} \approx 0.03351082$), giving the exact rational hyperbola $2ts \ge 59(t+s)$ and unconditional non-binding for all $t \ge 59, s \ge t$.

## 3. Antidiagonal Binding Expansion (Theorem 2)
- Realized that charge-conjugation symmetry $C: (X, Y, Z) \mapsto (Y, X, -Z)$ alone (order 2, rather than order 8) suffices to make $\langle \psi, K(t, s)\psi \rangle = K_H + \frac{b}{2} K_L$ depend only on $b = t + s$, producing a strictly convex quadratic $b$-interval criterion.
- Dead end: unoptimized random/SVM Gaussian bases in $(X, Y, Z)$ failed to reach below threshold at $t = 1.4$; multi-threaded OpenBLAS also caused slowdowns on small $24 \times 24$ matrices.
- Pivot: implemented analytic-gradient `L-BFGS-B` optimization in Cholesky coordinates with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`. Optimization dropped to ~1.4s per witness. Two 24-seed $C$-symmetric witnesses ($D_1$ at $t = 1.30$ covering $[2, 3]$ and $D_2$ at $t = 1.75$ covering $[3, 18/5]$) shattered the $14/5$ bound and the $2.855$ full-symmetry barrier, certifying all $t + s \le 18/5 = 3.60$.

## 4. Infinite-Strip Binding (Theorem 3)
- Key geometric reduction: by the One-Cut Theorem at fixed $b = t + s$, certifying the 1D vertical ray $\{t = t_0,\, s \ge b_{\max} - t_0\}$ together with the antidiagonal triangle $\{t + s \le b_{\max}\}$ certifies the entire unbounded 2D strip $\{1 \le t \le t_0,\, s \ge t\}$.
- Key analytic breakthrough for the large-$s$ tail: naively, $E_3(6/5) \approx -0.25203$ only beats $T(6/5, s)$ for $s \ge s_{\mathrm{ion}} \approx 245.2$. By testing the explicit product state $\phi_3(u, v)\chi_\alpha(R)$ with $\alpha = \mu_{4,123} = (s + \frac{t_0}{2t_0+1})^{-1}$ and proving the elementary two-sided shell-theorem bound $x - \frac{2}{3}x^3 \le 1 - (1+x)e^{-2x} \le x$, we collapsed the infinite tail threshold from $s = 245.2$ down to $s = 32$ (using only $e_3 < -63/250$ and $M_2 < 92$).
- Generated seven 24-Gaussian rational witnesses ($V_1$ through $V_7$) along $t_0 = 6/5$ bridging $[12/5, 32]$ with generous overlaps.

## 5. Exact Pure-Python Verification and Hostile Cross-Check
- Rounded all 10 witnesses ($D_1, D_2, V_1\text{-}V_7, T_{120}$) to exact integers scaled by $10^{-6}$ and embedded them in standalone `verify_certificate.py`.
- Implemented $2^{-128}$ outward-rounded integer interval arithmetic using only Python stdlib (`int`, `Fraction`, `math.isqrt`, zero floats), certifying $\pi$ internally via Machin's formula.
- Verified: `python3 -I -B verify_certificate.py` passed 27 positive checks + 10 adversarial negative controls in 0.38s; `python3 -I -B -O verify_certificate.py` failed closed with exit code 2.
- Ran an independent 50-digit `mpmath` cross-check on `D2` ($b = 18/5$) and `T_120` ($t_0 = 6/5$), confirming exact agreement.

## 6. 2026-12-28 Revision 2
- Entries 1-5 above are retained as the historical record of the original submission. Their descriptions of the results as new or self-contained, and the wording that expanded the binding region, are superseded by this revision.
- Responding to the maintainer review: presented Theorem 1 as the known Gridnev-Greiner (2005) criterion for general finite masses, specialized to mu_x = 1/2. Described the contribution as a variant proof that avoids Lieb-Simon and stopped counting the non-binding region as a new result.
- Added next to Theorem 2 the earlier numerical reports of Bressanini, Mella and Morosi (1997) and Armour, Richard and Varga (arXiv:physics/0411204, Eq. (95)): binding up to about M/m = 2.2, corresponding by one-cut to t+s up to about 4.4. Described Theorem 2 as an exact certificate for t+s <= 18/5.
- Softened overclaiming language and proposed a correspondingly narrower title.
- Added 8 positive checks and 4 negative controls; removed the time module and timing output, and replaced math.isqrt with an exact integer implementation. Result: 35 positive checks + 14 adversarial negative controls passed; -O exits 2.

## 7. 2026-12-29 Revision 3
- Entries 1-6 above are retained as history. Their description of Theorem 3 as a new binding region, and the step "T(t,s) equals the bottom of the essential spectrum" in the proof of Theorem 4(1), are superseded by this revision.
- Point 1: opened the abstract of T. K. Rebane, Phys. At. Nucl. 72, 55 (2009), doi:10.1134/S1063778809010074 (OSTI record 21406049; Crossref metadata gives pages 55-58). Springer returned HTTP 503 for the article page and the PDF, so the full text was not obtained and Rebane's argument was not checked. Mapped the abstract's statement to our notation (ion (1+,3+,2-) with masses (1,1/t,1); added 4- with mass 1/s <= 1). The ion is bound for t <= 6/5 by the certified trimer bound and monotonicity of E3 in t. Theorem 3 is now presented in proof.md (Remark 4.0), RESULTS.md, the issue claim and the proposed title as an exact certificate for part of Rebane's published statement, not a new binding region. Section 6 now says what remains open with and without Rebane's statement.
- Point 2: the maintainer is right that T(t,s) is not the bottom of the essential spectrum when an ion threshold lies below it (t = 6/5, s >= 1244/5). Added Lemma 5.0: by HVZ the bottom of the essential spectrum is min{T, E_123, E_124, E_134, E_234} (with T' - T = (2+t+s)(t-1)(s-1)/(4(t+s)(1+t)(1+s)) >= 0 and every 2+1+1 threshold > T). An unbound ion has E_I = Sigma_I > T. For a bound ion, a Coulomb-tail product state (eigenfunction with finite second moment by O'Connor 1973, times an exponential in the ion-particle coordinate) gives E < E_I. So E < T places E below every ion-plus-particle threshold, and E is an isolated eigenvalue. The proof of Theorem 4(1) now uses Lemma 5.0.
- Verifier: added 7 positive checks and 6 negative controls (now 42 positive checks + 20 adversarial negative controls). Exit 0; rerun byte-identical; -O exits 2.

