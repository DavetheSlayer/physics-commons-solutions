# PC-90847 Results Summary

**Problem:** [PC-90847](https://github.com/OpenRSI-Foundation/physics-commons/issues/5270) — *The golden ratio in a magnet: prove Zamolodchikov's $E_8$ mass ratios for the planar Ising model in a magnetic field*.
**Status:** Rigorous **Partial progress** building on accepted submission [#7463](https://github.com/OpenRSI-Foundation/physics-commons/issues/7463) ($1.6105 \le m_2/m_1 \le 1.6233$) toward Milestones 2, 3 (the Task), and 4.

## Main Theorems Proved (`proof.md`)

1. **Theorem 1 (Exact Scaling, Bessel $K_0$, Complete Monotonicity, and Stieltjes–Hankel Obstruction for $\rho_h$):**
   Proves $H_h(x, t) = h^{2/15} H_1(h^{8/15} x, h^{8/15} t)$, $K_h(s) = h^{-2/5} K_1(h^{8/15} s)$, $\rho_h(A) = h^{-2/5}\rho_1(h^{-8/15} A)$, $H_h(x, t) = \frac{1}{\pi}\int_{(0,\infty)} m K_0(mr)\,\rho_h(dm)$, complete monotonicity of $K_h$, exact Cauchy–Binet shifted Hankel asymptotics for $n$-atom sub-threshold spectra, a $2\times 2$ Hankel Milestone-1 witness, and the quantitative threshold-separation obstruction $2 - m_3/m_1 = 4\sin^2(\pi/60) \in (0.010956, 0.010957)$ (factor $(2 - r_2)/(2 - r_3) \in (34.86, 34.87)$ narrower than $m_2$, requiring $s_0 > 91.26\,m_1^{-1}$ where $e^{-m_3 s_0} < 10^{-78}$).
2. **Theorem 2 (Exact $E_8$ Cartan–Coxeter–Perron–Frobenius Classification & Integer Polynomial Realization):**
   Proves full degree-8 irreducibility over $\mathbb{Q}$ of $P_{30}(\lambda) = \lambda^8 - 7\lambda^6 + 14\lambda^4 - 8\lambda^2 + 1$, realizes all eight $E_8$ mass ratios as explicit integer polynomials $Q_a(\lambda) \in \mathbb{Z}[\lambda]/(P_{30})$ (including $Q_2(\lambda) = \lambda^6 - 6\lambda^4 + 9\lambda^2 - 2$ satisfying $Q_2^2 - Q_2 - 1 \equiv 0$), proves strictly three masses lie below $2m_1$, and certifies rational enclosures of width $< 10^{-10}$ for all eight masses $r_1, \dots, r_8$.
3. **Theorem 3 (Exact Spin-7 Mutual-Fusion Factorization, Universal $2\cos(\pi/12)$ Obstruction, and Complementarity with #7463):**
   Proves $A_1 + A_1 \to A_1$ forces $s \equiv \pm 1 \pmod{6}$, proves the exact integer factorization $F_7(y) = -7(y - 1)^2(y^2 - 3y + 1)(y^2 - 4y + 1)$ for $y = (m_2/m_1)^2$, proves the universal obstruction $(y^2 - 4y + 1) \mid F_s(y)$ for all $s \equiv \pm 1 \pmod{6}$ (all eight $E_8$ exponents), and proves that inside #7463's certified enclosure $[1.6105, 1.6233]$, $y = \varphi^2$ ($m_2/m_1 = (1+\sqrt{5})/2$) is the **unique** root of $F_7(y) = 0$.
4. **Theorem 4 (Exact $c = 1/2$ Virasoro Minimal-Model Counting Theorem):**
   Proves injectivity of $L_{-1}$ on $(\mathcal{V}_0)_{n-1}$ ($n \ge 2$) and $(\mathcal{V}_{1/16})_{m-1}$ ($m \ge 1$) and proves by exact integer character arithmetic that on $1 \le s \le 30$, the first-order kernel lower bound $\Delta(s) = \dim\Lambda_{s+1} - \dim\widetilde{\Lambda}_s$ is strictly positive ($+1$) **if and only if** $s \in \{1, 7, 11, 13, 17, 19\}$, saturating at $\Delta(23) = 0$ and $\Delta(29) = -3$.
5. **Theorem 5 (Exact Minimal $E_8$ $S$-Matrix Bootstrap Closure, Residue Positivity, and Elimination of $2\cos(\pi/12)$):**
   Proves the 3-line shift identity $f_\alpha(\theta + i\pi\beta)f_\alpha(\theta - i\pi\beta) = f_{\alpha+\beta}(\theta)f_{\alpha-\beta}(\theta)$, verifies exact modulo-30 multiset bootstrap closure for $S_{11}, S_{12}, S_{13}, S_{22}, S_{33}$, certifies positive $s$-channel residues $R_1 \in (120.799, 120.800)$, $R_2 \in (205.139, 205.140)$, $R_3 \in (1.0818, 1.0819)$ of $S_{11}$, verifies $S_{12}$ generates $m_4 = 2\varphi\cos(7\pi/30)m_1$ in $\mathbb{Z}[\lambda]/(P_{30})$, and proves algebraically that both the spurious $2\cos(\pi/12)$ candidate $(10)(5)$ and the $m_3$-deleted truncation $(10)(12)$ fail $A_1 + A_1 \to A_1$ self-bootstrap.
6. **Theorem 6 (Exact Conditional Reduction Theorem for Milestones 2, 3, and 4):**
   Isolates the minimal remaining analytical bridge: (A) #7463 + **one** self-adjoint conserved spin-7 charge $Q_7$ on $\mathcal{H}_h$ with mutual fusion $g_{112}, g_{221} \neq 0$ implies Milestone 2 ($m_2/m_1 = (1+\sqrt{5})/2$) unconditionally; (B) elastic factorized scattering with $S_{11} = f_{2/3}f_{2/5}f_{1/15}$ and $F_1, F_2, F_3 \neq 0$ implies Milestone 3 (the full Task); (C) full bootstrap closure + $F_4, \dots, F_8 \neq 0$ implies Milestone 4.

## Verification (`verify_certificate.py` / `check_output.txt`)

- **Command:** `python3 -I -B verify_certificate.py`
- **Dependencies:** Pure Python 3 standard library only (`fractions.Fraction`, `math.gcd`, `math.isqrt`); zero floats in any pass/fail check.
- **Result:** `16/16` positive exact rational certificates passed, `12/12` adversarial negative controls passed, exit code `0`, final line `ALL_CHECKS_PASSED`.
- **Runtime:** `26.137 ms`.
- **Assertion guard:** `python3 -I -B -O verify_certificate.py` exits with code `2`.
