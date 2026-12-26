# PC-90836 Results Summary

**Problem:** PC-90836 (Issue #6889) — Sign-problem-free Bose metal for hard-core bosons on $\mathbb{Z}^2$ with nearest-neighbour hopping $-1$ and $D_4$-invariant finite-range pair interaction $V \in \mathcal{V}_R$.

**Status:** Substantial unconditional partial progress (**five self-contained unconditional theorems** + **Exact Conditional Reduction Theorem**), certified by a pure-rational standard-library Python certificate (`verify_certificate.py`). We do **not** claim an unconditional resolution of the full PC-90836 Task.

## Key Unconditional Theorems & Exact Bounds

| Theorem | Core Result | Exact Certified Constants / Bounds |
|---|---|---|
| **Theorem 1** | Exact particle-hole duality, non-saturated window, and ferromagnetic phase-separation cone | $f(V,\mu) = f(V, V_{\mathrm{tot}}-\mu) + \frac{1}{2}V_{\mathrm{tot}} - \mu$; exact non-saturated window $\mu \in (-4, 4 + V_{\mathrm{tot}})$ for $\tilde{V} \ge 0$ (recovering Milestone $|\mu-2K| < 4+2K$); exact exclusion of $\mathcal{C}_{\mathrm{FM}}(R) = \{V(\pm e_j) \le -2,\ V(r) \le 0\ (|r|>1)\}$ where $f(V,\mu) = \min(0, \frac{1}{2}V_{\mathrm{tot}}-\mu)$ |
| **Theorem 2** | Finite-volume Perron-Frobenius positivity, $k=0$ dominance, and universal two-copy sign-problem obstruction | Connectedness of hard-core hopping graph on any finite connected $\Lambda$; $\langle b_{x_1}^\dagger\cdots b_{y_k}\rangle > 0$; $n(0) > n(k \ne 0)$; in the stoquastic two-copy Bell basis, $V(x-y)(n_x^{(1)}n_y^{(1)} + n_x^{(2)}n_y^{(2)})$ has exact off-diagonal entries $-\frac{1}{2}V(x-y)$ and $+\frac{1}{2}V(x-y)$ where $H_{\mathrm{hop}}^{(1+2)} = 0$, gauge-invariant under all stoquastic phase choices |
| **Theorem 3** | Exact mid-bond reflection-positive cone, $O(3)$ obstruction, and unconditional half-filling ODLRO beyond nearest neighbours | $R=1$ RP iff $K \ge 0$; $R=\sqrt{2}$ RP iff $K_1 \ge 2|K_2| \ge 0$; exact 5-site star bounds $8a \le \frac{\sqrt{6}}{2}$, $8a+4d \le \frac{3}{2}$; exact 2-site dimer bound $e_0 \le -1 - \frac{(2+K_1)^2}{192}$; pure-rational certified ODLRO $m_0^2(0,0) \ge 0.008281$, $m_0^2(K_1, 0) \ge 0.001749$ ($K_1 \in [0, \frac{1}{10}]$), $m_0^2(K_1, K_2) \ge 0.000168$ ($0 \le K_1 \le \frac{3}{50}, |K_2| \le \frac{1}{2}K_1$, with $m_0^2(\frac{1}{20}, \pm\frac{1}{40}) \ge 0.001534$) |
| **Theorem 4** | Unconditional strong-coupling checkerboard / Neel LRO | Certified $I_{\mathrm{Neel}} \le 1.422283$; for all $K_1 \ge 5$ and $-\frac{1}{2}K_1 \le K_2 \le 0$, $m_{\mathrm{Neel}}^2(K_1, K_2) \ge 0.001126 > 0$ (spontaneous $\mathbb{Z}^2$ translation symmetry breaking) |
| **Theorem 5** | Compressibility-convexity equivalence, kinetic bounds, $f$-sum rule, and thin-torus LSM gaplessness | $0 \le \kappa(\omega) \le \frac{\sqrt{6}}{4}$; $[X_1, [H_{V,\mu}, X_1]] = \sum_x (b_x^\dagger b_{x+e_1} + b_{x+e_1}^\dagger b_x)$; $\Delta E_{L,M} = 2ML\sin^2(\frac{\pi}{L})\kappa_{L,M} \le \frac{\pi^2\sqrt{6} M}{2L}$ at dense momenta $-2\pi M\rho \pmod{2\pi}$ for $\rho \notin \mathbb{Q}$ |
| **Theorem 6** | Exact Conditional Reduction Theorem | Isolates exact criteria (O1)-(O3) and off-half-filling 2D infrared bound separating Theorems 1-5 from a full disproof; certifies 1D divergence ($> \frac{20}{21} > \frac{1}{4}$) vs 2D convergence |

## Machine Verification Summary
- Command: `python3 -O -I -B verify_certificate.py`
- Result: `ALL_CHECKS_PASSED` (`16/16` positive checks, `12/12` adversarial negative controls, `1.13s`, exit code `0`; `--tamper-test` exits with code `2`; zero `assert` statements; pure Python standard library).
