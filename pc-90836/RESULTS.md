# PC-90836 Results Summary

**Problem:** PC-90836 (Issue #6889) — Sign-problem-free Bose metal for hard-core bosons on $\mathbb{Z}^2$ with nearest-neighbour hopping $-1$ and $D_4$-invariant finite-range pair interaction $V \in \mathcal{V}_R$.

**Status (Revision 3, 2026-12-28):** Partial progress: five theorems and a conditional reduction, checked by an exact standard-library certificate (`verify_certificate.py`). The nearest-neighbour symmetry-breaking cases in Theorems 3(3) and 4 are special cases of known theorems (Kennedy-Lieb-Shastry 1988; Kubo-Kishi 1988; Ozeki-Nishimori-Tomita 1989; Nishimori-Ozeki 1989); what is added there is the diagonal coupling $K_2 \ne 0$ and explicit rational certificates. We do **not** claim a resolution of the full PC-90836 Task.

## Theorems and Exact Bounds

| Theorem | Core Result | Exact Certified Constants / Bounds |
|---|---|---|
| **Theorem 1** | Exact particle-hole duality, non-saturated window, and ferromagnetic phase-separation cone | $f(V,\mu) = f(V, V_{\mathrm{tot}}-\mu) + \frac{1}{2}V_{\mathrm{tot}} - \mu$; exact non-saturated window $\mu \in (-4, 4 + V_{\mathrm{tot}})$ for $\tilde{V} \ge 0$ (recovering Milestone $|\mu-2K| < 4+2K$); on $\mathcal{C}_{\mathrm{FM}}(R) = \{V(\pm e_j) \le -2,\ V(r) \le 0\ (|r|>1)\}$, $f(V,\mu) = \min(0, \frac{1}{2}V_{\mathrm{tot}}-\mu)$, so $\rho \in \{0,1\}$ at every point of a Bose metal phase inside $\mathcal{C}_{\mathrm{FM}}(R) \times \mathbb{R}$ (no irrational-density point there) and no Bose metal phase is contained in it; whether one can meet it is open (Revision 3) |
| **Theorem 2** | Finite-volume Perron-Frobenius positivity, $k=0$ dominance, and universal two-copy sign-problem obstruction | Connectedness of hard-core hopping graph on any finite connected $\Lambda$; $\langle b_{x_1}^\dagger\cdots b_{y_k}\rangle > 0$; $n(0) > n(k \ne 0)$; in the stoquastic two-copy Bell basis, $V(x-y)(n_x^{(1)}n_y^{(1)} + n_x^{(2)}n_y^{(2)})$ has exact off-diagonal entries $-\frac{1}{2}V(x-y)$ and $+\frac{1}{2}V(x-y)$ where $H_{\mathrm{hop}}^{(1+2)} = 0$, gauge-invariant under all stoquastic phase choices |
| **Theorem 3** | Exact mid-bond reflection-positive cone, $O(3)$ obstruction, and half-filling ODLRO (nearest-neighbour cases known; $K_2 \ne 0$ extension) | $R=1$ RP iff $K \ge 0$; $R=\sqrt{2}$ RP iff $K_1 \ge 2|K_2| \ge 0$; 5-site star bounds $8a \le \frac{\sqrt{6}}{2}$, $8a+4d \le \frac{3}{2}$ for $D_4$- and $U(1)$-invariant states (Revision 2: false without these hypotheses, e.g. row $XX$ chains give $8a = 4/\pi$); exact 2-site dimer bound $e_0 \le -1 - \frac{(2+K_1)^2}{192}$; pure-rational certified ODLRO $m_0^2(0,0) \ge 0.008281$ (contained in Kennedy-Lieb-Shastry 1988), $m_0^2(K_1, 0) \ge 0.001749$ ($K_1 \in [0, \frac{1}{10}]$; contained in Kubo-Kishi 1988 and Ozeki-Nishimori-Tomita 1989), $m_0^2(K_1, K_2) \ge 0.000167$ ($0 \le K_1 \le \frac{3}{50}, |K_2| \le \frac{1}{2}K_1$, with $m_0^2(\frac{1}{20}, \pm\frac{1}{40}) \ge 0.001534$) |
| **Theorem 4** | Strong-coupling checkerboard / Neel LRO ($K_2 = 0$ known from Nishimori-Ozeki 1989 and Ozeki-Nishimori-Tomita 1989; new for $K_2 < 0$) | Certified $I_{\mathrm{Neel}} \le 1.422283$; for all $K_1 \ge 5$ and $-\frac{1}{2}K_1 \le K_2 \le 0$, $m_{\mathrm{Neel}}^2(K_1, K_2) \ge 0.001126 > 0$ (spontaneous $\mathbb{Z}^2$ translation symmetry breaking) |
| **Theorem 5** | Legendre duality for Condition 1, kinetic bounds, $f$-sum rule, and thin-torus LSM gaplessness (revised) | Condition 1 iff $e_V$ has no affine segment with slope in $O_V$ (the Revision 1 claim that $e_V$ is $C^1$ is withdrawn: density plateaus are allowed); $|\kappa| \le 1$ always, $0 \le \kappa(\omega) \le \frac{\sqrt{6}}{4}$ for $D_4$-invariant ground states; $[X_1, [H_{V,\mu}, X_1]] = \sum_x (b_x^\dagger b_{x+e_1} + b_{x+e_1}^\dagger b_x)$; $\Delta E_{L,M} = 2ML\sin^2(\frac{\pi}{L})\kappa_{L,M} \le \frac{2\pi^2 M}{L}$ at momenta tending to $-2\pi M\rho \pmod{2\pi}$ for $\rho \notin \mathbb{Q}$ |
| **Theorem 6** | Conditional reduction | Isolates criteria (O1)-(O3) and an off-half-filling 2D infrared bound that would turn Theorems 1-5 into a disproof; certifies 1D divergence ($> \frac{20}{21} > \frac{1}{4}$) vs 2D convergence |

## Machine Verification Summary
- Command: `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`
- Result: `ALL_CHECKS_PASSED` (`20/20` positive checks, `18/18` negative controls, exit code 0; output byte-identical on rerun). Under `python3 -O` the script refuses to run and exits 2; `--tamper-test` exits 2. Standard library only, exact `int`/`Fraction` arithmetic, no floats, no timing output.

## Revision 2 (2026-12-28)
- Theorem 3(2): the star bounds $8a \le \frac{\sqrt{6}}{2}$, $8a + 4d \le \frac{3}{2}$ now assume $D_4$ and $U(1)$ invariance; for general translation-invariant states only $2(t_1+t_2) \le \frac{\sqrt{6}}{2}$ holds. Theorem 5(2) now assumes $D_4$ invariance. Theorem 5(3) now uses $\kappa \le 1$, giving $\Delta E_{L,M} \le 2\pi^2 M/L$; the old bound $\frac{\pi^2\sqrt{6}M}{2L}$ fails at $L = 12$, $M = 1$, $V = 0$ ($\Delta E = \sqrt{6} - \sqrt{2} \approx 1.035 > 1.007$).
- Theorem 5(1): the "only if" claim that $e_V$ is continuously differentiable is withdrawn.
- Earlier nearest-neighbour theorems are now cited, and the new part is stated: proof.md Section 1.1.
- Point-by-point record: `REVISIONS.md`.

## Revision 3 (2026-12-28)
- Theorem 1(4): the claim that no Bose metal phase can intersect $\mathcal{C}_{\mathrm{FM}}(R) \times \mathbb{R}$ is withdrawn. The corrected statement: at every point of a Bose metal phase inside $\mathcal{C}_{\mathrm{FM}}(R) \times \mathbb{R}$ the density is $0$ or $1$ (so no irrational-density point lies there), and no Bose metal phase is contained in $\mathcal{C}_{\mathrm{FM}}(R) \times \mathbb{R}$. Whether a Bose metal phase can meet the cone is open.
- New checks: `P20` (corrected statement) and `N18` (rejects the withdrawn claim using the maintainer's $R = 1$ example).
- Point-by-point record: `REVISIONS.md`.
