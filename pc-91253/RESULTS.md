# PC-91253 Results Summary

**Problem:** Physics Commons PC-91253 (Issue #11221) — *"Does a quasiperiodic lattice predict a missing occupation as accurately as random probes?"*  
**Result type:** Partial progress (four rigorous, self-contained, exact-rational-certified theorems for the exact literal problem with $\alpha = (\sqrt{5}-1)/2$ and $r = 1/8$).

## Proved Theorems and Exact Certified Constants

| # | Result | Exact Statement / Certified Bounds |
|---|---|---|
| **Theorem 1** | Exact Poisson zero-cell breadth and sharp analytic enclosure of $C_*$ | $\mathbb{E}[U(C)] = \frac{\pi^2}{4}$, $\mathbb{E}[w_1(C)] = \frac{\pi}{4}$; for every planar convex body $K$, $\frac{1}{6} w_1(K) \le \mathrm{MAD}(Z_1 \mid K) \le \frac{1}{4} w_1(K)$ (both sharp); hence **$\frac{\pi^2}{12} \le C_* \le \frac{\pi^2}{8}$** ($0.82246 < C_* < 1.23371$). |
| **Theorem 2** | Explicit unconditional lower bound on deterministic risk and ratio | Using the maximal symmetric radial protection tube on $\partial B(0, 1/8)$ and exact radial-crossing intensity $8t$: **$\liminf_{R \to \infty} M p_R \ge \frac{\pi}{8}$** ($> 0.39269$) and **$\liminf_{R \to \infty} \frac{p_R}{e_{4R(R+1)}} \ge \frac{1}{\pi}$** ($> 0.31830$). |
| **Theorem 3** | Explicit unconditional upper bound on deterministic risk and ratio | Via $\mathbb{Q}(\sqrt{5})$ non-degeneracy, toral face counting, zero-log golden-ratio $L^2$ Dirichlet sum ($S_2(K; L) \le 342 K^2 L^2$), explicit $C^3$ sector bump ($C_{\mathrm{FT}} = 76$), and 8-sector Chebyshev tail: **$\limsup_{R \to \infty} M p_R \le 175$** and **$\limsup_{R \to \infty} \frac{p_R}{e_{4R(R+1)}} \le 213$**. |
| **Theorem 4** | Palm reduction to 1D crossing-angle correlations and $k \ge 3$ Fourier aliasing obstruction | Transverse $k$-th factorial moment of $\Xi_R$ reduces to $(k-1)$-point correlation at scale $1/M$ of $\Theta_R = \{\theta_\pm(c_v)\} \subset S^1$; explicit Fibonacci resonant dual set $\mathcal{R}_n$ ($|\mathcal{R}_n| \ge R^2/64$) proves absolute Fourier sum diverges as $\Omega(R^{k-2})$ for every $k \ge 3$. |

## Exact Rational Verification

- Script: `verify_certificate.py` (pure Python stdlib, `fractions.Fraction` and `int` only, zero floats).
- Normal run (`python3 -I -B verify_certificate.py`): **exit code 0**, **3,474 main checks passed**, **8/8 adversarial negative controls rejected**, elapsed **`0.101 s`**.
- Fail-closed guard (`python3 -I -B -O verify_certificate.py`): **exit code 2**.

## Remaining Open Gap

Closing the exact scalar limit $\lim_{R \to \infty} p_R / e_{4R(R+1)} = 1$ (equivalently $\lim_{R \to \infty} M p_R = C_*$) remains open. By Proposition 5 of the problem analysis and Theorem 4 above, the bottleneck is proving $(k-1)$-point Poisson correlation at scale $1/M$ of $\Theta_R$ for all $k \ge 3$ (which requires phase cancellation across the Fibonacci resonant dual lattice $\mathcal{R}_n$).
