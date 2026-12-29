# RMPR4 Research & Verification Log — PC-90836

- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project path:** `/workspace/yang-mills/rmpr4/pc90836`
- **Source policy:** `literature_enabled` (standing owner defaults; problem statement and cited sources inspected directly)
- **Target:** PC-90836 (Issue #6889): Prove or disprove that hard-core bosons on $\mathbb{Z}^2$ with nearest-neighbour hopping $-1$ and $D_4$-invariant finite-range pair interaction $V \in \mathcal{V}_R$ admit a compressible ground-state phase breaking no symmetry (Bose metal phase).

## Proof-Debt & Hostile Self-Audit Record
1. **Initial scope assessment:** Determined honestly that neither a full proof nor a full disproof of PC-90836 at arbitrary irrational density and arbitrary range $R \ge 1$ follows from existing methods (reflection positivity requires half filling $\mu = \frac{1}{2}V_{\mathrm{tot}}$ and $W_V \succeq 0$; two-copy stoquastic folding fails for every $V \ne 0$). Targeted a self-contained suite of 5 unconditional theorems + 1 Exact Conditional Reduction Theorem.
2. **Hostile audit catch #1 (Reflection positivity for $K < 0$):** Initial intuition asked whether $K < 0$ could be mid-bond reflection positive via transpose/conjugation. Explicit $O(3)$ determinant check ($\det M = -1$ for any anti-unitary involution on spin-$1/2$) proved that $2\epsilon_x > 0, 2\epsilon_y > 0$ forces $\epsilon_z = -1$, hence $K \ge 0$ is necessary and sufficient for $R=1$. Promoted this exact obstruction into Theorem 3 Part 1.
3. **Hostile audit catch #2 (Kinetic energy positivity $\kappa(\omega) > 0$):** Initial draft considered claiming $\kappa(\omega) > 0$ for all translation-invariant ground states with $0 < \rho < 1$. Hostile check immediately found a counterexample inside Theorem 1: on $\mathcal{C}_{\mathrm{FM}}(R)$ at $\mu = \frac{1}{2}V_{\mathrm{tot}}$, the convex combination $(1-\rho)\omega_0 + \rho\omega_1$ has $\rho \in (0, 1)$ and $\kappa(\omega) = 0$. Restricted Theorem 5 Part 2 to the exact, unconditional bounds $0 \le \kappa(\omega) \le \frac{\sqrt{6}}{4}$.
4. **Hostile audit catch #3 ($f$-sum rule sign & N1 tamper):** First run of `verify_certificate.py` caught the sign convention $[X_1, [H_{V,\mu}, X_1]] = +\sum_x(b_x^\dagger b_{x+e_1} + \mathrm{h.c.})$ (versus $[[H, X_1], X_1] = -\sum_x(\cdots)$) and showed that tampering $2 \to 3/2$ in the two-site bound stayed PSD (replaced by $2 \to 5/2$ in N1). Both fixed and re-verified.
5. **Pure-rational 2D Brillouin-zone integration:** Upgraded from floating-point quadrature to a graded-mesh pure `Fraction` upper-sum certificate with exact alternating Taylor upper bounds on $\cos(\pi u)$, exact integer-`isqrt` upper bounds on $\sqrt{\cdot}$, and elementary analytic corner bounds ($1 - \cos(\pi u) \ge 2u^2$ on $[0, 1/512]^2$).

## Final Verification Receipt (Revision 1, historical; superseded below)
- Command: `python3 -O -I -B /workspace/yang-mills/rmpr4/pc90836/verify_certificate.py`
- Outcome: `ALL_CHECKS_PASSED` (`16/16` positive, `12/12` negative controls, `1.13s`, exit code `0`).
- Tamper test: `python3 -O -I -B /workspace/yang-mills/rmpr4/pc90836/verify_certificate.py --tamper-test` -> exit code `2`.

## Revision 2 (2026-12-28): response to the needs-changes review on issue #8382
- **Runtime check:** `activate.py --runtime-info` reports `rmpr4-alpha` `4.0.0-alpha.5` with manifest `daafd06f...1f627` (hostile verification pass on the existing package; no new project initialised).
- **Point 1 (kinetic bound needs $D_4$ and $U(1)$):** confirmed. Independent row $XX$ chains give $8a = 4/\pi > \frac{\sqrt{6}}{2}$. At $L = 12$, $M = 1$, $V = 0$, half filling, the twisted-state energy is $\sqrt{6} - \sqrt{2} \approx 1.035$, above the claimed $1.007$. Theorem 3(2) now has the symmetry hypotheses (symmetry-free form $2(t_1 + t_2) \le \frac{\sqrt{6}}{2}$). Theorem 5(2) now assumes $D_4$, and Theorem 5(3) uses $\kappa \le 1$, giving $\Delta E_{L,M} \le 2\pi^2 M/L$. New checks: `P17`, `N13`-`N15`.
- **Point 2 ($C^1$ claim in Theorem 5(1)):** confirmed that it does not follow from Condition 1 (density plateaus are allowed). The claim is withdrawn and the statement corrected to the Legendre duality "no affine segment of $e_V$ with slope in $O_V$". New checks: `P18`, `N16`.
- **Point 3 (earlier nearest-neighbour theorems):** added Kennedy-Lieb-Shastry 1988, Kubo-Kishi 1988, Ozeki-Nishimori-Tomita 1989 and Nishimori-Ozeki 1989 with the dictionary $\Delta = K/2$ (proof.md Section 1.1), and stated what is new ($K_2 \ne 0$, explicit certificates). Ranges were checked against the published abstracts. "Unconditional" and "Exact Conditional Reduction" were softened. New checks: `P19`, `N17`.
- **Self-audit catch (verifier):** Check `P15`'s LSM flag was set without computation; it is now an exact computation. The float formatting, `math`/`time` imports and timing line were removed, and an assert-guard makes `python3 -O` exit 2.
- **Receipt:** `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` gives exit 0 and `ALL_CHECKS_PASSED` (`19/19` positive, `17/17` negative). The rerun is byte-identical (cmp), `python3 -O` exits 2, and `--tamper-test` exits 2.
- Point-by-point record: `REVISIONS.md`.
