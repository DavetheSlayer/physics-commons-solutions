# RMPR4 Research Log — PC-91191

## Stage 1: Problem Ingestion & Numerical Reconnaissance
- Loaded `rmpr4-alpha` (`4.0.0-alpha.5`) and read `pc-91191_problem.md` plus the proposers' repository `DelicateNorman/stimulated-mode-loss` (commit `700f6b751236a3097f41d490933594b33658fafe`: `README.md`, `proof.md`, `fidelity.py`).
- Ran multi-start complex vs. real optimization in orthonormal Legendre bases on $[0, 1]$ at $N = 2, 3, 4$:
  - $N = 2$: $P_2^{\mathbb C} \approx P_2^{\mathbb R} \approx 0.9965709701$ ($T \approx 0.896961$, imaginary Hessian has only the 2 constant-phase zero modes and $\lambda_{\max}(H_{\mathrm{im}}) \approx -0.38406$).
  - $N = 3$: $P_3^{\mathbb C} \approx P_3^{\mathbb R} \approx 0.99766743$.
  - $N = 4$: $P_4^{\mathbb C} \approx P_4^{\mathbb R} \approx 0.998307$.
- Conclusion: Evidence strongly favors $P_N^{\mathbb C} = P_N^{\mathbb R}$; pivoted to rigorous proof construction at $N = 2$ and structural results for $N = 3$ and general $N$.

## Stage 2: Exact $N = 2$ Phase-Elimination Identity & Critical Self-Correction
- Derived the exact integration-by-parts elimination of $w'$ in $\Phi[u + i w] = \Phi_{\mathrm{real}}[u] + T^2\beta^2 + \mathcal B(T, \eta, w) + I_4(w)$ and the degree-5 Barta polynomial $\phi_0(v) = v(1-v)(1 - \frac{3}{2}v + \frac{6}{5}v^2 - \frac{2}{5}v^3)$ proving $I_4(w) \le \frac{1}{5}\beta^4$.
- **Critical catch during exact rational verification:** An earlier draft of the IBP bracket wrote $4 T(\eta/v - \eta')$ instead of the true $4 T(\eta - \eta')$ (from $2 u^2/v^2 = 2 T^2 + 4 T \eta/v + 2\eta^2/v^2$, factoring out $1/v$ gives $4 T \eta$, not $4 T \eta/v$). The exact rational verifier (`P03` and `N08`) immediately caught this discrepancy (`Full diff = -58147/6652800` vs `0`), preventing a subtle algebraic error from entering the proof!
- Re-evaluating the true crossing-point quadratic form $\mathcal Q_{\mathrm{true}}(\eta; v_0)$ via FEM showed $\max_{v_0} \lambda_{\max}(\mathcal Q_{\mathrm{true}}) \approx 1.0154 > 1$ (peaking near $v_0 = 0.10$), and checking $u(v) = \alpha v$ explicitly refuted global pointwise dominance $\Phi[u + i w] \le \Phi_{\mathrm{real}}[u/\alpha]$ (recorded as Theorem 4 and Control `N07`).

## Stage 3: Parameter-Free 1D Picone Certification & Small-$gamma$ Exclusion
- Pivoted to the clean, parameter-free 1D envelope $\frac{w(v)^2}{\beta^2 v} \le 1 - v$, yielding the fixed 1D quadratic form $Q_0(\eta)$ with exact top eigenvalue $\approx 1.2498$.
- Proved an elementary 2-line bound $Q_0(\eta) \le \frac{47}{30}\gamma^2$, then used LP-guided rational polynomial design + exact 1D Bernstein elevation to certify $Q_0(\eta) \le \frac{32}{25}\gamma^2$ ($C = 1.28$) with a degree-7 rational polynomial (`P11`).
- Derived the exact 5-term expansion of $\Phi_{\mathrm{real}}[T v + \eta]$ in $\eta$, certifying the all-$\beta$ small-deviation exclusion $\gamma^2 \le \frac{1}{25}\alpha^2 \implies J_2[Y] < P_2^{\mathbb R}$ (`P16`–`P17`).
- Proved one-sided Takagi phase rigidity at $N = 3$ (real target $h$) and $N = 2$ (real input $f$) and all-$N$ real-imaginary Hessian decoupling (`P18`–`P22`).

## Stage 4: Verification & Hygiene
- Built standalone `verify_certificate.py` (100% stdlib `int`/`Fraction`, zero floats, fail-closed under `-O`).
- Ran `python3 -I -B verify_certificate.py > check_output.txt`: `36/36` checks passed (`22/22` positive + `14/14` negative) in `79.8 ms`.
- Verified `python3 -I -B -O verify_certificate.py` exits with code `2`.
- Removed all scratch files and verified exact 6-file UTF-8 hygiene.

## 2026-12-28 — Revision 2
- Responded to the two points in Schuture's review of issue #11504; see [REVISIONS.md](REVISIONS.md).
- Re-derived the first bound of Section 4.1. The coefficient of $-\beta^2$ is $\frac{1}{2}P_2^{\mathbb R} - \frac{1}{5}$, not $\frac{4}{5} - \frac{1}{2}P_2^{\mathbb R}$. Narrowed Theorem 3 part 3 and enlarged the remaining corner in Theorem 4 accordingly. The large-phase threshold $\beta^2 \ge \frac{49}{100}$ and the special case $\gamma^2 \le \frac{1}{5}\alpha^2$, $\beta^2 \ge \frac{1}{5}$ remain valid.
- Restricted Theorem 5 part 3: real-imaginary decoupling holds at every real pair, but the constant-phase directions are shown to lie in the Hessian kernel at critical points, and the kernel is infinite-dimensional wherever $A_N = 0$. Added an explicit $N = 2$ example.
- Removed timing and the `time` and `math` imports from the verifier, replacing `math.comb` by an integer helper.
- Ran `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`: 43/43 checks passed (25/25 positive + 18/18 negative); a rerun gave identical output. `python3 -O verify_certificate.py` exits with code 2.
