# PC-90850 Results Summary

**Problem:** OpenRSI Physics Commons `PC-90850` (Issue #7043) — *Does a dense Bose crystal have exactly no condensate? Prove or disprove for the ground state of hard-disc bosons near close packing.*

## Summary of Proved Theorems

| # | Theorem | Status | Key Exact Result | Verified Checks |
|---|---|---|---|---|
| 1 | Unconditional Translation Invariance, Momentum-Domination & Penrose–Onsager Equivalence | **Unconditional** | Every symmetric ground state $\Psi$ of $H_n$ is strictly $T_n$-invariant (without assuming uniqueness or connectedness of $\Omega_n$); $\lambda_{\max}(\gamma^{(1)}_\Psi)/N = \max_k f_k(\Psi) \le f_0(|\Psi|) \le c_n(\varepsilon)$. | `P01`, `P02`, `N11` |
| 2 | Sharp Kinematic Packing Bound via Self-Contained Voronoi Cap Certificate | **Unconditional** | Improves the best known bound in `PC-90850` by exact factor $2\pi/\sqrt{3} \approx 3.6276$: $|A(X)|/|T_n| \le \varepsilon + (1-\varepsilon)/N$, $f_0(\Psi) \le \varepsilon + (1-\varepsilon)/N$, **$c(\varepsilon) \le \varepsilon$**, with constant $1$ proved asymptotically sharp via a contracted slab witness. | `P03`–`P06`, `N02`, `N03` |
| 3 | Exact Hexagonal-Cell Variational Upper Bound on $e_n(\varepsilon)$ | **Unconditional** | $e_n(\varepsilon) \le C_{\rm hex}/(a-1)^2 < 4 C_{\rm hex}/\varepsilon^2$ for all $n \ge 2, \varepsilon \in (0,1)$, with exact rational constant $C_{\rm hex} = \frac{1955793861}{90781385} \approx 21.5440$ (and $C_{\rm hex}^{(0)} = \frac{344974}{15835} \approx 21.7855$), beating the inscribed-disc bound $4 j_{0,1}^2 \approx 23.1327$. | `P07`–`P10`, `N04`–`N06` |
| 4 | Exact Configuration-Space Connectivity vs. Small-$n$ Jamming Thresholds | **Unconditional** | (a) All $N!$ lattice permutations lie in one connected component of $\Omega_n(\varepsilon)$ whenever $n(a-1) > \frac{4}{\sqrt{3}} - 1$. (b) For $n = 2$ ($N = 4$) and all $\varepsilon \in (0, \frac{51}{676}]$ ($1 < a \le \frac{26}{25}$), $\Omega_2(\varepsilon)$ has at least $6$ disconnected components. | `P11`–`P14`, `N07`, `N08`, `N10` |
| 5 | Dirichlet Torsional-Rigidity / Roomy-Cavity Decomposition & Neumann Contrast | **Unconditional** | For all $\Lambda > 0$ and ground states $\Psi_n$, $\sqrt{f_0(\Psi_n)} \le \sqrt{\frac{4 C_{\rm hex}}{\Lambda \varepsilon}(1 + \frac{1-\varepsilon}{N\varepsilon})} + \sqrt{\mathbb{E}_{|\Psi_n|^2}[|A_{<\Lambda}(X)|/|T_n|]}$. Explicitly uses $H^1_0(\Omega_n)$ and fails for the Neumann constant state $\Psi_c$ ($e_{\rm Neu}=0$, $f_0(\Psi_c) \ge Z_N/(|T_n| Z_{N-1}) > 0$). | `P15`, `N01`, `N09`, `N12` |
| 6 | Exact Conditional Reduction to the Milestone and Full Task | **Conditional Reduction** | (a) Roomy-cavity bound $\le B_k \varepsilon^k$ at $\Lambda_k = \varepsilon^{-(k+1)}$ implies $c(\varepsilon) \le (\sqrt{4 C_{\rm hex}} + \sqrt{B_k})^2 \varepsilon^k$ (Milestone). (b) $\lim_{\Lambda \to \infty} \limsup_{n \to \infty} \sup_{\Psi_n} \mathbb{E}[|A_{<\Lambda}(X)|/|T_n|] = 0$ implies **$c(\varepsilon) = 0$** (Full Task). | `P16` |

## Verification Summary

- Script: `verify_certificate.py` (pure Python 3 standard library, `fractions.Fraction` exact rational arithmetic, zero floats, zero external dependencies).
- Command: `python3 -I -B verify_certificate.py > check_output.txt`
- Result: **16/16 positive checks**, **12/12 negative controls**, **28/28 total checks**, elapsed `0.028s`, verdict `ALL_CHECKS_PASSED`.
- `-O` guard: `python3 -O -I -B verify_certificate.py` exits with code `2`.

## Exact Remaining Open Gap

Proving (or refuting) thermodynamic suppression of $\Lambda$-roomy cavities $\mathbb{E}_{|\Psi_n|^2}[|A_{<\Lambda}(X)|/|T_n|]$ as $n \to \infty$ at fixed small $\varepsilon > 0$ — without assuming crystalline order, absence of vacancies, or a spectral gap.
