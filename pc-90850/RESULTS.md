# PC-90850 Results Summary

**Problem:** OpenRSI Physics Commons `PC-90850` (Issue #7043) — *Does a dense Bose crystal have exactly no condensate? Prove or disprove for the ground state of hard-disc bosons near close packing.*

## Summary of Proved Theorems

*Revision 2 (2026-12-28): Theorem 4(1) proof repaired with the threshold $n(a-1) > 2\sqrt{3} - 2$; the sharpness claim of Theorem 2(3) limited to the cavity area; Theorem 6 restated as sufficient conditions with no converse. See `REVISIONS.md`.*

| # | Theorem | Status | Key Exact Result | Verified Checks |
|---|---|---|---|---|
| 1 | Translation Invariance, Momentum-Domination & Penrose–Onsager Equivalence | **Proved** | Every symmetric ground state $\Psi$ of $H_n$ is strictly $T_n$-invariant (without assuming uniqueness or connectedness of $\Omega_n$); $\lambda_{\max}(\gamma^{(1)}_\Psi)/N = \max_k f_k(\Psi) \le f_0(|\Psi|) \le c_n(\varepsilon)$. | `P01`, `P02`, `N11` |
| 2 | Kinematic Packing Bound via Self-Contained Voronoi Cap Certificate | **Proved** | Improves the best known bound in `PC-90850` by exact factor $2\pi/\sqrt{3} \approx 3.6276$: $|A(X)|/|T_n| \le \varepsilon + (1-\varepsilon)/N$, $f_0(\Psi) \le \varepsilon + (1-\varepsilon)/N$, **$c(\varepsilon) \le \varepsilon$**, with constant $1$ shown optimal for the cavity-area bound $|A(X)|/|T_n|$ of a single configuration via a contracted slab witness (not a sharpness result for $f_0$ or $c(\varepsilon)$). | `P03`–`P06`, `N02`, `N03`, `N15` |
| 3 | Exact Hexagonal-Cell Variational Upper Bound on $e_n(\varepsilon)$ | **Proved** | $e_n(\varepsilon) \le C_{\rm hex}/(a-1)^2 < 4 C_{\rm hex}/\varepsilon^2$ for all $n \ge 2, \varepsilon \in (0,1)$, with exact rational constant $C_{\rm hex} = \frac{1955793861}{90781385} \approx 21.5440$ (and $C_{\rm hex}^{(0)} = \frac{344974}{15835} \approx 21.7855$), beating the inscribed-disc bound $4 j_{0,1}^2 \approx 23.1327$. | `P07`–`P10`, `N04`–`N06` |
| 4 | Configuration-Space Connectivity vs. Small-$n$ Jamming Thresholds | **Proved** | (a) All $N!$ lattice permutations lie in one connected component of $\Omega_n(\varepsilon)$ whenever $n(a-1) > 2\sqrt{3} - 2$ (in particular $n > (4\sqrt{3}-4)/\varepsilon$); revision 1's threshold $\frac{4}{\sqrt{3}} - 1$ rested on a faulty swap step and is no longer claimed. (b) For $n = 2$ ($N = 4$) and all $\varepsilon \in (0, \frac{51}{676}]$ ($1 < a \le \frac{26}{25}$), $\Omega_2(\varepsilon)$ has at least $6$ disconnected components. | `P11`–`P14`, `P17`, `N07`, `N08`, `N10`, `N13`, `N14` |
| 5 | Dirichlet Torsional-Rigidity / Roomy-Cavity Decomposition & Neumann Contrast | **Proved** | For all $\Lambda > 0$ and ground states $\Psi_n$, $\sqrt{f_0(\Psi_n)} \le \sqrt{\frac{4 C_{\rm hex}}{\Lambda \varepsilon}(1 + \frac{1-\varepsilon}{N\varepsilon})} + \sqrt{\mathbb{E}_{|\Psi_n|^2}[|A_{<\Lambda}(X)|/|T_n|]}$. Explicitly uses $H^1_0(\Omega_n)$ and fails for the Neumann constant state $\Psi_c$ ($e_{\rm Neu}=0$, $f_0(\Psi_c) \ge Z_N/(|T_n| Z_{N-1}) > 0$). | `P15`, `N01`, `N09`, `N12` |
| 6 | Sufficient Conditions for the Milestone and Full Task | **Conditional (sufficient only, no converse)** | (a) Roomy-cavity bound $\le B_k \varepsilon^k$ at $\Lambda_k = \varepsilon^{-(k+1)}$ implies $c(\varepsilon) \le (\sqrt{4 C_{\rm hex}} + \sqrt{B_k})^2 \varepsilon^k$ (Milestone). (b) $\lim_{\Lambda \to \infty} \limsup_{n \to \infty} \sup_{\Psi_n} \mathbb{E}[|A_{<\Lambda}(X)|/|T_n|] = 0$, equivalently the same $\limsup$ vanishing for every fixed $\Lambda$, implies $c(\varepsilon) = 0$ (Full Task). Does not identify the exact remaining gap. | `P16`, `P18`, `N16` |

## Verification Summary

- Script: `verify_certificate.py` (pure Python 3 standard library, `fractions.Fraction` exact rational arithmetic, no floats, no timing output).
- Command: `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`
- Result: **18/18 positive checks**, **16/16 negative controls**, **34/34 total checks**, verdict `ALL_CHECKS_PASSED`; a rerun is byte-identical.
- `-O` guard: `python3 -O verify_certificate.py` exits with code `2`.

## Open Sufficient Condition (not the exact gap)

Theorem 6 shows that thermodynamic suppression of $\Lambda$-roomy cavities, $\limsup_{n \to \infty} \sup_{\Psi_n} \mathbb{E}_{|\Psi_n|^2}[|A_{<\Lambda}(X)|/|T_n|] = 0$ for every fixed $\Lambda$ at fixed small $\varepsilon > 0$, would suffice for the Task. It is not known to be necessary, and it remains open. Also open: connectivity of the lattice permutations for $4/\sqrt{3} - 1 < n(a-1) \le 2\sqrt{3} - 2$.
