# Results Summary for PC-91218

## Classification
**Partial progress** (unconditional, 100% exact rational proofs of two new lower bounds, including the first rigorous breaking of the Designolle–Farkas dimension-free barrier $(1+\cos(\pi/9))/3$ for $d = 3$).

## Main Certified Bounds (Exact over $\mathbb{Q}$, Zero Floats)

| Result | Quantity | Exact Bound | Decimal | Status | Method |
| --- | --- | --- | --- | --- | --- |
| MUB Upper Bound (Thm 1) | $H_4^g(3)$ | $\le \frac{3+\sqrt{5}}{8}$ | $0.65450850$ | Certified (P01–P03) | Exact $\mathbb{Q}(\omega, \sqrt{5})$ 72-outcome parent POVM + dual tightness |
| Dimension-Free Level 3 (Thm 2) | $\chi_4^g(3)$ | $\ge \frac{161641}{250000}$ | $0.646564$ | Certified (P07–P11) | $N=53$ pure word-by-word SOS (zero $d=3$ identities); certifies DF Table I `0.64656` |
| **$d=3$ Barrier-Breaking Bound (Thm 3)** | **$H_4^g(3)$** | **$\ge \frac{81}{125}$** | **$0.648$** | **Certified (P12–P19)** | **$N=77$ $S_4/S_3$-equivariant SOS + explicit $d=3$ Cayley–Hamilton & $\det(G_{0123})=0$** |

### Exact Rational Ordering Certified (P04–P06)

$$
\underbrace{\frac{5+\sqrt{7}}{12}}_{\approx 0.637146\text{ (Designolle 2026)}}
\; < \;
\underbrace{\frac{161641}{250000}}_{0.646564\text{ (Thm 2, }N=53)}
\; < \;
\underbrace{\frac{1+\cos(\pi/9)}{3}}_{\approx 0.64656421\text{ (DF barrier)}}
\; < \;
\underbrace{\frac{81}{125}}_{0.648\text{ (Thm 3, }N=77)}
\; < \;
\underbrace{\frac{3+\sqrt{5}}{8}}_{\approx 0.65450850\text{ (4 qutrit MUBs)}}
$$

- **Gap closure:** $\frac{81}{125}$ closes $> 62\%$ of the analytic gap between Designolle's $\frac{5+\sqrt{7}}{12}$ and the MUB benchmark $\frac{3+\sqrt{5}}{8}$.
- **Dimension-free barrier strictly broken:** Proved purely over $\mathbb{Q}$ via $\mu_{4,3}(4 \cdot \frac{81}{125}) > 0$, where $\mu_{4,3}(z) = z^3 - 4z^2 + 4z - \frac{8}{9}$ is the exact average characteristic polynomial of the 81 MUB sum operators.

## Verifier Summary (`verify_certificate.py`)
- **Language & Dependencies:** 100% pure Python stdlib (`int`, `fractions.Fraction`, zero floats, zero third-party packages).
- **Positive certificates:** `20/20 PASSED` (`P01`–`P20`), including exact $LDL^T$ SPD checks on all $8$ $S_4/S_3$ irrep blocks for both $N=53$ and $N=77$, exact vanishing of all $157 + 257 = 414$ word equations ($N=53$) and all $733 + 1013 = 1746$ trace-word equations ($N=77$), exact verification of all $100$ raw $d=3$ Cayley–Hamilton and $\det(G_{0123})$ identities, and direct exact evaluation on 4 rational qutrit PVMs (81 tuples).
- **Adversarial negative controls:** `12/12 PASSED` (`N01`–`N12`), confirming rejection of corrupted PSD blocks, over-claimed bounds, corrupted multipliers, dropped $d=3$ identities, and $d=4$ evaluations of $d=3$ identities.
- **Fail-closed `-O` check:** `python3 -I -B -O verify_certificate.py` exits with status code `2`.

## Non-Certified Numerical Frontier (What Remains Open)
- Numerical $d=3$ SOS bounds reach $\eta \approx 0.653142$ at full degree 4 ($N=161$, 92.1% gap closure) and $\eta \approx 0.653779$ at partial degree 5 ($N=209$, 95.8% gap closure), approaching $\frac{3+\sqrt{5}}{8}$ smoothly without attaining it at low degree.
- Seesaw SDP and SIC-POVM searches found no counterexample (all seesaw runs converged to $\frac{3+\sqrt{5}}{8}$ within $10^{-8}$). Proving exact equality $H_4^g(3) = \frac{3+\sqrt{5}}{8}$ remains open.
