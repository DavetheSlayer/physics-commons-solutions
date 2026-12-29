# PC-90901 Revisions

## Revision 2 (2026-12-28): response to the maintainer review on OpenRSI-Foundation/physics-commons#8553

Review by @Schuture (2026-12-26 12:14 UTC), three points. Base: Revision 1 as published.

### Point 1: Theorem 4 bound $\Sigma_n \le 20/n^2$ -- **fixed (claim withdrawn and replaced by proved statements)**

*Maintainer:* the tail term $q D_{\mathrm{KL}}(b\|p)$ equals $\frac{3}{2}\ln n/n^3 + O(n^{-3})$ with positive sign, the rest behaves like $20/n^2 - 115.2/n^3$, so $n^2\Sigma_n > 20$ once $\ln n \approx 78$; state $(20 + o(1))/n^2$ or prove a bound with a larger constant, and credit arXiv:2411.00944 (Eqs. (3), (14)-(16)), which obtains the smaller constant $2\pi^2$ with max-cooling.

*Check.* For this bath $\hat{b}$ is uniform on all $2^n$ states, so the tail is $P_n D_{\mathrm{KL}}(\Omega/d \| P)$, a sum over shells. We confirmed: $0 \le$ tail $\le 3\ln n/(2n^3)$ (proved), and $n^3\cdot$tail $- \frac{3}{2}\ln n \in [-1.7, -1]$ at $n = 16, 64, 256$ (exact brackets, P19). A 60-digit evaluation (exploratory, mpmath, not part of the verifier) gives $n(n^2 A_n - 20) = -110.37, -114.16, -115.17, -115.18$ at $n = 64, 256, 4096, 8192$, where $A_n$ is the non-tail part, and $n^3\cdot$tail $- \frac{3}{2}\ln n \to -1.624$. So $n^2\Sigma_{\mathrm{MC}} \approx 20 + (1.5\ln n - 116.8)/n$, which exceeds 20 for $\ln n \gtrsim 78$, in agreement with the maintainer. The Revision 1 proof also used a ratio expansion $P_{i-1}/P_i = 1 + O(1/n)$ uniformly in $i$, which fails at the edges (N15: $P_1/P_2 = 35721/61504$ and $P_{63}/P_{64} > 50$ at $n = 64$).

*Change (proof.md Section 5).*
- Heading and statement: "$\Sigma_n \le 20/n^2$" withdrawn (Part 5 records it).
- New Part 3 (proved): $20/n^2 - O(\ln n/n^3) \le \Sigma_{\mathrm{MC}}(n) \le 20/n^2 + (528 + 121.5\ln n)/n^3$, hence $\Sigma_{\mathrm{MC}}(n) = (20 + o(1))/n^2$. Tool: $(x-y)^2/(2\max(x,y)) \le x\ln(x/y) - x + y \le (x-y)^2/(2\min(x,y))$ applied shell by shell, with explicit per-term bounds.
- New Part 4 (proved): $\Sigma_{\mathrm{MC}}(n) \le 22/n^2$ for every $n \ge 4$; analytic for $n \ge 700$, exact rational certificate of the Part 3 upper bound for $4 \le n \le 699$ (maximum $n^2 U(n) = 21.8396\ldots$ at $n = 67$).
- Credit paragraph next to the theorem: Lipka-Bartosik and Perarnau-Llobet, arXiv:2411.00944. Opened and checked: Eq. (3) ($\Sigma = 2\pi^2/n^2$ for $n \gg 1$), Eq. (14) (Hamiltonian on the dyadic ladder $\Omega_0 = 1$, $\Omega_i = 2^{i-1}$), Eq. (15) (energies), Eq. (16) and Appendix B Eqs. (B43)-(B46) (leading term $2\pi^2/n^2$), with the max-cooling unitary and $q = \frac{1}{2}n^{-\alpha}$. Their constant $2\pi^2 \approx 19.74$ is smaller than our 20. What we add: rational weights (exact checks) and the all-$n$ bound.

*Verifier.* P19 (tail bound, $L(n) \le \Sigma_{\mathrm{MC}} \le U(n)$, tail asymptotics), P20 (all-$n$ bound: exact range, per-term inequalities, analytic constants), P21 (lower bound approaching 20), N15. P12 is relabelled as a finite-range check ($n = 4, 8, 12, 16, 32, 64$ only).

### Point 2: Theorem 6.1 "if and only if" and Theorem 3 are max-cooling only -- **weakened (reduction claim withdrawn)**

*Maintainer:* PC-90901 allows any unitary with $q_n \le \frac{1}{2}n^{-3}$, so failure of Conditions I/II does not exclude a solution; either prove that max-cooling loses nothing at order $n^{-2}$, or present it as a max-cooling criterion and remove the reduction/isolation statements, including the "What remains open" paragraph of log.md.

*Check.* We could not prove that max-cooling loses nothing. Theorem 1(2) only shows optimality among unitaries with $q = q_{\min}$. A brute-force search over all $8!$ permutations for small baths found a counterexample to optimality under the PC-90901 constraint: for $n = 2$ and $p = (300, 30, 10, 1)/341$, the permutation $U'$ (initial index $s\cdot 4 + m \mapsto (0, 2, 3, 6, 1, 4, 5, 7)$) has $q' = 21/341 \le 1/16$ and $\Sigma(U') \in [0.512339, 0.512340] < \Sigma_{\mathrm{MC}} \in [0.590809, 0.590810]$ (N13). This does not say anything about order $n^{-2}$ for large local baths, but it shows that the restriction to max-cooling is a real restriction.

*Change.* Theorem 6 renamed "Proposition 6: Max-Cooling Dyadic-Shell Criterion" with a scope paragraph; the iff is stated for max-cooling only. Removed: "Exact Conditional Reduction Theorem", "isolating the remaining open problem", "reduction" claims in the status paragraph, RESULTS.md, the issue text, and log.md Section 3 (rewritten; Revision 1 text: "What remains open: Whether there exists a translation-invariant $(D, k, r, J)$-local Hamiltonian ... whose Gibbs state simultaneously satisfies $\mathcal{C}_n = \Omega(n^2)$ and smooth macroscopic dyadic-shell delocalization (Conditions I and II of Theorem 6), or whether locality + translation invariance unconditionally rules out such a density of states."). Theorem 3 is retitled as a max-cooling bound with a scope note. Proposition 6(2), which follows from Theorem 2 and holds for every unitary, is kept; its examples (2D/3D Ising criticality) are now marked as expected, not proved.

### Point 3: Corollaries 3a and 3b assume shell hypotheses -- **fixed (3a proved from energy concentration; 3b narrowed to an explicit two-window hypothesis)**

*Maintainer:* prove that energy concentration implies the shell hypotheses (state counting, pigeonhole boundary shell), stating the temperature range of the concentration bound, or label the corollaries conditional and narrow "all bimodal first-order baths".

*Change (proof.md Section 4).*
- **Lemma 3d (state counting, proved).** For a window $\{|E_m - E_c| \le \Delta\}$ and $\eta \in (0, 1]$, there is a band of shells of width $\le 1 + (2\beta\Delta + \ln(2/\eta))/\ln 2$ outside which the window carries mass $\le \eta$. Proof: the $r_2$ states with $E \le E_c + \Delta$ satisfy $r_2 \le Z e^{\beta(E_c + \Delta)}$; window states of rank $< R = \lfloor \eta Z e^{\beta(E_c - \Delta)} \rfloor$ carry mass $\le \eta$.
- **Corollary 3a(ii) (proved).** If $\tau(|H - \bar E| > \Delta) \le \varepsilon$, then with $W_0 = 1 + (2\beta\Delta + \ln(2/\varepsilon))/\ln 2$ and $n \ge W_0 + 2K + 1$: $\Sigma_{\mathrm{MC}} \ge \frac{1}{W_0+K}(\sqrt{\frac{1-2\varepsilon}{W_0+K+1}} - \sqrt{2\varepsilon/K})_+^2 - P_n^2$. The boundary shell is chosen by pigeonhole among $K$ shells next to the band.
- **Corollary 3a(iii), temperature range.** Only Chebyshev is used: any $\beta$ at which $V(\beta) \le vn$ gives $\Sigma_{\mathrm{MC}} \ge 0.018/W_0^2 - P_n^2 = \Omega(1/(\beta^2 v n))$. For translation-invariant local baths this is the summable-correlation regime of Theorem 2(2), where Theorem 2(2) already gives $\Omega(1/n)$ for every unitary, so 3a(iii) is not a new local-bath obstruction. Kuwahara-Saito (Gaussian concentration above a threshold temperature, abstract checked) is mentioned only as an alternative.
- **Corollary 3b (narrowed).** Assumes two disjoint windows of half-width $\Delta$ with masses $\mu_1, \mu_2$ and outside mass $\varepsilon < \min \mu_j$; proves an explicit lower bound and $\Omega(1/n)$ when $\Delta = O(\sqrt n)$, $\varepsilon \le \mu_*/100$. "All bimodal first-order baths" is replaced: we do not prove the two-window hypothesis for any local Hamiltonian at a first-order transition, and the result is for max-cooling only. "Each peak independently contributes $\Omega(1/n)$" is no longer claimed.

*Verifier.* P22 (Lemma 3d on product baths $n = 16, 24$ and 1D Ising $n = 12$), P23 (Corollary 3a(ii) end to end on the product bath $n = 400$, $x = 1/3$, window $100 \pm 35$), N14 (Corollary 3a with the boundary hypothesis dropped is false on the Theorem 4 bath at $n = 64$).

### Other changes
- Verifier: removed `import math` and `import time` (integer `_isqrt` and `_comb` added), removed the timing output; 23/23 positive, 15/15 negative, exit 0; `python3 -O` exits 2; check_output.txt regenerated with `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` and reproduced byte for byte.
- Wording: "six unconditional theorems" became "five theorems and a max-cooling criterion"; Theorem 2(3) "Unconditional ... from first principles" became "via the exact transfer matrix".
- Not re-audited (not raised by the maintainer): Theorems 1, 2 and 5 beyond wording.


## Revision 3 (2026-12-29): response to the maintainer's latest review on OpenRSI-Foundation/physics-commons#8553

Review by @Schuture (2026-12-29 01:01 CST), one point. Base: Revision 2 as published (commit e81270c). The changes of Revision 2 are retained.

### Point 1: Credit for the all-unitary heat-capacity bound -- **fixed (attribution)**

*Maintainer:* credit the all-unitary bound where it is stated (Theorem 2 and Proposition 6(2) in proof.md, RESULTS.md and the issue claim): Theorem 2(1) follows from Reeb and Wolf (arXiv:1306.4352) together with the second law, and Lipka-Bartosik and Perarnau-Llobet (arXiv:2411.00944, Section IV, Eq. (17) and the text after it) already conclude that only environments close to a critical point can beat $O(1/n)$. Present Theorem 2(1) and that conclusion as known, and Theorem 2(2)-(3) and Proposition 6(2) as consequences.

*Check.* We agree with the attribution.
- Reeb and Wolf, arXiv:1306.4352v3, Section 4.2: Eq. (39) splits the relative entropy into the distance to the thermal state of equal energy plus the distance between the two thermal states. Eq. (45) gives $D \ge (\Delta Q)^2/(2\max_{\gamma}\operatorname{Var}_{\gamma}(H))$, and Eq. (46) gives $D \ge (\beta\Delta Q)^2/(2\max_{\gamma}\beta^2\operatorname{Var}_{\gamma}(H))$, for heat of either sign. Their Theorem 3, Eq. (22), gives $\Sigma \ge D$, and Eq. (23) is the second law, $\beta\Delta Q \ge \Delta S$ (their $\Delta S$ is the decrease of the system entropy). Together with $\Delta S \ge \ln 2 - h_2(q)$, this is exactly Theorem 2(1).
- The review names Reeb-Wolf Eq. (49). In v3, Eq. (49) is $D \ge (\beta\Delta Q)^2/(2N(d))$, stated only **if** $\beta\Delta Q \le 0$; the text after Theorem 7 says separately that similar bounds are possible for $\beta\Delta Q > 0$. Erasure in PC-90901 has positive heat, so we cite the earlier and general Eqs. (45)-(46), from the same derivation. This changes only the equation number, not the credit.
- Lipka-Bartosik and Perarnau-Llobet, arXiv:2411.00944v1, Section IV, Eq. (17), state the heat-capacity bound for any thermodynamic process, citing Reeb and Wolf. The text after it concludes that faster convergence than $O(1/n)$ requires environments close to a critical point, and notes that a phase transition is not sufficient. Their Eq. (17) uses the denominator $2\max_{\gamma}\gamma^2 V(\gamma)$; our Theorem 2(1) uses $2\beta^2\sup_{\gamma}V(\gamma)$, as in Reeb-Wolf Eq. (46). This difference of normalisation is noted in proof.md.

*Change.* Explicit credit is now written beside Theorem 2, in Theorem 2(1), beside Proposition 6(2), in RESULTS.md and in the issue claim, as well as in the opening status of proof.md. Theorem 2(1) and the criticality conclusion are labelled as known. Theorem 2(2), Theorem 2(3) and Proposition 6(2) are labelled as consequences. The package states what it adds: explicit constants for the local baths of PC-90901, the transfer-matrix variance bound for the 1D periodic Ising ring, and the explicit constant in the necessary $\Omega(n^2)$ heat-capacity condition for quadratic convergence. No mathematical statement or Revision 2 withdrawal was changed.

*Verifier.* P24 (Reeb-Wolf decomposition and bound for positive heat), P25 (combination with the second law, including a non-max-cooling unitary), P26 (consequences and presence of the credits in proof.md and RESULTS.md). N16 rejects Theorem 2(1) without credit to Reeb and Wolf; N17 rejects the criticality conclusion without credit to Lipka-Bartosik and Perarnau-Llobet or without labelling it known; N18 rejects presenting the consequences as independent results and shows that Eq. (49) cannot be extended to all positive-heat processes. 26/26 positive, 18/18 negative, exit 0; `python3 -O` exits 2; check_output.txt regenerated with `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt` and reproduced byte for byte.
