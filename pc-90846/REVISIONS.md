# PC-90846 Revision 2 (2026-12-28)

Point-by-point answer to the maintainer review on OpenRSI-Foundation/physics-commons#8384.

## Point 1: Theorem 2, Part 4 (large-alpha upper bound)
- **Verdict: fixed** (stated range kept, proof replaced).
- The maintainer is right: the step $\lfloor 81\alpha^2/4000 \rfloor \ge \sqrt{20\kappa}$ is false when $\sqrt{20\kappa}$ is not an integer. At $\kappa = 0.19$, $\alpha^2 = 96.3$ (inside the stated range, since $\frac{4000}{81}\sqrt{3.8} < 96.27$), $L = 1 < 1.949$ and $\langle f_1, Df_1\rangle = (1 + 0.19 \cdot 6)\|f_1\|^2 = 2.14\|f_1\|^2 > 2\|f_1\|^2$. Verifier check `N13` reproduces this exactly.
- New proof (proof.md, Theorem 2, Part 4): with $x = 81\alpha^2/4000$ and $L = \lfloor x \rfloor$, the hypothesis is $x \ge 1$, $20\kappa \le x^2$. Using the exact tent values $F_L = (A_L/B_L)^3$, $K_L = 18/(2L^2+1)$, $r_L = 90(4L^2-1)/A_L$:
  - ray condition $b^2 > 4aK$: reduces to $\Phi_1(x) > 0$ on $[L, L+1]$; $\Phi_1$ is a concave quadratic, so the endpoints suffice; cleared of positive denominators these are degree-17 polynomials $P_1(L), P_2(L)$;
  - bound $S < 19000/\alpha^4$: by Part 3 it suffices that $\alpha^2\sqrt{1+\kappa r_L} \le 114000F_L/(7K_L^2)$; the worst case is $\alpha^2 \to \frac{4000}{81}(L+1)$, $\kappa \to (L+1)^2/20$, giving a degree-36 polynomial $P_3(L)$;
  - all coefficients of $P_j(1+m)$ are nonnegative and the constant terms are positive, so $P_j(L) > 0$ for every integer $L \ge 1$.
- Verifier `P09` computes the three polynomials exactly, checks the coefficient signs and degrees, cross-checks them against direct Fraction evaluation for $L = 1..6$, and evaluates the construction at 28 in-range points, including $(0.19, 96.3)$ and boundary points $\kappa = x^2/20$.
- The maintainer's alternative range $\alpha^2 \ge \frac{4000}{81}\max(1, \lceil\sqrt{20\kappa}\rceil)$ is therefore not needed; the original statement stands with the new proof.
- Side note: the old `P09` sample grid contained points outside the stated range (e.g. $\kappa = 1/2$, $\alpha^2 = 100$); the new check uses in-range points only.

## Point 2: Theorem 6, window hypothesis for $E_{\mathrm{in}}$
- **Verdict: fixed** (hypothesis added).
- The proof applies the Input B bounds at $\lambda = E_{\mathrm{in}}$, but they were assumed only on $I_\varepsilon$. This cannot be derived from the other assumptions: $\tilde{E}_\varepsilon$, and hence $I_\varepsilon$, is defined through $\Delta(E_{\mathrm{in}})$ itself, and the item 1 bounds on $I_\varepsilon$ say nothing about $\Delta$ outside it. Verifier `N14` gives a toy self-energy $\Delta(\lambda) = s/(0-\lambda)$ that satisfies the item 1 bounds on $I_\varepsilon$ while $E_{\mathrm{in}} \notin I_\varepsilon$ and $|\Delta(E_{\mathrm{in}})| > 100\,C s$.
- Theorem 6 now has Input B, item 3: $\Sigma(E_{\mathrm{in}} + i0^+)$ exists and $E_{\mathrm{in}} \in I_\varepsilon$ (equivalently $|\Delta(E_{\mathrm{in}})| \le W_\varepsilon$). The proof cites it where $|\Delta(E_{\mathrm{in}})| \le C\varepsilon^{-M}\sigma_\varepsilon^2$ is used. Verifier `P17` checks the resulting chain of bounds on the same toy model with $E_{\mathrm{in}} \in I_\varepsilon$.
- Found during the re-check (not raised by the maintainer): the proof claimed $\Gamma > 0$ on all of $I_\varepsilon$ because a ratio was "exponentially small"; the ratio is $\frac{C}{c}\varepsilon^{K-2M}$, which is only polynomial. Positivity is now claimed only on the shrunk window $I'_\varepsilon$ (half-width $\le \varepsilon^{2M+1}$), where it holds and where it is used. An intermediate inequality ($|\Delta(E_{\mathrm{in}})| \le \Gamma_0$, which does not follow from the hypotheses) was replaced by the correct bound $C\varepsilon^{-M}\sigma_\varepsilon^2|x| + C^2\varepsilon^{-2M}\sigma_\varepsilon^4$.

## Other changes
- Verifier: removed the `time` import and the timing line, so `check_output.txt` is reproducible byte for byte. Totals: 17/17 positive, 14/14 negative, exit 0; `python3 -O` exits 2.
- Wording softened: "unconditional" no longer describes the package as a whole (Theorems 1--5 do not depend on Inputs A/B; Theorem 6 is conditional), "complete rigorous proof" became "proof", "self-contained from first principles" now names the standard textbook facts used, and "minimal inputs" became "inputs that would settle the Task".
- Title unchanged: no claim was withdrawn.
