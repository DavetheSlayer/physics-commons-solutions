# Revisions: PC-90874

## 2026-12-28: response to the maintainer review on OpenRSI-Foundation/physics-commons#7959

### Point 1: Theorem 3(3), case $\beta_2 \ne 0$

- **Maintainer's objection: correct.** The old proof said $\theta_{\mathrm{link}}(x_1) = 1 - x_1$ moves the crossing $2\times 2$ square with $x_1 \in \{0,1,2\}$ out of the action. In fact it maps it to the crossing square with $x_1 \in \{-1,0,1\}$, which is also in the action. So the full action is link-reflection symmetric, and symmetry alone decides nothing. The old verifier control NC6 encoded the false claim. It is replaced by a control showing the claim is false.
- **Repair: claim kept, proof replaced.** The link-RP convention used in the original proof (crossing-link temporal gauge) is now stated explicitly in Section 3. The new proof is a two-configuration test on the gauge-fixed kernel $K(V,W) = e^{-S(V, I, \theta W)}$. For a pair $V_1, V_2$, $K_{12}K_{21}/(K_{11}K_{22}) = e^Q$, where $Q$ involves only crossing faces. If $Q > 0$, the $2\times 2$ Gram matrix has negative determinant, and narrow bump functions around $V_1, V_2$ give $\langle F\,\Theta F\rangle < 0$.
- **The pair.** $V_1 \equiv I$. $V_2$ changes one layer-1 link $a$ (to $A = ((1-u^2) + 2u\mathbf{i})/(1+u^2)$) and one $x_1$-link $b$ from layer 1 to layer 2 (to $B = \sigma\mathbf{i}$). Exactly three crossing faces contribute, giving
  $Q = \frac{4u}{1+u^2}\bigl[-\sigma\beta_2 - u\beta_2 - u\beta_f - \frac{8}{3}\frac{u\beta_a}{1+u^2}\bigr]$.
  With $\sigma = -\operatorname{sign}\beta_2$ and $0 < u < |\beta_2|/(|\beta_2| + |\beta_f| + \frac{8}{3}|\beta_a|)$, $Q > 0$. So link-RP fails at every $\beta$ with $\beta_2 \ne 0$.
- **$L = 4$.** No link of layer $x_1 = 2$ is varied, and no face crossing the second plane contains a reflected varied link. So one argument covers all even $L \ge 4$, and no separate $L = 4$ restriction is needed.
- **Scope (stated explicitly).** The result is for temporal-gauge link-RP, i.e. for arbitrary $F$ of the $\Lambda_+$ links. Whether positivity restricted to gauge-invariant $F$ also fails for $\beta_2 \ne 0$ is left open and is not claimed.
- **Verifier.** Exact enumeration of every face containing $a$, $b$, $\theta a$, $\theta b$ for $L = 4, 6, 8$ reproduces the closed form and $K_{12} = K_{21}$. $Q > 0$ is checked at six couplings with both signs of $\beta_2$. Control: at the Wilson point $(1,0,0)$ the same pair gives $Q < 0$.

### Point 2: Theorem 1, Step 6 (cube-cube correlations)

- **Maintainer's objection: correct on both counts.** (i) The partition-function ratios must exclude polymers touching $E(B_1)$, $E(B_2)$, not only those incompatible with $X_1, X_2$. (ii) $\langle f\rangle\langle g\rangle$ contains pairs $(Y_1, Y_2)$ that overlap or touch the other cube, and these were not covered.
- **Repair.** Step 6 is rewritten as the exact identity $\langle f;g\rangle = T_C + T_{\mathrm{good}} + T_{\mathrm{bad}}$: connected type, good pairs with a coupling factor $R(A_1 \cup A_2) - R(A_1)R(A_2)$, and the previously missing bad pairs. All ratios are $R(A) = \widetilde Z(\Gamma_A)/\widetilde Z(\Gamma)$ with $A \supseteq E(B_i)$. Each term is bounded by the KP cluster input (3) and the family bound (4), now stated in Step 5.
- **New constant.** $K_r = 3(65/64)^{10(r-1)r^4} e^{10(r-1)r^4/32} \le 3e^{15(r-1)r^4/32}$ (was $2(65/64)^{10(r-1)r^4}$). The decay rate $\frac{1}{8}$ and $m(\beta) \ge \frac{1}{8}$ on $\mathcal{P}_{\mathrm{KP}}$ are unchanged. The distance is now specified as the $\ell_1$ graph distance, which dominates the Euclidean distance. Restated in the theorem, Step 6, `RESULTS.md` and the issue body.
- **Verifier.** An exact toy polymer model (7 Ising links, 8 faces) checks the corrected formula for $\langle f\rangle$ and the identity $\langle f;g\rangle = T_C + T_{\mathrm{good}} + T_{\mathrm{bad}}$, and shows $T_{\mathrm{bad}} \ne 0$. Negative controls show that the old ratio gives the wrong $\langle f\rangle$ and that the old two cases do not sum to $\langle f;g\rangle$. Exponent bookkeeping and $K_2 < 5400$ are checked exactly.

### Additional correction found during the audit: Theorem 1, Step 5 (area law)

- The area-law step had the same omission: the ratio must also exclude polymers touching the $2(R+T)$ loop links. With the corrected ratio, $|\log R| \le \alpha(2(R+T) + |X_{\mathrm{loop}}|)$, so
  $|\langle W_{R\times T}\rangle_{L,\beta}| \le e^{4\alpha(R+T) - 2\delta RT} \le \frac{11}{10} e^{-RT/16}$.
  The string-tension constant changes from $\frac{3}{32}$ to $\frac{1}{16}$. The prefactor $\frac{11}{10}$ is unchanged. Updated in the theorem, the summary, `RESULTS.md` and the issue body.

### Other changes

- `verify_certificate.py`: 97 positive checks (was 68) and 14 negative controls (was 10). Still stdlib-only exact `Fraction` arithmetic, exit 0, and exit 2 under `python3 -O`. The output contains no timing; `check_output.txt` was regenerated and reproduces byte-for-byte.
- `log.md`: dated entry appended.
