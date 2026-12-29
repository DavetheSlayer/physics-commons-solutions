# PC-90891 Revisions

## Revision 2 (2026-12-28)

Response to the maintainer review by @Schuture on OpenRSI-Foundation/physics-commons#8526 (2026-12-26).

### Point 1: local bound in Theorem 4. Verdict: withdrawn (claim removed from the theorem, title and summary)

- The maintainer is right. For $G = \mathbb{Z}_n$, $\beta = 0$, $N \ge 3$, the clock operator $Q = Z_y$ on an edge $y$ collinear with $x$ (sharing the vertex $s_1$) satisfies $\|Q\|_{\sigma_0} = 1$, $Q \perp \ker\mathcal{D}_{x,0}$, and $\mathcal{E}_{x,0}(Q,Q) = 2n - 3$ exactly. Since $\kappa(0) = n^2/18$, the old bound $\operatorname{gap}(\mathcal{D}_{x,\beta}) \ge \kappa(\beta)$ fails for every $n \ge 35$ (proof.md, Proposition 4.2; verifier P20, N13).
- What went wrong: the proof bounds $\mathcal{E}_{x,\beta}(Q,Q)$ from below by $\kappa(\beta)$ times the squared distance from $Q\sigma_\beta^{1/2}$ to $W_x$ (operators trivial on $x$). But $\ker\mathcal{D}_{x,\beta}$ is strictly smaller than that set, so this is not a bound on $\operatorname{gap}(\mathcal{D}_{x,\beta})$.
- What is kept: the inequality itself, which summed over $x$ gives $\operatorname{gap}(\mathcal{L}_{N,\beta}) \ge \kappa(\beta)\operatorname{gap}(\mathbf{H}_{\Lambda_N,\beta})$. This is now Theorem 4, "local-to-global comparison".
- Credit: this is a variant of Theorem 12 and Proposition 13 of arXiv:2505.08991. A single-exponential lower bound on $\operatorname{gap}(\mathcal{D}_x)$ is already Proposition 14 there (quoting their reference [33, Proposition 5.11]), under that paper's Assumptions 1-3. The only addition here is the explicit constant $\kappa(\beta)$, obtained without going through $\operatorname{gap}(\mathcal{D}_x)$.
- Title: "self-contained local Glauber-Davies lower bound" is removed (proposed title in title_new.txt). RESULTS.md, the issue summary and the claim are updated.

### Point 2: Theorem 7(1). Verdict: fixed (corrected, with the needed block bound stated as an explicit hypothesis)

- With $\ell = c_0\beta$, the block bound $e^{-c_1\ell^2\beta}$ gives $e^{-c_1c_0^2\beta^3}$, not $e^{-C\beta^2}$. Theorem 7(1) now assumes (a) the geometric spatial-mixing decay and (b) the block bound $\operatorname{gap}(\mathbf{H}_{R_\ell,\beta}) \ge c_1 e^{-C_1\ell\beta}$. Under both it gives $e^{-C_1c_0\beta^2}$. Neither hypothesis is proved, and the text says so (verifier P21, N14).
- "Exact Conditional Reduction Theorem" is softened to "Conditional Reduction Theorem". The recursion proof is labelled an outline of arXiv:2505.08991, Section 3.

### Point 3: Davies part of Theorem 3. Verdict: fixed (re-proved by detailed balance)

- The removed claim, that $(1,1) \to (0,0)$ plaquette transitions have $\omega \le -2$, is false when star defects change at the same time. Example for $\mathbb{Z}_2$: $X_xZ_x$ maps syndrome $(c_1,c_2,f_1,f_2) = (1,1,0,0)$ to $(0,0,1,1)$ with $\omega = 0$ (N15).
- New argument, with $\Pi = B_{p_+}B_{p_-}$ and $\bar\Pi = (\mathbb{1}-B_{p_+})(\mathbb{1}-B_{p_-})$:
  - $[S(\omega), Q] = \bar\Pi S(\omega)\Pi Q - Q\Pi S(\omega)\bar\Pi$, because the block $\Pi S(\omega)\Pi$ commutes with $Q$.
  - Since $\sigma_\beta X_1 = e^{\beta\omega}X_1\sigma_\beta$, detailed balance gives $\hat g(\omega)\operatorname{Tr}(\sigma_\beta X_1^\dagger X_1) = \hat g(-\omega)\operatorname{Tr}(\sigma_\beta X_1X_1^\dagger) \le \|X_1\|^2\operatorname{Tr}(\sigma_\beta\bar\Pi)$, and the second term is bounded by the same weight directly.
  - $\operatorname{Tr}(\sigma_\beta\bar\Pi) \le |G|^{2N^2}e^{-2\beta}/\mathrm{GSD}(G)$, so $\mathcal{E}_{N,\beta}(Q,Q) = O_N(e^{-2\beta})$.
- The decomposition and the detailed-balance trace identity are checked as exact matrix identities on the $1 \times 2$ torus for $\mathbb{Z}_2$ and $\mathbb{Z}_3$ (P19).
- $\operatorname{gap}(\mathcal{L}_{N,\beta})$ is now defined explicitly as the gap of the dissipative part (Dirichlet form).

### Verifier

- New: P19 (Theorem 3 Davies decomposition and detailed balance), P20 (exact $\mathbb{Z}_n$ clock-operator Dirichlet form and orthogonality to $\ker\mathcal{D}_{x,0}$), P21 (Theorem 7 exponent bookkeeping).
- New negative controls: N13 (withdrawn local gap bound), N14 ($\beta^2$ milestone from an $\ell^2\beta$ block bound), N15 ($\omega \le -2$ claim).
- P13 is relabelled as the comparison constant. The `time` import and timing output are removed.
- Result: 21/21 positive, 15/15 negative, exit 0. A rerun is byte-identical to check_output.txt, and `python3 -O` exits 2.

### Not re-audited

Theorems 1, 2, 5 and 6 were not re-checked beyond the existing certificates. The dyadic recursion of Theorem 7 remains an outline.
