# Revisions — PC-90866

## Revision 2 (2026-12-28): response to @Schuture's review (issue #8023)

### Point 1: Theorem 3 and the places that reuse it (verdict: fixed by restriction)
- **Positivity interval.** The mirrored Mahoux–Martin argument uses the Mandelstam equation in the elastic strip of the crossed variable, so at energy $s > 36$ it covers only $4 < t \le 16$. Since $b_2$ is decreasing with $b_2(16) = 676/9$, $t_*(s) \le 16$ exactly when $s \ge 676/9$. Theorem 3(2) now states $\rho(s,t) \ge 0$ for $t \in (4, \min(t_*(s), 16))$; for $36 < s < 676/9$ the part $16 < t < t_*(s)$ is withdrawn. Checked by P15; N14 rejects the old claim at $(s,t) = (64, 18)$.
- **Theorem 4(2) support.** Now "supported on $t \ge \min(t_*(s), 16)$" (on $t \ge t_*(s)$ only for $s \ge 676/9$). Same change in the necessary-conditions list.
- **Vanishing of $\rho$ (Theorem 3(1)).** Restricted to $V = \{4 < s \le 16, t < b_1(s)\} \cup \{4 < t \le 16, s < b_1(t)\}$. No claim is made at points with $s, t > 16$, such as $(17, 17)$; $(20, 20)$ is kept only as the intersection of the extended curves. Checked by P16; N14 rejects $(17,17)$ as covered.
- **Prefactor.** Corrected to $\frac{2}{\pi\sqrt{s(s-4)}}$, re-derived from the Froissart–Gribov constant, the identity $Q_l(z_1)Q_l(z_2) = \int_{z_+}^\infty Q_l(z)\,dz/\sqrt{\Delta}$, $\Delta = 4K/(s-4)^2$ and $dz = 2dt/(s-4)$. Checked by P17; N13 rejects the old $\frac{1}{\pi\sqrt{s(s-4)}}$.

### Point 2: Theorem 1(2) (verdict: fixed; constant weakened under the original hypothesis)
- With cutoff exponent $a$, the weighted tail is $O((\log s)^{5/2}s^{1+n-a})$ and is divided by $(s-4)D$ with $D = \frac{s-4}{16\pi}\sigma(s)$. Under $\sigma \ge s^{-1}$, $D$ is only of order one, so $a > n$ is needed: Theorem 1(2)(a) now gives $n^2/16$.
- Theorem 1(2)(b): if $\sigma(s) \ge s^{-\delta}$ eventually for every $\delta > 0$, then $(n-1)^2/16$.
- Theorem 2(3) is unchanged, because $\sigma \ge c(\log s)^2$ satisfies the hypothesis of (b).
- Checked by P18; N15 shows the old choice leaves a tail exponent $1 - 2\varepsilon > 0$.

### Point 3: what was known and what is new (verdict: fixed)
- New Section 1.1 in proof.md, a "Known vs new" section in RESULTS.md, and the same credit in the issue claim.
- Theorem 5: exclusion credited to Kupsch, arXiv:0801.4871, Sec. 3.3 (opened: $p \in \mathbb{R}$, $q \ge -1$ excluded; $q < -1$ gives no contradiction). The conclusion is limited to the excluded factorized forms; Revision 1's claim that the leading $j$-plane singularity of any Froissart-saturating amplitude must move with $t$ is withdrawn.
- Theorem 4(1): credited to Kupsch's Eq. (18) (Sec. 3.2, due to Goebel and Martin); what we add is the explicit constant.
- Theorem 3(2): credited to Eq. (15) of Martin and Roy, arXiv:1710.07140 (opened: $4 \le t \le 16$, $\frac{16t}{t-4} \le s \le 4(\frac{3t+4}{t-4})^2$, i.e. $4 + \frac{64}{s-16} \le t \le 4 + \frac{32}{\sqrt{s}-6}$), with the domain attributed there to Mahoux and Martin; the support boundary is their Eq. (13).
- Also softened: "unconditional" in the title and headings, and the "equivalent" conditional bridge (now "necessary conditions"). Dangling reference numbers [7], [8] fixed.

### Verifier
18/18 positive checks and 15/15 negative controls (Revision 1: 14 + 12). New: P15–P18, N13–N15.

## Revision 3 (2026-12-28): response to @Schuture's second review (issue #8023)

### Point 1: closed rational boundary curves listed as new (verdict: fixed; credit added, novelty claim withdrawn)
- We opened Martin and Roy, arXiv:1710.07140v1. Eq. (13) is the support boundary $s \ge \frac{16t}{t-4}$; Eq. (15) is the positivity domain $4 \le t \le 16$, $\frac{16t}{t-4} \le s \le 4\left(\frac{3t+4}{t-4}\right)^2$ (equivalently $4 + 64/(s-16) \le t \le 4 + 32/(\sqrt{s}-6)$); Eq. (16) is its mirror $4 \le s \le 16$, $\frac{16s}{s-4} \le t \le 4\left(\frac{3s+4}{s-4}\right)^2$. These are exactly our $b_1$ and $b_2$, and their derivation via $\theta \le 3\theta_0$ is the same multiple-angle argument as our $\cosh(2k\alpha)$.
- The closed rational curves are now credited as known in the claim (issue body, item 3 and "Known vs new"), in proof.md (Section 1.1 and a credit note at the start of Section 4) and in RESULTS.md. What we still list as ours is only the strip bookkeeping of Revision 2 and the exact certificates.
- New check P19 verifies that Martin–Roy's Eqs. (13), (15), (16) coincide with $b_1$, $b_2$ (including $\cosh 3\theta_0 = 1 + 2b_2/(t-4)$) and that Eq. (16) is the crossing mirror of Eq. (15).

### Point 2: Theorem 5 for every real $p$ (verdict: weakened; restricted to $p > -1$)
- The proof uses $C_p(t) \propto \Gamma(p+1)/\Gamma(p+\frac32) > 0$. For $-\frac32 < p < -1$, $\Gamma(p+1) < 0 < \Gamma(p+\frac32)$, so $C_p < 0$; at $p = -\frac32$, $1/\Gamma(0) = 0$, so $C_p = 0$ and for $-1 \le q \le 0$ the leading term vanishes and $a_j$ need not diverge; at negative integers $\Gamma(p+1)$ has a pole. In addition $Q_j$ has poles at $j = -1, -2, \dots$, which obstruct the continuation $j \downarrow p$ for $p \le -1$.
- Theorem 5 is now stated for $p > -1$ only, where both Gamma factors are finite and positive and $Q_j$ is holomorphic on $\operatorname{Re} j > -1$. A remark after the proof explains why $p \le -1$ is excluded. We give no separate argument for $p \le -1$ and claim nothing there; Kupsch's statement for all $p \in \mathbb{R}$ is cited as his. The excluded forms named in the theorem ($p = 1$) are unaffected.
- New check P20 (signs of $\Gamma(p+1)$, $\Gamma(p+\frac32)$ for sampled $p > -1$, no pole of $\Gamma(j+1)$ on $(-1, p]$) and negative control N16 (old "every real $p$": $C_p < 0$ at $p = -5/4$, $C_p = 0$ at $p = -3/2$, undefined at $p = -1, -2, -3$).

### Point 3: Kupsch's Lemma 1 in the necessary conditions (verdict: fixed)
- We re-opened Kupsch, arXiv:0801.4871v3, Sec. 6.1–6.2. Sec. 6.2 says that $\operatorname{Im} a_l(s)$ is positive for $l \ge \Lambda(s)$ and $s > 20$ (from Mahoux–Martin), that positivity for $l < \Lambda(s)$ at higher energies remains open, and that Lemma 1 (Eq. (78): $\operatorname{Im}\beta(t+i0) < 0$ just above $t = 4$) only shows that the partial-wave coefficients of the residue $\beta$ are negative for large angular momenta, so the method of Sec. 5.2 cannot be applied.
- proof.md Section 6 now says this. Revisions 1–2's statement that Lemma 1 breaks positivity $\operatorname{Im} a_l(s) \ge 0$ for large $l$ is withdrawn as a misreading. We also now cite Sec. 6.1 (not 6.2) for the fixed-point solutions with $|a_l| \le 1$, and note that our Theorem 3(2) certifies only the part of the Mahoux–Martin domain with $t \le 16$, which is non-empty near the support boundary only for $s > 64/3$.
- Negative control N17 records that the sign in Lemma 1 concerns $\beta$ (it is negative for $4 < t < 5$) and that the boundary-adjacent positivity interval certified by Theorem 3(2) is non-empty for every sampled $s > 64/3$.

### Verifier
- Added P19, P20, N16, N17. Result: 20/20 positive checks and 17/17 negative controls pass; output deterministic (rerun byte-identical); `python3 -O` exits 2.

### Title
- No change proposed: the title already credits Martin–Roy results, and neither the Theorem 5 restriction nor the Section 6 correction concerns a claim in the title.
