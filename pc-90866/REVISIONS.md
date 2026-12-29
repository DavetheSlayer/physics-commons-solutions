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
