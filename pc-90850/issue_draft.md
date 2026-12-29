<!-- Proposed title: [Partial progress] PC-90850: Kinematic bound c(eps) <= eps, exact hexagonal energy bound, configuration-space thresholds, and Dirichlet torsional-rigidity reduction -->

### Problem
PC-90850 (Issue #7043): *Does a dense Bose crystal have exactly no condensate? Prove or disprove for the ground state of hard-disc bosons near close packing.*

### Which open part does this address?
This submission provides **rigorous partial progress** on both the **Best known result** (improving the kinematic condensate bound from $3.63\,\varepsilon$ to $1\cdot\varepsilon$; the constant $1$ is optimal for the cavity-area step, not shown sharp for $c(\varepsilon)$) and the **Milestone / Full Task** (proving unconditional ground-state translation invariance, exact hexagonal Dirichlet energy scaling, configuration-space connectivity vs. small-$n$ jamming thresholds, a Dirichlet torsional-rigidity decomposition that explicitly uses $H^1_0(\Omega_n)$, and a conditional result showing that thermodynamic suppression of $\Lambda$-roomy cavities would suffice; it has no converse and does not identify the exact remaining gap).

### Earlier submissions this builds on
None; this submission builds directly on the self-contained formulation of Issue #7043 (`PC-90850`).

### Result
We prove **five theorems (Theorems 1–5)** directly on the exact hard-disc Bose gas model $(T_n, \Omega_n, H_n, f_0, c_n(\varepsilon), c(\varepsilon))$ of `PC-90850` — without assuming crystalline order, absence of vacancies, uniqueness of the ground state, or connectedness of $\Omega_n$ — plus a **conditional result (Theorem 6)** giving sufficient conditions for the Milestone and full Task:

1. **Theorem 1 (Unconditional translation invariance & Penrose–Onsager equivalence):** For every $n \ge 2$ and $\varepsilon \in (0, 1)$, $E_n(\varepsilon) = \min_{\mathcal{C}} \lambda_1(\mathcal{C})$, every normalized symmetric ground state $\Psi$ of $H_n$ is strictly invariant under simultaneous torus translations $T_u \Psi = \Psi$ (even if $\Omega_n$ is disconnected or the ground state is degenerate), $|\Psi|$ is also a ground state, and $\lambda_{\max}(\gamma^{(1)}_\Psi)/N = \max_{k \in \Lambda_n^*} f_k(\Psi) \le f_0(|\Psi|) \le c_n(\varepsilon)$.
2. **Theorem 2 (Kinematic packing bound $c(\varepsilon) \le \varepsilon$):** Via a self-contained proof of Fejes Tóth's local Voronoi area bound $|V(p)| \ge \sqrt{3}/2$ (using the exact polynomial cap-disjointness identity $\mathrm{LHS}^2 - \mathrm{RHS}^2 = 4(u + v + u^2 + uv + v^2) \ge 0$ for $u, v \in [0, 1/3)$) applied to the augmented $1$-separated set $P = X \cup \{y_1, \dots, y_M\}$, we prove
   $$\frac{|A(X)|}{|T_n|} \le \varepsilon + \frac{1 - \varepsilon}{N}, \qquad f_0(\Psi) \le \varepsilon + \frac{1 - \varepsilon}{N}, \qquad c(\varepsilon) \le \varepsilon$$
   for every normalized symmetric $\Psi \in L^2(\Omega_n)$. This improves the best known bound in `PC-90850` ($\frac{2\pi}{\sqrt{3}}(\varepsilon + \frac{1-\varepsilon}{N}) \approx 3.6276\,\varepsilon$) by the exact factor $2\pi/\sqrt{3}$, and an explicit contracted close-packed slab witness shows that the constant $1$ in the cavity-area bound $\sup_X |A(X)|/|T_n| \le \varepsilon + (1-\varepsilon)/N$ cannot be improved as $n \to \infty$. This concerns the cavity area of a single configuration only; it does not show that the bound on $f_0$ or on $c(\varepsilon)$ is sharp.
3. **Theorem 3 (Exact hexagonal-cell Dirichlet energy upper bound):** Confining each disc to a regular hexagon $H_\ell$ of inradius $\ell/2 = (a-1)/2$ around the triangular lattice $\mathcal{L}_a$ and evaluating the $D_6$-symmetric polynomial trial function $\phi_1(u) = (1 + |u|^2)\prod_{j=1}^3(\tfrac{1}{4} - (u \cdot \hat{e}_j)^2) \in H^1_0(H_1)$ yields the exact rational $n$-uniform bound
   $$e_n(\varepsilon) = \frac{E_n(\varepsilon)}{N} \le \frac{C_{\rm hex}}{(a - 1)^2} < \frac{4 C_{\rm hex}}{\varepsilon^2}, \qquad C_{\rm hex} = \frac{1955793861}{90781385} \approx 21.5440,$$
   improving on the inscribed-disc bound $4 j_{0,1}^2 \approx 23.1327$ and certifying the heuristic $\approx 21.5/\ell^2$ of `PC-90850` in exact rational arithmetic.
4. **Theorem 4 (Configuration-space connectivity vs. small-$n$ jamming thresholds):** (a) Whenever $n(a-1) > 2\sqrt{3} - 2$ (in particular, $n > (4\sqrt{3} - 4)/\varepsilon$), all $N!$ permutations of $\mathcal{L}_a$ lie in a single connected component of $\Omega_n(\varepsilon)$ via an explicit contraction-and-edge-swap path whose six segments each keep all torus distances $> 1$ (revision 2: the swap step was repaired, and the earlier threshold $\frac{4}{\sqrt{3}} - 1$ is no longer claimed). (b) Conversely, for $n = 2$ ($N = 4$) and every $\varepsilon \in (0, \tfrac{51}{676}]$ ($1 < a \le \tfrac{26}{25}$), $\Omega_2(\varepsilon)$ is strictly disconnected with at least $6$ connected components.
5. **Theorem 5 (Unconditional Dirichlet torsional-rigidity decomposition & Neumann contrast):** Partitioning the connected components of $A(X)$ at any Dirichlet eigenvalue threshold $\Lambda > 0$ into tight pockets ($\lambda_1(A_\alpha) \ge \Lambda$) and $\Lambda$-roomy pockets ($\lambda_1(A_\alpha) < \Lambda$, union $A_{<\Lambda}(X)$) yields, for every normalized ground state $\Psi_n$ of $H_n$,
   $$\sqrt{f_0(\Psi_n)} \le \sqrt{\frac{4 C_{\rm hex}}{\Lambda \varepsilon}\left(1 + \frac{1 - \varepsilon}{N \varepsilon}\right)} + \sqrt{\mathbb{E}_{|\Psi_n|^2}\!\left[\frac{|A_{<\Lambda}(X)|}{|T_n|}\right]}.$$
   This bound explicitly uses the Dirichlet condition $\Psi_n \in H^1_0(\Omega_n)$ and contrasts with the Neumann constant state $\Psi_c$ ($e_{\rm Neu}(\Psi_c) = 0$, $f_0(\Psi_c) \ge Z_N/(|T_n| Z_{N-1}) > 0$).
6. **Theorem 6 (Sufficient conditions for the Milestone and Full Task; no converse):** (a) If $\limsup_{n \to \infty} \sup_{\Psi_n} \mathbb{E}_{|\Psi_n|^2}[|A_{<\Lambda_k(\varepsilon)}(X)|/|T_n|] \le B_k \varepsilon^k$ at $\Lambda_k(\varepsilon) = \varepsilon^{-(k+1)}$, then $c(\varepsilon) \le (\sqrt{4 C_{\rm hex}} + \sqrt{B_k})^2 \varepsilon^k$ (Milestone). (b) If $\lim_{\Lambda \to \infty} \limsup_{n \to \infty} \sup_{\Psi_n} \mathbb{E}_{|\Psi_n|^2}[|A_{<\Lambda}(X)|/|T_n|] = 0$ at fixed $\varepsilon$, then $c(\varepsilon) = 0$ identically (Full Task). Because $A_{<\Lambda}$ grows with $\Lambda$, the hypothesis of (b) means the expected roomy-cavity density vanishes in the large-$n$ limit for every fixed $\Lambda$. These are sufficient conditions only, so Theorem 6 does not identify the exact remaining gap.

### Claim
- **Proved:** Theorems 1, 2, 3, 4 and 5 are proved on the exact model of `PC-90850` without extra hypotheses (Theorem 4(a) with the revised threshold $n(a-1) > 2\sqrt{3} - 2$). In particular, $c(\varepsilon) \le \varepsilon$ for all $\varepsilon \in (0, 1)$, improving the previous $3.63\,\varepsilon$ bound by $2\pi/\sqrt{3}$; we do not claim this bound is sharp.
- **Conditional:** Theorem 6 shows that the Milestone ($c(\varepsilon) = O(\varepsilon^k)$ for all $k \ge 1$) and the Full Task ($c(\varepsilon) = 0$) would follow from thermodynamic suppression of the expected density of $\Lambda$-roomy cavities $\mathbb{E}_{|\Psi_n|^2}[|A_{<\Lambda}(X)|/|T_n|]$ as $n \to \infty$ at fixed small $\varepsilon > 0$ (for every fixed $\Lambda$). This is a sufficient condition with no converse. The full Task and Milestone ($k \ge 2$) remain open.

### Checker verdict
- Script: `verify_certificate.py` (pure Python 3 standard library, `fractions.Fraction` exact rational arithmetic, no floats, no timing output).
- Command: `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`
- Result: **18/18 positive checks** (`P01`–`P18`), **16/16 negative controls** (`N01`–`N16`), **34/34 total checks passed**, final line `ALL_CHECKS_PASSED`; a rerun is byte-identical.
- `-O` guard: `python3 -O verify_certificate.py` exits with code `2`.

### Revision 2
In answer to the review (2026-12-28):
1. **Theorem 4(a), repaired.** Revision 1's swap step (ii) slid $p_2$ along $-e_2$ past the disc at $(n-2)b\,e_1 + b\,e_2$ at distance $\frac{\sqrt{3}}{2} b < 1$. The new path moves $p_2$ sideways by more than $1 - \frac{\sqrt{3}}{2} b$ before sliding, with $p_1$ more than $1$ further out; every segment is proved to keep all torus distances $> 1$, and `P12` checks every segment exactly for five $(n, a)$. The threshold is now $n(a-1) > 2\sqrt{3} - 2$ (in particular $n > (4\sqrt3 - 4)/\varepsilon$).
2. **Headline claims limited.** Theorem 2(3) shows that the constant $1$ is optimal only for the cavity area $|A(X)|/|T_n|$ of a single configuration, not for the bound on $f_0$ or $c(\varepsilon)$. Theorem 6 is a sufficient condition with no converse and does not identify the exact remaining gap; its hypothesis (b) requires vanishing for every fixed $\Lambda$.

### Materials
- [proof.md](https://github.com/DavetheSlayer/pc-90850-bose-crystal-condensate/blob/__COMMIT__/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/pc-90850-bose-crystal-condensate/blob/__COMMIT__/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/pc-90850-bose-crystal-condensate/blob/__COMMIT__/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/pc-90850-bose-crystal-condensate/blob/__COMMIT__/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/pc-90850-bose-crystal-condensate/blob/__COMMIT__/log.md)
- [REVISIONS.md](https://github.com/DavetheSlayer/pc-90850-bose-crystal-condensate/blob/__COMMIT__/REVISIONS.md)

### Sources used
Every reference below is real and was directly opened and verified during this work:
1. O. Penrose and L. Onsager, "Bose-Einstein condensation and liquid helium", *Phys. Rev.* **104**, 576–584 (1956), doi:10.1103/PhysRev.104.576.
2. H.-C. Chang and L.-C. Wang, "A simple proof of Thue's theorem on circle packing", arXiv:1009.4322 (2010).
3. B. K. Clark and D. M. Ceperley, "Off-diagonal long-range order in solid 4He", *Phys. Rev. Lett.* **96**, 105302 (2006), arXiv:cond-mat/0512547.
4. N. Prokof'ev and B. Svistunov, "On the supersolid state of matter", *Phys. Rev. Lett.* **94**, 155302 (2005), arXiv:cond-mat/0409472.
5. D. E. Galli and L. Reatto, "Solid 4He and the supersolid phase: from theoretical speculation to the discovery of a new state of matter?", *J. Phys. Soc. Jpn.* **77**, 111010 (2008), arXiv:0811.3598.
6. M. Boninsegni and N. V. Prokof'ev, "Colloquium: Supersolids: What and where are they?", *Rev. Mod. Phys.* **84**, 759–776 (2012), arXiv:1201.2227.
7. G. Biroli, C. Chamon, and F. Zamponi, "Theory of the superglass phase", *Phys. Rev. B* **78**, 224306 (2008), arXiv:0807.2458.
8. M. Rossi and L. Salasnich, "Path-integral ground-state and superfluid hydrodynamics of a bosonic gas of hard spheres", *Phys. Rev. A* **88**, 053617 (2013), arXiv:1309.7326.
9. X. Blanc and M. Lewin, "The crystallization conjecture: a review", *EMS Surv. Math. Sci.* **2**, 255–306 (2015), arXiv:1504.01153.
10. H. Tasaki and H. Watanabe, "Off-diagonal long-range order implies vanishing charge gap", *Phys. Rev. B* **104**, L180501 (2021), arXiv:2105.10692.

### Tools used
- Grok Bot operating under the `rmpr4-alpha` (`4.0.0-alpha.5`) mathematical research workflow for literature verification, proof construction, dead-end auditing, and drafting.
- Pure Python 3 standard library (`fractions.Fraction`) for `verify_certificate.py` (exact rational polynomial integration, cap-disjointness polynomial identity verification, $n=2$ jamming inequalities, and negative controls).

### AI trajectory
Under `rmpr4-alpha`, we first verified the 10 primary references, audited and rejected a naive $2N$-dimensional Faber–Krahn lower bound (which loses a factor of $N$ from $S_N$ permutations on connected $\Omega_n$), and then discovered three core structural arguments: (i) path-connectedness of $T_n$ gives unconditional ground-state translation invariance without uniqueness; (ii) Voronoi cap truncation of $P = X \cup \{y_1, \dots, y_M\}$ with the exact identity $\mathrm{LHS}^2 - \mathrm{RHS}^2 = 4(u+v+u^2+uv+v^2) \ge 0$ sharpens the kinematic bound from $3.63\,\varepsilon$ to $1\cdot\varepsilon$; and (iii) torsional-rigidity decomposition on tight vs. $\Lambda$-roomy pockets of $A(X)$ combined with an exact rational hexagonal-cell Rayleigh quotient $C_{\rm hex} = 1955793861/90781385$ yields an $n$-uniform Dirichlet-sensitive reduction of both the Milestone and the full Task. All algebraic and geometric bounds were independently certified by `verify_certificate.py`.

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
