# Nonlinear Bondi--Sachs Obstructions under Sachs Peeling and Newman--Penrose Conservation for Kerr Price's Law (`PC-90868`)

> **Revision 3 (2026-12-28).** In reply to the maintainer's second review of issue #8018: (1) Corollary 5(3) is withdrawn as a reduction of `PC-90868`. Under peeling, settling to Kerr and (H2), bounded $\Psi_0^1$ is equivalent to the vanishing of all $\ell \ge 3$ modes of $c_3$ (Theorem 3(2), now stated as an equivalence), and (H3), with $G_m = 0$ from Theorem 2(3), already gives the $O(u^{-4})$ decay of the $\ell = 2$ modes; so its hypotheses contain its conclusion. It is kept only as Remark 5.3, a reformulation. (2) In Theorem 5(2) the $\ell = 4$ rate is corrected (a tail one power slower than the linear $\ell = 4$ tail gives news of order $u^{-6}$, not $u^{-9}$), and the claim that $\ell = 2 \times \ell = 2 \to \ell = 2$ is the only quadratic channel able to threaten $u^{-4}$ is withdrawn. The point-by-point record is in `REVISIONS.md`.

> **Revision 2 (2026-12-28).** In reply to the maintainer review of issue #8018: (1) Theorem 4(3) was false as stated (the example $W$ of Theorem 4(4) satisfies its old hypothesis with $c_0 = 0$ but has null-infinity limit $u^{-3}$); it now carries explicit remainder bounds at null infinity, and the same bounds are part of hypothesis (H3) and of the proof of Theorem 5(3). (2) Results that assume Sachs peeling, a late-time power-law expansion of the shear, or bounded $Psi_0^1$ are now stated as conditional; the words "unconditional" and "reducing the entire threshold to the quadrupole sector" are withdrawn, and (H2) is listed as an open gap in Section 7. (3) The quadrupole argument is credited to the problem statement #7223 and to Rostworowski (arXiv:2612.11693, Eq. (3)); Section 8 lists what is taken from there and what is added here. The point-by-point record is in `REVISIONS.md`.

## 1. Problem Setup and Scope of Results

We study Physics Commons problem **`PC-90868`** (issue `#7223`): in vacuum general relativity ($G = c = 1$, $\Lambda = 0$), fix subextremal Kerr parameters $b = (M, a)$ with $|a| < M$, a horizon-penetrating spacelike slice $\Sigma_b := \{\tilde t = 0,\ \varrho \ge M\}$ with induced Kerr data $(\gamma_b, k_b)$, and a radius $R > M$. Let $\mathcal{D}_R(b)$ denote the set of smooth solutions $(\gamma, k)$ of the vacuum constraint equations on $\Sigma_b$ satisfying $(\gamma, k) = (\gamma_b, k_b)$ for $\varrho \ge R$. In a Bondi--Sachs chart $(u, r, \theta^A)$ extending from the Kerr region $u < u_0$ near spatial infinity to $\{u < u_*,\ r > r_0(u),\ \theta \in S^2\}$ with
$$g^{uu} = g^{uA} = 0, \qquad \det(g_{AB}) = r^4 \det(\mathring q_{AB}),$$
and asymptotic expansion
$$g_{ur} \to -1, \qquad g_{uu} \to -1, \qquad g_{uA} = O(1), \qquad g_{AB} = r^2 \mathring q_{AB} + r\, C_{AB}(u, \theta) + o(r),$$
the Bondi news tensor is $N_{AB} := \partial_u C_{AB}$ (vanishing for $u < u_0$), with norm $|N|(u) := \sup_{S^2} |N(u, \cdot)|_{\mathring q}$. The full task of `PC-90868` asks whether for every subextremal $b$ and $R > M$ there exist $d \ge 0$ and $\varepsilon > 0$ such that every $(\gamma, k) \in \mathcal{D}_R(b)$ with $\|(\gamma, k)\|_d < \varepsilon$ has complete future null infinity ($u_* = \infty$) with continuous news satisfying
$$\lim_{u \to \infty} u^4\, |N|(u) = 0.$$

**Exact status of this contribution.** We do **not** claim a resolution of `PC-90868` (global nonlinear stability with Sachs peeling and late-time control remains open). We prove **five theorems** on the vacuum Bondi--Sachs, Newman--Penrose, Kerr multipole, and flat wave-zone equations, together with Remark 5.3 (formerly a Conditional Reduction Corollary; withdrawn as a reduction in Revision 3, because its hypotheses already contain its conclusion). Their hypotheses differ and are stated in each theorem: Theorem 1(a), Theorem 2(2), Theorem 4(1),(2),(4) and Theorem 5(2) are exact identities without dynamical assumptions (Theorem 2(2) uses the encoding of the Newman--Penrose constants by multipole moments from Bäckdahl 2009, and Theorem 5(1) quotes the standard Teukolsky--Starobinsky identity); Theorem 1(b) and Theorem 2(1),(3) **assume Sachs peeling**; Theorem 3 **assumes** peeling, settling to a Kerr final state, and a **term-by-term differentiable late-time power-law expansion of the shear**, and its conclusion for $\ell \ge 3$ **assumes in addition that $\Psi_0^1$ stays bounded**; Theorem 4(3) assumes explicit remainder bounds; Remark 5.3 assumes (H1)--(H3), which already contain its conclusion. The quadrupole argument behind Theorems 2 and 4 is due to the problem statement #7223 (see Section 8).

1. **Theorem 1 (BMS Frame Invariance and Nonlinear Bondi--Sachs Hierarchy):** Exact invariance of $\lim_{u\to\infty} u^p |N|(u) = 0$ and $\limsup_{u\to\infty} u^p |N|(u) > 0$ ($p \ge 2$) under the full BMS group with sharp bilateral Lorentz-boost distortion bounds, and, **assuming Sachs peeling**, derivation of the nonlinear vacuum Newman--Penrose asymptotic Bianchi hierarchy at $\mathscr{I}^+$. (The frame independence of the rate is already remarked in #7223; part (a) writes it out with explicit constants.)
2. **Theorem 2 (Nonlinear Conservation and Kerr Vanishing of the Ten Newman--Penrose Constants on $\mathcal{D}_R(b)$):** Nonlinear conservation $\partial_u G_m \equiv 0$ ($m = -2, \dots, 2$) in vacuum GR with radiation and memory **under Sachs peeling** (a known result, re-derived here), exact 3D translation invariance of the Bäckdahl--Geroch--Hansen multipole tensor $I_{ab} = 3\,\mathrm{STF}(C_a C_b) - M Q_{ab}$, exact vanishing $G_m \equiv 0$ for all subextremal Kerr $(M, a)$ and hence for all data in $\mathcal{D}_R(b)$, and sharp contrast with nonzero Brill--Lindquist two-black-hole constants.
3. **Theorem 3 (Conditional Nonlinear Logarithmic Obstruction for the $\ell \ge 3$ Modes of a $u^{-4}$ News Tail):** Proof that, **assuming Sachs peeling, settling to a final subextremal Kerr state $(M_f, a_f)$, and a term-by-term differentiable late-time power-law expansion of the shear**, a $u^{-4}$ news asymptotic $N(u,\theta) = -3 c_3(\theta) u^{-4} + O(u^{-4-\delta})$ generates an explicit logarithmic divergence in $\Psi_0^1(u,\theta)$ with exact rational eigenvalue $\Lambda_\ell^{\mathrm{NP}} = -\frac{1}{16}\frac{(\ell+3)!}{(\ell-3)!}$ ($0$ at $\ell = 2$, $-45$ at $\ell = 3$, $-315$ at $\ell = 4$, $-1260$ at $\ell = 5$). Hence, **if in addition $\Psi_0^1$ stays bounded as $u \to \infty$**, $(c_3)_{\ell,m} = 0$ for all $\ell \ge 3$: under these hypotheses a $u^{-4}$ news tail can only be quadrupolar ($\ell = 2$).
4. **Theorem 4 (Exact Multipole Tail Hierarchy $F_k^{(\ell)}$, Quadrupole Limit-Interchange Criterion, and Explicit $O(r^{-5})$-Sourced Counterexample):** Complete analysis of the exact wave-zone solutions $F_k^{(\ell)}(u, v)$ of $\mathcal{L}_\ell \phi = (\partial_u\partial_v + \frac{\ell(\ell+1)}{(v-u)^2})\phi = 0$, proving $[r^{-(\ell+1)}] F_0^{(\ell)} = (-1)^{\ell+1} 2^{-(\ell+1)} \binom{2\ell+1}{\ell+1}$ ($-5/4$ at $\ell = 2$) is a nonzero $u$-independent constant while $[r^{-(\ell+1)}] F_k^{(\ell)} \equiv 0$ for all $k \ge 1$; establishing the extraction identity $c_0 = -\frac{4}{5}\lim_{u\to\infty}[r^{-3}]\Phi_{2,m}$ and, **under explicit remainder bounds at null infinity** ($R_K|_{\mathscr{I}^+} = O(u^{-4})$, $\partial_u R_K|_{\mathscr{I}^+} = O(u^{-5})$), the bounds $\Phi|_{\mathscr{I}^+} = O(u^{-4})$ and news $O(u^{-5})$ when $c_0 = 0$; and constructing an explicit smooth wave-zone function $W(u, r) = F_0^{(2)}(u, r) + \frac{5}{4}(r+u)^{-3}$ with $[r^{-3}]W \equiv 0$ yet $\lim_{r\to\infty} W = u^{-3}$ (news $\sim -3 u^{-4}$), sourced by an explicit $O(r^{-5})$ inhomogeneous term $S(u, r) = \frac{15}{4(r+u)^5} + \frac{15}{8 r^2(r+u)^3} = \frac{45}{8 r^5} + O(r^{-6})$, which shows that the remainder bounds cannot be dropped. The profiles $F_0^{(2)}, F_1^{(2)}$ and the coefficients $-5/4$, $0$ are taken from #7223 and arXiv:2612.11693; the general-$\ell$ formulas and $W$ are added here.
5. **Theorem 5 (Teukolsky--Starobinsky Positivity and Quadratic Angular Selection Rules):** Exact zero- and finite-frequency Teukolsky--Starobinsky constants ($|C_{2,m}(0)|^2 = 576$, $|C_{3,m}(0)|^2 = 14400$, $|C_{4,m}(0)|^2 = 129600$), exact rational Gaunt integrals for quadratic $\ell = 2 \times \ell = 2 \to \ell \in \{0, 2, 3, 4\}$ mode coupling ($16/15, -32/105, 0, 16/315$), and Remark 5.3, which restates the threshold under (H1)--(H3); it is a reformulation, not a reduction (Revision 3).

The algebraic, harmonic, multipole, and asymptotic identities below are checked in exact rational arithmetic (`fractions.Fraction`, no floats, no `math` import) by `verify_certificate.py` (`18/18` positive checks, `16/16` negative controls); the analytic steps (limits, integrations, and the use of the hypotheses) are checked only by the written proofs.

---

## 2. Theorem 1: BMS Frame Invariance and Nonlinear Bondi--Sachs Hierarchy

### Conventions
We use the Newman--Penrose (NP) normalization of the spin-weight raising and lowering operators $\eth_{\mathrm{NP}}, \eth'_{\mathrm{NP}}$ on the unit round 2-sphere $(S^2, \mathring q)$, related to the Goldberg et al. operators by $\eth_{\mathrm{NP}} = \frac{1}{\sqrt{2}}\eth$ and $\eth'_{\mathrm{NP}} = \frac{1}{\sqrt{2}}\eth'$. On orthonormal spin-weighted spherical harmonics $ {}_s Y_{\ell, m}$ ($\ell \ge |s|$, $|m| \le \ell$),
$$\eth_{\mathrm{NP}}({}_s Y_{\ell, m}) = +\sqrt{\frac{(\ell - s)(\ell + s + 1)}{2}}\,{}_{s+1} Y_{\ell, m}, \qquad \eth'_{\mathrm{NP}}({}_s Y_{\ell, m}) = -\sqrt{\frac{(\ell + s)(\ell - s + 1)}{2}}\,{}_{s-1} Y_{\ell, m}.$$
Consequently,
$$\eth'_{\mathrm{NP}}\eth_{\mathrm{NP}}({}_s Y_{\ell, m}) = -\frac{(\ell - s)(\ell + s + 1)}{2}\,{}_s Y_{\ell, m}, \qquad \eth_{\mathrm{NP}}\eth'_{\mathrm{NP}}({}_s Y_{\ell, m}) = -\frac{(\ell + s)(\ell - s + 1)}{2}\,{}_s Y_{\ell, m},$$
and the commutator identity
$$[\eth'_{\mathrm{NP}}, \eth_{\mathrm{NP}}]\,\eta = s\,\eta$$
holds for every smooth spin-weight-$s$ field $\eta$ on $S^2$. For any smooth spin-weight-$(s+1)$ field $f$ and spin-weight-$s$ field $g$, integration by parts on $(S^2, \mathring q)$ gives
$$\oint_{S^2} \bar g\, (\eth'_{\mathrm{NP}} f)\, d\Omega = -\oint_{S^2} \overline{(\eth_{\mathrm{NP}} g)}\, f\, d\Omega.$$

### Statement of Theorem 1
**(a) Exact BMS invariance.** Let $N_{AB}(u, \theta)$ be a continuous Bondi news tensor on $\{u \in \mathbb{R},\ \theta \in S^2\}$ vanishing for $u < u_0$. Under any BMS transformation consisting of a supertranslation $\alpha \in C^\infty(S^2)$ and a proper orthochronous Lorentz transformation $\Phi \in \mathrm{PSL}(2, \mathbb{C})$ with velocity $\mathbf{v} \in \mathbb{R}^3$, $v := |\mathbf{v}| < 1$, Lorentz factor $\gamma = (1 - v^2)^{-1/2}$, and conformal factor
$$\Omega(\theta) = \frac{1}{\gamma(1 - \mathbf{v}\cdot \hat n(\theta))} \in \left[\sqrt{\frac{1-v}{1+v}},\ \sqrt{\frac{1+v}{1-v}}\right],$$
the transformed Bondi retarded time and news norm satisfy
$$u' = \Omega(\theta)\,(u - \alpha(\theta)), \qquad |N'(u', \Phi(\theta))|_{\mathring q} = \Omega(\theta)^{-2}\, |N(u, \theta)|_{\mathring q}.$$
Therefore, for every real exponent $p \ge 2$ (in particular $p = 4$ and $p = 5$):
1. $\lim_{u\to\infty} u^p |N|(u) = 0 \iff \lim_{u'\to\infty} (u')^p |N'|(u') = 0$.
2. $\limsup_{u\to\infty} u^p |N|(u) > 0 \iff \limsup_{u'\to\infty} (u')^p |N'|(u') > 0$, with the sharp bilateral distortion bounds
$$\left(\frac{1 - v}{1 + v}\right)^{(p-2)/2} \le \frac{\limsup_{u'\to\infty} (u')^p |N'|(u')}{\limsup_{u\to\infty} u^p |N|(u)} \le \left(\frac{1 + v}{1 - v}\right)^{(p-2)/2}.$$
At $p = 4$, the bounds are $\frac{1-v}{1+v}$ and $\frac{1+v}{1-v}$; under pure rotations ($v = 0$) and arbitrary supertranslations, the ratio is identically $1$.

**(b) Exact nonlinear vacuum Bondi--Sachs / Newman--Penrose hierarchy.** Assume the vacuum metric admits a Bondi--Sachs chart with Sachs peeling as $r \to \infty$:
$$\Psi_k = \frac{\Psi_k^0(u, \theta)}{r^{5-k}} + \frac{\Psi_k^1(u, \theta)}{r^{6-k}} + O(r^{-(7-k)}) \quad (k = 0, \dots, 4), \qquad \sigma = \frac{\sigma^0(u, \theta)}{r^2} + O(r^{-4}),$$
where the complex asymptotic shear $\sigma^0$ encodes $C_{AB}$ (with $N = \partial_u \sigma^0$, $|N| \asymp |\partial_u \sigma^0|$), and the $r^{-3}$ coefficient $\sigma^1$ vanishes identically by the Bondi determinant condition $\det(g_{AB}) = r^4 \det(\mathring q_{AB})$. Then the vacuum Newman--Penrose Bianchi identities reduce on $\mathscr{I}^+$ to the exact nonlinear system
$$\Psi_4^0 = -\partial_u^2 \bar\sigma^0, \qquad \Psi_3^0 = -\eth_{\mathrm{NP}} \partial_u \bar\sigma^0,$$
$$\partial_u \Psi_2^0 = \eth_{\mathrm{NP}} \Psi_3^0 + \sigma^0 \Psi_4^0, \qquad \partial_u \Psi_1^0 = \eth_{\mathrm{NP}} \Psi_2^0 + 2\sigma^0 \Psi_3^0, \qquad \partial_u \Psi_0^0 = \eth_{\mathrm{NP}} \Psi_1^0 + 3\sigma^0 \Psi_2^0,$$
and at subleading order $r^{-6}$ in $\Psi_0$:
$$\partial_u \Psi_0^1 = -\eth'_{\mathrm{NP}}\!\left(\eth_{\mathrm{NP}} \Psi_0^0 + 4\,\sigma^0 \Psi_1^0\right).$$
Moreover, the Bondi mass $M_B(u) := -\frac{1}{4\pi}\oint_{S^2} \operatorname{Re}(\Psi_2^0 + \sigma^0 \partial_u \bar\sigma^0)\,d\Omega$ obeys the exact monotone mass-loss law
$$\frac{dM_B}{du} = -\frac{1}{4\pi}\oint_{S^2} |\partial_u \sigma^0|^2\, d\Omega \le 0.$$

### Proof of Theorem 1
**(a)** Set $\Omega_{\min} := \sqrt{\frac{1-v}{1+v}}$ and $\Omega_{\max} := \sqrt{\frac{1+v}{1-v}}$, noting $\Omega_{\min}\Omega_{\max} = 1$ since $\frac{1-v^2}{(1\mp v)^2} = \frac{1\pm v}{1\mp v}$. Let $A := \sup_{S^2} |\alpha| < \infty$. For any $(u', \theta') = (\Omega(\theta)(u - \alpha(\theta)), \Phi(\theta))$ with $u' > \Omega_{\max} A$, we have $u = u'/\Omega(\theta) + \alpha(\theta) > 0$ and
$$(u')^p |N'(u', \theta')|_{\mathring q} = \Omega(\theta)^{p-2}\, (u - \alpha(\theta))^p\, |N(u, \theta)|_{\mathring q} = \Omega(\theta)^{p-2}\left(1 - \frac{\alpha(\theta)}{u}\right)^p u^p |N(u, \theta)|_{\mathring q}.$$
Since $u \to \infty$ uniformly in $\theta$ as $u' \to \infty$ (because $u \ge u'/\Omega_{\max} - A$), we have $(1 - \alpha(\theta)/u)^p \to 1$ uniformly on $S^2$. For $p \ge 2$, $\Omega_{\min}^{p-2} \le \Omega(\theta)^{p-2} \le \Omega_{\max}^{p-2}$. Taking $\sup_{\theta' \in S^2}$ and then $\limsup_{u' \to \infty}$ yields
$$\Omega_{\min}^{p-2} \limsup_{u\to\infty} u^p |N|(u) \le \limsup_{u'\to\infty} (u')^p |N'|(u') \le \Omega_{\max}^{p-2} \limsup_{u\to\infty} u^p |N|(u),$$
which gives both equivalences and the sharp bilateral bounds (attained when the late-time news is concentrated at the apex $\mathbf{v}\cdot\hat n = \pm v$).

**(b)** In the Bondi--Sachs null tetrad $(l, n, m, \bar m)$ with $l = \partial_r$, $n = \partial_u - \frac{1}{2}\partial_r + O(r^{-1})$, and $\delta = r^{-1}\eth_{\mathrm{NP}} - \sigma^0 r^{-2}\eth'_{\mathrm{NP}} + O(r^{-3})$, the spin coefficients satisfy $\kappa = \epsilon = 0$, $\rho = -r^{-1} + O(r^{-3})$, $\sigma = \sigma^0 r^{-2} + O(r^{-4})$, $\mu = -(2r)^{-1} + O(r^{-2})$, $\gamma = O(r^{-2})$, $\lambda = (\partial_u \bar\sigma^0) r^{-1} + O(r^{-2})$, and $\tau = (\eth'_{\mathrm{NP}}\sigma^0) r^{-2} + O(r^{-3})$ (in the standard Newman--Unti / Newman--Penrose Bondi frame).
Expanding the radial Bianchi identities (B1) $D\Psi_1 - \delta'\Psi_0 = 4\rho\Psi_1 + (\pi - 4\alpha)\Psi_0$ at $r^{-6}$ and (B2) $D\Psi_2 - 3\rho\Psi_2 = (\delta' + 2\pi - 2\alpha)\Psi_1 - \lambda\Psi_0$ at $r^{-5}$ gives:
$$(-5 + 4)\Psi_1^1 = \eth'_{\mathrm{NP}} \Psi_0^0 \implies \Psi_1^1 = -\eth'_{\mathrm{NP}}\Psi_0^0, \qquad (-4 + 3)\Psi_2^1 = \eth'_{\mathrm{NP}}\Psi_1^0 \implies \Psi_2^1 = -\eth'_{\mathrm{NP}}\Psi_1^0.$$
Expanding the $\Delta$-Bianchi identities at leading order yields the standard hierarchy $\partial_u \Psi_k^0 = \eth_{\mathrm{NP}} \Psi_{k+1}^0 + (3-k)\sigma^0 \Psi_{k+2}^0$ for $k = 0, 1, 2$ together with $\Psi_3^0 = -\eth_{\mathrm{NP}}\partial_u \bar\sigma^0$ and $\Psi_4^0 = -\partial_u^2\bar\sigma^0$.
At subleading order $r^{-6}$ in (B5), $\Delta\Psi_0 - \delta\Psi_1 = (4\gamma - \mu)\Psi_0 - (4\tau + 2\beta)\Psi_1 + 3\sigma\Psi_2$:
- From $\Delta\Psi_0 + \mu\Psi_0$: $\partial_u \Psi_0^1 - \frac{1}{2}(-5)\Psi_0^0 - \frac{1}{2}\Psi_0^0 = \partial_u \Psi_0^1 + 2\Psi_0^0$.
- From $-\delta\Psi_1$: $-\eth_{\mathrm{NP}}\Psi_1^1 + \sigma^0 \eth'_{\mathrm{NP}}\Psi_1^0 = +\eth_{\mathrm{NP}}\eth'_{\mathrm{NP}}\Psi_0^0 + \sigma^0\eth'_{\mathrm{NP}}\Psi_1^0$.
- From $3\sigma\Psi_2$: $3\sigma^0 \Psi_2^1 = -3\sigma^0 \eth'_{\mathrm{NP}}\Psi_1^0$.
- From $-4\tau\Psi_1$: $-4(\eth'_{\mathrm{NP}}\sigma^0)\Psi_1^0$.

Moving all non-$\partial_u\Psi_0^1$ terms to the right-hand side gives
$$\partial_u \Psi_0^1 = -(\eth_{\mathrm{NP}}\eth'_{\mathrm{NP}} + 2)\Psi_0^0 - 4\sigma^0(\eth'_{\mathrm{NP}}\Psi_1^0) - 4(\eth'_{\mathrm{NP}}\sigma^0)\Psi_1^0.$$
By the spin-weight-$+2$ commutator $[\eth'_{\mathrm{NP}}, \eth_{\mathrm{NP}}]\Psi_0^0 = 2\Psi_0^0$, we have $\eth_{\mathrm{NP}}\eth'_{\mathrm{NP}} + 2 = \eth'_{\mathrm{NP}}\eth_{\mathrm{NP}}$. Combining the two nonlinear terms by the Leibniz rule for $\eth'_{\mathrm{NP}}$ yields
$$\partial_u \Psi_0^1 = -\eth'_{\mathrm{NP}}\!\left(\eth_{\mathrm{NP}}\Psi_0^0 + 4\,\sigma^0\Psi_1^0\right).$$
Finally, substituting $\Psi_3^0 = -\eth_{\mathrm{NP}}\partial_u\bar\sigma^0$ and $\Psi_4^0 = -\partial_u^2\bar\sigma^0$ into $\partial_u(\Psi_2^0 + \sigma^0\partial_u\bar\sigma^0) = -\eth_{\mathrm{NP}}^2\partial_u\bar\sigma^0 + |\partial_u\sigma^0|^2$ and integrating over $S^2$ (where $\oint_{S^2} \eth_{\mathrm{NP}}^2(\cdot)\,d\Omega = 0$) gives $\frac{dM_B}{du} = -\frac{1}{4\pi}\oint_{S^2}|\partial_u\sigma^0|^2\,d\Omega \le 0$. $\square$

---

## 3. Theorem 2: Exact Nonlinear Conservation and Kerr Vanishing of the Ten Newman--Penrose Constants on $\mathcal{D}_R(b)$

### Statement of Theorem 2
Define the five complex (ten real) Newman--Penrose constants on each Bondi cut $u = \mathrm{const}$ of $\mathscr{I}^+$ by
$$G_m(u) := \oint_{S^2} \Psi_0^1(u, \theta)\,{}_{2}\bar Y_{2,m}(\theta)\,d\Omega, \qquad m \in \{-2, -1, 0, 1, 2\}.$$
1. **(Exact nonlinear conservation)** Under the Bondi--Sachs peeling assumptions of Theorem 1(b),
$$\partial_u G_m(u) \equiv 0 \qquad \forall\, m \in \{-2, -1, 0, 1, 2\},$$
identically in full nonlinear vacuum general relativity, even in the presence of arbitrary gravitational radiation ($\partial_u\sigma^0 \ne 0$) and permanent Christodoulou memory ($\sigma^0(\infty) \ne \sigma^0(-\infty)$).
2. **(Exact 3D translation invariance and Kerr vanishing)** For any stationary asymptotically flat vacuum spacetime with Geroch--Hansen monopole mass $M$, complex mass-current dipole $C_a$, and symmetric trace-free complex quadrupole $Q_{ab}$ (in Cartesian coordinates), the Newman--Penrose constants are encoded by the symmetric trace-free complex tensor (Bäckdahl 2009)
$$I_{ab} := 3\,\mathrm{STF}(C_a C_b) - M Q_{ab} = 3\left(C_a C_b - \frac{1}{3}\delta_{ab}\sum_{c=1}^3 C_c^2\right) - M Q_{ab}.$$
Under any spatial origin shift $T = (T_x, T_y, T_z) \in \mathbb{R}^3$,
$$C'_a = C_a - \frac{1}{2}M T_a, \qquad Q'_{ab} = Q_{ab} - 3\,\mathrm{STF}(T_a C_b) + \frac{3}{4}M\,\mathrm{STF}(T_a T_b),$$
the tensor $I_{ab}$ is **identically invariant**: $I'_{ab} = I_{ab}$. In particular, for every Kerr spacetime with parameters $b = (M, a)$ ($C_z = iMa$, $C_x = C_y = 0$, $Q_{zz} = -2Ma^2$, $Q_{xx} = Q_{yy} = Ma^2$, off-diagonals zero),
$$I_{ab}^{\mathrm{Kerr}} \equiv 0 \implies G_m^{\mathrm{Kerr}} = 0 \qquad \forall\, m \in \{-2, -1, 0, 1, 2\}.$$
3. **(Consequence for `PC-90868` data $\mathcal{D}_R(b)$ and contrast with Brill--Lindquist data)** For every restricted data set $(\gamma, k) \in \mathcal{D}_R(b)$ whose development admits Bondi--Sachs peeling on $\{u < u_*\}$, since the spacetime coincides with Kerr for $u < u_0$, we have $G_m(u) = G_m^{\mathrm{Kerr}} = 0$ for all $u < u_*$ and all $m \in \{-2, \dots, 2\}$. By contrast, for time-symmetric two-black-hole Brill--Lindquist data of masses $m_1, m_2 > 0$ separated by $d > 0$ along the $z$-axis ($M = m_1 + m_2$, $C_a = 0$ in the center-of-mass frame, $Q_{zz} = \frac{2 m_1 m_2 d^2}{m_1 + m_2} > 0$), $I_{zz} = -M Q_{zz} = -2 m_1 m_2 d^2 \ne 0$, so $G_0 \ne 0$.

### Proof of Theorem 2
1. Differentiating $G_m(u)$ under the integral sign and substituting Theorem 1(b) gives
$$\partial_u G_m(u) = -\oint_{S^2} {}_{2}\bar Y_{2,m}\,\eth'_{\mathrm{NP}}\!\left(\eth_{\mathrm{NP}}\Psi_0^0 + 4\sigma^0\Psi_1^0\right) d\Omega = +\oint_{S^2} \overline{\eth_{\mathrm{NP}}({}_{2}Y_{2,m})}\left(\eth_{\mathrm{NP}}\Psi_0^0 + 4\sigma^0\Psi_1^0\right) d\Omega.$$
Since $\eth_{\mathrm{NP}}({}_{2}Y_{2,m}) = \sqrt{\frac{(2-2)(2+2+1)}{2}}\,{}_{3}Y_{2,m} = 0$, the integrand vanishes identically and $\partial_u G_m(u) \equiv 0$.
2. Expanding $3\,\mathrm{STF}(C'_a C'_b) - M Q'_{ab}$ under $C'_a = C_a - \frac{1}{2}M T_a$ and $Q'_{ab} = Q_{ab} - 3\,\mathrm{STF}(T_a C_b) + \frac{3}{4}M\,\mathrm{STF}(T_a T_b)$ yields
$$3\,\mathrm{STF}(C'_a C'_b) = 3\,\mathrm{STF}(C_a C_b) - 3M\,\mathrm{STF}(T_a C_b) + \frac{3}{4}M^2\,\mathrm{STF}(T_a T_b),$$
$$M Q'_{ab} = M Q_{ab} - 3M\,\mathrm{STF}(T_a C_b) + \frac{3}{4}M^2\,\mathrm{STF}(T_a T_b).$$
Subtracting the two lines cancels every $T$-dependent term identically, giving $I'_{ab} = I_{ab}$.
For Kerr $(M, a)$: $\sum_c C_c^2 = C_z^2 = -M^2 a^2$, so
$$I_{zz}^{\mathrm{Kerr}} = 3\left(C_z^2 - \frac{1}{3}C_z^2\right) - M Q_{zz} = 2 C_z^2 - M Q_{zz} = 2(-M^2 a^2) - M(-2 M a^2) = 0,$$
$$I_{xx}^{\mathrm{Kerr}} = I_{yy}^{\mathrm{Kerr}} = 3\left(0 - \frac{1}{3}C_z^2\right) - M Q_{xx} = -(-M^2 a^2) - M(M a^2) = 0,$$
and all off-diagonal components vanish trivially. (In axisymmetry, $G_0 = 2\sqrt{30\pi}\,I_{zz} = 2\sqrt{30\pi}(2 C_z^2 - M Q_{zz})$, recovering Bäckdahl's formula.)
3. For $(\gamma, k) \in \mathcal{D}_R(b)$, the domain of dependence of $\{\varrho \ge R\}$ is isometric to Kerr $g_b$, so $G_m(u) = G_m^{\mathrm{Kerr}} = 0$ for all $u < u_0$. By part 1, $G_m(u) = 0$ for all $u < u_*$. For Brill--Lindquist data, $I_{zz} = -M Q_{zz} = -2 m_1 m_2 d^2 \ne 0$. $\square$

---

## 4. Theorem 3: Conditional Nonlinear Logarithmic Obstruction for the $\ell \ge 3$ Modes of a $u^{-4}$ News Tail

### Lemma 3.1 (Kerr Bondi-Frame Purity of $\Psi_0^{0,\mathrm{Kerr}}$)
For any Kerr spacetime $(M_f, a_f)$, in its rest-frame Bondi--Sachs null tetrad, $\sigma^{0,\mathrm{Kerr}} = 0$, $\Psi_2^{0,\mathrm{Kerr}} = -M_f$ (pure $\ell = 0$), $\Psi_1^{0,\mathrm{Kerr}} \propto i M_f a_f \sin\theta$ (pure $\ell = 1$, $s = +1$), and $\Psi_0^{0,\mathrm{Kerr}} \propto M_f a_f^2 \sin^2\theta$ (pure $\ell = 2$, $s = +2$). In particular,
$$\eth_{\mathrm{NP}}\Psi_1^{0,\mathrm{Kerr}} = 0, \qquad \eth_{\mathrm{NP}}\Psi_0^{0,\mathrm{Kerr}} = 0.$$

*Proof.* In the Kinnersley tetrad, Kerr is Petrov type D with $\Psi_0 = \Psi_1 = \Psi_3 = \Psi_4 = 0$ and $\Psi_2 = -M_f/(r - i a_f \cos\theta)^3 = -M_f r^{-3} + O(r^{-4})$. Passing to the Bondi--Sachs outgoing null congruence requires a null rotation $l' = l + \bar B m + B\bar m + |B|^2 n$ with $B = \frac{i a_f \sin\theta}{\sqrt{2}\,r} + O(r^{-2})$. By the Weyl scalar transformation law, $\Psi_1' = 3 B \Psi_2 + O(r^{-5}) \propto i M_f a_f \sin\theta\, r^{-4}$ and $\Psi_0' = 6 B^2 \Psi_2 + O(r^{-6}) \propto M_f a_f^2 \sin^2\theta\, r^{-5}$. Since $ {}_2 Y_{\ell, 0}(\theta) \propto (1 - x^2) P''_\ell(x)$ ($x = \cos\theta$), the overlap $\int_{-1}^1 (1 - x^2)^2 P''_\ell(x)\,dx$ vanishes identically for all $\ell \ge 3$ (by integrating by parts twice and using orthogonality of $P_\ell$ to degree-$2$ polynomials). Hence $\Psi_0^{0,\mathrm{Kerr}}$ is strictly pure $\ell = 2$, so $\eth_{\mathrm{NP}}\Psi_0^{0,\mathrm{Kerr}} = 0$, and similarly $\Psi_1^{0,\mathrm{Kerr}}$ is pure $\ell = 1$, so $\eth_{\mathrm{NP}}\Psi_1^{0,\mathrm{Kerr}} = 0$. $\square$

### Statement of Theorem 3
*Hypotheses (Revision 2: this theorem is conditional).* Let $(M, g)$ be a vacuum Bondi--Sachs spacetime satisfying the peeling assumptions of Theorem 1(b) on $\{u < \infty\}$ and settling down in its final Kerr rest frame ($\sigma^0 \to 0$, $\Psi_2^0 \to -M_f$, $\Psi_1^0 \to \Psi_1^{0,\mathrm{Kerr}}$, $\Psi_0^0 \to \Psi_0^{0,\mathrm{Kerr}}$ as $u \to \infty$) to a subextremal Kerr black hole $(M_f, a_f)$. Suppose the asymptotic shear admits a late-time power-law expansion (for some real $p > 2$ and $\delta > 0$)
$$\sigma^0(u, \theta) = \frac{c_p(\theta)}{u^p} + O(u^{-p-\delta}), \qquad N(u, \theta) = \partial_u \sigma^0(u, \theta) = -\frac{p\,c_p(\theta)}{u^{p+1}} + O(u^{-p-1-\delta}),$$
differentiable term-by-term in $u$ and $\theta$ (with $c_p \in C^\infty(S^2)$ expanded as $c_p(\theta) = \sum_{\ell \ge 2}\sum_{m=-\ell}^{\ell} c_{p;\ell,m}\,{}_2 Y_{\ell,m}(\theta)$). Then:
1. **(Exact nonlinear Bianchi cascade)** As $u \to \infty$,
$$\Psi_3^0 = p\,\eth_{\mathrm{NP}}\bar c_p\, u^{-(p+1)} + O(u^{-p-1-\delta}), \qquad \Psi_2^0 = -M_f - \eth_{\mathrm{NP}}^2 \bar c_p\, u^{-p} + O(u^{-p-\delta}),$$
$$\Psi_1^0 = \Psi_1^{0,\mathrm{Kerr}} + \frac{1}{p-1}\eth_{\mathrm{NP}}^3 \bar c_p\, u^{-(p-1)} + O(u^{-(p-1)-\delta}),$$
$$\Psi_0^0 = \Psi_0^{0,\mathrm{Kerr}} - \frac{1}{(p-1)(p-2)}\eth_{\mathrm{NP}}^4 \bar c_p\, u^{-(p-2)} + O(u^{-(p-2)-\delta}),$$
where every nonlinear term ($\sigma^0 \Psi_4^0 = O(u^{-2p-2})$, $2\sigma^0 \Psi_3^0 = O(u^{-2p-1})$, $3\sigma^0 \Psi_2^0 = O(u^{-p})$, and $-4\eth'_{\mathrm{NP}}(\sigma^0\Psi_1^0) = O(u^{-p})$) is strictly subleading for all $p > 2$.
2. **(Critical $p = 3$ logarithmic obstruction)** At the `PC-90868` threshold $p = 3$ ($N \sim -3 c_3 u^{-4}$), integrating $\partial_u \Psi_0^1 = -\eth'_{\mathrm{NP}}\eth_{\mathrm{NP}}\Psi_0^0 - 4\eth'_{\mathrm{NP}}(\sigma^0\Psi_1^0)$ yields, for $u \ge u_1$,
$$\Psi_0^1(u, \theta) = \Psi_0^1(u_1, \theta) + \left(\sum_{\ell \ge 3}\sum_{m=-\ell}^{\ell} \Lambda_\ell^{\mathrm{NP}}\,(-1)^m \bar c_{3;\ell,m}\,{}_2 Y_{\ell,-m}(\theta)\right)\ln u + O(1),$$
where the exact obstruction eigenvalue is
$$\Lambda_\ell^{\mathrm{NP}} = -\frac{1}{16}\frac{(\ell + 3)!}{(\ell - 3)!} = \begin{cases} 0 & (\ell = 2), \\ -45 & (\ell = 3), \\ -315 & (\ell = 4), \\ -1260 & (\ell = 5), \\ < 0 & (\forall\,\ell \ge 3). \end{cases}$$
Consequently, **if in addition $\Psi_0^1(u, \theta)$ remains bounded on $S^2$ as $u \to \infty$, then $(c_3)_{\ell, m} = 0$ identically for every $\ell \ge 3$ and $|m| \le \ell$**: under the hypotheses of this theorem and this boundedness, a $u^{-4}$ news tail is pure quadrupole ($\ell = 2$). Conversely, if $c_{3;\ell,m} = 0$ for all $\ell \ge 3$, the $\ln u$ term vanishes and $\Psi_0^1$ stays bounded. So, **under the hypotheses of this theorem, bounded $\Psi_0^1$ is equivalent to the vanishing of all $\ell \ge 3$ modes of $c_3$** (Revision 3: stated as an equivalence; this is why Remark 5.3 is not a reduction). Without the boundedness of $\Psi_0^1$ no conclusion on the $\ell \ge 3$ modes is drawn, and without the expansion hypothesis (whose validity is open, Section 7) the theorem says nothing about the actual late-time news.
3. **(Exact criticality of $p = 3$ vs. $p = 4$)** For $2 < p < 3$ ($N$ slower than $u^{-4}$), any nonzero $\ell \ge 3$ mode in $c_p$ forces an algebraic blowup $\Psi_0^1 \sim u^{3-p}$. For $p = 4$ (Price's law, $N \sim u^{-5}$), $\partial_u \Psi_0^1 = O(u^{-2})$ is integrable on $[u_1, \infty)$, so $\Psi_0^1(u, \theta)$ converges to a finite limit as $u \to \infty$ with zero obstruction for all $\ell \ge 2$.

### Proof of Theorem 3
1. Substituting $\sigma^0 = c_p u^{-p} + O(u^{-p-\delta})$ into Theorem 1(b):
- $\Psi_4^0 = -\partial_u^2 \bar\sigma^0 = -p(p+1)\bar c_p u^{-(p+2)} + O(u^{-p-2-\delta})$ and $\Psi_3^0 = -\eth_{\mathrm{NP}}\partial_u \bar\sigma^0 = +p\,\eth_{\mathrm{NP}}\bar c_p u^{-(p+1)} + O(u^{-p-1-\delta})$.
- $\partial_u \Psi_2^0 = \eth_{\mathrm{NP}}\Psi_3^0 + \sigma^0\Psi_4^0 = p\,\eth_{\mathrm{NP}}^2\bar c_p u^{-(p+1)} + O(u^{-p-1-\delta})$ since $2p + 2 > p + 1$ for $p > 2$. Integrating from $u = \infty$ with $\Psi_2^0(\infty) = -M_f$ gives $\Psi_2^0 = -M_f - \eth_{\mathrm{NP}}^2\bar c_p u^{-p} + O(u^{-p-\delta})$.
- $\partial_u \Psi_1^0 = \eth_{\mathrm{NP}}\Psi_2^0 + 2\sigma^0\Psi_3^0 = -\eth_{\mathrm{NP}}^3\bar c_p u^{-p} + O(u^{-p-\delta})$ since $\eth_{\mathrm{NP}}(-M_f) = 0$ and $2p + 1 > p$. Integrating from $u = \infty$ gives $\Psi_1^0 = \Psi_1^{0,\mathrm{Kerr}} + \frac{1}{p-1}\eth_{\mathrm{NP}}^3\bar c_p u^{-(p-1)} + O(u^{-(p-1)-\delta})$.
- $\partial_u \Psi_0^0 = \eth_{\mathrm{NP}}\Psi_1^0 + 3\sigma^0\Psi_2^0 = \frac{1}{p-1}\eth_{\mathrm{NP}}^4\bar c_p u^{-(p-1)} + O(u^{-(p-1)-\delta})$ since $\eth_{\mathrm{NP}}\Psi_1^{0,\mathrm{Kerr}} = 0$ by Lemma 3.1 and $3\sigma^0\Psi_2^0 = -3M_f c_p u^{-p}$ decays strictly faster than $u^{-(p-1)}$ (for $\delta' = \min(\delta, 1)$). Integrating from $u = \infty$ gives $\Psi_0^0 = \Psi_0^{0,\mathrm{Kerr}} - \frac{1}{(p-1)(p-2)}\eth_{\mathrm{NP}}^4\bar c_p u^{-(p-2)} + O(u^{-(p-2)-\delta'})$.
2. Substituting into $\partial_u \Psi_0^1 = -\eth'_{\mathrm{NP}}\eth_{\mathrm{NP}}\Psi_0^0 - 4\eth'_{\mathrm{NP}}(\sigma^0\Psi_1^0)$ and using $\eth_{\mathrm{NP}}\Psi_0^{0,\mathrm{Kerr}} = 0$ (Lemma 3.1) together with $\sigma^0\Psi_1^0 = O(u^{-p})$ ($p > p - 2$), we obtain
$$\partial_u \Psi_0^1 = +\frac{1}{(p-1)(p-2)}\,\eth'_{\mathrm{NP}}\eth_{\mathrm{NP}}\,\eth_{\mathrm{NP}}^4 \bar c_p\, u^{-(p-2)} + O(u^{-(p-2)-\delta'}).$$
Using $\overline{{}_2 Y_{\ell, m}} = (-1)^m {}_{-2}Y_{\ell, -m}$, the eigenvalues
$$\eth_{\mathrm{NP}}^4({}_{-2}Y_{\ell,-m}) = \frac{1}{4}(\ell-1)\ell(\ell+1)(\ell+2)\,{}_2 Y_{\ell,-m}, \qquad \eth'_{\mathrm{NP}}\eth_{\mathrm{NP}}({}_2 Y_{\ell,-m}) = -\frac{1}{2}(\ell-2)(\ell+3)\,{}_2 Y_{\ell,-m}$$
multiply at $p = 3$ (where $\frac{1}{(p-1)(p-2)} = \frac{1}{2}$) to
$$\Lambda_\ell^{\mathrm{NP}} = \frac{1}{2}\cdot\left(-\frac{(\ell-2)(\ell+3)}{2}\right)\cdot\left(\frac{(\ell-1)\ell(\ell+1)(\ell+2)}{4}\right) = -\frac{1}{16}\frac{(\ell+3)!}{(\ell-3)!}.$$
Integrating $u^{-1}$ from $u_1$ to $u$ yields the $\ln u$ term; orthogonality of $\{{}_2 Y_{\ell,-m}\}$ implies boundedness of $\Psi_0^1(u,\cdot)$ as $u \to \infty$ forces $\Lambda_\ell^{\mathrm{NP}} \bar c_{3;\ell,m} = 0$, hence $c_{3;\ell,m} = 0$ for all $\ell \ge 3$. Conversely, if $c_{3;\ell,m} = 0$ for all $\ell \ge 3$, the coefficient of $u^{-1}$ vanishes (it has no $\ell = 2$ part, since $\Lambda_2^{\mathrm{NP}} = 0$), and the remainder $O(u^{-1-\delta'})$ is integrable on $[u_1, \infty)$, so $\Psi_0^1$ stays bounded.
3. Integrating $u^{-(p-2)}$ yields $u^{3-p}/(3-p)$ for $2 < p < 3$ and $-u^{-1} \in L^1([u_1,\infty))$ for $p = 4$. $\square$

---

## 5. Theorem 4: Exact Multipole Tail Hierarchy $F_k^{(\ell)}$, Quadrupole Limit-Interchange Criterion, and $O(r^{-5})$-Sourced Counterexample

Let $(u, v)$ be flat double-null coordinates with $v = u + 2r$ ($r = (v-u)/2 > 0$), and consider the exact multipole wave operator
$$\mathcal{L}_\ell := \partial_u \partial_v + \frac{\ell(\ell+1)}{(v-u)^2} \qquad (\ell \in \mathbb{Z}_{\ge 0}).$$

### Statement of Theorem 4
1. **(Exact fundamental tail hierarchy)** For every $\ell \ge 0$ and every integer $k \ge 0$, define
$$F_0^{(\ell)}(u, v) := \frac{(v - u)^{\ell+1}}{(u v)^{\ell+1}}, \qquad F_k^{(\ell)}(u, v) := \frac{(-1)^k}{(\ell+1)_k}\,\partial_t^k F_0^{(\ell)}(u, v),$$
where $\partial_t := \partial_u|_v + \partial_v|_u = \partial_u|_r$ and $(\ell+1)_k = \prod_{j=0}^{k-1}(\ell+1+j)$. In particular,
$$F_1^{(\ell)}(u, v) = F_0^{(\ell)}(u, v)\left(\frac{1}{u} + \frac{1}{v}\right).$$
Then every $F_k^{(\ell)}$ is an **exact solution** of $\mathcal{L}_\ell F_k^{(\ell)} \equiv 0$ on $\{u > 0,\ v > u\}$ with radiative limit at $\mathscr{I}^+$
$$\lim_{r \to \infty} F_k^{(\ell)}(u, r) = u^{-(\ell+1+k)}.$$
At $\ell = 2$, $F_0^{(2)}|_{\mathscr{I}^+} = u^{-3}$ (news $\sim -3 u^{-4}$) and $F_1^{(2)}|_{\mathscr{I}^+} = u^{-4}$ (Price's law, news $\sim -4 u^{-5}$).
2. **(Exact $1/r$ Laurent expansion and universal annihilation of the $r^{-(\ell+1)}$ charge for $k \ge 1$)** For fixed $u > 0$ and $2r > u$, $F_0^{(\ell)}(u, r)$ has the convergent expansion
$$F_0^{(\ell)}(u, r) = \sum_{j=0}^{\infty} \binom{-(\ell+1)}{j} \frac{u^{j-\ell-1}}{2^j\, r^j}.$$
Its $r^{-(\ell+1)}$ coefficient is the **nonzero $u$-independent constant**
$$[r^{-(\ell+1)}]\, F_0^{(\ell)}(u, r) = (-1)^{\ell+1} \frac{1}{2^{\ell+1}} \binom{2\ell+1}{\ell+1} = \begin{cases} -5/4 & (\ell = 2), \\ +35/16 & (\ell = 3), \\ -63/16 & (\ell = 4), \end{cases}$$
whereas for **every $k \ge 1$** and every $\ell \ge 0$,
$$[r^{-(\ell+1)}]\, F_k^{(\ell)}(u, r) \equiv 0 \qquad \forall\, u > 0.$$
3. **(Quadrupole Interchange-of-Limits Criterion; corrected in Revision 2)** Suppose a quadrupole wave-zone scalar $\Phi(u, r)$ admits on $\{u \ge u_1,\ r > u/2\}$ a decomposition $\Phi(u, r) = \sum_{k=0}^K c_k F_k^{(2)}(u, r) + R_K(u, r)$, where for each fixed $u$ the remainder $R_K(u, \cdot)$ has an asymptotic expansion in powers of $1/r$ through order $r^{-3}$, and
   - (i) $\lim_{u\to\infty} [r^{-3}] R_K(u, r) = 0$;
   - (ii) the limit $R_K^{\infty}(u) := \lim_{r \to \infty} R_K(u, r)$ exists and $R_K^{\infty}(u) = O(u^{-4})$ as $u \to \infty$;
   - (iii) $R_K^{\infty}$ is $C^1$ and $\partial_u R_K^{\infty}(u) = O(u^{-5})$ as $u \to \infty$.

   Write $\Phi^{\infty}(u) := \lim_{r\to\infty}\Phi(u, r)$ for the value at null infinity. Then:
   - (a) (uses (i) only) $c_0 = -\frac{4}{5}\lim_{u \to \infty} [r^{-3}]\,\Phi(u, r)$;
   - (b) (uses (i), (ii)) if $\lim_{u\to\infty}[r^{-3}]\Phi(u, r) = 0$, then $c_0 = 0$ and $\Phi^{\infty}(u) = O(u^{-4})$;
   - (c) (uses (i)--(iii)) under the hypothesis of (b), $\partial_u \Phi^{\infty}(u) = O(u^{-5})$.

   In the intended application, $\lim_{u\to\infty}[r^{-3}]\Phi = 0$ is the assumption that $[r^{-3}]\Phi$ is fixed by the Newman--Penrose constant $G_m$, which vanishes on $\mathcal{D}_R(b)$ under peeling (Theorem 2(3)); this link is the heuristic of #7223 and is assumed, not proved. Hypothesis (ii) cannot be dropped: with all $c_k = 0$ and $R_K = W$ from part 4, (i) holds and $c_0 = 0$, yet $\Phi^{\infty} = u^{-3}$ (this was the error in the first version, which stated the conclusion of (b) under (i) alone). Note also that (ii) with $c_0 = 0$ already contains the $\ell = 2$ decay; the content of part 3 is the identification of $c_0$ through the $r^{-3}$ coefficient, not a proof of the decay.
4. **(Explicit $O(r^{-5})$-sourced example showing that the remainder bound in part 3 cannot be dropped)** Define on $\{u > 0,\ r > 0\}$:
$$W(u, r) := F_0^{(2)}(u, r) + \frac{5}{4}\frac{1}{(r + u)^3}.$$
Then $W$ is smooth and satisfies:
- $\lim_{r \to \infty} W(u, r) = u^{-3}$ for every $u > 0$ (hence $\partial_u W|_{\mathscr{I}^+} = -3 u^{-4}$, violating $\lim_{u\to\infty} u^4 |N|(u) = 0$);
- $[r^{-3}]\, W(u, r) \equiv -\frac{5}{4} + \frac{5}{4} = 0$ identically for **every** $u > 0$;
- $W$ solves the inhomogeneous quadrupole wave equation $\mathcal{L}_2 W = S(u, r)$ with exact strictly positive source
$$S(u, r) = \frac{15}{4(r + u)^5} + \frac{15}{8 r^2(r + u)^3} = \frac{45}{8 r^5} + O(r^{-6}) \quad (r \to \infty\text{ at fixed }u).$$

### Proof of Theorem 4
1. Direct differentiation gives $\partial_v\left[\frac{(v-u)^{\ell+1}}{v^{\ell+1}}\right] = (\ell+1)\frac{(v-u)^\ell}{v^{\ell+2}}(v - (v-u)) = (\ell+1) u \frac{(v-u)^\ell}{v^{\ell+2}}$, so $\partial_v F_0^{(\ell)} = (\ell+1)\frac{(v-u)^\ell}{u^\ell v^{\ell+2}}$. Differentiating in $u$: $\partial_u\left[\frac{(v-u)^\ell}{u^\ell}\right] = -\ell\frac{(v-u)^{\ell-1}}{u^{\ell+1}}(u + (v-u)) = -\ell v\frac{(v-u)^{\ell-1}}{u^{\ell+1}}$, whence $\partial_u\partial_v F_0^{(\ell)} = -\ell(\ell+1)\frac{(v-u)^{\ell-1}}{(uv)^{\ell+1}} = -\frac{\ell(\ell+1)}{(v-u)^2} F_0^{(\ell)}$. Since $\partial_t(v - u) = 0$, $[\partial_t, \mathcal{L}_\ell] = 0$, so every $F_k^{(\ell)}$ solves $\mathcal{L}_\ell F_k^{(\ell)} = 0$. At $r \to \infty$, $F_0^{(\ell)} = u^{-(\ell+1)}(1 + u/(2r))^{-(\ell+1)} \to u^{-(\ell+1)}$, and differentiating $k$ times in $u$ at fixed $r$ gives $\lim_{r\to\infty} F_k^{(\ell)}(u, r) = \frac{(-1)^k}{(\ell+1)_k}\partial_u^k(u^{-(\ell+1)}) = u^{-(\ell+1+k)}$.
2. By the generalized binomial theorem for $|u/(2r)| < 1$,
$$F_0^{(\ell)}(u, r) = u^{-(\ell+1)}\left(1 + \frac{u}{2r}\right)^{-(\ell+1)} = \sum_{j=0}^\infty \binom{-(\ell+1)}{j} \frac{u^{j-\ell-1}}{2^j r^j}.$$
At $j = \ell+1$, the exponent of $u$ is $0$ and $\binom{-(\ell+1)}{\ell+1} = (-1)^{\ell+1}\binom{2\ell+1}{\ell+1}$. Since $\partial_t = \partial_u|_r$, differentiating the convergent power series $k \ge 1$ times with respect to $u$ at fixed $r$ annihilates the $u$-independent $j = \ell+1$ term identically.
3. (a) Taking $[r^{-3}]$ of $\Phi = \sum_{k=0}^K c_k F_k^{(2)} + R_K$ and using part 2 gives $[r^{-3}]\Phi(u, r) = -\frac{5}{4} c_0 + [r^{-3}] R_K(u, r)$; letting $u \to \infty$ and using (i) gives $c_0 = -\frac{4}{5}\lim_{u\to\infty}[r^{-3}]\Phi(u, r)$. (b) If that limit is $0$, then $c_0 = 0$, and by part 1, $\Phi^{\infty}(u) = \sum_{k=1}^K c_k u^{-(3+k)} + R_K^{\infty}(u)$; every term of the finite sum is $O(u^{-4})$ for $u \ge u_1 > 0$, and $R_K^{\infty} = O(u^{-4})$ by (ii). (c) Differentiating, $\partial_u\Phi^{\infty}(u) = -\sum_{k=1}^K (3+k) c_k u^{-(4+k)} + \partial_u R_K^{\infty}(u) = O(u^{-5})$ by (iii). For $\Phi = R_K = W$ (all $c_k = 0$), part 4 gives $[r^{-3}]R_K \equiv 0$, so (i) holds, but $R_K^{\infty} = u^{-3}$ violates (ii), and indeed $\Phi^{\infty} = u^{-3}$; so (b) fails without (ii).
4. Since $(r+u)^{-3} = r^{-3}(1 + u/r)^{-3} = r^{-3} - 3u r^{-4} + O(r^{-5})$ at fixed $u$, we have $\lim_{r\to\infty} W(u, r) = \lim_{r\to\infty} F_0^{(2)}(u, r) = u^{-3}$ and $[r^{-3}]W = -\frac{5}{4} + \frac{5}{4} = 0$. In $(u, v)$ coordinates, $r + u = (v+u)/2$, so $\frac{5}{4}(r+u)^{-3} = 10(v+u)^{-3}$. Applying $\mathcal{L}_2 = \partial_u\partial_v + \frac{6}{(v-u)^2}$ gives
$$S = 10\left(\frac{12}{(v+u)^5} + \frac{6}{(v-u)^2(v+u)^3}\right) = \frac{15}{4(r+u)^5} + \frac{15}{8 r^2(r+u)^3} = \frac{45}{8 r^5} + O(r^{-6}). \quad \square$$

---

## 6. Theorem 5: Teukolsky--Starobinsky Positivity, Quadratic Angular Selection Rules, and Remark 5.3

### Statement of Theorem 5
1. **(Teukolsky--Starobinsky algebraic coupling)** For linearized gravitational perturbations ($s = \pm 2$) of subextremal Kerr $(M, a)$, the zero-frequency Teukolsky--Starobinsky constant coupling $\Psi_0$ and $\Psi_4$ satisfies
$$|C_{\ell, m}(0)|^2 = \big[(\ell - 1)\ell(\ell + 1)(\ell + 2)\big]^2 = 16\,\big(\mathrm{eig}_\ell(\eth_{\mathrm{NP}}^4)\big)^2 = \begin{cases} 576 & (\ell = 2), \\ 14400 & (\ell = 3), \\ 129600 & (\ell = 4), \end{cases}$$
strictly positive for every radiative multipole $\ell \ge 2$ (and vanishing at $\ell = 1$). On Schwarzschild ($a = 0$), the exact finite-frequency identity $|C_{\ell, m}(\omega)|^2 = [(\ell-1)\ell(\ell+1)(\ell+2)]^2 + 144 M^2 \omega^2 \ge |C_{\ell, m}(0)|^2 > 0$ holds for all $\omega \in \mathbb{R}$.
2. **(Quadratic $\ell = 2 \times \ell = 2$ selection rules)** For axisymmetric even-parity quadrupole perturbations ($ {}_{\pm 2}Y_{2,0}(\theta) \propto 1 - x^2$, $x = \cos\theta$), the exact rational overlap integrals with Legendre harmonics $P_\ell(x)$ are
$$\int_{-1}^{1} (1 - x^2)^2 P_\ell(x)\,dx = \begin{cases} 16/15 & (\ell = 0), \\ -32/105 & (\ell = 2), \\ 0 & (\ell = 3), \\ 16/315 & (\ell = 4), \\ 0 & (\ell \ge 5). \end{cases}$$
In particular, the axisymmetric even-parity product of two $\ell = 2$ modes has nonzero overlap with $\ell = 0, 2, 4$ and zero overlap with $\ell = 3$ (and with $\ell \ge 5$). These are statements about angular integrals only. For orientation: by Theorem 4(1), the linear $\ell = 4$ tail at null infinity is $F_1^{(4)}|_{\mathscr{I}^+} = u^{-6}$ (news of order $u^{-7}$), and a tail one power slower, $F_0^{(4)}|_{\mathscr{I}^+} = u^{-5}$, gives news $-5u^{-6}$, which still decays faster than $u^{-4}$; any such rate for the actual nonlinear $\ell = 4$ component is an assumption, not a result of this submission. (Revision 3: the earlier text gave the $\ell = 4$ rate as $u^{-9}$, which was wrong, and stated that $\ell = 2 \times \ell = 2 \to \ell = 2$ is the only quadratic channel able to threaten the threshold $u^{-4}$. That statement is withdrawn: only the angular integrals above are established, the $\ell = 4$ decay is assumed, and only axisymmetric even-parity quadrupole first-order data are considered; other first-order multipoles, non-axisymmetric or odd-parity modes, the spin-weighted structure of the actual quadratic sources, and higher-order couplings are not analysed.)
3. **(Remark 5.3; formerly the Conditional Reduction Corollary, withdrawn as a reduction in Revision 3)** Let $(\gamma, k) \in \mathcal{D}_R(b)$ be any restricted initial data set for subextremal Kerr $b = (M, a)$ whose maximal globally hyperbolic development satisfies:
   - (H1) Complete future null infinity ($u_* = \infty$) with Bondi--Sachs peeling (Theorem 1(b)) settling down to a subextremal Kerr final state $(M_f, a_f)$ with $\Psi_0^1(u, \theta)$ uniformly bounded on $S^2$ as $u \to \infty$;
   - (H2) A late-time expansion of the shear $\sigma^0(u, \theta) = c_3(\theta) u^{-3} + O(u^{-3-\delta})$, $N(u, \theta) = -3 c_3(\theta) u^{-4} + O(u^{-4-\delta})$ ($\delta > 0$) in the final Kerr rest frame, differentiable term by term as in Theorem 3; and
   - (H3) For each $|m| \le 2$, the $\ell = 2$ projection $(\sigma^0)_{2,m}(u)$ equals $\Phi_{2,m}^{\infty}(u) = \lim_{r\to\infty}\Phi_{2,m}(u, r)$ for a quadrupole wave-zone scalar $\Phi_{2,m}$ with a decomposition as in Theorem 4(3) whose remainder satisfies **all three** conditions (i) $\lim_{u\to\infty}[r^{-3}]R_K = 0$, (ii) $R_K^{\infty} = O(u^{-4})$, (iii) $\partial_u R_K^{\infty} = O(u^{-5})$; and $\lim_{u\to\infty}[r^{-3}]\Phi_{2,m}(u, r)$ is fixed by $G_m$ so that it vanishes when $G_m = 0$. (Revision 2: conditions (ii) and (iii) were missing; without them the example $W$ of Theorem 4(4) satisfies the old (H3).)

   Then $c_3(\theta) \equiv 0$ on $S^2$, and therefore $\lim_{u \to \infty} u^4\,|N|(u) = 0$ in **every** Bondi frame (by Theorem 1(a)).

   *This is not a reduction of `PC-90868` (Revision 3).* Under peeling, settling to Kerr and (H2), the bounded-$\Psi_0^1$ part of (H1) is **equivalent** to $c_{3;\ell,m} = 0$ for all $\ell \ge 3$ (Theorem 3(2)), and (H3), together with $G_m = 0$ (Theorem 2(3), which uses only the peeling in (H1)), gives $(\sigma^0)_{2,m} = O(u^{-4})$ by Theorem 4(3)(b), that is $c_{3;2,m} = 0$. So the hypotheses already contain the conclusion $c_3 \equiv 0$, and the remark only records how the threshold reads in terms of $\Psi_0^1$ and the quadrupole wave-zone data. We do not know hypotheses that are shown to be weaker than the conclusion and still imply it.

### Proof of Theorem 5
1. Follows directly from the eigenvalue $\eth_{\mathrm{NP}}^4({}_{-2}Y_{\ell,m}) = \frac{1}{4}(\ell-1)\ell(\ell+1)(\ell+2)\,{}_2 Y_{\ell,m}$ and the standard Schwarzschild Teukolsky--Starobinsky identity $|C_{\ell,m}(\omega)|^2 = [(\ell-1)\ell(\ell+1)(\ell+2)]^2 + 144 M^2 \omega^2$.
2. Expanding $(1 - x^2)^2 = \frac{8}{15} P_0(x) - \frac{16}{21} P_2(x) + \frac{8}{35} P_4(x)$ and using $\int_{-1}^1 P_\ell(x)^2\,dx = \frac{2}{2\ell+1}$ gives $\frac{16}{15}, -\frac{32}{105}, 0, \frac{16}{315}, 0$ respectively.
3. (Remark 5.3; each step reads off a hypothesis, see the remark after its statement.) By Theorem 2(3), which uses the peeling in (H1), $G_m(u) \equiv 0$ for all $u < \infty$. By Theorem 3(2), whose hypotheses are (H1) (peeling, settling to Kerr, bounded $\Psi_0^1$) and (H2) (term-by-term differentiable expansion), $(c_3)_{\ell,m} = 0$ for all $\ell \ge 3$. By (H3), $\lim_{u\to\infty}[r^{-3}]\Phi_{2,m} = 0$, and Theorem 4(3)(b), which uses the remainder bounds (i) and (ii), gives $c_0 = 0$ and $(\sigma^0)_{2,m} = \Phi_{2,m}^{\infty} = O(u^{-4})$; comparing with $(\sigma^0)_{2,m} = c_{3;2,m} u^{-3} + O(u^{-3-\delta})$ from (H2) gives $c_{3;2,m} = 0$ for all $|m| \le 2$ (Theorem 4(3)(c), using (iii), gives in addition $(N)_{2,m} = O(u^{-5})$). Hence $c_3 \equiv 0$, and (H2) gives $N = O(u^{-4-\delta})$, so $\lim_{u\to\infty} u^4 |N|(u) = 0$ in the final Kerr rest frame and, by Theorem 1(a), in every Bondi frame. $\square$

---

## 7. Remaining Open Gaps for `PC-90868`

The conditional results above leave the following open (each of (H1)--(H3) is unproved for data in $\mathcal{D}_R(b)$). Revision 3: under (H2), the hypotheses (H1) and (H3) already contain the conclusion $c_3 \equiv 0$ (Remark 5.3), so proving them would already settle the threshold in the regime of (H2); they are listed as open questions, not as a reduction of `PC-90868`.
1. Establishing global nonlinear stability of subextremal Kerr for $\mathcal{D}_R(b)$ with **complete future null infinity, Sachs peeling, and uniform boundedness of $\Psi_0^1(u,\theta)$ as $u \to \infty$** (removing hypothesis (H1)).
2. Proving or refuting the **late-time expansion hypothesis (H2)**: that the asymptotic shear has a late-time power-law expansion $\sigma^0 = c_3 u^{-3} + O(u^{-3-\delta})$, differentiable term by term in $u$ and $\theta$. Theorem 3 and Remark 5.3 rely on it, and no result we know establishes it for data in $\mathcal{D}_R(b)$.
3. Proving or refuting the **quadrupole wave-zone limit-interchange hypothesis (H3)**, including the remainder bounds (ii)--(iii) of Theorem 4(3), in full nonlinear vacuum general relativity—specifically, determining whether the actual nonlinear Einstein wave-zone sources in the $\ell = 2$ sector cancel at order $O(r^{-5})$ (preserving $c_0 = 0$ and Price's law $N \sim u^{-5}$) or generate a non-canceling $O(r^{-5})$ source of the type exhibited in Theorem 4(4) (which would evade $G_m = 0$ and produce a $u^{-4}$ news tail).

---

## 8. Credit and What Is Added Here (Revision 2)

**Taken from the problem statement #7223** (Yue Ma; remark "An argument for the faster rate (ours, heuristic)" under the Statement, and the remark "Frame"):
- the quadrupole part of the flat-space master scalar at late times in the form $c_0 F_0 + c_1 F_1 + \dots$ with $v = u + 2r$, $F_0 = (v-u)^3/(uv)^3$ (one power slower than Price's rate) and $F_1 = F_0\,(1/u + 1/v)$ (Price's rate); #7223 attributes these profiles to A. Rostworowski, arXiv:2612.11693, whose Eq. (3) gives $\mathcal{F}_0$, $\mathcal{F}_1$ for $\ell = 2$ and whose text gives the general form $(\bar v - \bar u)^{\ell+1}/(\bar v \bar u)^{\ell+1}$ (we opened the arXiv text);
- the $r^{-3}$ coefficients $-5/4$ of $F_0$ and $0$ of $F_1$ at fixed $u$;
- the link of this coefficient to the $r^{-6}$ term of $\Psi_0$, whose $\ell = 2$ part gives the Newman--Penrose constants; the exact conservation of these constants in vacuum, also with radiation, and their vanishing for Kerr (with references to Newman--Penrose 1968, Frauendiener--Goodenbour--Stevens 2024, Grant--Nichols 2022, Bäckdahl 2009, Wu--Shang 2007), hence their vanishing on $\mathcal{D}_R(b)$, suggesting $c_0 = 0$;
- the observation that the argument assumes that the large-$r$ and large-$u$ expansions can be interchanged, which #7223 states is exactly what has to be proved or refuted, and the remark that the conservation law concerns $\ell = 2$ only;
- the frame remark (a supertranslation shifts $u$ by a bounded function; a boost multiplies $u$ by $\Omega$ and $|N|$ by $\Omega^{-2}$), which Theorem 1(a) writes out with explicit bounds.

Theorem 2(1),(2) re-derive known results (conservation and Kerr vanishing of the Newman--Penrose constants) and check them in exact arithmetic; Theorem 4(3)(a) is the #7223 argument written as an identity.

**Added in this submission** (all conditional where stated above):
- the $\ell \ge 3$ logarithmic obstruction of Theorem 3, with the eigenvalue $\Lambda_\ell^{\mathrm{NP}} = -\frac{1}{16}\frac{(\ell+3)!}{(\ell-3)!}$ and the critical exponent $p = 3$, under peeling, settling to Kerr, the term-by-term differentiable expansion of the shear, and bounded $\Psi_0^1$;
- the explicit example $W$ of Theorem 4(4), with its exact source $S$, showing that the vanishing of the $r^{-3}$ coefficient alone does not control the $u^{-3}$ term at null infinity, and the remainder bounds (ii)--(iii) of Theorem 4(3) that this example makes necessary;
- the general-$\ell$ normalisation $F_k^{(\ell)} = \frac{(-1)^k}{(\ell+1)_k}\partial_t^k F_0^{(\ell)}$, the coefficient $(-1)^{\ell+1}2^{-(\ell+1)}\binom{2\ell+1}{\ell+1}$, and its vanishing for all $k \ge 1$;
- the Kerr Bondi-frame purity Lemma 3.1, the explicit 3D translation check of $I_{ab}$, the Teukolsky--Starobinsky and Gaunt-integral values of Theorem 5(1),(2), and the exact-arithmetic verifier. (Revision 3: the former conditional corollary Theorem 5(3) is withdrawn as a contribution; it is kept as Remark 5.3, a reformulation whose hypotheses contain its conclusion.)
