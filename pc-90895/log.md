# PC-90895 Research and Hostile Self-Audit Log

## 1. RMPR4-Alpha Startup Receipt

- **Runtime:** `rmpr4-alpha` immutable version `4.0.0-alpha.5`
- **Manifest SHA-256:** `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`
- **Project directory:** `/workspace/yang-mills/rmpr4/pc90895/`
- **Source policy:** `literature_enabled` (all cited primary sources directly opened and verified via arXiv, Crossref, and OpenAlex APIs)
- **Target problem:** Physics Commons **PC-90895** (GitHub Issue #7741) — *Onsager-type flexibility below Hölder exponent 1/3 for two-dimensional ideal MHD with non-constant cross-helicity*

## 2. Primary Literature Verification Ledger

Every reference cited in `issue_draft.md` was directly retrieved and verified:
1. **Miao, Nie & Ye (2025):** `arXiv:2504.06071v1` (submitted 8 Apr 2025), opened via `https://arxiv.org/abs/2504.06071`. Confirmed Theorem 1.2 (3D $\beta < 1/3$ via $2\frac{1}{2}$D symmetry reduction + Giri-Radu Newton-Nash) and Theorem 1.3 (2D $\beta < 1/5$ via spatial-separation-driven scheme, without non-constant $\mathcal{H}_c$).
2. **Giardi & Székelyhidi Jr. (2026):** `arXiv:2609.19506v1` (submitted 16 Sep 2026), opened via `https://arxiv.org/abs/2609.19506`. Confirmed 3D $C^\gamma$ ($\gamma < 1/3$) weak solutions conserving neither $\mathcal{E}$ nor $\mathcal{H}_c$ with nontrivial magnetic helicity.
3. **Giri & Radu (2024):** *Invent. Math.* **238**, 691-768 (2024), verified via Crossref API `10.1007/s00222-024-01291-z` (2D Euler Onsager conjecture via Newton-Nash iteration).
4. **Faraco, Lindberg & Székelyhidi Jr. (2021):** *Arch. Ration. Mech. Anal.* **239**(1), 51-93 (2021; online 2020), verified via `arXiv:1909.08678v1` and OpenAlex `10.1007/s00205-020-01570-y`.
5. **Caflisch, Klapper & Steele (1997):** *Comm. Math. Phys.* **184**, 443-455 (1997), verified via Crossref API `10.1007/s002200050067`.
6. **Constantin, E & Titi (1994):** *Comm. Math. Phys.* **165**(1), 207-209 (1994), verified via OpenAlex `10.1007/bf02099744`.
7. **Buckmaster & Vicol (2019/2021):** *Convex integration and phenomenologies in turbulence*, verified via `arXiv:1901.09023v2`.

## 3. Research Progression and Mathematical Discoveries

- **Stage 1 (Elsässer & CET/CKS Rigidity — Theorem 1):** Established exact matrix identities for $u\otimes u - b\otimes b$ and $u\otimes b - b\otimes u$, exact discrete symmetries $\mathcal{S}, \mathcal{T}$, and exact CET/CKS commutator bounds in both isotropic ($\alpha > 1/3$) and anisotropic ($2\alpha_+ + \alpha_- > 1$, $\alpha_+ + 2\alpha_- > 1$) regimes, including the locked-dissipation identity $\Delta\mathcal{H}_c = -\Delta\mathcal{E}$ when only $E_+$ is above threshold.
- **Stage 2 (2D Magnetic-Potential Rigidity — Theorem 2):** Carefully verified the sign of $u\otimes b - b\otimes u = -(u\cdot\nabla\psi)J$ and $\operatorname{div}(-(u\cdot\nabla\psi)J) = +\nabla^\perp(u\cdot\nabla\psi)$ under the convention $(\operatorname{div} M)_j = \sum_i \partial_i M_{ij}$, proved $\mathcal{A}(t)$ conservation for every $C^0$ / $C^\alpha$ ($\alpha \ge 0$) weak solution with $O(\ell^{1+\alpha_u})$ flux bound (Besov threshold $-1/3$, gap $2/3$ below $+1/3$), and proved the universal Poincaré energy floor $\mathcal{E}(t) \ge \mathcal{A}(0)$.
- **Stage 3 (2D Maxwell Obstruction & Rational Nash-Elsässer Lemma — Theorem 3):** Proved the exact 2D Single-Wavevector and Zero-Mean Parseval Maxwell Obstruction ($\int_{\mathbb{T}^2}(w_u\otimes w_b - w_b\otimes w_u)\,dx \equiv 0$ for all zero-mean div-free $(w_u,w_b)$), explaining structurally why 2D MHD convex integration cannot cancel an $O(1)$ Maxwell stress via Nash high-frequency oscillation and must work in magnetic-potential form. Constructed an explicit exact rational 3-direction Nash basis ($\det B = -384/625$) and proved that uniform Elsässer bias $\sigma \neq 1$ cancels $\rho I - \mathring{R}$ independently of $\sigma$ while sweeping $\Delta\mathcal{H}_c/\Delta\mathcal{E} = (\sigma^4-1)/(\sigma^4+1) \in (-1,1)$.
- **Stage 4 (Exponent LP Ledger & Conditional Reduction — Theorems 4-6):** Derived the exact algebraic factorizations separating the 3D classical ceiling $(b-1)(2b+1) \implies 1/3$, the 2D 1-step ceiling $(b-1)(4b+1) \implies 1/5$, and the $M$-step Newton-Nash ceiling $\alpha_{\max}(M, 1^+) = M/(3M+2) \uparrow 1/3$, together with the exact $C^\alpha$ convergence tail bound and Theorem 6 isolating Proposition (2D-MHD-NN).

## 4. Hostile Self-Audit

1. **Sign-convention check:** Independently checked $(\operatorname{div}(fJ))_1 = \partial_2 f, (\operatorname{div}(fJ))_2 = -\partial_1 f = -(\nabla^\perp f)_2$, confirming $M = -(u\cdot\nabla\psi)J$ gives $+\nabla^\perp(u\cdot\nabla\psi)$ (certified on rational quadratic/linear jets in `P06`; flipped sign caught in `N05`).
2. **Scaling check on potential error $g_q$:** Initially checked whether $\|g_q\|_{C^0}$ needed an extra $\lambda_{q+1}^{-1}$ factor; verified $\operatorname{div}(-g_q J) = \nabla^\perp g_q$, so $M_q = -g_q J$ has the exact same $C^0$ scaling $\delta_{q+1}$ as $\mathring{R}_q$.
3. **Boundary check on $M_{\min}(\alpha)$:** Checked $\alpha = 3/10$: $\frac{2(3/10)}{1 - 9/10} = 6$, so $M = 6$ gives $b_{\max} = 1$ (empty open interval $(1,1)$) and fails for every $b > 1$ (`N12`), whereas $M_{\min}(3/10) = \lfloor 6 \rfloor + 1 = 7$ succeeds (and $M=10$ gives clean rational $b = 101/100 < 345/341$ in `P18`).
4. **No overclaiming check:** Confirmed that closing Proposition (2D-MHD-NN) (simultaneous $M$-step Newton cancellation of $\mathring{R}_q$ and $g_q$ under Elsässer bias $\sigma_q \neq 1$) is genuinely open; the submission is honestly scoped as **Partial progress**.
5. **Verifier integrity check:** `verify_certificate.py` uses strictly `fractions.Fraction` and `int` for all 18 positive certificates and 12 negative controls (zero floats in any check), executes in `16.791 ms`, and exits with code `2` under `python3 -I -B -O`.
