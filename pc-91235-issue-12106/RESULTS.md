# Results Summary: PC-91235

**Problem:** PC-91235 (proposal #10980). First filed as issue #12106 under the wrong number PC-090941; PC-90941 (proposal #8114) is a different question about annealed importance sampling, which this work does not address.

**Status:** Partial progress. PC-91235 has been answered **No** by N. Polikarpova (#12069) and D. Titov (#12084, accepted); priority for the negative answer belongs to those works. Theorems 1-4 below add results beyond them (see "What is added" and proof.md, Section 9). Theorem 5 is a known step from He, Lei, Shao, and Zhang and is not an added result. Exact rational inputs are checked by a standalone pure-Python verifier.

## Theorems

1. **Theorem 1 (Coupled lower bound on barrier height, $C_{\mathrm{PI}}$, $C_{\mathrm{mLSI}}$, and single-stage proximal sampler):**
   For every $d \ge 2$, $\overline{L} \ge 5$, and $M \ge d + \overline{L}$, the explicit balanced double-well potential
   $$V_{\alpha, \sigma}(x) = \frac{x_1^2}{2\sigma^2} - \frac{\alpha}{2}\log\!\left(1 + \frac{x_1^2}{\alpha}\right) + \frac{1}{2}\sum_{j=2}^d x_j^2 \qquad \left(\alpha = \frac{\overline{L}-1}{2},\; \sigma^2 = \frac{2(M-d+1)}{\overline{L}+1}\right)$$
   lies in $\mathcal{V}(d, \overline{L}, M)$ (with uniform OU-path Hessian eigenvalues in $[-(2\alpha+1), 9/8]$), has barrier height $\Omega(\overline{L}\log((M-d)/\overline{L}))$, and satisfies, with $C_{\mathrm{PI}}$ and $C_{\mathrm{mLSI}}$ as in eqs. (2) and (3) of He, Lei, Shao, and Zhang (arXiv:2507.11236v4),
   $$C_{\mathrm{PI}}(\pi_{V_{\alpha,\sigma}}) > \left(\frac{2(M - d + 1)}{e(\overline{L} + 1)}\right)^{(\overline{L}+1)/4} - 1, \qquad C_{\mathrm{mLSI}}(\pi_{V_{\alpha,\sigma}}) \ge \frac{1}{2} C_{\mathrm{PI}}(\pi_{V_{\alpha,\sigma}}),$$
   $$C_{\mathrm{PI}}(\mathbf{P}^{(T)}) > \sqrt{\frac{T - 1}{2}} \left(\frac{2(M - d + 1)}{e(\overline{L} + 1)}\right)^{(\overline{L}+1)/4} \quad (\forall T > 1).$$
   In this normalisation a standard Gaussian has $C_{\mathrm{PI}} = 1$ and $C_{\mathrm{mLSI}} = 1/2$, so the factor $1/2$ cannot be dropped in general. No sharpness is claimed: the exponent $(\overline{L}+1)/4$ is a quarter of the exponent $\overline{L}+1$ in the upper bound $O(\lambda^2)^{\overline{L}+1}$ of Theorem 2 of He et al., and the bases differ.

2. **Theorem 2 (Limitation of Gaussian-base disjoint-ball packings):**
   For any isotropic Gaussian base $p_0 = \mathcal{N}(0, \sigma_0^2 I_d)$ ($\sigma_0 > 0$), $w \in (0, 1/2]$, and any packing of $N$ pairwise disjoint balls $B_r(v_j)$ on a sphere of radius $R \ge 3r$ supporting perturbations $p_{v_j} = (1-w)p_0 + w q_{v_j}$ satisfying OU-path $\overline{L}$-log-smoothness,
   $$N \le w^{-73} \exp\!\bigl(820(\overline{L} + 1)\bigr).$$
   So a Proposition 1-type construction cannot by itself go beyond $\exp(O(\overline{L} + \log(1/w)))$ hidden instances. #12069 and #12084 use different constructions.

3. **Theorem 3 (Proposition 1 of #10980 in $k$ coordinates, with new constants):**
   A direct extension of Proposition 1 of proposal #10980: that proposition in $k$ coordinates, times a standard Gaussian in the other $d - k$ coordinates, with new constants ($R = 8\sqrt{k}$, $r = 2\sqrt{k}$, $c = 7500$, threshold $3/4$). For every $d \ge 4$, $k \in \{4, \dots, d\}$, and $\varepsilon \in (0, 1/4)$, any randomized adaptive exact first-order algorithm on $\mathcal{V}(d, C_0 k, d + 26 k)$ ($C_0 = 3 \times 10^7$ in place of $2 \times 10^8$) requires $Q \ge \frac{1}{2}(3/2)^{k-2} = \exp(\Omega(\overline{L}))$ queries. For $d \ge 104$ and $4 \le k \le \lfloor d/26 \rfloor$ this holds at $M = 2d$. It is weaker than the lower bounds of #12069 and #12084 where those apply.

4. **Theorem 4 (Fixed-dimension deterministic polynomial upper bound):**
   A deterministic first-order Taylor-grid quadrature estimates $\Delta F(V)$ to error $< \varepsilon$ with probability $1$ on all of $\mathcal{V}(d, \overline{L}, M)$ using at most $(2 + 4\sqrt{2 d \overline{L} M}/\varepsilon)^d$ queries. So any super-polynomial lower bound needs $d \to \infty$, as in #12069 and #12084.

5. **Theorem 5 (Known step: He, Lei, Shao, and Zhang, arXiv:2507.11236v4):**
   This is their approximate conservation of variance bound (arXiv:2507.11236v4, Theorem 6, applied in Section 1.2 with the covariance bound $1/s + L_s/(s(1+s))$), with $L_s \le \overline{L}$ over $[s_1, s_2]$.
   Along the dyadic schedule $s_j = 2^j s_{\min}$, the one-stage variance ratio between $\nu_{s_j}$ and $\nu_{s_{j+1}}$ is at most $2^{\overline{L}+1}$ for every $V \in \mathcal{V}(d, \overline{L}, M)$, splitting the coupled factor of He et al. (2025, Theorem 1) into $O(\log(\overline{L}(M+\overline{L}d)/\varepsilon^2))$ stages. This is an analysis tool only.

## What is added beyond #12069 and #12084

- Lower bounds on functional-inequality constants (Poincaré, modified log-Sobolev, proximal-sampler Poincaré) for an explicit family in the class (Theorem 1); these are different quantities from query complexity.
- A limitation of Proposition 1-type Gaussian-base packings (Theorem 2).
- Proposition 1 of #10980 in $k$ coordinates at every $(d, k)$, including $M = 2d$ (Theorem 3).
- A fixed-dimension polynomial upper bound (Theorem 4).

Theorem 5 is not among the added results: it is the known variance bound of He, Lei, Shao, and Zhang cited above.

## Revision 2 (2026-12-28)

- Re-filed under PC-91235 (was PC-090941). Credited #12069 and #12084 (answer No) and removed the statements that the question is open.
- Theorem 3 is presented as a direct extension of Proposition 1 of #10980, not a main new lower bound.
- Theorem 1(3) corrected to $C_{\mathrm{mLSI}} \ge C_{\mathrm{PI}}/2$ (normalisation of eq. (3) of He et al.); the claims of sharpness and of resolving the tightness of their Theorem 2 are withdrawn.
- Details: REVISIONS.md.

## Revision 3 (2026-12-29)

- Theorem 5 attributed to He, Lei, Shao, and Zhang (arXiv:2507.11236v4, Theorem 6 and Section 1.2) and removed from "What is added".
- The outer inequality of Theorem 5 is now stated as non-strict, so that it also holds for constant $f$.

## Verification Summary

- Verifier: `verify_certificate.py` (pure Python stdlib `int`/`Fraction`, no external dependencies, no floats, no timing). It checks the exact rational inputs of proof.md and the attribution of Theorem 5 in proof.md and RESULTS.md; the analytic steps are written out in proof.md.
- Command: `GOMAXPROCS=1 python3 verify_certificate.py` -> **PASS** (`422` checks + `17/17` negative controls rejected), exit code 0. The saved output `check_output.txt` is byte-identical on rerun.
- Fail-closed check: `python3 -O verify_certificate.py` -> exit code `2`.
