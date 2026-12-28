# Results Summary: PC-090941

**Status:** Partial progress (five proved theorems bracketing the open question from both sides, plus standalone pure-Python exact rational verification).

## Proved Theorems

1. **Theorem 1 (Sharp coupled lower bound on barrier height, $C_{\mathrm{PI}}$, $C_{\mathrm{mLSI}}$, and single-stage proximal sampler):**
   For every $d \ge 2$, $\overline{L} \ge 5$, and $M \ge d + \overline{L}$, the explicit balanced double-well potential
   $$V_{\alpha, \sigma}(x) = \frac{x_1^2}{2\sigma^2} - \frac{\alpha}{2}\log\!\left(1 + \frac{x_1^2}{\alpha}\right) + \frac{1}{2}\sum_{j=2}^d x_j^2 \qquad \left(\alpha = \frac{\overline{L}-1}{2},\; \sigma^2 = \frac{2(M-d+1)}{\overline{L}+1}\right)$$
   lies in $\mathcal{V}(d, \overline{L}, M)$ (with exact uniform OU-path Hessian eigenvalues in $[-(2\alpha+1), 9/8]$), has barrier height $\Omega(\overline{L}\log((M-d)/\overline{L}))$, and satisfies
   $$C_{\mathrm{mLSI}}(\pi_{V_{\alpha,\sigma}}) \ge C_{\mathrm{PI}}(\pi_{V_{\alpha,\sigma}}) > \left(\frac{2(M - d + 1)}{e(\overline{L} + 1)}\right)^{(\overline{L}+1)/4} - 1,$$
   $$C_{\mathrm{PI}}(\mathbf{P}^{(T)}) > \sqrt{\frac{T - 1}{2}} \left(\frac{2(M - d + 1)}{e(\overline{L} + 1)}\right)^{(\overline{L}+1)/4} \quad (\forall T > 1).$$
   This proves sharpness of the coupled exponent in He, Lei, Shao, and Zhang (2025, arXiv:2507.11236v4, Theorem 2) and rules out resolving PC-090941 positively via global functional inequalities or single-stage proximal sampling.

2. **Theorem 2 (No-Go barrier for Gaussian-base disjoint-ball packing lower bounds):**
   For any isotropic Gaussian base $p_0 = \mathcal{N}(0, \sigma_0^2 I_d)$ ($\sigma_0 > 0$), $w \in (0, 1/2]$, and any packing of $N$ pairwise disjoint balls $B_r(v_j)$ on a sphere of radius $R \ge 3r$ supporting perturbations $p_{v_j} = (1-w)p_0 + w q_{v_j}$ satisfying OU-path $\overline{L}$-log-smoothness,
   $$N \le w^{-73} \exp\!\bigl(820(\overline{L} + 1)\bigr).$$
   This rules out resolving PC-090941 negatively via any Proposition 1-type Gaussian-base disjoint-ball packing construction.

3. **Theorem 3 (Sub-dimensional $\exp(\Omega(\overline{L}))$ oracle lower bound with sharpened constant):**
   For every $d \ge 4$, $k \in \{4, \dots, d\}$, and $\varepsilon \in (0, 1/4)$, any randomized adaptive exact first-order algorithm on $\mathcal{V}(d, C_0 k, d + 26 k)$ ($C_0 = 3 \times 10^7$, sharpening Proposition 1's $2 \times 10^8$ by $> 6.6\times$) requires $Q \ge \frac{1}{2}(3/2)^{k-2} = \exp(\Omega(\overline{L}))$ queries. For $d \ge 104$ and $4 \le k \le \lfloor d/26 \rfloor$, this holds at the minimum second moment $M = 2d$ in the sub-dimensional regime $\overline{L} \ll d$.

4. **Theorem 4 (Fixed-dimension deterministic polynomial upper bound & regime localization):**
   A deterministic first-order Taylor-grid quadrature estimates $\Delta F(V)$ to error $< \varepsilon$ with probability $1$ on all of $\mathcal{V}(d, \overline{L}, M)$ using at most $(2 + 4\sqrt{2 d \overline{L} M}/\varepsilon)^d$ queries, ruling out fixed-$d$ disproofs (such as $\varepsilon^{-\Omega(\overline{L})}$ at fixed $d$) and localizing the open question strictly to joint $d, \overline{L} \to \infty$.

5. **Theorem 5 (Geometric-schedule stagewise decoupling):**
   Along the dyadic schedule $s_j = 2^j s_{\min}$, the one-stage variance conservation ratio between $\nu_{s_j}$ and $\nu_{s_{j+1}}$ is strictly below $2^{\overline{L}+1}$ for every $V \in \mathcal{V}(d, \overline{L}, M)$, decomposing the coupled factor of He et al. (2025, Theorem 1) into $O(\log(\overline{L}(M+\overline{L}d)/\varepsilon^2))$ decoupled stages.

## Verification Summary

- Verifier: `verify_certificate.py` (pure Python stdlib `int`/`Fraction`, zero external dependencies, zero floats anywhere).
- Command: `python3 -I -B verify_certificate.py` -> **PASS** (`326` exact rational checks + `8/8` adversarial negative controls rejected in `0.013 s`).
- Fail-closed check: `python3 -I -B -O verify_certificate.py` -> exit code `2`.
