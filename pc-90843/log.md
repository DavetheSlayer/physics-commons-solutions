# PC-90843 Research, Self-Audit, and Verification Log

- **Problem:** Physics Commons PC-90843 (Issue #6873)
- **Workflow:** RMPR4-alpha (`4.0.0-alpha.5`, manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Workspace:** `/workspace/yang-mills/rmpr4/pc90843/`

## 1. Research Progression & Hostile Self-Audit Findings

1. **Exact Kerr–Schild sign and exterior geometry (Theorem 1).**
   - Verified ingoing Kerr–Schild sign convention $\ell_0 = +1$, $\ell_i = \bigl(\frac{rx+ay}{r^2+a^2}, \frac{ry-ax}{r^2+a^2}, \frac{z}{r}\bigr)$ against the exact Schwarzschild expansions $\theta_+(S_R) = \frac{2(1-2M/R)}{R\sqrt{1+2M/R}}$ and $\theta_-(S_R) = -\frac{2\sqrt{1+2M/R}}{R}$ (confirmed by negative control `NEG-02` that flipping $\ell_0 \to -1$ produces a past-trapped white-hole interior).
   - *Self-audit catch #1:* Initial naive bound on $2|\Gamma(e_a, e_a)\cdot\hat{x}|$ via global $\|\Gamma\|_{\mathrm{op}}$ gave $3.09 > 1.66$, failing to certify positivity of $R\,\theta_+(S_R)$. Resolved by exploiting the exact Kerr–Schild identities $\ell\cdot x = r$ (giving $|\ell - \hat{x}|_\delta < \tfrac{101}{1000}$) and $|e\cdot\nabla r| \le \tfrac{1}{99}|e|_\delta$ for $e \perp \hat{x}$ (giving $|D_e\ell|_\delta \le \tfrac{10000}{9801 R}|e|_\delta$), yielding a clean, closed-form exact rational proof of $R\,\theta_+(S_R) > \tfrac{7}{10} > 0$ (`POS-04`).

2. **Initial-slice area lower bound without $B_2$ (Theorem 2).**
   - *Self-audit catch #2:* Rejected an initial idea to bound Euclidean mean curvature $H_{\mathrm{Euc}}$ pointwise by $H_g$ (false when $g \neq \delta$ for saddle surfaces with large principal curvatures $\pm K$). Also noted that circumradius $\ge \rho_{\min}$ alone does not bound area (thin cigar counterexample), and that outer-trappedness $\theta_+ < 0$ alone does not bound $|H_g|$ (`NEG-06`).
   - Resolved by using BOTH signs of future-trappedness ($\theta_+ < 0$ and $\theta_- < 0 \implies |H_g| < -\operatorname{tr}_\Sigma k \le 6 B_0^2$) together with a self-contained Cartesian monotonicity proof in linear frame coordinates $y = g(p)^{1/2}(x - p)$ requiring only $(B_0, B_1)$ and giving $\operatorname{Area}_g(\Sigma) \ge \pi R_0^2 e^{-\Lambda_* R_0} > 0$ (`POS-09`).

3. **No $k = 0$ subclass in $\mathcal{D}(B)$ (self-audit catch #3).**
   - Checked whether time-symmetric ($k = 0$) data lie in $\mathcal{D}(B)$: **No**, because Condition 1 prescribes the exact ingoing Kerr–Schild exterior on $\{|x| \ge 1\}$, which has nonzero shift $\beta_i = 2H\ell_i$ and nonzero $k_{ij}$ whenever $M > 0$. Avoided any false claim of applying the Riemannian Penrose inequality directly inside $\mathcal{D}(B)$.

4. **Sharp angular radiation bound vs. naive hemisphere lower bound (Theorem 4, self-audit catch #4).**
   - Checked whether $|\vec{P}_B(u)| \le \varepsilon M$ forces every hemisphere to receive $\ge \frac{1-2\varepsilon}{2} M$ of radiated energy: **False**, because radiation concentrated on the equator $\hat{n}\cdot e = 0$ has $\vec{P}_{\mathrm{rad}}\cdot e = 0$ and puts zero energy in the open hemisphere $\{\hat{n}\cdot e < 0\}$ (`NEG-10`). Replaced with the sharp cap upper bound $E(C_\theta(e)) \le \frac{1+\varepsilon}{1+\cos\theta} M$ (`POS-13`), saturated by equal antipodal beams.

5. **Certificate debugging during exact rational implementation.**
   - Caught a non-subextremal Pythagorean test point ($a = 63/440 > 1/10$) in `POS-02`, replaced with exact subextremal triple $(r, a, s) = (3/2, 40/533, 1601/1066)$.
   - Caught arithmetic slip $101008$ vs exact $100992$ in `POS-11` ($208\times 99 + 80400 = 100992$).
   - Fixed independent `rat_sqrt_lower` rounding slack in `POS-16` by defining `delta_lb = 10 * m_lb` directly.
   - Adjusted `NEG-05` test scale from $B_1 = 10^6$ to $B_1 = 10^7$ so the $> 10^6$ shrinkage factor holds strictly including the $+6 B_0^2$ term.

## 2. Final Verification Receipt (Synchronized with `check_output.txt`)

- **Normal run:** `python3 -I -B verify_certificate.py` -> exit code `0`, `ALL_CHECKS_PASSED`.
- **Counts:** `16/16` positive certificates passed, `12/12` adversarial negative controls passed (`28/28` total).
- **Runtime:** `42.713 ms`.
- **`-O` guard run:** `python3 -O -I -B verify_certificate.py` -> exit code `2` (`ERROR: verify_certificate.py must not be run with -O (__debug__ is False).`).
- **Literature verification:** Classical references (Penrose 1965, Hawking 1971, Witten 1981, Schoen–Yau 1982) checked via web search for exact titles and DOIs; remaining references taken directly from the verified PC-90843 problem statement.
