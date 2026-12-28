# RMPR Research and Verification Log -- PC-91245

## Startup and Runtime Binding

- Workflow: `rmpr4-alpha` (`4.0.0-alpha.5`, `manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- Project directory: `/workspace/yang-mills/rmpr4/pc91245_work/`.
- Target: Physics Commons PC-91245 (Issue #11141) -- determine whether $J > J_0(B)$ can ever hold at matched storage response $B = \operatorname{Im} Y(i)$, or prove $J \le J_0(B)$ unconditionally (or freeze strongest unconditional partial theorems).

## Exploratory Phase and Caught Sentinels

1. **Exact First-Harmonic Reduction & Adjoint Sensitivity Scan:**
   - Derived $J = \frac{1}{2}(B a_1 - A b_1)$ and the adjoint equation $(-B\frac{d}{dt} + 4 S^3)\psi = 4 S^3\sin t$.
   - Evaluated the small-loss sensitivity $\sigma(B, r) = (\partial J / \partial A)|_{A=0}$ across $B \in [0.005, 200]$ and $r \in [10^{-4}, 10^4]$: $\sigma(B, r) < 0$ everywhere, with $\sigma \approx -0.06$ to $-0.11$ at $B = 0.005$ (reflecting the $O(B^{1/3})$ night-side cooling tail) and $\sigma \sim -1.44 / B^3$ as $B \to \infty$.
2. **Caught Sentinel #1 (Fourier Aliasing False Positive at $B = 200, 1000$):**
   - An initial $N = 128$ collocation scan at $B = 200, 1000$ with $r = 10^5$ produced tiny apparent positive differences $J - J_0 \approx +2.7 \times 10^{-12}$ and $+1.2 \times 10^{-11}$.
   - Immediate mesh refinement ($N = 64, 128, 256, 512, 1024$) proved this was a pure Fourier-aliasing artifact from the corners of $q(t) = \max(0, \cos t)$ at $t = \pm \pi/2$: at $N = 256, 512, 1024$, $J - J_0$ flipped cleanly negative ($-3.8 \times 10^{-12}$ at $B = 200$, $-1.45 \times 10^{-12}$ at $B = 1000$).
   - Multi-store random search (300 networks, 2--5 stores, $B \in [0.01, 100]$) also yielded $J < J_0(B)$ on every trial.
3. **Caught Sentinel #2 (Adversarial Refutation of Conjectured Ratio Bound):**
   - Random sampling suggested $|\widehat{\Delta L}(k)|\cdot B \le k A |Y(ik)|$ for all $k \ge 2$, but Nelder-Mead adversarial optimization over 3-store networks found a violation at $k = 2$ with ratio $1.0000141787 > 1$.
   - Pivoted immediately to the 100% exact two-line algebraic factorization $r(k^2-1) + ik(1+r^2) = (kr+i)(k+ir)$, giving $|\widehat{\Delta L}(k)| \le k^2 A$ unconditionally, together with the exact closed-form Parseval sum $\sum_{n=1}^{\infty} \frac{n^2}{(4n^2-1)^2} = \frac{\pi^2}{64}$.

## Proof Architecture and Sharpening

1. **Universal Energy & Admittance Bounds (Theorem 1):** Proved $\langle LT, T^4 \rangle \ge 0$ via $\int (T-U_j)U_j^4\,dt = \frac{1}{5r_j}\int (U_j^5)'\,dt = 0$, giving $\|LT\|_{L^2}^2 + \|T^4-S_0^4\|_{L^2}^2 \le \frac{1}{4}-\frac{1}{\pi^2}$, and proved $A_k + B_k > 2B$ for $k \ge 2$ via $k^2(1-r)^2 + kr + (k-2)r^3 > 0$.
2. **Inverse-Positivity $L^\infty$ Enclosure (Theorem 2):** Decomposed $u = u_{\mathrm{lin}} - u_{\mathrm{nl}}$; at the maximum $t_*$ of $u_{\mathrm{nl}}$, the $\ell u_{\mathrm{nl}}(t_*)$ terms cancel identically in $\ell u_{\mathrm{nl}}(t_*) \le R(u(t_*))$, yielding $T(t_*)^4 \ge S_0^4 + \ell u_{\mathrm{lin}}(t_*)$ and $0 \le u_{\mathrm{nl}} \le h(-M_{\mathrm{lin}}(B))$ for all $B \ge 4$.
3. **High-Inertia Exclusion $B \ge 10$ (Theorem 3):** Combined quadratic first-harmonic orthogonality $\langle (u^{(1)})^2, \cos(t+\phi)\rangle = 0$, the exact phase-shifted cosine identity $\alpha_c^2 + \alpha_s^2 = 1 - \frac{\ell(\ell+2A)}{(\ell+A)^2+B^2} < 1$, explicit upper-root exclusion $U_\infty < \ell/(2C_R)$, and a two-regime split ($0 < A \le \alpha B$ vs $A \ge \alpha B$). Certified $[15, +\infty)$ with 1 uniform tail cell and $[10, 15]$ with 11 contiguous rational cells.
4. **All-$B$ Lower Bound on $J_0(B)$ and Large-Loss Exclusion (Theorem 4):** Exploited $q(t) - q(t+\pi) = \cos t$ and $S(t)^{-3} \le \pi^{3/4} + 6\pi/B$ to prove $J_0(B) \ge J_{0,\mathrm{lb}}(B) > 0$ for all $B > 0$ with exact $O(B)$ and $\frac{\ell}{4B}$ asymptotics, excluding $A > A_{\max}(B)$ for every $B > 0$.

## Final Verification

- Built standalone zero-float 96-bit dyadic rational-interval verifier `verify_certificate.py`.
- `python3 -I -B verify_certificate.py`: exit 0, **179/179** exact checks passed, **8/8** adversarial negative controls properly rejected.
- `python3 -I -B -O verify_certificate.py`: exit 2 (fail-closed).
- Recorded exact deterministic output in `check_output.txt`.
