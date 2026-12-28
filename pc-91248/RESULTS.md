# PC-91248 Technical Summary (Certified Partial Progress)

**Problem:** Physics Commons PC-91248 (Issue #11177) -- *Can more than thirteen strictly stable zonal ice climates coexist under the same annual forcing?*

**Result:** **Partial progress** (5 exact unconditional theorems certified by a standalone zero-float pure-Python verifier: `180` exact checks + `9` adversarial negative controls = `189` total checks in `0.838s`).

## Proved Theorems

1. **Theorem 1 (Exact Obliquity Trichotomy & Complete Elliptic Characterization):**
   - Exact equatorial curvature formula $S(0) = \frac{8}{\pi^2} E(s^2)$ and $S''(0) = \frac{8}{\pi^2}(K(s^2) - 2 E(s^2))$ for $s = \sin\beta$.
   - Positive-coefficient series $g(m) = \frac{2}{\pi}(K(m) - 2 E(m)) = -1 + \sum_{n=1}^\infty a_n \frac{2n+1}{2n-1} m^n$ proving strict monotonicity/convexity and unique critical obliquity $m_2 = s_2^2 \in [\frac{82611476}{10^8}, \frac{82611477}{10^8}]$, $s_2 \in [\frac{90890855}{10^8}, \frac{90890856}{10^8}]$ ($\beta_2 \approx 65.3550^\circ$).
   - Complete trichotomy: $0 < \beta \le \pi/4$ (strictly decreasing on $[0, \pi/2]$, signs $(+,-)$, $m \le 2$, no `101`); $\pi/4 < \beta < \beta_2$ (unique interior minimum, signs $(-,+,-,+)$, $m \le 4$, no `01010`); $\beta_2 \le \beta < \pi/2$ (strictly increasing on $[0, \pi/2]$, signs $(-,+)$, $m \le 2$, no `010`).

2. **Theorem 2 (Exact Legendre Spectral Basis, Positive Power Series for $G_0$, M-Matrix Structure, and Bifurcation Constraints):**
   - Exact eigenbases $\mathcal{L}_0 P_n = (1 + d^2 n(n+1)) P_n$ ($n \ge 0$) and $\mathcal{L}_1 P_n^1 = (1 + d^2 n(n+1)) P_n^1$ ($n \ge 1$) in $x = \sin\phi \in [-1, 1]$.
   - Globally convergent positive-coefficient power series $l(x) = \sum_{k=0}^\infty c_k (\frac{1+x}{2})^k$, $c_{k+1} = \frac{k(k+1) + d^{-2}}{(k+1)^2} c_k$, with exact Wronskian $W_0 = 2 d^2 l(0) l'(0)$ and geometric tail bounds for $N \ge \lceil d^{-2} \rceil$.
   - Exact M-matrix structure ($M^{-1} > 0$ entrywise at every strictly stable profile), yielding: (a) strict monotonicity of every stable branch in $h$ ($\sigma_i \frac{dx_i}{dh} > 0$), and (b) impossibility of symmetry-breaking pitchfork bifurcations from any even strictly stable climate (Perron--Frobenius eigenvector of $\lambda_{\min}(M)$ is strictly positive, hence even).

3. **Theorem 3 (Universal Unconditional Large-Diffusion Rigidity):**
   - Uniform flux-integral slope bound $|U'(x)| \le \frac{S_{\max} - c S_{\min}}{d^2}$ for all $x \in (-1, 1)$ and all stationary solutions $U$.
   - Universal margin-count bound $m < \frac{2(S_{\max} - c S_{\min})}{(1-c) S_{\min} d^2}$ via $Q[1] > 0$.
   - Unconditional rigidity: for $d^2 \ge \frac{2(S_{\max} - c S_{\min})}{(1-c) S_{\min}}$, no partial-ice profile ($m \ge 1$) is strictly stable, so at most $2$ climates coexist (e.g., $d^2 \ge 7/3$ at $\sin\beta = 4/5, c = 1/2$).

4. **Theorem 4 (Variation-Diminishing Property of $U_1$ and Quantitative Weak-Contrast Bound):**
   - Elementary maximum-principle proof that $U_1 = \mathcal{L}_0^{-1} S$ preserves the exact obliquity trichotomy of $S$ at every $d > 0$.
   - Quantitative weak-contrast theorem: for any regular value $h$ of $U_1$ and explicit $1 - c < \min(\frac{\eta}{S_{\max}}, \frac{\mu d^2}{2 S_{\max}}, \frac{\mu}{8 S_{\max} G_0^{\max}})$, at most $13$ strictly stable climates coexist (and at most $5$ when $\beta \le \pi/4$ or $\beta \ge \beta_2$), via P-matrix / Gale--Nikaido global univalence.

5. **Theorem 5 (Certified Sharp Obstruction to Monotonicity-Only Proofs):**
   - For the explicit degree-6 even positive polynomial $S(x) = \frac{1}{5} + \frac{653}{5000} x^2 - \frac{9}{25} x^4 + \frac{1}{3} x^6$ (strictly increasing on $(0, 1]$, only 2 monotone intervals $(-, +)$) at $(d, c, h) = (\frac{1}{5}, \frac{1}{20}, \frac{543}{5000})$, **7 distinct strictly stable climates** coexist (all-ice, all-water, two `01`, two `10`, and symmetric `101` with $\lambda_{\min}(M) \ge 0.04299 > 0$), beating the naive 5-climate monotone-hemisphere bound.
   - Global phase consistency holds automatically by the maximum principle from $c S_{\max} = \frac{4559}{300000} < \frac{543}{5000} = h < \frac{1}{5} = S_{\min}$.

## What Remains Open

Resolving the full global bound $\le 13$ across the remaining intermediate finite-diffusion, finite-contrast regime ($0 < d < \sqrt{\frac{2(S_{\max} - c S_{\min})}{(1-c) S_{\min}}}$ and $c$ not close to $1$) for the **exact** orbital insolation $S(\phi)$. Theorem 5 proves that any such resolution must use quantitative/unimodality properties of the exact orbital $S(\phi)$ beyond the sign pattern of $S'$. Exploratory numerical scans of 1-margin and 2-margin profiles on the exact orbital $S(\phi)$ found no counterexample.
